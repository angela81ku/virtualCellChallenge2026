#!/usr/bin/env python3
"""Do TF targets transfer across cell lines better than non-TFs?

Using the perturbations shared by the K562 x RPE1 pseudo-bulks, correlate the two log2FC
vectors one perturbation at a time, then compare the TF and non-TF groups. This decides
whether TF-specific tools like CellOracle have any headroom.

    uv run python scripts/05_tf_transfer.py

Only needs the two bulk files (450 MB together), no single-cell data, and runs locally.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy import stats

from vcc.contracts import GeneSpace
from vcc.data.delta_table import build_delta_table
from vcc.data.gene_classes import composition, is_transcription_factor


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument("--target", type=Path, default=Path("data/public/rpe1_raw_bulk.h5ad"))
    ap.add_argument("--perts", type=Path, default=Path("data/reference/pert_counts.csv"))
    args = ap.parse_args()

    gene_space = GeneSpace.official()

    if args.perts.exists():
        official = [
            line.strip() for line in args.perts.read_text().splitlines()[1:] if line.strip()
        ]
        comp = composition(official)
        print(f"Composition of the official {comp['total']} targets")
        print(
            f"  sequence-specific TF   {comp['transcription_factor']:4d}"
            f"  ({comp['transcription_factor'] / comp['total']:.1%})"
            f"  of which zinc-finger {comp['zinc_finger']}"
        )
        print(
            f"  chromatin/co-factor    {comp['chromatin_cofactor']:4d}"
            f"  ({comp['chromatin_cofactor'] / comp['total']:.1%})"
        )
        print(
            f"  neither                {comp['neither']:4d}  "
            f"({comp['neither'] / comp['total']:.1%})\n"
        )

    src = build_delta_table(args.source, gene_space)
    tgt = build_delta_table(args.target, gene_space)
    shared = sorted(set(src.log2fc) & set(tgt.log2fc))
    mask = src.covered_genes & tgt.covered_genes
    print(f"{args.source.stem}: {len(src):,} perts / {args.target.stem}: {len(tgt):,} perts")
    print(
        f"{len(shared):,} shared perturbations, {int(mask.sum()):,} genes measured on both sides\n"
    )

    rows = []
    for target in shared:
        a, b = src.log2fc[target][mask], tgt.log2fc[target][mask]
        if a.std() < 1e-9 or b.std() < 1e-9:
            continue  # an all-zero vector has no correlation
        rows.append((float(np.corrcoef(a, b)[0, 1]), is_transcription_factor(target)))

    tf = np.array([r for r, flag in rows if flag])
    non_tf = np.array([r for r, flag in rows if not flag])
    if len(tf) == 0 or len(non_tf) == 0:
        print("one of the groups is empty, nothing to compare")
        return 1

    print(f"{'group':<8}{'n':>7}{'median r':>10}{'mean r':>10}{'r>0.2':>9}")
    for name, values in (("TF", tf), ("non-TF", non_tf)):
        print(
            f"{name:<8}{len(values):>7}{np.median(values):>10.4f}"
            f"{values.mean():>10.4f}{(values > 0.2).mean():>9.1%}"
        )

    u = stats.mannwhitneyu(tf, non_tf, alternative="two-sided")
    print(f"\nMann-Whitney U  p = {u.pvalue:.3g}")
    print(f"median difference (TF - non-TF) = {np.median(tf) - np.median(non_tf):+.4f}")
    print("\nnegative = TFs transfer worse -> a TF model works on the panel's hardest subset")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
