#!/usr/bin/env python3
"""Measure how much of a perturbation effect survives the move from one cell line to another.

This is the premise of the whole delta lookup strategy. If K562 effects do not transfer at all,
the lookup table is useless and we need a different approach.

Outside analysis claims only 0.016-0.037 survives across cell types (see docs/results.md).
**Measure it ourselves once**; do not rely on someone else's number.

Method: Replogle knocked down the same batch of genes in K562 and in RPE1. For every shared
perturbation, compare its log2FC vector between the two cell lines.

    uv run python scripts/03_measure_transfer.py

### Why the mismatched control is mandatory

"Paired correlation = 0.05" on its own cannot tell weak signal from pure noise. So we also
compute the **mismatched** correlation (gene A in K562 vs gene B in RPE1). The gap between the
two is the genuinely transferable signal.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np

CONTROL_TAG = "non-targeting"


def perturbation_symbol(name: str) -> str | None:
    """obs index looks like '0_A1BG_P1_ENSG00000121410' -> 'A1BG'."""
    parts = str(name).split("_")
    return parts[1].upper() if len(parts) >= 2 else None


def log2fc_table(path: Path, min_cells: int, max_fold_expr: float):
    """Return (perturbation symbol -> log2FC vector, array of gene symbols).

    log2FC = log2( that perturbation's CPM / the mean CPM of all non-targeting )
    """
    a = ad.read_h5ad(path)
    X = np.asarray(a.X, dtype=np.float64)
    # Normalise each row to CPM, cancelling library-size differences
    X = X / np.clip(X.sum(axis=1, keepdims=True), 1e-9, None) * 1e6

    names = [str(n) for n in a.obs_names]
    is_ctrl = np.array([CONTROL_TAG in n.lower() for n in names])
    control = X[is_ctrl].mean(axis=0)

    ok = (
        (~is_ctrl)
        & (a.obs["num_cells_filtered"].to_numpy() >= min_cells)
        & (a.obs["fold_expr"].to_numpy() <= max_fold_expr)
    )
    eps = 1.0
    lfc = np.log2((X[ok] + eps) / (control + eps))

    genes = np.array([str(g).upper() for g in a.var["gene_name"]])
    table: dict[str, np.ndarray] = {}
    for row, name in zip(lfc, [n for n, keep in zip(names, ok, strict=True) if keep], strict=True):
        sym = perturbation_symbol(name)
        if sym and sym not in table:  # several guides per gene: take the first
            table[sym] = row
    print(
        f"  {path.name}: {int(is_ctrl.sum())} controls / "
        f"{len(table):,} perturbations passing QC ({int(ok.sum())} rows) / {len(genes):,} genes"
    )
    return table, genes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument("--rpe1", type=Path, default=Path("data/public/rpe1_raw_bulk.h5ad"))
    ap.add_argument("--min-cells", type=int, default=25)
    ap.add_argument(
        "--max-fold-expr", type=float, default=0.5, help="must knock down at least half"
    )
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    print("reading pseudo-bulk:")
    k_tab, k_genes = log2fc_table(args.k562, args.min_cells, args.max_fold_expr)
    r_tab, r_genes = log2fc_table(args.rpe1, args.min_cells, args.max_fold_expr)

    shared_perts = sorted(set(k_tab) & set(r_tab))
    shared_genes = sorted(set(k_genes) & set(r_genes))
    print(f"\nshared perturbations: {len(shared_perts):,}   shared genes: {len(shared_genes):,}")
    if not shared_perts:
        print("no shared perturbations, nothing to compare")
        return 1

    ki = {g: i for i, g in enumerate(k_genes)}
    ri = {g: i for i, g in enumerate(r_genes)}
    kcols = [ki[g] for g in shared_genes]
    rcols = [ri[g] for g in shared_genes]

    K = np.stack([k_tab[p][kcols] for p in shared_perts])
    R = np.stack([r_tab[p][rcols] for p in shared_perts])

    def corr(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        a = a - a.mean(axis=1, keepdims=True)
        b = b - b.mean(axis=1, keepdims=True)
        num = (a * b).sum(axis=1)
        den = np.sqrt((a * a).sum(axis=1) * (b * b).sum(axis=1))
        return num / np.clip(den, 1e-12, None)

    matched = corr(K, R)

    rng = np.random.default_rng(args.seed)
    perm = rng.permutation(len(shared_perts))
    # Make sure nobody got paired with itself
    while np.any(perm == np.arange(len(perm))):
        perm = rng.permutation(len(shared_perts))
    mismatched = corr(K, R[perm])

    print("\n=== correlation of the same knockdown's effect in K562 vs RPE1 ===")
    for label, v in (
        ("matched (same gene)", matched),
        ("mismatched (random) <- control", mismatched),
    ):
        print(
            f"  {label:30s} median {np.median(v):+.4f}   "
            f"mean {v.mean():+.4f}   IQR [{np.percentile(v, 25):+.3f}, {np.percentile(v, 75):+.3f}]"
        )

    gap = np.median(matched) - np.median(mismatched)
    print(f"\n  matched exceeds mismatched by {gap:+.4f}")
    above = (matched > np.percentile(mismatched, 95)).mean() * 100
    print(f"  fraction of matched above the 95th percentile of mismatched: {above:.1f}%")

    print("\n=== the 10 perturbations with the strongest signal ===")
    for i in np.argsort(matched)[::-1][:10]:
        print(f"  {shared_perts[i]:<12s} r = {matched[i]:+.3f}")

    print("\n=== reading ===")
    if gap < 0.02:
        print("  almost no transferable signal across cell lines -- rethink the lookup strategy")
    elif gap < 0.10:
        print(
            "  signal is weak but real. One source is not enough; merge several screens "
            "(consistent with outside analysis)"
        )
    else:
        print("  signal is clear. The lookup strategy is viable")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
