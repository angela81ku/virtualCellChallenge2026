#!/usr/bin/env python3
"""Inventory the official validation control data and produce the numbers in docs/data_inventory.md.

Depends only on h5py + numpy + scipy, not anndata -- so it runs in a clean environment too.

    python scripts/00_inspect_controls.py [--data-dir data/controls]
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

CONTEXTS = ("A", "B", "C")

MARKERS = {
    "T-cell (Jurkat?)": ["CD3D", "CD3E", "LCK", "ZAP70", "TRBC1", "DNTT", "IKZF1"],
    "epithelial (HeLa?)": ["KRT7", "KRT8", "KRT17", "VIM", "FOLR1", "CDKN2A"],
    "squamous/basal": ["KRT5", "KRT13", "KRT15", "TP63", "COL17A1", "IRF6"],
    "erythroid (K562?)": ["HBG1", "HBG2", "GATA1", "GYPA"],
    "hepatic (HEPG2?)": ["ALB", "APOA1", "TTR", "HNF4A"],
}
Y_GENES = ["RPS4Y1", "DDX3Y", "UTY", "EIF1AY", "KDM5D"]


def read_col(path: Path) -> list[str]:
    with path.open() as fh:
        return [r[0] for r in csv.reader(fh)][1:]


def decode(arr) -> list[str]:
    return [x.decode() if isinstance(x, bytes) else str(x) for x in arr]


def pseudobulk(h5: h5py.File, n_genes: int, chunk: int = 2000) -> np.ndarray:
    """Accumulate each gene's total count chunk by chunk, never reading the whole matrix into
    memory.
    """
    indptr = h5["X/indptr"][:]
    n_obs = len(indptr) - 1
    gsum = np.zeros(n_genes, dtype=np.float64)
    for start in range(0, n_obs, chunk):
        end = min(start + chunk, n_obs)
        lo, hi = indptr[start], indptr[end]
        np.add.at(gsum, h5["X/indices"][lo:hi], h5["X/data"][lo:hi].astype(np.float64))
    return gsum


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path("data/controls"))
    args = ap.parse_args()
    d = args.data_dir

    manifest = json.loads((d / "manifest.json").read_text())
    genes = read_col(d / "gene_names.csv")
    targets = read_col(d / "pert_counts.csv")
    gi = {g: i for i, g in enumerate(genes)}

    print(f"manifest: {manifest['n_genes']} genes, {manifest['n_constructs']} perturbations")
    print(f"gene_names.csv: {len(genes)}   pert_counts.csv: {len(targets)}")
    print(f"targets inside the gene space: {sum(t in gi for t in targets)}/{len(targets)}")
    per_ctx = manifest["n_constructs"] * manifest["cells_per_pert"]
    total = per_ctx * len(CONTEXTS)
    print(
        f"submission spec: {per_ctx:,} rows/context x {len(CONTEXTS)} contexts "
        f"= {total:,} rows x {len(genes)} columns"
    )
    print("  **no control cells** -- a non-targeting row rejects the whole submission")
    print(f"  dense float32 = {total * len(genes) * 4 / 1e9:.1f} GB -- it must stay sparse\n")

    cpm = {}
    for ctx in CONTEXTS:
        with h5py.File(d / f"context_{ctx}.h5ad", "r") as f:
            var = decode(f["var/_index/values"][:])
            indptr = f["X/indptr"][:]
            n_obs = len(indptr) - 1
            nnz = f["X/data"].shape[0]
            data = f["X/data"][:]
            umi = np.add.reduceat(data, indptr[:-1])
            ntc = decode(f["obs/ntc_id/categories"][:])
            per_ntc = np.bincount(f["obs/ntc_id/codes"][:])
            gsum = pseudobulk(f, len(genes))

        assert var == genes, f"context {ctx}: var_names do not match gene_names.csv"
        cpm[ctx] = gsum / gsum.sum() * 1e6
        print(f"--- context {ctx} ---")
        print(f"  {n_obs} cells x {len(var)} genes, sparsity {1 - nnz / (n_obs * len(var)):.3f}")
        print("  var order == gene_names.csv: True")
        print(f"  median UMI/cell {np.median(umi):.0f}")
        print(f"  {len(ntc)} NTC guides, {per_ntc.min()}-{per_ntc.max()} cells each")
        print(
            f"  raw counts: {np.all(data == np.floor(data))}, "
            f"min {data.min():.0f} max {data.max():.0f}"
        )

    lg = {c: np.log1p(cpm[c]) for c in CONTEXTS}
    print("\n=== pseudobulk correlation between contexts (log1p CPM, Pearson) ===")
    for a, b in (("A", "B"), ("A", "C"), ("B", "C")):
        print(f"  {a}–{b}: {np.corrcoef(lg[a], lg[b])[0, 1]:.4f}")

    print("\n=== marker (CPM, A/B/C) ===")
    for label, gs in MARKERS.items():
        cells = [f"{g} {'/'.join(f'{cpm[c][gi[g]]:.0f}' for c in CONTEXTS)}" for g in gs if g in gi]
        print(f"  {label:22s} " + "  ".join(cells))
    ymax = {c: max(cpm[c][gi[g]] for g in Y_GENES if g in gi) for c in CONTEXTS}
    print(f"  {'Y chromosome (max CPM)':22s} " + "  ".join(f"{c} {ymax[c]:.0f}" for c in CONTEXTS))

    print("\n=== basal expression of the 300 targets (CPM) ===")
    pidx = np.array([gi[t] for t in targets])
    for c in CONTEXTS:
        v = cpm[c][pidx]
        print(
            f"  {c}: median {np.median(v):.1f}  <1CPM {int((v < 1).sum())}  "
            f">100CPM {int((v > 100).sum())}"
        )
    dead = [t for i, t in enumerate(targets) if all(cpm[c][pidx[i]] < 1 for c in CONTEXTS)]
    print(f"  targets below 1 CPM in all three contexts: {len(dead)} {dead}")


if __name__ == "__main__":
    main()
