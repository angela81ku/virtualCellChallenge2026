#!/usr/bin/env python3
"""盤點官方 validation 對照資料, 產出 docs/data_inventory.md 裡的數字。

只依賴 h5py + numpy + scipy, 不需要 anndata —— 這樣在乾淨環境也跑得動。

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
    """逐 chunk 累加每個基因的總 count, 不把矩陣整個讀進記憶體。"""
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
    print(f"targets 落在基因空間內: {sum(t in gi for t in targets)}/{len(targets)}")
    per_ctx = manifest["n_constructs"] * manifest["cells_per_pert"]
    total = per_ctx * len(CONTEXTS)
    print(
        f"提交規格: {per_ctx:,} 列/context × {len(CONTEXTS)} contexts "
        f"= {total:,} 列 × {len(genes)} 欄"
    )
    print("  **不含對照細胞** —— 含 non-targeting 列會被整份退回")
    print(f"  稠密 float32 = {total * len(genes) * 4 / 1e9:.1f} GB —— 必須保持稀疏\n")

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

        assert var == genes, f"context {ctx}: var_names 與 gene_names.csv 不符"
        cpm[ctx] = gsum / gsum.sum() * 1e6
        print(f"--- context {ctx} ---")
        print(f"  {n_obs} cells × {len(var)} genes, 稀疏度 {1 - nnz / (n_obs * len(var)):.3f}")
        print("  var 順序 == gene_names.csv: True")
        print(f"  UMI/cell 中位數 {np.median(umi):.0f}")
        print(f"  {len(ntc)} 個 NTC guide, 每個 {per_ntc.min()}–{per_ntc.max()} cells")
        print(
            f"  raw counts: {np.all(data == np.floor(data))}, "
            f"min {data.min():.0f} max {data.max():.0f}"
        )

    lg = {c: np.log1p(cpm[c]) for c in CONTEXTS}
    print("\n=== context 間 pseudobulk 相關性 (log1p CPM, Pearson) ===")
    for a, b in (("A", "B"), ("A", "C"), ("B", "C")):
        print(f"  {a}–{b}: {np.corrcoef(lg[a], lg[b])[0, 1]:.4f}")

    print("\n=== marker (CPM, A/B/C) ===")
    for label, gs in MARKERS.items():
        cells = [f"{g} {'/'.join(f'{cpm[c][gi[g]]:.0f}' for c in CONTEXTS)}" for g in gs if g in gi]
        print(f"  {label:22s} " + "  ".join(cells))
    ymax = {c: max(cpm[c][gi[g]] for g in Y_GENES if g in gi) for c in CONTEXTS}
    print(f"  {'Y 染色體 (max CPM)':22s} " + "  ".join(f"{c} {ymax[c]:.0f}" for c in CONTEXTS))

    print("\n=== 300 個 target 的本底表現 (CPM) ===")
    pidx = np.array([gi[t] for t in targets])
    for c in CONTEXTS:
        v = cpm[c][pidx]
        print(
            f"  {c}: 中位 {np.median(v):.1f}  <1CPM {int((v < 1).sum())}  "
            f">100CPM {int((v > 100).sum())}"
        )
    dead = [t for i, t in enumerate(targets) if all(cpm[c][pidx[i]] < 1 for c in CONTEXTS)]
    print(f"  三個 context 都 <1 CPM 的 target: {len(dead)} 個 {dead}")


if __name__ == "__main__":
    main()
