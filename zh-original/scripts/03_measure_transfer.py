#!/usr/bin/env python3
"""量「擾動效應從一條細胞株轉到另一條」還剩多少。

這是整個 delta 查表策略的前提。如果 K562 的效應完全轉不到別的細胞株，
那查表就沒用, 得改用別的方法。

外部分析宣稱跨細胞類型只剩 0.016–0.037（見 docs/results.md）。
**我們自己量一次**, 不要靠別人的數字。

方法: Replogle 在 K562 與 RPE1 上打了同一批基因。對每個共同的擾動,
比較它在兩條細胞株裡的 log2FC 向量。

    uv run python scripts/03_measure_transfer.py

### 為什麼一定要有「錯配對照」

單看「配對相關性 = 0.05」無法判斷那是微弱訊號還是純噪音。
所以同時算**錯配**的相關性（K562 的基因 A vs RPE1 的基因 B）。
兩者的差距才是真正的可轉移訊號。
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np

CONTROL_TAG = "non-targeting"


def perturbation_symbol(name: str) -> str | None:
    """obs index 形如 '0_A1BG_P1_ENSG00000121410' → 'A1BG'。"""
    parts = str(name).split("_")
    return parts[1].upper() if len(parts) >= 2 else None


def log2fc_table(path: Path, min_cells: int, max_fold_expr: float):
    """回傳 (擾動symbol -> log2FC 向量, 基因symbol 陣列)。

    log2FC = log2( 該擾動的 CPM / 所有 non-targeting 的平均 CPM )
    """
    a = ad.read_h5ad(path)
    X = np.asarray(a.X, dtype=np.float64)
    # 每列正規化成 CPM, 消掉 library size 差異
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
        if sym and sym not in table:  # 同一基因多把 guide 取第一個
            table[sym] = row
    print(
        f"  {path.name}: {int(is_ctrl.sum())} 對照 / "
        f"{len(table):,} 個通過品管的擾動 ({int(ok.sum())} 列) / {len(genes):,} 基因"
    )
    return table, genes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument("--rpe1", type=Path, default=Path("data/public/rpe1_raw_bulk.h5ad"))
    ap.add_argument("--min-cells", type=int, default=25)
    ap.add_argument("--max-fold-expr", type=float, default=0.5, help="至少要打掉一半")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    print("讀取 pseudo-bulk:")
    k_tab, k_genes = log2fc_table(args.k562, args.min_cells, args.max_fold_expr)
    r_tab, r_genes = log2fc_table(args.rpe1, args.min_cells, args.max_fold_expr)

    shared_perts = sorted(set(k_tab) & set(r_tab))
    shared_genes = sorted(set(k_genes) & set(r_genes))
    print(f"\n共同的擾動: {len(shared_perts):,}   共同的量測基因: {len(shared_genes):,}")
    if not shared_perts:
        print("沒有共同擾動, 無法比較")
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
    # 確保沒有人被配到自己
    while np.any(perm == np.arange(len(perm))):
        perm = rng.permutation(len(shared_perts))
    mismatched = corr(K, R[perm])

    print("\n=== 同一個 knockdown 在 K562 vs RPE1 的效應相關性 ===")
    for label, v in (("配對 (同一個基因)", matched), ("錯配 (隨機配對) ← 對照", mismatched)):
        print(
            f"  {label:26s} 中位 {np.median(v):+.4f}   "
            f"平均 {v.mean():+.4f}   IQR [{np.percentile(v, 25):+.3f}, {np.percentile(v, 75):+.3f}]"
        )

    gap = np.median(matched) - np.median(mismatched)
    print(f"\n  配對比錯配高 {gap:+.4f}")
    above = (matched > np.percentile(mismatched, 95)).mean() * 100
    print(f"  配對 > 錯配的 95 百分位的比例: {above:.1f}%")

    print("\n=== 訊號最強的 10 個擾動 ===")
    for i in np.argsort(matched)[::-1][:10]:
        print(f"  {shared_perts[i]:<12s} r = {matched[i]:+.3f}")

    print("\n=== 判讀 ===")
    if gap < 0.02:
        print("  跨細胞株幾乎沒有可轉移的訊號 —— 查表策略需要重新考慮")
    elif gap < 0.10:
        print("  訊號微弱但確實存在。單一來源不夠, 需要合併多個螢幕（與外部分析一致）")
    else:
        print("  訊號明顯。查表策略可行")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
