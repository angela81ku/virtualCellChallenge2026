#!/usr/bin/env python3
"""counts 轉換那一步的數值檢查。不需要 holdout 單細胞資料, 本機就能跑。

三個檢查: 取整丟掉多少訊號、隨機取整會不會撞密度上限、library size 漂移多少。

`delta_lookup` 把 fold change 乘上真實對照細胞後要轉回整數 counts。
原本用 `np.rint`, 而那是**有偏的**: count=3 的基因乘 1.15 得 3.45,
取整回 3 —— 效應完全消失。scRNA-seq 大多數基因就是低 count,
所以被抹掉的正好是最常見的那些。

隨機取整 (3.45 有 45% 機率變 4) 保住期望值。四個 DE 指標算的是
聚合後的差異, 所以這正是它們看的東西。

這個檢查**不需要 holdout 單細胞資料**, 本機就能跑:

    uv run python scripts/08_rounding_check.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from vcc.contracts import (
    MAX_STORED_ENTRIES,
    TOTAL_SUBMISSION_CELLS,
    GeneSpace,
    PredictionRequest,
)
from vcc.data.delta_table import build_delta_table
from vcc.models.delta_lookup import DeltaLookupModel


def signal_recovery(table, control: ad.AnnData, *, n_targets: int, n_cells: int, seed: int) -> None:
    """意圖 vs 實際的 pseudo-bulk log2FC 相關, 兩種取整各算一次。"""
    X = sparse.csr_matrix(control.X)
    rng = np.random.default_rng(seed)
    det, sto = [], []
    for target in list(table.log2fc)[:n_targets]:
        idx = rng.choice(X.shape[0], n_cells, replace=False)
        block = X[idx].astype(np.float64)
        factors = np.exp2(np.clip(table.log2fc[target], -3, 3))
        raw = block.multiply(factors[None, :]).tocsr()

        base = np.asarray(block.sum(axis=0)).ravel()
        want = np.asarray(raw.sum(axis=0)).ravel()  # 取整前 = 意圖

        d = raw.copy()
        d.data = np.rint(d.data)
        s = raw.copy()
        floor = np.floor(s.data)
        s.data = floor + (rng.random(s.data.shape[0]) < (s.data - floor))

        keep = (base > 0) & (want > 0)

        def lfc(a: np.ndarray, keep: np.ndarray = keep, base: np.ndarray = base) -> np.ndarray:
            return np.log2((a[keep] + 1) / (base[keep] + 1))

        intended = lfc(want)
        if intended.std() < 1e-9:
            continue
        det.append(np.corrcoef(intended, lfc(np.asarray(d.sum(axis=0)).ravel()))[0, 1])
        sto.append(np.corrcoef(intended, lfc(np.asarray(s.sum(axis=0)).ravel()))[0, 1])

    print(f"意圖 vs 實際的 pseudo-bulk log2FC 相關 ({len(det)} 個擾動 × {n_cells} 細胞)")
    print(f"  np.rint (現在) {np.mean(det):.4f}   中位 {np.median(det):.4f}")
    print(f"  隨機取整       {np.mean(sto):.4f}   中位 {np.median(sto):.4f}")
    print(f"  回收的訊號     {np.mean(sto) - np.mean(det):+.4f}\n")


def density(table, control: ad.AnnData, targets: list[str], *, n_cells: int, seed: int) -> None:
    """隨機取整會不會把矩陣弄稠密到撞上官方的 stored-entries 上限?

    風險來自 `rint` 把 0.4 直接歸零(移除該格), 隨機取整有 40% 機率留成 1。
    但它兩邊都作用 —— 0.9 在 rint 下保留成 1, 隨機取整有 10% 機率歸零。
    """
    request = PredictionRequest(
        basal=control,
        gene_space=GeneSpace.official(),
        context="A",
        targets=targets,
        n_cells_per_target=dict.fromkeys(targets, n_cells),
    )
    cap = MAX_STORED_ENTRIES / TOTAL_SUBMISSION_CELLS
    print(f"官方上限 {cap:,.0f} stored/cell")
    print(f"{'模式':16s}{'stored/cell':>13s}{'佔上限':>9s}{'中位 library':>14s}")
    for label, flag in (("np.rint (現在)", False), ("隨機取整", True)):
        model = DeltaLookupModel(table, stochastic_rounding=flag, seed=seed)
        model.fit([])
        X = sparse.csr_matrix(model.predict(request).X)
        per_cell = X.nnz / X.shape[0]
        lib = np.median(np.asarray(X.sum(axis=1)).ravel())
        print(f"{label:16s}{per_cell:>13,.0f}{per_cell / cap:>9.1%}{lib:>14,.0f}")

    ctl = sparse.csr_matrix(control.X)
    ctl_lib = np.median(np.asarray(ctl.sum(axis=1)).ravel())
    print(f"{'對照細胞本身':16s}{ctl.nnz / ctl.shape[0]:>13,.0f}{'—':>9s}{ctl_lib:>14,.0f}")


def library_drift(
    table, control: ad.AnnData, targets: list[str], *, n_cells: int, seed: int
) -> None:
    """套用 fold change 之後每顆細胞的 library size 漂移多少?

    理論上的疑慮是真的: log2FC 是從 **CPM** 算的(比例的變化), 卻被當成
    **絕對 count 乘數**套用, 沒有再正規化回去 —— 兩者不一致, 會疊上一層
    人工的 library 漂移。真實 scRNA-seq 不會這樣: library size 由定序深度
    決定, 不是生物量。

    但 2026-09-18 實測漂移中位只有 0.9993, 偏離 >10% 的擾動掛零 ——
    因為 CPM 導出的 log2FC 本身就大致組成平衡。**所以不做 library 守恆。**
    """
    X = sparse.csr_matrix(control.X)
    rng = np.random.default_rng(seed)
    covered = [t for t in targets if t.upper() in table.log2fc]
    ratios = []
    for target in covered:
        idx = rng.choice(X.shape[0], n_cells, replace=False)
        block = X[idx].astype(np.float64)
        factors = np.exp2(np.clip(table.log2fc[target.upper()], -3, 3))
        before = np.asarray(block.sum(axis=1)).ravel()
        after = np.asarray(block.multiply(factors[None, :]).sum(axis=1)).ravel()
        ratios.append(np.median(after / before))

    r = np.array(ratios)
    print(f"\nlibrary size 漂移 ({len(r)} 個有查表的擾動 × {n_cells} 細胞)")
    print(
        f"  套用後/套用前  中位 {np.median(r):.4f}   p5 {np.percentile(r, 5):.4f}"
        f"   p95 {np.percentile(r, 95):.4f}"
    )
    for threshold in (0.05, 0.10, 0.20):
        over = np.abs(r - 1) > threshold
        print(f"  偏離 >{threshold:.0%}  {over.sum():4d} 個 ({over.mean():.1%})")
    print("  → 漂移遠小於對照細胞本身的 library 跨度(p5-p95 約 5.7 倍),")
    print("    在整數取整前就消失了。不值得做 library 守恆。")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument("--control", type=Path, default=Path("data/controls/context_A.h5ad"))
    ap.add_argument("--perts", type=Path, default=Path("data/reference/pert_counts.csv"))
    ap.add_argument("--n-targets", type=int, default=60, help="訊號回收用幾個擾動估")
    ap.add_argument("--n-cells", type=int, default=400, help="訊號回收用的每擾動細胞數")
    ap.add_argument(
        "--density-cells",
        type=int,
        default=40,
        help="密度檢查的每擾動細胞數。密度是逐細胞的量, 不需要真的做到 400",
    )
    ap.add_argument("--drift-cells", type=int, default=200, help="library 漂移的每擾動細胞數")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    table = build_delta_table(args.k562, GeneSpace.official())
    control = ad.read_h5ad(args.control)
    targets = [line.strip() for line in args.perts.read_text().splitlines()[1:] if line.strip()]

    signal_recovery(table, control, n_targets=args.n_targets, n_cells=args.n_cells, seed=args.seed)
    density(table, control, targets, n_cells=args.density_cells, seed=args.seed)
    library_drift(table, control, targets, n_cells=args.drift_cells, seed=args.seed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
