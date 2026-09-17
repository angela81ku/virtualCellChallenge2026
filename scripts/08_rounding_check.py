#!/usr/bin/env python3
"""確定性取整丟掉了多少訊號? 隨機取整會不會撞到密度上限?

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
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    table = build_delta_table(args.k562, GeneSpace.official())
    control = ad.read_h5ad(args.control)
    targets = [line.strip() for line in args.perts.read_text().splitlines()[1:] if line.strip()]

    signal_recovery(table, control, n_targets=args.n_targets, n_cells=args.n_cells, seed=args.seed)
    density(table, control, targets, n_cells=args.density_cells, seed=args.seed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
