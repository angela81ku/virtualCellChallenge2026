#!/usr/bin/env python3
"""我們叫出的顯著基因數, 比真實資料多還是少?

動機: `reach` / `jac` 取決於有幾個基因通過 Wilcoxon 的顯著門檻, 而那取決於
預測細胞的細胞間變異 —— 變異小 = 檢定力高 = 叫出更多基因。實驗 3 往
「更異質」的方向試過 (responder_fraction < 1), 單調變差到 -0.130;
**反方向沒試過**。

但在動噪音之前要先知道往哪動。`jac` 是顯著基因集合的 Jaccard ——
叫太多或叫太少都會掉。所以先量:

    de_wilcoxon_nsig_counts_pred   我們叫出幾個
    de_wilcoxon_nsig_counts_real   真實資料叫出幾個

  - pred < real → 檢定力不足, 降噪音可能有用
  - pred > real → 已經叫太多, 降噪音會更糟, 這條路關閉
  - pred ≈ real → 沒有 headroom

這兩個指標**不在 vcc2026 profile 裡**(profile 只有 10 個), 要自己加上去。
加測診斷指標不影響那六個計分指標的值。

    uv run python scripts/09_de_power_check.py \
        --holdout /data/public/vcc2025_h1_training.h5ad --n-targets 60

⚠️ 需要單細胞 holdout 與大記憶體機器。
"""

from __future__ import annotations

import argparse
import sys
from importlib import import_module
from pathlib import Path

import numpy as np
import polars as pl
from cell_eval2 import compute_metrics

from vcc.contracts import GeneSpace
from vcc.data.delta_table import build_delta_table
from vcc.eval.harness import attach_controls, official_config
from vcc.models.delta_lookup import DeltaLookupModel

sys.path.insert(0, str(Path(__file__).parent))
build_mock = import_module("04_mock_challenge").build_mock

#: profile 的 10 個 + 這兩個診斷用的計數。
DIAGNOSTIC = ("de_wilcoxon_nsig_counts_pred", "de_wilcoxon_nsig_counts_real")


def summarise(frame: pl.DataFrame, label: str) -> None:
    col = next(c for c in ("target", "target_gene", "perturbation") if c in frame.columns)
    wide = frame.filter(pl.col("metric").is_in(list(DIAGNOSTIC))).pivot(
        values="value", index=col, on="metric"
    )
    pred = wide[DIAGNOSTIC[0]].to_numpy().astype(float)
    real = wide[DIAGNOSTIC[1]].to_numpy().astype(float)
    keep = np.isfinite(pred) & np.isfinite(real)
    pred, real = pred[keep], real[keep]
    ratio = pred / np.clip(real, 1, None)

    print(f"\n── {label} ({len(pred)} 個擾動) ──")
    print(
        f"  預測叫出的顯著基因數  中位 {np.median(pred):8,.0f}   p5-p95 "
        f"{np.percentile(pred, 5):,.0f}-{np.percentile(pred, 95):,.0f}"
    )
    print(
        f"  真實叫出的            中位 {np.median(real):8,.0f}   p5-p95 "
        f"{np.percentile(real, 5):,.0f}-{np.percentile(real, 95):,.0f}"
    )
    print(f"  pred/real 比值        中位 {np.median(ratio):8.3f}")
    print(
        f"    叫得比真實少的擾動  {(ratio < 1).sum():4d} / {len(ratio)}  ({(ratio < 1).mean():.0%})"
    )
    if np.median(ratio) < 0.8:
        print("  → 檢定力不足, **降低預測細胞的噪音可能有用**")
    elif np.median(ratio) > 1.25:
        print("  → 已經叫太多, 降噪音只會更糟。這條路關閉")
    else:
        print("  → 已經對齊, 沒有 headroom")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--holdout", type=Path, required=True)
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument("--n-targets", type=int, default=60)
    ap.add_argument("--cells-per-target", type=int, default=150)
    ap.add_argument("--n-control", type=int, default=4000)
    ap.add_argument(
        "--min-abs-log2fc",
        type=float,
        nargs="+",
        default=[0.0],
        help="弱效應下限的掃描值。要把 pred/real 比值拉回 1 附近",
    )
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    gene_space = GeneSpace.official()
    table = build_delta_table(args.k562, gene_space)
    print(f"K562 查表 {len(table):,} 個擾動")

    request, truth = build_mock(
        args.holdout,
        gene_space,
        set(table.log2fc),
        n_targets=args.n_targets,
        cells_per_target=args.cells_per_target,
        n_control=args.n_control,
        seed=args.seed,
    )

    config = official_config(metrics=list(DIAGNOSTIC))
    for lo in args.min_abs_log2fc:
        model = DeltaLookupModel(table, min_abs_log2fc=lo, seed=args.seed)
        model.fit([])
        pred = attach_controls(model.predict(request), truth)
        summarise(
            compute_metrics(pred, truth, config=config),
            f"{args.holdout.stem}  min|lfc|={lo:g}",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
