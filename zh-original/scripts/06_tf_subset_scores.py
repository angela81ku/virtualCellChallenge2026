#!/usr/bin/env python3
"""目前的模型在 TF 標的上是不是已經沒有 headroom？

2026-09-17 量到 TF 擾動的跨細胞株轉移顯著比非 TF 差 (中位 r 0.041 vs 0.099,
`scripts/05_tf_transfer.py`)。接著的問題是: **要不要在模型裡對 TF 用不同的參數?**

在 delta 查表裡「對某個擾動比較沒信心」唯一能做的是把它的 log2FC 縮小。
而均勻 shrinkage 已經掃描過 —— λ 越小 pds/nmae/fid/reach 單調變差
(`docs/decisions.md`)。所以先問一個更基本的問題, 不要直接寫 shrinkage:

    目前模型在那 62 個 TF 上的分數是多少?

  - 已經 ≈0 或負 → 沒有 headroom, 縮小只會更負, 這條路確認關閉
  - 意外地不差    → 上面的推論有問題, 值得重看

做法是把 per-perturbation 指標依 TF / 非 TF 切開, 兩邊**各自**對同一條
baseline 做 reference scaling, 得到與排行榜同尺度的子集分數。

    uv run python scripts/06_tf_subset_scores.py \
        --holdout /data/public/rpe1_raw_singlecell.h5ad

⚠️ 需要單細胞 holdout (8-15 GB) 與約 32 GB RAM —— 在雲端機器上跑, 不是本機。

⚠️ `pds` 是 panel 內排名, 逐擾動的值是**對照完整 panel**算出來的。
    這裡的子集聚合是那些列的條件平均, 不是把 panel 換成只有 TF 重算 ——
    後者會回答一個不同的問題 (「只比 TF 的話有多難」), 我們要的是前者。
"""

from __future__ import annotations

import argparse
import gc
import sys
import time
from importlib import import_module
from pathlib import Path

import anndata as ad
import numpy as np
import polars as pl
from cell_eval2 import aggregate_metrics_wide, score_metrics

from vcc.contracts import GeneSpace
from vcc.data.delta_table import build_delta_table, perturbation_symbol
from vcc.data.gene_classes import composition, is_transcription_factor
from vcc.eval.harness import METRIC_SHORT_NAMES, baseline_reference, evaluate
from vcc.models.delta_lookup import DeltaLookupModel

# build_mock 住在 04 裡。第三個腳本要用的話就該搬進 src/vcc/eval/, 目前兩個, 先借用。
sys.path.insert(0, str(Path(__file__).parent))
build_mock = import_module("04_mock_challenge").build_mock


def build_panel(
    path: Path,
    gene_space: GeneSpace,
    known: set[str],
    *,
    cells_per_target: int,
    tf_fraction: float,
    rng: np.random.Generator,
) -> list[str]:
    """挑一份 panel: **全部的 TF**, 加上抽到指定比例的非 TF。

    為什麼不用隨機 panel: TF 只佔 holdout 可用擾動的 1.5%, 隨機抽 200 個
    只會抽到 3 個 TF —— 沒有檢定力。

    為什麼不用 50/50 平衡: `pds` 是 **panel 內排名**, panel 的組成會改變難度。
    官方 300 個標的裡 TF 佔 20.7%, 所以這裡也對齊到約 21% —— 讓 TF 那些列
    面對的競爭對手結構跟真實比賽一樣。
    """
    backed = ad.read_h5ad(path, backed="r")
    col = next(
        (c for c in ("gene", "gene_transcript", "perturbation", "target_gene") if c in backed.obs),
        backed.obs.columns[0],
    )
    canonical = {g.upper(): g for g in gene_space.genes}
    labels = backed.obs[col].astype(str)
    sym = labels.map(
        lambda x: canonical.get(
            (perturbation_symbol(x) or x).upper(), (perturbation_symbol(x) or x).upper()
        )
    )
    is_ctrl = labels.str.lower().str.contains("non-targeting|control", regex=True)
    counts = sym[~is_ctrl].value_counts()
    usable = [s for s in counts.index if s in known and counts[s] >= cells_per_target]
    del backed

    tf = sorted(s for s in usable if is_transcription_factor(s))
    non_tf = sorted(s for s in usable if not is_transcription_factor(s))
    if not tf:
        raise ValueError("這個 holdout 一個 TF 都沒有, 換一個")

    # n_tf / (n_tf + n_non) = tf_fraction  ->  n_non = n_tf * (1/f - 1)
    n_non = min(len(non_tf), round(len(tf) * (1.0 / tf_fraction - 1.0)))
    picked_non = sorted(rng.choice(non_tf, n_non, replace=False).tolist())
    panel = sorted(tf + picked_non)
    print(f"  可用擾動 {len(usable):,}  (TF {len(tf)} / 非 TF {len(non_tf):,})")
    print(f"  panel {len(panel)} 個: TF {len(tf)} ({len(tf) / len(panel):.1%}) + 非 TF {n_non}")
    return panel


def pert_column(frame: pl.DataFrame) -> str:
    """逐擾動結果表的擾動欄位名。cell-eval2 版本間有差異, 逐一試。"""
    for cand in ("target", "target_gene", "perturbation", "pert"):
        if cand in frame.columns:
            return cand
    raise ValueError(f"找不到擾動欄位, 有: {frame.columns}")


def subset_scores(
    user: pl.DataFrame, base: pl.DataFrame, keep: set[str], col: str
) -> dict[str, float]:
    """把兩邊都限縮到 `keep` 這些擾動, 再算 reference-scaled 分數。

    baseline 必須用**同一個子集**重新聚合 —— 拿全 panel 的 baseline 去除
    子集的 user 值, 分母對不上, 出來的數字沒有意義。
    """
    u = user.filter(pl.col(col).is_in(list(keep)))
    b = base.filter(pl.col(col).is_in(list(keep)))
    if u.height == 0 or b.height == 0:
        return {}
    scored = score_metrics(aggregate_metrics_wide(u), aggregate_metrics_wide(b))
    vals = dict(zip(scored["metric"], scored["from_baseline"], strict=True))
    out = {short: float(vals[full]) for full, short in METRIC_SHORT_NAMES.items() if full in vals}
    if "avg_score" in vals:
        out["overall"] = float(vals["avg_score"])
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--holdout",
        type=Path,
        required=True,
        help="當作「沒見過的細胞株」的單細胞資料 (H1 hESC 或 RPE1)",
    )
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument(
        "--tf-fraction",
        type=float,
        default=0.21,
        help="panel 裡 TF 的佔比。預設對齊官方 300 個標的的 20.7%%",
    )
    ap.add_argument("--cells-per-target", type=int, default=150)
    ap.add_argument("--n-control", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    gene_space = GeneSpace.official()

    print("建 K562 delta 查表")
    t = time.time()
    table = build_delta_table(args.k562, gene_space)
    print(f"  {len(table):,} 個擾動  {time.time() - t:.1f}s")

    print(f"\n從 {args.holdout.name} 挑 panel")
    panel = build_panel(
        args.holdout,
        gene_space,
        set(table.log2fc),
        cells_per_target=args.cells_per_target,
        tf_fraction=args.tf_fraction,
        rng=np.random.default_rng(args.seed),
    )

    print("\n造題")
    request, truth = build_mock(
        args.holdout,
        gene_space,
        set(table.log2fc),
        n_targets=len(panel),
        cells_per_target=args.cells_per_target,
        n_control=args.n_control,
        seed=args.seed,
        targets=panel,
    )

    print("\n算 baseline 基準線（官方的 0 分點）")
    t = time.time()
    base = baseline_reference(truth)
    print(f"  完成 {time.time() - t:.0f}s")

    model = DeltaLookupModel(table, shrinkage=1.0, seed=args.seed)
    model.name = "delta_lookup(λ=1)"
    model.fit([])
    pred = model.predict(request)
    res = evaluate(pred, truth, context=request.context, model=model.name, baseline=base)
    del pred
    gc.collect()

    col = pert_column(res.per_pert)
    base_pert = base.results
    base_col = pert_column(base_pert)
    if base_col != col:
        base_pert = base_pert.rename({base_col: col})

    targets = [str(x) for x in res.per_pert[col].unique().to_list()]
    comp = composition(targets)
    tf = {t for t in targets if is_transcription_factor(t)}
    non_tf = set(targets) - tf
    print(f"\n題目 {comp['total']} 個標的: TF {len(tf)} / 非 TF {len(non_tf)}")
    if len(tf) < 15:
        print("⚠️ TF 太少, 子集分數不可信。加大 --n-targets 再跑一次")

    rows = []
    for name, keep in (("全部", set(targets)), ("TF", tf), ("非 TF", non_tf)):
        s = subset_scores(res.per_pert, base_pert, keep, col)
        if s:
            rows.append({"子集": name, "n": len(keep), **s})

    order = ["子集", "n", "overall", *METRIC_SHORT_NAMES.values()]
    out = pl.DataFrame(rows).select([c for c in order if c in rows[0]])
    print("\n" + str(out))
    print(
        "\n判讀: TF 的 overall 若已 ≈0 或為負 → 沒有 headroom,\n"
        "      對 TF 做 shrinkage 只會讓它更負 (幅度不是失分的地方, 方向才是)。"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
