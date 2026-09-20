#!/usr/bin/env python3
"""本地模擬比賽：K562 訓練 → RPE1 測試。

完全複製官方的 zero-shot 設定 ——
RPE1 只交出對照細胞當 basal，擾動後的細胞留著當答案。

這是**不花排行榜額度**就能比較模型的唯一方法，也是整個專案的迭代迴圈。

    uv run python scripts/04_mock_challenge.py --n-targets 40

記憶體: RPE1 單細胞是 8.7 GB。用 backed 模式只讀需要的那些列,
峰值約等於子集的大小而不是整個檔案。
"""

from __future__ import annotations

import argparse
import gc
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
from scipy import sparse

from vcc.contracts import CONTROL_LABEL, PERT_COL, GeneSpace, PredictionRequest
from vcc.data.delta_table import build_delta_table, merge_delta_tables, perturbation_symbol
from vcc.data.transfer_confidence import build_gene_confidence
from vcc.eval.harness import baseline_reference, compare, evaluate
from vcc.models.baselines import ControlSampleModel
from vcc.models.delta_lookup import DeltaLookupModel


def find_pert_column(obs: pd.DataFrame) -> str:
    """Replogle 單細胞的擾動欄位名稱在不同版本間有差異，逐一試。"""
    for cand in ("gene", "gene_transcript", "perturbation", "target_gene", "guide_identity"):
        if cand in obs.columns:
            return cand
    raise ValueError(f"找不到擾動欄位，obs 有: {list(obs.columns)}")


def build_mock(
    path: Path,
    gene_space: GeneSpace,
    known: set[str],
    *,
    n_targets: int,
    cells_per_target: int,
    n_control: int,
    seed: int,
    targets: list[str] | None = None,
) -> tuple[PredictionRequest, ad.AnnData]:
    """從 holdout 單細胞造出 (預測請求, ground truth)。

    `targets` 給定時就用那份清單, 不隨機抽 —— 給需要控制 panel 組成的實驗用
    (例如 `06_tf_subset_scores.py` 要讓 TF 佔比貼近官方 panel 的 21%)。
    指定 targets 時 `n_targets` 被忽略。
    """
    rng = np.random.default_rng(seed)
    backed = ad.read_h5ad(path, backed="r")
    col = find_pert_column(backed.obs)
    print(f"  擾動欄位: {col!r}   {backed.n_obs:,} cells × {backed.n_vars:,} genes")

    # 擾動符號要對回**官方基因空間的原始大小寫**。全轉大寫會讓 C16orf86
    # 這類名稱在評分時對不上, 評分器就不會排除被擾動基因自己那一列 ——
    # 官方警告那會**灌水分數**。
    canonical = {g.upper(): g for g in gene_space.genes}
    labels = backed.obs[col].astype(str)
    sym = labels.map(
        lambda x: canonical.get(
            (perturbation_symbol(x) or x).upper(), (perturbation_symbol(x) or x).upper()
        )
    )
    is_ctrl = labels.str.lower().str.contains("non-targeting|control", regex=True)

    # 只挑 K562 查表裡有、而且細胞數夠的擾動 —— 否則這道題無法區分
    # 「模型不會」與「答案本身沒訊號」
    counts = sym[~is_ctrl].value_counts()
    usable = [s for s in counts.index if s in known and counts[s] >= cells_per_target]
    if targets is not None:
        missing = sorted(set(targets) - set(usable))
        if missing:
            raise ValueError(f"指定的 targets 有 {len(missing)} 個不可用, 例如 {missing[:5]}")
        chosen = sorted(targets)
        n_targets = len(chosen)
    else:
        if len(usable) < n_targets:
            raise ValueError(f"可用的擾動只有 {len(usable)} 個，不足 {n_targets}")
        chosen = sorted(rng.choice(usable, n_targets, replace=False))

    # 只把需要的列讀進記憶體
    rows, out_labels = [], []
    for t in chosen:
        idx = np.flatnonzero((sym == t).to_numpy() & ~is_ctrl.to_numpy())
        idx = rng.choice(idx, cells_per_target, replace=False)
        rows.append(np.sort(idx))
        out_labels.extend([t] * cells_per_target)

    ctrl_idx = np.flatnonzero(is_ctrl.to_numpy())
    n_ctrl = min(n_control, len(ctrl_idx))
    ctrl_idx = np.sort(rng.choice(ctrl_idx, n_ctrl, replace=False))
    rows.append(ctrl_idx)
    out_labels.extend([CONTROL_LABEL] * n_ctrl)

    take = np.concatenate(rows)
    print(f"  取出 {len(take):,} 顆細胞（{n_targets} 擾動 × {cells_per_target} + {n_ctrl} 對照）")
    sub = backed[take].to_memory()
    del backed
    gc.collect()

    # 對齊到官方基因空間：有的填值，沒有的補 0
    src = [str(g).upper() for g in sub.var.get("gene_name", sub.var_names)]
    pos = {g.upper(): i for i, g in enumerate(gene_space.genes)}
    pairs = [(i, pos[g]) for i, g in enumerate(src) if g in pos]
    si = np.asarray([i for i, _ in pairs])
    di = np.asarray([j for _, j in pairs])
    print(f"  基因對齊: {len(pairs):,}/{len(gene_space):,}")

    X = sparse.csr_matrix(sub.X)[:, si]
    aligned = sparse.csr_matrix((X.shape[0], len(gene_space)), dtype=np.float32)
    aligned[:, di] = X
    aligned = aligned.tocsr()
    aligned.eliminate_zeros()

    obs = pd.DataFrame(
        {PERT_COL: pd.Categorical(out_labels)},
        index=[f"rpe1_{i:06d}" for i in range(aligned.shape[0])],
    )
    truth = ad.AnnData(aligned, obs=obs, var=pd.DataFrame(index=list(gene_space.genes)))
    del sub, X
    gc.collect()

    basal = truth[np.asarray(out_labels) == CONTROL_LABEL].copy()
    request = PredictionRequest(
        context=path.stem,
        basal=basal,
        targets=list(chosen),
        gene_space=gene_space,
        n_cells_per_target={t: cells_per_target for t in chosen},
    )
    return request, truth


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--holdout",
        "--rpe1",
        dest="holdout",
        type=Path,
        default=Path("data/public/rpe1_raw_singlecell.h5ad"),
        help="當作「沒見過的細胞株」的單細胞資料",
    )
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument(
        "--no-expand-coverage",
        action="store_true",
        help="合併時把基因覆蓋鎖在第一個來源上 —— 只拿方向的收益, 不吃新增覆蓋",
    )
    ap.add_argument(
        "--extra-source",
        type=Path,
        nargs="+",
        default=[],
        help="額外的 pseudo-bulk 來源, 與 --k562 **逐基因**平均（見 merge_delta_tables）",
    )
    ap.add_argument("--n-targets", type=int, default=40)
    ap.add_argument("--cells-per-target", type=int, default=150)
    ap.add_argument("--n-control", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument(
        "--shrinkage",
        type=float,
        nargs="+",
        default=[1.0],
        help="delta 的縮放係數, 可給多個做掃描",
    )
    ap.add_argument(
        "--min-abs-log2fc",
        type=float,
        nargs="+",
        default=[],
        help="弱效應下限的掃描值。低於門檻的 log2FC 當作 1.0(不動)",
    )
    ap.add_argument(
        "--stochastic-rounding",
        action="store_true",
        help="額外跑一個用隨機取整的 delta_lookup, 與 rint 版並排比較",
    )
    ap.add_argument(
        "--skip-control-sample",
        action="store_true",
        help="不跑 control_sample 基線, 省一次評估的時間",
    )
    ap.add_argument(
        "--confidence-source",
        type=Path,
        help="第二條細胞株的 pseudo-bulk, 用來算逐基因轉移信心",
    )
    ap.add_argument(
        "--confidence-power",
        type=float,
        nargs="+",
        default=[1.0],
        help="信心權重的銳利度, 可給多個做掃描",
    )
    args = ap.parse_args()

    gene_space = GeneSpace.official()

    print("建 delta 查表")
    t = time.time()
    tables = [build_delta_table(args.k562, gene_space)]
    print(
        f"  {args.k562.name}: {len(tables[0]):,} 個擾動 / "
        f"{int(tables[0].covered_genes.sum()):,} 個基因"
    )
    for extra in args.extra_source:
        tables.append(build_delta_table(extra, gene_space))
        print(
            f"  {extra.name}: {len(tables[-1]):,} 個擾動 / "
            f"{int(tables[-1].covered_genes.sum()):,} 個基因"
        )
    table = merge_delta_tables(tables, expand_coverage=not args.no_expand_coverage)
    if len(tables) > 1:
        print(f"  合併後: {len(table):,} 個擾動 / {int(table.covered_genes.sum()):,} 個基因")
    print(f"  {time.time() - t:.1f}s")

    print("\n從 RPE1 單細胞造題")
    # **panel 必須用第一個來源的擾動集合。** build_mock 是從「查表裡有的擾動」
    # 抽 panel, 而合併後的表擾動更多 —— 直接用 set(table.log2fc) 會讓
    # 「K562 only」與「K562+CD4」兩組抽到**不同的 panel**, 差異裡就混進了
    # panel 組成的變化。2026-09-20 的第一輪 A/B 踩到這個。
    request, truth = build_mock(
        args.holdout,
        gene_space,
        set(tables[0].log2fc),
        n_targets=args.n_targets,
        cells_per_target=args.cells_per_target,
        n_control=args.n_control,
        seed=args.seed,
    )

    print("\n算 baseline 基準線（官方的 0 分點，約 40 秒，只算一次）")
    t = time.time()
    base = baseline_reference(truth)
    print(f"  完成 {time.time() - t:.0f}s")

    models: list = [] if args.skip_control_sample else [ControlSampleModel(seed=args.seed)]
    for sh in args.shrinkage:
        m = DeltaLookupModel(table, shrinkage=sh, seed=args.seed)
        m.name = f"delta_lookup(λ={sh:g})"
        models.append(m)

    for lo in args.min_abs_log2fc:
        m = DeltaLookupModel(table, min_abs_log2fc=lo, seed=args.seed)
        m.name = f"delta(min|lfc|={lo:g})"
        models.append(m)

    if args.stochastic_rounding:
        # 同一個 seed, 而且取整用的是獨立 RNG —— 所以與上面的 λ=1 版
        # 抽到完全相同的細胞。兩者的差異只來自取整方式。
        m = DeltaLookupModel(table, stochastic_rounding=True, seed=args.seed)
        m.name = "delta+隨機取整"
        models.append(m)

    if args.confidence_source is not None:
        print(f"\n算逐基因轉移信心: {args.k562.name} × {args.confidence_source.name}")
        for power in args.confidence_power:
            conf = build_gene_confidence(args.k562, args.confidence_source, gene_space, power=power)
            info = conf.summary()
            print(
                f"  power={power:g}  共同擾動 {info['n_shared_perturbations']:.0f}"
                f" | 估出 {info['genes_estimated']:.0f} 個基因"
                f" | r 中位 {info['median_r']:+.3f}"
                f" | 權重中位 {info['median_weight']:.3f}"
            )
            m = DeltaLookupModel(table, gene_weights=conf.weight, seed=args.seed)
            m.name = f"delta+conf(p={power:g})"
            models.append(m)
    results = []
    for m in models:
        m.fit([])
        t = time.time()
        pred = m.predict(request)
        dt_p = time.time() - t
        t = time.time()
        res = evaluate(pred, truth, context=request.context, model=m.name, baseline=base)
        results.append(res)
        ov = res.overall
        print(
            f"\n{m.name}: 預測 {dt_p:.1f}s / 評估 {time.time() - t:.0f}s   overall {ov:+.4f}"
            if ov is not None
            else ""
        )
        for k, v in res.scored_metrics().items():
            print(f"    {k:6s} {v:+.4f}")
        del pred
        gc.collect()

    print("\n=== 並排比較（baseline-relative，與排行榜同尺度）===")
    with pl.Config(tbl_width_chars=150, tbl_cols=-1):
        print(compare(results).sort("overall", descending=True))
    print("\n=== 原始指標值（診斷用）===")
    with pl.Config(tbl_width_chars=150, tbl_cols=-1):
        print(compare(results, scaled=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
