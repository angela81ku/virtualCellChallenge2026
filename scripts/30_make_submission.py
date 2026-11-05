#!/usr/bin/env python3
"""產生一份完整提交檔 (三個 context, 360,000 × 18,533)。

    uv run python scripts/30_make_submission.py --model control_sample
    uv run python scripts/30_make_submission.py --model mean --contexts A

產出 submissions/<model>.h5ad, 接著用官方 CLI 打包與檢查:

    vcc prep submissions/<model>.h5ad -g data/controls/gene_names.csv \
        --perts data/controls/pert_counts.csv --dry-run

記憶體: 逐 context 產生、逐塊寫檔, 峰值約一個 context 的 basal (~2 GB),
不是整份提交的 17 GB。
"""

from __future__ import annotations

import argparse
import functools
import time
from pathlib import Path

import scanpy as sc

from vcc.contracts import (
    CELLS_PER_PERT,
    VAL_CONTEXTS,
    GeneSpace,
    PredictionRequest,
    load_target_genes,
    validate_prediction,
)
from vcc.data.delta_table import build_delta_table
from vcc.models.baselines import ControlSampleModel, MeanBaseline
from vcc.models.delta_lookup import DeltaLookupModel
from vcc.submit.package import SubmissionWriter, check_caps, context_label

MODELS = {
    "control_sample": ControlSampleModel,
    "mean": MeanBaseline,
    "delta_lookup": DeltaLookupModel,
}

# 這支要跑十幾分鐘。非 tty 時 Python 會緩衝 stdout, 進度全部卡在緩衝區裡,
# 分不出是還在跑還是卡死了。
print = functools.partial(print, flush=True)  # noqa: A001


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=sorted(MODELS), default="control_sample")
    ap.add_argument("--data-dir", type=Path, default=Path("data/controls"))
    ap.add_argument("--out-dir", type=Path, default=Path("submissions"))
    ap.add_argument("--contexts", default=",".join(VAL_CONTEXTS))
    ap.add_argument("--cells-per-pert", type=int, default=CELLS_PER_PERT)
    ap.add_argument(
        "--perts",
        type=Path,
        help="標的清單 CSV。**最終階段一定要指定** —— 預設是驗證階段的 300 個",
    )
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument(
        "--delta-source",
        type=Path,
        help="delta_lookup 用的 pseudo-bulk（例如 Replogle K562 gwps）",
    )
    ap.add_argument("--shrinkage", type=float, default=1.0)
    args = ap.parse_args()

    contexts = [c.strip() for c in args.contexts.split(",") if c.strip()]
    gene_space = GeneSpace.official()
    # **最終階段的 300 個標的與驗證階段不同**(2026-11-05 實測: 只重疊 129 個)。
    # load_target_genes() 預設讀 data/reference/pert_counts.csv —— 那是驗證階段的。
    # 不指定 --perts 就會用舊清單產生預測, 被 vcc prep 退回。
    targets = load_target_genes(args.perts) if args.perts else load_target_genes()
    if args.model == "delta_lookup":
        if args.delta_source is None:
            raise SystemExit("delta_lookup 需要 --delta-source 指向 pseudo-bulk 檔案")
        print(f"建 delta 查表: {args.delta_source}")
        table = build_delta_table(args.delta_source, gene_space)
        cov = table.coverage(targets)
        print(
            f"  {len(table):,} 個擾動 | target 覆蓋 {cov['targets_covered']}/{cov['targets_total']}"
            f" ({cov['target_fraction']:.0%}) | 基因覆蓋 {cov['genes_covered']:,}"
            f"/{cov['genes_total']:,} ({cov['gene_fraction']:.0%})"
        )
        model = DeltaLookupModel(table, shrinkage=args.shrinkage, seed=args.seed)
    else:
        model = MODELS[args.model](seed=args.seed)
    model.fit([])

    out = args.out_dir / f"{args.model}.h5ad"
    print(
        f"模型 {model.name} | contexts {contexts} | {len(targets)} targets "
        f"× {args.cells_per_pert} cells"
    )

    started = time.time()
    with SubmissionWriter(out, gene_space) as writer:
        for name in contexts:
            t = time.time()
            basal = sc.read_h5ad(args.data_dir / f"context_{name}.h5ad")

            # context 標籤從對照檔讀, 不自己打字串 —— 標籤弄反是這裡最貴的錯誤,
            # 而且分數不會告訴你搞錯了
            label = context_label(basal)
            if label != name:
                raise ValueError(f"context_{name}.h5ad 的標籤是 {label!r}")

            request = PredictionRequest(
                context=label,
                basal=basal,
                targets=targets,
                gene_space=gene_space,
                n_cells_per_target={t_: args.cells_per_pert for t_ in targets},
            )
            pred = model.predict(request)
            validate_prediction(pred, request)
            writer.add(pred, context=label)
            print(f"  {label}: {pred.n_obs:,} cells  {time.time() - t:.0f}s")
            del basal, pred

    stats = writer.stats
    print(f"\n{out}  {stats['file_mb']:,.0f} MB  ({time.time() - started:.0f}s)")
    print(f"  細胞數        {stats['n_obs']:,.0f}  (上限 400,000)")
    print(f"  stored entries {stats['stored_entries']:,.0f}  (上限 4,750,000,000)")
    print(f"  每顆細胞       {stats['per_cell']:,.0f}  (約 13,200 為上限)")
    print(f"  最大 library   {stats['max_library_size']:,.0f}  (上限 1,000,000)")

    problems = check_caps(stats)
    if problems:
        print("\n✗ 超過官方上限:")
        for p in problems:
            print(f"    {p}")
        return 1
    print("\n✓ 全部在上限內。下一步:")
    print(
        f"    vcc prep {out} -g {args.data_dir}/gene_names.csv "
        f"--perts {args.data_dir}/pert_counts.csv --dry-run"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
