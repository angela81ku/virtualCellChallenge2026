#!/usr/bin/env python3
"""TF 標的的跨細胞株轉移是不是比非 TF 好？

用 K562 × RPE1 兩份 pseudo-bulk 共有的擾動, 逐一算兩邊 log2FC 向量的相關,
再按 TF / 非 TF 分組比較。這決定 CellOracle 這類 TF 專用工具有沒有 headroom。

    uv run python scripts/05_tf_transfer.py

只需要兩份 bulk 檔 (合計 450 MB), 不需要單細胞資料, 本機就能跑。
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy import stats

from vcc.contracts import GeneSpace
from vcc.data.delta_table import build_delta_table
from vcc.data.gene_classes import composition, is_transcription_factor


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument("--target", type=Path, default=Path("data/public/rpe1_raw_bulk.h5ad"))
    ap.add_argument("--perts", type=Path, default=Path("data/reference/pert_counts.csv"))
    args = ap.parse_args()

    gene_space = GeneSpace.official()

    if args.perts.exists():
        official = [
            line.strip() for line in args.perts.read_text().splitlines()[1:] if line.strip()
        ]
        comp = composition(official)
        print(f"官方 {comp['total']} 個標的的組成")
        print(
            f"  序列專一性 TF     {comp['transcription_factor']:4d}"
            f"  ({comp['transcription_factor'] / comp['total']:.1%})"
            f"  其中鋅指 {comp['zinc_finger']}"
        )
        print(
            f"  染色質/轉錄輔因子 {comp['chromatin_cofactor']:4d}"
            f"  ({comp['chromatin_cofactor'] / comp['total']:.1%})"
        )
        print(
            f"  兩者都不是        {comp['neither']:4d}  ({comp['neither'] / comp['total']:.1%})\n"
        )

    src = build_delta_table(args.source, gene_space)
    tgt = build_delta_table(args.target, gene_space)
    shared = sorted(set(src.log2fc) & set(tgt.log2fc))
    mask = src.covered_genes & tgt.covered_genes
    print(f"{args.source.stem}: {len(src):,} 擾動 / {args.target.stem}: {len(tgt):,} 擾動")
    print(f"共有 {len(shared):,} 個擾動, 兩邊都量到 {int(mask.sum()):,} 個基因\n")

    rows = []
    for target in shared:
        a, b = src.log2fc[target][mask], tgt.log2fc[target][mask]
        if a.std() < 1e-9 or b.std() < 1e-9:
            continue  # 全零向量算不出相關
        rows.append((float(np.corrcoef(a, b)[0, 1]), is_transcription_factor(target)))

    tf = np.array([r for r, flag in rows if flag])
    non_tf = np.array([r for r, flag in rows if not flag])
    if len(tf) == 0 or len(non_tf) == 0:
        print("其中一組是空的, 無法比較")
        return 1

    print(f"{'組別':<8}{'n':>7}{'中位 r':>10}{'平均 r':>10}{'r>0.2':>9}")
    for name, values in (("TF", tf), ("非 TF", non_tf)):
        print(
            f"{name:<8}{len(values):>7}{np.median(values):>10.4f}"
            f"{values.mean():>10.4f}{(values > 0.2).mean():>9.1%}"
        )

    u = stats.mannwhitneyu(tf, non_tf, alternative="two-sided")
    print(f"\nMann-Whitney U  p = {u.pvalue:.3g}")
    print(f"中位數差 (TF - 非TF) = {np.median(tf) - np.median(non_tf):+.4f}")
    print("\n負值 = TF 轉移得比較差 → TF 專用模型是在 panel 裡最難的子集上工作")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
