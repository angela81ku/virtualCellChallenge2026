"""TF 標的的跨細胞株轉移是不是比非 TF 好？

K562 × RPE1 兩份 pseudo-bulk 共有的擾動, 逐一算兩邊 log2FC 向量的相關,
再按 TF / 非 TF 分組比較。這決定 CellOracle 這類 TF 專用工具有沒有 headroom。
"""

import re

import numpy as np
from scipy import stats

from vcc.contracts import GeneSpace
from vcc.data.delta_table import build_delta_table

gs = GeneSpace.official()
k = build_delta_table("data/public/K562_gwps_raw_bulk.h5ad", gs)
r = build_delta_table("data/public/rpe1_raw_bulk.h5ad", gs)
shared = sorted(set(k.log2fc) & set(r.log2fc))
mask = k.covered_genes & r.covered_genes
print(f"K562 {len(k):,} 擾動 / RPE1 {len(r):,} 擾動 → 共有 {len(shared):,}")
print(f"兩邊都量到的基因: {int(mask.sum()):,}\n")

TF_EXPLICIT = {
    "BCL6",
    "DEAF1",
    "DMTF1",
    "E2F1",
    "E2F4",
    "ELK1",
    "FOXN2",
    "FOXO4",
    "GLI3",
    "GMEB2",
    "GTF2IRD1",
    "HOMEZ",
    "MTF1",
    "MYPOP",
    "MYRF",
    "NFE2L1",
    "PLAGL2",
    "STAT6",
    "TEAD4",
    "TFCP2",
    "THAP3",
    "THAP7",
    "ZHX3",
    "ZFP62",
}
ZNF = re.compile(r"^(ZNF\d|ZKSCAN|ZBTB|ZFP\d)")


def is_tf(g):
    return bool(ZNF.match(g)) or g.upper() in TF_EXPLICIT


rows = []
for t in shared:
    a, b = k.log2fc[t][mask], r.log2fc[t][mask]
    if a.std() < 1e-9 or b.std() < 1e-9:
        continue
    rows.append((t, float(np.corrcoef(a, b)[0, 1]), is_tf(t)))

tf = np.array([c for _, c, f in rows if f])
non = np.array([c for _, c, f in rows if not f])
u = stats.mannwhitneyu(tf, non, alternative="two-sided")
print(f"{'組別':<10}{'n':>6}{'中位 r':>10}{'平均 r':>10}{'r>0.2 比例':>12}")
for name, v in (("TF", tf), ("非 TF", non)):
    print(f"{name:<10}{len(v):>6}{np.median(v):>10.4f}{v.mean():>10.4f}{(v > 0.2).mean():>12.1%}")
print(f"\nMann-Whitney U p = {u.pvalue:.3g}")
print(f"中位數差異     = {np.median(tf) - np.median(non):+.4f}")
