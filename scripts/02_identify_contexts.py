#!/usr/bin/env python3
"""用公開的細胞株表現譜資料庫指認 A/B/C 是哪三條細胞株。

官方只給匿名代號。但對照細胞的表現譜就是那條細胞株的身分 —— 拿它去比對
Human Protein Atlas 的 1,206 條細胞株，最相似的那條就是答案。

這比看 marker 基因可靠得多: marker 只看幾十個基因, 這裡看的是數千個
**在細胞株之間變異最大**的基因。

    # 先下載 (約 196 MB, 解開後 1 GB)
    curl -L -o rna_celline.tsv.zip \
        https://www.proteinatlas.org/download/tsv/rna_celline.tsv.zip
    unzip rna_celline.tsv.zip

    uv run python scripts/02_identify_contexts.py --hpa rna_celline.tsv

最終測試集 (D/E/F) 釋出時可以直接重跑這支。
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import polars as pl
import scanpy as sc
from scipy.stats import spearmanr

from vcc.contracts import VAL_CONTEXTS, GeneSpace

#: 只用變異最大的基因來比對。全轉錄體會被 housekeeping 基因灌水,
#: 每一對細胞株看起來都像 —— 有鑑別力的是那些在細胞株之間差很多的基因。
N_VARIABLE_GENES = 3_000

#: HPA 是 bulk RNA-seq, 我們是 10x 單細胞 pseudobulk。跨平台有系統性偏差,
#: 所以用 Spearman (只看排序) 而不是 Pearson。
CORRELATION = "spearman"


def load_hpa(path: Path) -> tuple[np.ndarray, list[str], list[str]]:
    """讀 HPA 長格式並轉成 基因 × 細胞株 的矩陣。"""
    df = (
        pl.scan_csv(path, separator="\t")
        .select(
            pl.col("Gene name").alias("gene"),
            pl.col("Cell line").alias("line"),
            pl.col("nTPM").alias("ntpm"),
        )
        # 同一個 gene symbol 可能對到多個 Ensembl ID, 取最大值代表該基因
        .group_by("gene", "line")
        .agg(pl.col("ntpm").max())
        .collect()
    )
    wide = df.pivot(index="gene", on="line", values="ntpm")
    genes = wide["gene"].to_list()
    lines = [c for c in wide.columns if c != "gene"]
    mat = wide.select(lines).to_numpy().astype(np.float32)
    return np.nan_to_num(mat), genes, lines


def context_pseudobulk(data_dir: Path, gene_space: GeneSpace) -> dict[str, np.ndarray]:
    """每個 context 的 pseudobulk CPM。逐一載入後立刻釋放。"""
    out = {}
    for ctx in VAL_CONTEXTS:
        adata = sc.read_h5ad(data_dir / f"context_{ctx}.h5ad")
        assert list(adata.var_names) == list(gene_space.genes), f"{ctx}: 基因順序不符"
        total = np.asarray(adata.X.sum(axis=0)).ravel().astype(np.float64)
        out[ctx] = total / total.sum() * 1e6
        del adata
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--hpa", type=Path, required=True, help="rna_celline.tsv")
    ap.add_argument("--data-dir", type=Path, default=Path("data/controls"))
    ap.add_argument("--top", type=int, default=8, help="每個 context 列出前幾名")
    ap.add_argument("--n-genes", type=int, default=N_VARIABLE_GENES)
    args = ap.parse_args()

    gene_space = GeneSpace.official()
    print(f"讀 HPA: {args.hpa}")
    hpa, hpa_genes, lines = load_hpa(args.hpa)
    print(f"  {len(hpa_genes):,} 基因 × {len(lines):,} 細胞株")

    ours = context_pseudobulk(args.data_dir, gene_space)
    print(f"  我們: {len(gene_space):,} 基因 × {len(VAL_CONTEXTS)} contexts")

    # 兩邊共有的基因
    ours_idx = {g: i for i, g in enumerate(gene_space.genes)}
    shared = [g for g in hpa_genes if g in ours_idx]
    print(f"  共有基因: {len(shared):,}")

    hpa_pos = {g: i for i, g in enumerate(hpa_genes)}
    h = np.log1p(hpa[[hpa_pos[g] for g in shared]])
    o = {c: np.log1p(ours[c][[ours_idx[g] for g in shared]]) for c in VAL_CONTEXTS}

    # 只留在細胞株之間變異最大的基因
    var_rank = np.argsort(h.var(axis=1))[::-1][: args.n_genes]
    h = h[var_rank]
    o = {c: v[var_rank] for c, v in o.items()}
    print(f"  取變異最大的 {len(var_rank):,} 個基因來比對\n")

    for ctx in VAL_CONTEXTS:
        rho = np.array([spearmanr(o[ctx], h[:, j]).statistic for j in range(h.shape[1])])
        order = np.argsort(rho)[::-1]
        best, second = rho[order[0]], rho[order[1]]
        print(f"=== context {ctx} ===   第一名領先第二名 {best - second:+.4f}")
        for rank, j in enumerate(order[: args.top], 1):
            mark = " ←" if rank == 1 else ""
            print(f"  {rank:2d}. {lines[j]:<28s} rho = {rho[j]:.4f}{mark}")
        print()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
