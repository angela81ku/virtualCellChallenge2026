#!/usr/bin/env python3
"""Identify which three cell lines A/B/C are, using a public cell-line expression database.

The organisers only give anonymous codes. But a control cell's expression profile *is* that
cell line's identity -- compare it against the Human Protein Atlas' 1,206 cell lines and the
most similar one is the answer.

This is far more reliable than looking at marker genes: markers use a few dozen genes, while
this uses thousands of the genes that **vary most between cell lines**.

    # download first (about 196 MB, 1 GB unpacked)
    curl -L -o rna_celline.tsv.zip \
        https://www.proteinatlas.org/download/tsv/rna_celline.tsv.zip
    unzip rna_celline.tsv.zip

    uv run python scripts/02_identify_contexts.py --hpa rna_celline.tsv

Re-run this directly when the final test set (D/E/F) is released.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import polars as pl
import scanpy as sc
from scipy.stats import spearmanr

from vcc.contracts import VAL_CONTEXTS, GeneSpace

#: Compare using only the most variable genes. The whole transcriptome gets flooded by
#: housekeeping genes and every pair of lines looks alike -- the discriminating power is in
#: the genes that differ a lot between cell lines.
N_VARIABLE_GENES = 3_000

#: HPA is bulk RNA-seq and we have 10x single-cell pseudobulk. Cross-platform bias is systematic,
#: so use Spearman (ranks only) rather than Pearson.
CORRELATION = "spearman"


def load_hpa(path: Path) -> tuple[np.ndarray, list[str], list[str]]:
    """Read HPA long format and pivot it into a genes x cell-lines matrix."""
    df = (
        pl.scan_csv(path, separator="\t")
        .select(
            pl.col("Gene name").alias("gene"),
            pl.col("Cell line").alias("line"),
            pl.col("nTPM").alias("ntpm"),
        )
        # One gene symbol may map to several Ensembl IDs; take the max as that gene's value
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
    """Pseudobulk CPM per context. Loaded one at a time and released immediately."""
    out = {}
    for ctx in VAL_CONTEXTS:
        adata = sc.read_h5ad(data_dir / f"context_{ctx}.h5ad")
        assert list(adata.var_names) == list(gene_space.genes), f"{ctx}: gene order mismatch"
        total = np.asarray(adata.X.sum(axis=0)).ravel().astype(np.float64)
        out[ctx] = total / total.sum() * 1e6
        del adata
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--hpa", type=Path, required=True, help="rna_celline.tsv")
    ap.add_argument("--data-dir", type=Path, default=Path("data/controls"))
    ap.add_argument("--top", type=int, default=8, help="how many top hits to list per context")
    ap.add_argument("--n-genes", type=int, default=N_VARIABLE_GENES)
    args = ap.parse_args()

    gene_space = GeneSpace.official()
    print(f"reading HPA: {args.hpa}")
    hpa, hpa_genes, lines = load_hpa(args.hpa)
    print(f"  {len(hpa_genes):,} genes x {len(lines):,} cell lines")

    ours = context_pseudobulk(args.data_dir, gene_space)
    print(f"  ours: {len(gene_space):,} genes x {len(VAL_CONTEXTS)} contexts")

    # Genes present on both sides
    ours_idx = {g: i for i, g in enumerate(gene_space.genes)}
    shared = [g for g in hpa_genes if g in ours_idx]
    print(f"  shared genes: {len(shared):,}")

    hpa_pos = {g: i for i, g in enumerate(hpa_genes)}
    h = np.log1p(hpa[[hpa_pos[g] for g in shared]])
    o = {c: np.log1p(ours[c][[ours_idx[g] for g in shared]]) for c in VAL_CONTEXTS}

    # Keep only the genes that vary most between cell lines
    var_rank = np.argsort(h.var(axis=1))[::-1][: args.n_genes]
    h = h[var_rank]
    o = {c: v[var_rank] for c, v in o.items()}
    print(f"  comparing on the {len(var_rank):,} most variable genes\n")

    for ctx in VAL_CONTEXTS:
        rho = np.array([spearmanr(o[ctx], h[:, j]).statistic for j in range(h.shape[1])])
        order = np.argsort(rho)[::-1]
        best, second = rho[order[0]], rho[order[1]]
        print(f"=== context {ctx} ===   first place leads second by {best - second:+.4f}")
        for rank, j in enumerate(order[: args.top], 1):
            mark = " ←" if rank == 1 else ""
            print(f"  {rank:2d}. {lines[j]:<28s} rho = {rho[j]:.4f}{mark}")
        print()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
