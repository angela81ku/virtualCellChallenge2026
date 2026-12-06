"""Build a delta lookup table from public Perturb-seq pseudo-bulk.

"How far, and in which direction, knocking down gene g moves every other gene" -- this is the
only perturbation knowledge we can get externally. The official data has none (see `CLAUDE.md`).

Source: the **pseudo-bulk** of Replogle et al. 2022 (357 MB), not the single-cell version
(65.8 GB). A lookup table only needs each perturbation's mean expression profile.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np

from vcc.contracts import GeneSpace

CONTROL_TAG = "non-targeting"


#: obs index looks like '0_A1BG_P1_ENSG00000121410'
def perturbation_symbol(name: str) -> str | None:
    parts = str(name).split("_")
    return parts[1].upper() if len(parts) >= 2 else None


@dataclass
class DeltaTable:
    """log2 fold change per target, aligned to the official gene space."""

    log2fc: dict[str, np.ndarray]
    """target symbol -> a vector of length len(gene_space). 0 for genes that were not measured."""

    covered_genes: np.ndarray
    """Boolean mask: which genes were actually measured in the source data."""

    source: str

    def __len__(self) -> int:
        return len(self.log2fc)

    def coverage(self, targets: list[str]) -> dict[str, float]:
        hit = sum(t.upper() in self.log2fc for t in targets)
        return {
            "targets_covered": hit,
            "targets_total": len(targets),
            "target_fraction": hit / max(len(targets), 1),
            "genes_covered": int(self.covered_genes.sum()),
            "genes_total": len(self.covered_genes),
            "gene_fraction": float(self.covered_genes.mean()),
        }


def build_delta_table(
    path: Path | str,
    gene_space: GeneSpace,
    *,
    min_cells: int = 25,
    max_fold_expr: float = 1.0,
    pseudocount: float = 1.0,
) -> DeltaTable:
    """Read Replogle pseudo-bulk, compute log2FC and align it to the official gene space.

    `max_fold_expr` defaults to **1.0 (no filtering)**. Measurement shows that filtering hard on
    knockdown efficiency does not improve cross-cell-line transfer signal, it only costs
    coverage -- see `docs/transfer.md`.
    """
    path = Path(path)
    adata = ad.read_h5ad(path)
    X = np.asarray(adata.X, dtype=np.float64)
    X = X / np.clip(X.sum(axis=1, keepdims=True), 1e-9, None) * 1e6  # CPM

    names = [str(n) for n in adata.obs_names]
    is_ctrl = np.array([CONTROL_TAG in n.lower() for n in names])
    if not is_ctrl.any():
        raise ValueError(f"no {CONTROL_TAG} control rows found in {path.name}")
    control = X[is_ctrl].mean(axis=0)

    keep = (
        (~is_ctrl)
        & (adata.obs["num_cells_filtered"].to_numpy() >= min_cells)
        & (adata.obs["fold_expr"].to_numpy() <= max_fold_expr)
    )

    # Source gene -> position in the official gene space.
    # **Upper-case both sides before matching**: the official space has 301 mixed-case names like
    # C1orf112, and upper-casing only the source side would lose all of them.
    src_genes = [str(g).upper() for g in adata.var["gene_name"]]
    pos = {g.upper(): i for i, g in enumerate(gene_space.genes)}
    pairs = [(i, pos[g]) for i, g in enumerate(src_genes) if g in pos]
    if not pairs:
        raise ValueError(f"the genes in {path.name} do not intersect the official gene space")
    src_idx = np.asarray([i for i, _ in pairs])
    dst_idx = np.asarray([j for _, j in pairs])

    covered = np.zeros(len(gene_space), dtype=bool)
    covered[dst_idx] = True

    table: dict[str, np.ndarray] = {}
    for row_i in np.flatnonzero(keep):
        sym = perturbation_symbol(names[row_i])
        if sym is None or sym in table:  # several guides per gene: take the first
            continue
        lfc = np.log2((X[row_i, src_idx] + pseudocount) / (control[src_idx] + pseudocount))
        vec = np.zeros(len(gene_space), dtype=np.float32)
        vec[dst_idx] = lfc.astype(np.float32)
        table[sym] = vec

    return DeltaTable(log2fc=table, covered_genes=covered, source=path.name)


def merge_delta_tables(tables: Sequence[DeltaTable], *, expand_coverage: bool = True) -> DeltaTable:
    """Merge several lookup tables into one, averaging **per gene**.

    Added 2026-09-20, after discovering that for the official 300 targets we really only have
    the one K562 line:

        K562 gwps    ∩ official 300 = 272
        RPE1 / Nadig ∩ official 300 = 0

    Transfer r~0.10 means a single-source estimate is noisy, and averaging independent sources is
    the most basic variance reduction there is.

    ## Why per gene rather than averaging whole vectors

    Each source measures a different set of genes (K562 gwps covers 41% of the official space,
    CD4 about 53%). Averaging whole vectors would **halve any gene only one side measured** --
    that is not averaging, it is dragging signal towards 0. So each gene is averaged only over
    the sources that actually measured it:

        merged[g] = Σ_i log2fc_i[g]·covered_i[g] / Σ_i covered_i[g]

    A target present in only one source is carried over from that source, undiscounted.

    ## `expand_coverage=False`

    Measured 2026-09-20: merging all of K562+CD4 clearly improved `fid` on both sides (averaging
    independent sources really does make direction more reliable), but `nmae`/`reach` got worse on
    both. The mechanism is coverage jumping from 7,681 genes to 17,964 -- the extra ten thousand
    have **CD4 as their only source**, and CD4 is primary T cells with probe-based sequencing,
    whose magnitude estimates are inaccurate for cancer cell lines.

    `expand_coverage=False` pins coverage to the genes of the **first source**: genes measured on
    both sides are averaged (taking the gain in direction), and genes unique to the other sources
    are dropped (avoiding the loss in magnitude). For the first source this is pure refinement,
    with coverage unchanged.
    """
    if not tables:
        raise ValueError("nothing to merge")
    if len(tables) == 1:
        return tables[0]

    n_genes = len(tables[0].covered_genes)
    for t in tables:
        if len(t.covered_genes) != n_genes:
            raise ValueError(
                "sources have different gene-space lengths -- align them to one GeneSpace first"
            )

    if expand_coverage:
        covered = np.zeros(n_genes, dtype=bool)
        for t in tables:
            covered |= t.covered_genes
    else:
        covered = tables[0].covered_genes.copy()

    merged: dict[str, np.ndarray] = {}
    for target in {k for t in tables for k in t.log2fc}:
        total = np.zeros(n_genes, dtype=np.float64)
        weight = np.zeros(n_genes, dtype=np.float64)
        for t in tables:
            vec = t.log2fc.get(target)
            if vec is None:
                continue
            mask = t.covered_genes.astype(np.float64)
            total += np.asarray(vec, dtype=np.float64) * mask
            weight += mask
        vec = np.divide(total, weight, out=np.zeros(n_genes), where=weight > 0)
        vec[~covered] = 0.0  # with coverage pinned, genes outside it are always "no change"
        merged[target] = vec.astype(np.float32)

    return DeltaTable(
        log2fc=merged,
        covered_genes=covered,
        source=" + ".join(t.source for t in tables),
    )
