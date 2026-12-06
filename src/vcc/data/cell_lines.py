"""Harmonise Perturb-seq from several cell lines into (log2FC table, baseline expression).

The four lines (K562 / RPE1 / Jurkat / HepG2) share the same batch of ~2,000 essential
perturbations: that is the training grid for learning "how an effect changes with cell line".
See `docs/transfer.md`.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from vcc.contracts import GeneSpace

CONTROL_TAGS = ("non-targeting", "control")


def _is_control(name: str) -> bool:
    low = str(name).lower()
    return any(tag in low for tag in CONTROL_TAGS)


@dataclass
class CellLineData:
    """One cell line's perturbation effects and baseline state, both aligned to the official gene
    space.
    """

    name: str
    log2fc: dict[str, np.ndarray]
    """Perturbation symbol -> a vector of length len(gene_space); NaN where not measured."""

    baseline: np.ndarray
    """log1p(CPM) of the control cells; NaN where not measured. **The only context information
    available zero-shot.**
    """

    measured: np.ndarray
    """Boolean mask: which genes this line actually measured."""

    def __len__(self) -> int:
        return len(self.log2fc)


def _assemble(
    cats: np.ndarray,
    cpm: np.ndarray,
    n_cells: np.ndarray,
    src_idx: np.ndarray,
    dst_idx: np.ndarray,
    gene_space: GeneSpace,
    name: str,
    min_cells: int,
) -> CellLineData:
    is_ctrl = np.array([_is_control(c) for c in cats])
    if not is_ctrl.any():
        raise ValueError(f"{name}: no control cells found")
    control = cpm[is_ctrl].mean(axis=0)
    lfc = np.log2((cpm + 1) / (control + 1))

    measured = np.zeros(len(gene_space), dtype=bool)
    measured[dst_idx] = True
    table: dict[str, np.ndarray] = {}
    for i, cat in enumerate(cats):
        if is_ctrl[i] or n_cells[i] < min_cells or cat in table:
            continue
        v = np.full(len(gene_space), np.nan, dtype=np.float32)
        v[dst_idx] = lfc[i, src_idx]
        table[cat] = v

    base = np.full(len(gene_space), np.nan, dtype=np.float32)
    base[dst_idx] = np.log1p(control[src_idx])
    return CellLineData(name=name, log2fc=table, baseline=base, measured=measured)


def _gene_mapping(source_genes: list[str], gene_space: GeneSpace) -> tuple[np.ndarray, np.ndarray]:
    """**Upper-case both sides before matching** -- the official space has 301 mixed-case names like
    C1orf112.
    """
    pos = {g.upper(): i for i, g in enumerate(gene_space.genes)}
    pairs = [(i, pos[g.upper()]) for i, g in enumerate(source_genes) if g.upper() in pos]
    if not pairs:
        raise ValueError("gene symbols do not intersect the official space")
    return np.array([i for i, _ in pairs]), np.array([j for _, j in pairs])


def load_pseudobulk_line(
    path: Path | str, gene_space: GeneSpace, *, name: str, min_cells: int = 25
) -> CellLineData:
    """Read Replogle-format pseudo-bulk (one row per perturbation)."""
    adata = ad.read_h5ad(path)
    X = np.asarray(adata.X, dtype=np.float64)
    cpm = X / np.clip(X.sum(axis=1, keepdims=True), 1e-9, None) * 1e6
    cats = np.array(
        [str(n).split("_")[1] if len(str(n).split("_")) >= 2 else str(n) for n in adata.obs_names]
    )
    # The symbol column for control rows is literally 'non-targeting'
    n_cells = adata.obs["num_cells_filtered"].to_numpy()
    src, dst = _gene_mapping([str(g) for g in adata.var["gene_name"]], gene_space)
    return _assemble(cats, cpm, n_cells, src, dst, gene_space, name, min_cells)


def load_singlecell_line(
    path: Path | str,
    gene_space: GeneSpace,
    *,
    name: str,
    pert_col: str = "gene",
    min_cells: int = 25,
) -> CellLineData:
    """Read a single-cell file and aggregate it to pseudo-bulk in place.

    Group-by sum via a sparse indicator matrix, **never densifying** -- expanding a
    260,000 x 8,882 matrix would eat 9 GB.
    """
    adata = ad.read_h5ad(path)
    labels = adata.obs[pert_col].astype(str).str.upper().to_numpy()
    X = sparse.csr_matrix(adata.X)
    cats, inverse = np.unique(labels, return_inverse=True)
    group = sparse.csr_matrix(
        (np.ones(len(inverse)), (inverse, np.arange(len(inverse)))),
        shape=(len(cats), len(inverse)),
    )
    totals = (group @ X).toarray().astype(np.float64)
    cpm = totals / np.clip(totals.sum(axis=1, keepdims=True), 1e-9, None) * 1e6
    n_cells = np.bincount(inverse, minlength=len(cats))
    names = [str(v) for v in adata.var.get("gene_name", adata.var_names)]
    src, dst = _gene_mapping(names, gene_space)
    return _assemble(cats, cpm, n_cells, src, dst, gene_space, name, min_cells)


def shared_perturbations(lines: list[CellLineData]) -> list[str]:
    """Perturbations present in every line."""
    common: set[str] | None = None
    for line in lines:
        keys = set(line.log2fc)
        common = keys if common is None else (common & keys)
    return sorted(common or set())


def shared_genes(lines: list[CellLineData]) -> np.ndarray:
    """Genes measured in every line."""
    mask = np.ones(len(lines[0].measured), dtype=bool)
    for line in lines:
        mask &= line.measured
    return mask
