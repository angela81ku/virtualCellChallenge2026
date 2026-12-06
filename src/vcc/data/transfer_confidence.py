"""Per-gene cross-cell-line transfer confidence.

## Why this is needed

Measurement shows perturbation effects transfer weakly across cell lines (paired median
r=0.103, see `docs/transfer.md`), but **the spread is enormous** -- `SMG5` is 0.665.

Uniform shrinkage treats reliable and unreliable genes alike, which forces a choice between
`pds` (wants full magnitude) and `mse` (wants to be conservative).
A mock-challenge sweep confirmed that trade-off (see `docs/results.md`).

Scaling by confidence gives every gene its own coefficient: conserved responses keep their
full magnitude, non-conserved ones get pulled towards "no change".

## How it is computed

Take the perturbations done on both cell lines (K562 x RPE1 share 1,714 perturbations) and
ask, for **each response gene**:

> "When these perturbations push this gene in some direction in K562,
>   does it move the same way in RPE1?"

That correlation is the gene's transfer confidence. It captures "which downstream responses
are conserved across cell types", not "which perturbation is stronger".
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from vcc.contracts import GeneSpace
from vcc.data.delta_table import build_delta_table


@dataclass
class GeneConfidence:
    """Per-gene transfer confidence, aligned to the official gene space."""

    weight: np.ndarray
    """Coefficients of length len(gene_space). Mean 1 when `normalize=True` (values may exceed 1).
    """

    estimated: np.ndarray
    """Boolean mask: which genes were actually estimated (the rest are filled with the median)."""

    n_shared_perturbations: int
    raw_correlation: np.ndarray
    """The raw correlation before clipping and the power transform, for diagnostics."""

    def summary(self) -> dict[str, float]:
        est = self.raw_correlation[self.estimated]
        return {
            "n_shared_perturbations": float(self.n_shared_perturbations),
            "genes_estimated": float(self.estimated.sum()),
            "median_r": float(np.median(est)) if est.size else float("nan"),
            "frac_r_above_0.2": float((est > 0.2).mean()) if est.size else float("nan"),
            "median_weight": float(np.median(self.weight)),
        }


def build_gene_confidence(
    source_a: Path | str,
    source_b: Path | str,
    gene_space: GeneSpace,
    *,
    power: float = 1.0,
    normalize: bool = True,
    min_perturbations: int = 100,
) -> GeneConfidence:
    """Compute per-gene transfer confidence from two cell lines' pseudo-bulk.

    `power` controls sharpness: 0 means no weighting at all (falls back to current behaviour),
    1 is linear, and >1 punishes low-confidence genes harder.

    `normalize=True` (the default) rescales the weights to **mean 1** -- reliable genes above 1,
    unreliable ones below, but **the total magnitude is unchanged**.

    This matters: the median confidence is only 0.106, so using it directly as a coefficient
    would shrink most log2FCs to a tenth, and counts are integers -- small changes get eaten
    entirely by `round()` (measured: at lambda=0.3, pds falls back to random). What we want is
    to **redistribute** magnitude, not to shrink it overall.
    """
    table_a = build_delta_table(source_a, gene_space)
    table_b = build_delta_table(source_b, gene_space)

    shared = sorted(set(table_a.log2fc) & set(table_b.log2fc))
    if len(shared) < min_perturbations:
        raise ValueError(
            f"only {len(shared)} shared perturbations, fewer than {min_perturbations} required"
        )

    A = np.stack([table_a.log2fc[p] for p in shared])  # (perturbations, genes)
    B = np.stack([table_b.log2fc[p] for p in shared])

    # Only genes actually measured on both sides can have a confidence
    estimated = table_a.covered_genes & table_b.covered_genes

    # Correlate per *gene* across perturbations -- the question is "is this response gene conserved"
    a = A - A.mean(axis=0, keepdims=True)
    b = B - B.mean(axis=0, keepdims=True)
    num = (a * b).sum(axis=0)
    den = np.sqrt((a * a).sum(axis=0) * (b * b).sum(axis=0))
    r = np.divide(num, den, out=np.zeros_like(num), where=den > 1e-12)
    r[~estimated] = np.nan

    # A negative correlation means "inverted", not "trustworthy" -- clip it to 0.
    # The scorer double-punishes sign errors, so we would rather predict no change.
    clipped = np.clip(np.nan_to_num(r, nan=0.0), 0.0, 1.0)
    weight = clipped**power if power != 1.0 else clipped

    # Genes we could not estimate get the median: we do not know, but no reason to be pessimistic
    # either
    if estimated.any():
        weight[~estimated] = float(np.median(weight[estimated]))

    if normalize:
        mean_w = float(weight[estimated].mean()) if estimated.any() else float(weight.mean())
        if mean_w > 1e-9:
            weight = weight / mean_w

    return GeneConfidence(
        weight=weight.astype(np.float32),
        estimated=estimated,
        n_shared_perturbations=len(shared),
        raw_correlation=r.astype(np.float32),
    )
