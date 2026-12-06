"""Baseline models.

This year's scoring is reference-scaled: **0 is defined as "predict that context's mean profile
for every perturbation"**. So the baselines here are not "some bad model", they are the origin
of the coordinate system for every experiment -- without them no score means anything.

Both predict "the perturbation had no effect"; they differ in how the 400 cells are generated:

  MeanBaseline        Multinomial resampling from the context's mean expression proportions.
                      Matches the official definition of 0.
  ControlSampleModel  Sampling control cells directly, with replacement. Preserves the real
                      count structure (including dropout and latent heterogeneity like cell cycle).

Which one scores higher is an **empirical question**: measure it with the harness, do not guess.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from vcc.contracts import PERT_COL, PerturbationModel, PredictionRequest

# How many cells to generate at a time. multinomial materialises a dense array first, and too
# large a batch exhausts 8 GB of RAM (batch x 18,533 x 4 bytes). 1,000 cells is about 74 MB.
_BATCH = 1_000


def _matrix(adata: ad.AnnData) -> sparse.csr_matrix:
    """Fetch .X and guarantee it is CSR. AnnData.X may be None by type, which is rejected here."""
    X = adata.X
    if X is None:
        raise ValueError("AnnData.X is None -- there is no expression matrix to use")
    return sparse.csr_matrix(X)


def _library_sizes(basal: ad.AnnData, n: int, rng: np.random.Generator) -> np.ndarray:
    """Draw n values from the control cells' library-size distribution.

    Not a fixed value, because real sequencing depth spans a factor of two or three (p5 about
    6,800, p95 about 38,900), and cells generated from a single value lose points on the
    distribution metrics.
    """
    obs = np.asarray(_matrix(basal).sum(axis=1)).ravel()
    return rng.choice(obs, size=n, replace=True).astype(np.int64)


def _mean_proportions(basal: ad.AnnData) -> np.ndarray:
    """Pseudobulk expression proportions, summing to 1."""
    total = np.asarray(_matrix(basal).sum(axis=0)).ravel().astype(np.float64)
    return total / total.sum()


def _multinomial_counts(
    proportions: np.ndarray, lib_sizes: np.ndarray, rng: np.random.Generator
) -> sparse.csr_matrix:
    """Sample according to proportions, with each cell's total count equal to its library size."""
    blocks = []
    for start in range(0, len(lib_sizes), _BATCH):
        chunk = lib_sizes[start : start + _BATCH]
        # Generator.multinomial broadcasts over n -- looping cell by cell is 30x slower
        dense = rng.multinomial(chunk, proportions)
        blocks.append(sparse.csr_matrix(dense.astype(np.float32)))
    return sparse.vstack(blocks, format="csr")


def _assemble(X: sparse.csr_matrix, request: PredictionRequest, prefix: str) -> ad.AnnData:
    labels = [t for t, k in request.n_cells_per_target.items() for _ in range(k)]
    obs = pd.DataFrame(
        {PERT_COL: pd.Categorical(labels)},
        index=[f"{prefix}_{request.context}_{i:06d}" for i in range(X.shape[0])],
    )
    var = pd.DataFrame(index=list(request.gene_space.genes))
    X.eliminate_zeros()  # explicit zeros count towards the official stored-entries cap
    return ad.AnnData(X, obs=obs, var=var)


class MeanBaseline(PerturbationModel):
    """Predict the context mean profile for every perturbation -- the official definition of 0.

    We cannot submit the mean itself: submissions require integer raw counts and the mean is
    fractional. So we resample multinomially, giving integers with realistic sampling noise.
    """

    name = "mean_baseline"

    def __init__(self, seed: int = 0) -> None:
        self.seed = seed

    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """Zero-shot; no training needed."""

    def predict(self, request: PredictionRequest) -> ad.AnnData:
        rng = np.random.default_rng(self.seed)
        n = request.n_expected_cells
        X = _multinomial_counts(
            _mean_proportions(request.basal), _library_sizes(request.basal, n, rng), rng
        )
        return _assemble(X, request, "mean")


class ControlSampleModel(PerturbationModel):
    """Sample control cells directly, with replacement.

    Also predicts "the perturbation had no effect", but preserves the real count structure --
    dropout patterns, cell-cycle stage and residual guide-to-guide variation all come along.
    Compared with MeanBaseline's multinomial noise, this cell-to-cell heterogeneity is real.
    """

    name = "control_sample"

    def __init__(self, seed: int = 0) -> None:
        self.seed = seed

    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """Zero-shot; no training needed."""

    def predict(self, request: PredictionRequest) -> ad.AnnData:
        rng = np.random.default_rng(self.seed)
        n = request.n_expected_cells
        idx = rng.choice(request.basal.n_obs, size=n, replace=True)
        X = _matrix(request.basal)[idx].astype(np.float32)
        return _assemble(X, request, "ctrl")
