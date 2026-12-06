"""Shared fixtures. All small synthetic data -- tests must not depend on the 631 MB official
h5ad, or CI cannot run them and neither can a teammate who just cloned."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from vcc.contracts import N_GENES, GeneSpace, load_target_genes


@pytest.fixture(scope="session")
def gene_space() -> GeneSpace:
    return GeneSpace.official()


@pytest.fixture(scope="session")
def targets() -> list[str]:
    return load_target_genes()


@pytest.fixture(scope="session")
def basal(gene_space: GeneSpace) -> ad.AnnData:
    """Fake control cells: 600 of them, power-law expression, with a spread of library sizes.

    Deliberately realistic -- integer counts, sparse, varying depth -- so that a baseline's
    behaviour on them means something.
    """
    rng = np.random.default_rng(0)
    n_cells = 600
    weights = rng.pareto(1.2, size=N_GENES) + 0.01
    proportions = weights / weights.sum()
    lib = rng.integers(4_000, 25_000, size=n_cells)
    rows = [
        sparse.csr_matrix(rng.multinomial(lib[i : i + 50], proportions).astype(np.float32))
        for i in range(0, n_cells, 50)
    ]
    X = sparse.vstack(rows, format="csr")
    X.eliminate_zeros()
    return ad.AnnData(
        X,
        obs=pd.DataFrame(
            {"ntc_id": pd.Categorical([f"ntc-{i % 8}" for i in range(n_cells)])},
            index=[f"ctrl_{i}" for i in range(n_cells)],
        ),
        var=pd.DataFrame(index=list(gene_space.genes)),
    )
