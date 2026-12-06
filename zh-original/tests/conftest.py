"""共用 fixture。全部用小的合成資料 —— 測試不可依賴 631 MB 的官方 h5ad,
不然 CI 跑不動、隊友 clone 完也跑不了。"""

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
    """假的對照細胞: 600 顆, 表現量呈冪律分佈, library size 有跨度。

    刻意做得像真的 —— counts 是整數、稀疏、深度不一 —— 這樣 baseline
    在它上面的行為才有意義。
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
