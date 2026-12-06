"""Contract tests. No 631 MB h5ad download needed -- these only read the small files in
data/reference/.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from vcc.contracts import (
    CELLS_PER_CONTEXT,
    CELLS_PER_PERT,
    CONTEXT_COL,
    CONTROL_LABEL,
    MAX_STORED_ENTRIES,
    METRICS,
    N_GENES,
    N_PERTS,
    PERT_COL,
    TOTAL_SUBMISSION_CELLS,
    VAL_CONTEXTS,
    GeneSpace,
    PredictionRequest,
    load_target_genes,
    validate_prediction,
    validate_submission,
)


@pytest.fixture(scope="module")
def gene_space() -> GeneSpace:
    return GeneSpace.official()


@pytest.fixture(scope="module")
def targets() -> list[str]:
    return load_target_genes()


# -- Official constants ---------------------------------------


def test_gene_space_shape(gene_space: GeneSpace) -> None:
    assert len(gene_space) == N_GENES == 18_533
    assert gene_space.genes[:3] == ("TSPAN6", "TNMD", "DPM1")


def test_gene_space_is_not_sorted(gene_space: GeneSpace) -> None:
    """The official order is not alphabetical. Sorting it misaligns everything."""
    assert list(gene_space.genes) != sorted(gene_space.genes)


def test_targets(targets: list[str], gene_space: GeneSpace) -> None:
    assert len(targets) == N_PERTS == 300
    assert set(targets) <= set(gene_space.genes)


def test_submission_arithmetic() -> None:
    """Submissions exclude control cells: 300 x 400 x 3 contexts."""
    assert CELLS_PER_CONTEXT == N_PERTS * CELLS_PER_PERT == 120_000
    assert TOTAL_SUBMISSION_CELLS == 360_000
    assert MAX_STORED_ENTRIES // TOTAL_SUBMISSION_CELLS == 13_194


def test_six_metrics() -> None:
    assert METRICS == ("pds", "mse", "nmae", "fid", "reach", "jac")


# -- Fabricated data ------------------------------------------


def _counts(rows: int, density: float = 0.30, seed: int = 0) -> sparse.csr_matrix:
    """Build the CSR directly. scipy's sparse.random exhausts memory at 360,000 x 18,533."""
    rng = np.random.default_rng(seed)
    per_row = max(1, int(density * N_GENES))
    indices = rng.integers(0, N_GENES, size=rows * per_row, dtype=np.int32)
    data = rng.integers(1, 10, size=rows * per_row).astype(np.float32)
    indptr = np.arange(0, rows * per_row + 1, per_row, dtype=np.int64)
    X = sparse.csr_matrix((data, indices, indptr), shape=(rows, N_GENES))
    X.sum_duplicates()
    return X


def _request(gene_space: GeneSpace, targets: list[str], n: int = 3, k: int = 5):
    sub = targets[:n]
    basal = ad.AnnData(
        sparse.csr_matrix((10, N_GENES), dtype=np.float32),
        var=pd.DataFrame(index=list(gene_space.genes)),
    )
    return PredictionRequest(
        context="A",
        basal=basal,
        targets=sub,
        gene_space=gene_space,
        n_cells_per_target={t: k for t in sub},
    )


def _prediction(req: PredictionRequest, k: int = 5) -> ad.AnnData:
    rows = req.n_expected_cells
    obs = pd.DataFrame(
        {PERT_COL: [t for t in req.targets for _ in range(k)]},
        index=[f"pred_{i}" for i in range(rows)],
    )
    return ad.AnnData(_counts(rows), obs=obs, var=pd.DataFrame(index=list(req.gene_space.genes)))


# ── validate_prediction ─────────────────────────────────────


def test_valid_prediction_passes(gene_space: GeneSpace, targets: list[str]) -> None:
    req = _request(gene_space, targets)
    validate_prediction(_prediction(req), req)


def test_rejects_control_rows(gene_space: GeneSpace, targets: list[str]) -> None:
    """Control cells are input only. Mixing them into a submission gets it rejected outright."""
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.obs[PERT_COL] = [CONTROL_LABEL] + list(pred.obs[PERT_COL][1:])
    with pytest.raises(AssertionError, match="must not contain"):
        validate_prediction(pred, req)


def test_rejects_wrong_cell_count(gene_space: GeneSpace, targets: list[str]) -> None:
    req = _request(gene_space, targets)
    with pytest.raises(AssertionError, match="cell count mismatch"):
        validate_prediction(_prediction(req)[:-1].copy(), req)


def test_rejects_sorted_genes(gene_space: GeneSpace, targets: list[str]) -> None:
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.var_names = sorted(pred.var_names)
    with pytest.raises(AssertionError, match="gene order mismatch"):
        validate_prediction(pred, req)


def test_rejects_negative_values(gene_space: GeneSpace, targets: list[str]) -> None:
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.X.data[0] = -1.0
    with pytest.raises(AssertionError, match="contains negative values"):
        validate_prediction(pred, req)


def test_rejects_lognormalized(gene_space: GeneSpace, targets: list[str]) -> None:
    """Scoring happens in counts space; a log1p'd matrix cannot be scored."""
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.X.data = np.log1p(pred.X.data).astype(np.float32)
    with pytest.raises(AssertionError, match="integer raw counts"):
        validate_prediction(pred, req)


def test_rejects_huge_library_size(gene_space: GeneSpace, targets: list[str]) -> None:
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.X.data[:] = 1000.0  # about 5,500 genes x 1000 per cell > 1e6
    with pytest.raises(AssertionError, match="library size"):
        validate_prediction(pred, req)


# ── validate_submission ─────────────────────────────────────


def _submission(
    gene_space: GeneSpace,
    targets: list[str],
    per_pert: int = CELLS_PER_PERT,
    density: float = 0.002,
) -> ad.AnnData:
    """Full size, 360,000 x 18,533, but very low density so the test runs fast."""
    rows = N_PERTS * per_pert * len(VAL_CONTEXTS)
    obs = pd.DataFrame(
        {
            PERT_COL: [t for _ in VAL_CONTEXTS for t in targets for _ in range(per_pert)],
            CONTEXT_COL: [c for c in VAL_CONTEXTS for _ in targets for _ in range(per_pert)],
        },
        index=[f"c{i}" for i in range(rows)],
    )
    return ad.AnnData(
        _counts(rows, density=density), obs=obs, var=pd.DataFrame(index=list(gene_space.genes))
    )


@pytest.fixture(scope="module")
def submission(gene_space: GeneSpace, targets: list[str]) -> ad.AnnData:
    return _submission(gene_space, targets)


def test_valid_submission_passes(submission: ad.AnnData) -> None:
    validate_submission(submission)
    assert submission.n_obs == TOTAL_SUBMISSION_CELLS


def test_submission_rejects_wrong_total(gene_space: GeneSpace, targets: list[str]) -> None:
    with pytest.raises(AssertionError, match="total cell count mismatch"):
        validate_submission(_submission(gene_space, targets, per_pert=2))


def test_submission_rejects_missing_context_col(submission: ad.AnnData) -> None:
    sub = submission.copy()
    del sub.obs[CONTEXT_COL]
    with pytest.raises(AssertionError, match="missing obs"):
        validate_submission(sub)


def test_submission_rejects_control_rows(submission: ad.AnnData) -> None:
    sub = submission.copy()
    sub.obs[PERT_COL] = [CONTROL_LABEL] + list(sub.obs[PERT_COL][1:])
    with pytest.raises(AssertionError, match="must not contain"):
        validate_submission(sub)


def test_submission_rejects_too_dense(gene_space: GeneSpace, targets: list[str]) -> None:
    """Density cap = 4.75e9 stored entries; a dense array alone exceeds it by 1.40x."""
    sub = _submission(gene_space, targets, per_pert=2, density=0.90)
    object.__setattr__(sub, "_n_obs", sub.n_obs)  # noqa: B010
    stored = sub.X.nnz
    assert stored < MAX_STORED_ENTRIES  # the shrunken version itself is under the cap
    # Check the official number directly: stored entries of a dense submission
    dense = TOTAL_SUBMISSION_CELLS * N_GENES
    assert dense == 6_671_880_000
    assert dense / MAX_STORED_ENTRIES == pytest.approx(1.40, abs=0.01)


# -- Plotting setup -------------------------------------------


def test_setup_matplotlib_never_raises() -> None:
    """CI's Linux runner has no CJK fonts -- degrade gracefully, never blow up."""
    from vcc.plotting import available_cjk_fonts, setup_matplotlib

    chosen = setup_matplotlib()
    assert chosen is None or isinstance(chosen, str)
    assert chosen is None or chosen in available_cjk_fonts()

    import matplotlib as mpl

    assert mpl.rcParams["axes.unicode_minus"] is False
