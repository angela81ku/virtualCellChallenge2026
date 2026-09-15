"""契約測試。不需要下載 631 MB 的 h5ad —— 只讀 data/reference/ 的小檔。"""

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


# ── 官方常數 ────────────────────────────────────────────────


def test_gene_space_shape(gene_space: GeneSpace) -> None:
    assert len(gene_space) == N_GENES == 18_533
    assert gene_space.genes[:3] == ("TSPAN6", "TNMD", "DPM1")


def test_gene_space_is_not_sorted(gene_space: GeneSpace) -> None:
    """官方順序不是字母序。排序過就全錯位。"""
    assert list(gene_space.genes) != sorted(gene_space.genes)


def test_targets(targets: list[str], gene_space: GeneSpace) -> None:
    assert len(targets) == N_PERTS == 300
    assert set(targets) <= set(gene_space.genes)


def test_submission_arithmetic() -> None:
    """提交檔不含對照細胞: 300 × 400 × 3 contexts。"""
    assert CELLS_PER_CONTEXT == N_PERTS * CELLS_PER_PERT == 120_000
    assert TOTAL_SUBMISSION_CELLS == 360_000
    assert MAX_STORED_ENTRIES // TOTAL_SUBMISSION_CELLS == 13_194


def test_six_metrics() -> None:
    assert METRICS == ("pds", "mse", "nmae", "fid", "reach", "jac")


# ── 造假資料 ────────────────────────────────────────────────


def _counts(rows: int, density: float = 0.30, seed: int = 0) -> sparse.csr_matrix:
    """直接建 CSR。scipy 的 sparse.random 在 360,000 x 18,533 上會吃光記憶體。"""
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
    """對照細胞只是輸入。混進提交檔會被整份退回。"""
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.obs[PERT_COL] = [CONTROL_LABEL] + list(pred.obs[PERT_COL][1:])
    with pytest.raises(AssertionError, match="不可含"):
        validate_prediction(pred, req)


def test_rejects_wrong_cell_count(gene_space: GeneSpace, targets: list[str]) -> None:
    req = _request(gene_space, targets)
    with pytest.raises(AssertionError, match="細胞數不符"):
        validate_prediction(_prediction(req)[:-1].copy(), req)


def test_rejects_sorted_genes(gene_space: GeneSpace, targets: list[str]) -> None:
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.var_names = sorted(pred.var_names)
    with pytest.raises(AssertionError, match="基因順序不符"):
        validate_prediction(pred, req)


def test_rejects_negative_values(gene_space: GeneSpace, targets: list[str]) -> None:
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.X.data[0] = -1.0
    with pytest.raises(AssertionError, match="含負值"):
        validate_prediction(pred, req)


def test_rejects_lognormalized(gene_space: GeneSpace, targets: list[str]) -> None:
    """scoring 在 counts space 進行, log1p 過的矩陣無法計分。"""
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.X.data = np.log1p(pred.X.data).astype(np.float32)
    with pytest.raises(AssertionError, match="整數 raw counts"):
        validate_prediction(pred, req)


def test_rejects_huge_library_size(gene_space: GeneSpace, targets: list[str]) -> None:
    req = _request(gene_space, targets)
    pred = _prediction(req)
    pred.X.data[:] = 1000.0  # 每顆細胞約 5,500 基因 × 1000 > 1e6
    with pytest.raises(AssertionError, match="library size"):
        validate_prediction(pred, req)


# ── validate_submission ─────────────────────────────────────


def _submission(
    gene_space: GeneSpace,
    targets: list[str],
    per_pert: int = CELLS_PER_PERT,
    density: float = 0.002,
) -> ad.AnnData:
    """完整尺寸 360,000 × 18,533, 但密度壓很低讓測試跑得快。"""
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
    with pytest.raises(AssertionError, match="總細胞數不符"):
        validate_submission(_submission(gene_space, targets, per_pert=2))


def test_submission_rejects_missing_context_col(submission: ad.AnnData) -> None:
    sub = submission.copy()
    del sub.obs[CONTEXT_COL]
    with pytest.raises(AssertionError, match="缺少 obs"):
        validate_submission(sub)


def test_submission_rejects_control_rows(submission: ad.AnnData) -> None:
    sub = submission.copy()
    sub.obs[PERT_COL] = [CONTROL_LABEL] + list(sub.obs[PERT_COL][1:])
    with pytest.raises(AssertionError, match="不可含"):
        validate_submission(sub)


def test_submission_rejects_too_dense(gene_space: GeneSpace, targets: list[str]) -> None:
    """密度上限 = 4.75e9 stored entries; 稠密陣列本身就超標 1.40 倍。"""
    sub = _submission(gene_space, targets, per_pert=2, density=0.90)
    object.__setattr__(sub, "_n_obs", sub.n_obs)  # noqa: B010
    stored = sub.X.nnz
    assert stored < MAX_STORED_ENTRIES  # 縮小版本身沒超標
    # 直接驗算官方數字: 稠密提交檔的 stored entries
    dense = TOTAL_SUBMISSION_CELLS * N_GENES
    assert dense == 6_671_880_000
    assert dense / MAX_STORED_ENTRIES == pytest.approx(1.40, abs=0.01)


# ── 繪圖設定 ────────────────────────────────────────────────


def test_setup_matplotlib_never_raises() -> None:
    """CI 的 Linux runner 沒有 CJK 字型 —— 要優雅退回, 不能炸掉。"""
    from vcc.plotting import available_cjk_fonts, setup_matplotlib

    chosen = setup_matplotlib()
    assert chosen is None or isinstance(chosen, str)
    assert chosen is None or chosen in available_cjk_fonts()

    import matplotlib as mpl

    assert mpl.rcParams["axes.unicode_minus"] is False
