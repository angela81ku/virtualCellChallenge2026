"""Delta 查表模型與查表建構的測試。用合成的 pseudo-bulk，不需要 357 MB 的公開資料。"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from vcc.contracts import (
    CONTROL_LABEL,
    MAX_COUNTS_PER_CELL,
    N_GENES,
    PERT_COL,
    GeneSpace,
    PredictionRequest,
    validate_prediction,
)
from vcc.data.delta_table import DeltaTable, build_delta_table, perturbation_symbol
from vcc.models.delta_lookup import DeltaLookupModel


@pytest.fixture(scope="module")
def fake_bulk(tmp_path_factory, gene_space: GeneSpace, targets: list[str]) -> Path:
    """仿 Replogle pseudo-bulk：3 個對照 + 4 個擾動，其中一個把已知基因打下去。"""
    rng = np.random.default_rng(0)
    src_genes = list(gene_space.genes[:500]) + ["NOT_IN_OUR_SPACE"]
    subs = targets[:4]

    rows, names = [], []
    base = rng.uniform(5, 500, size=len(src_genes))
    for i in range(3):
        rows.append(base * rng.uniform(0.95, 1.05, size=len(src_genes)))
        names.append(f"{900 + i}_non-targeting_non-targeting_non-targeting")
    for i, t in enumerate(subs):
        eff = base.copy()
        eff[10:20] *= 0.25  # 已知的下調
        eff[30:40] *= 4.0  # 已知的上調
        rows.append(eff)
        names.append(f"{i}_{t}_P1P2_ENSG0000000{i}")

    adata = ad.AnnData(
        np.asarray(rows, dtype=np.float32),
        obs=pd.DataFrame(
            {
                "num_cells_filtered": [500] * len(names),
                "fold_expr": [1.0] * 3 + [0.1] * len(subs),
            },
            index=names,
        ),
        var=pd.DataFrame(
            {"gene_name": src_genes},
            index=[f"ENSG{i:011d}" for i in range(len(src_genes))],
        ),
    )
    path = tmp_path_factory.mktemp("bulk") / "fake_bulk.h5ad"
    adata.write_h5ad(path)
    return path


@pytest.fixture(scope="module")
def table(fake_bulk: Path, gene_space: GeneSpace) -> DeltaTable:
    return build_delta_table(fake_bulk, gene_space)


# ── 查表建構 ────────────────────────────────────────────


def test_perturbation_symbol() -> None:
    assert perturbation_symbol("0_A1BG_P1_ENSG00000121410") == "A1BG"
    assert perturbation_symbol("10747_non-targeting_non-targeting_non-targeting") == "NON-TARGETING"
    assert perturbation_symbol("nounderscore") is None


def test_table_shape(table: DeltaTable, gene_space: GeneSpace, targets: list[str]) -> None:
    assert len(table) == 4
    for vec in table.log2fc.values():
        assert vec.shape == (len(gene_space),)
        assert vec.dtype == np.float32
    assert set(table.log2fc) <= set(targets)


def test_only_source_genes_covered(table: DeltaTable) -> None:
    """來源沒量到的基因必須是 0，不能捏造。"""
    assert table.covered_genes.sum() == 500
    assert not table.covered_genes[500:].any()
    for vec in table.log2fc.values():
        assert np.all(vec[~table.covered_genes] == 0)


def test_known_effects_recovered(table: DeltaTable) -> None:
    """人工放進去的上下調要被算出來，方向與大小都對。"""
    vec = next(iter(table.log2fc.values()))
    assert np.all(vec[10:20] < -1.0)  # 打到 0.25 倍 ≈ log2 -2
    assert np.all(vec[30:40] > 1.0)  # 放大 4 倍 ≈ log2 +2
    untouched = np.r_[0:10, 20:30, 40:500]
    assert np.abs(vec[untouched]).max() < 0.5


def test_coverage_report(table: DeltaTable, targets: list[str]) -> None:
    cov = table.coverage(targets)
    assert cov["targets_covered"] == 4
    assert cov["genes_covered"] == 500
    assert 0 < cov["gene_fraction"] < 1


def test_rejects_bulk_without_controls(tmp_path: Path, gene_space: GeneSpace) -> None:
    adata = ad.AnnData(
        np.ones((2, 3), dtype=np.float32),
        obs=pd.DataFrame(
            {"num_cells_filtered": [9, 9], "fold_expr": [0.1, 0.1]}, index=["0_AAA_P1", "1_BBB_P1"]
        ),
        var=pd.DataFrame({"gene_name": list(gene_space.genes[:3])}),
    )
    path = tmp_path / "no_ctrl.h5ad"
    adata.write_h5ad(path)
    with pytest.raises(ValueError, match="對照"):
        build_delta_table(path, gene_space)


# ── 模型 ────────────────────────────────────────────────


@pytest.fixture
def request_(basal: ad.AnnData, gene_space: GeneSpace, table: DeltaTable) -> PredictionRequest:
    subs = sorted(table.log2fc)
    return PredictionRequest(
        context="MOCK",
        basal=basal,
        targets=subs,
        gene_space=gene_space,
        n_cells_per_target={t: 30 for t in subs},
    )


def test_satisfies_contract(table: DeltaTable, request_: PredictionRequest) -> None:
    m = DeltaLookupModel(table, seed=0)
    m.fit([])
    validate_prediction(m.predict(request_), request_)


def test_fit_requires_table(request_: PredictionRequest) -> None:
    with pytest.raises(ValueError, match="沒有 delta 查表"):
        DeltaLookupModel(None).fit([])


def test_unknown_target_is_left_unchanged(table: DeltaTable) -> None:
    """查不到的 target 一律 factor = 1 —— 寧可不動也不要猜錯方向。"""
    m = DeltaLookupModel(table)
    assert np.all(m.factors("NOT_A_REAL_GENE", N_GENES) == 1.0)


def test_uncovered_genes_unchanged(table: DeltaTable) -> None:
    m = DeltaLookupModel(table)
    f = m.factors(next(iter(table.log2fc)), N_GENES)
    assert np.all(f[~table.covered_genes] == 1.0)
    assert not np.all(f[table.covered_genes] == 1.0)


def test_direction_is_applied(table: DeltaTable, request_: PredictionRequest) -> None:
    """下調的基因總量要真的變少，上調的要變多。"""
    m = DeltaLookupModel(table, seed=0)
    m.fit([])
    pred = m.predict(request_)
    got = np.asarray(pred.X.sum(axis=0)).ravel()
    ref = np.asarray(request_.basal.X.sum(axis=0)).ravel()
    ref = ref / ref.sum() * got.sum()
    assert got[10:20].sum() < ref[10:20].sum()
    assert got[30:40].sum() > ref[30:40].sum()


def test_max_abs_log2fc_caps_factor(table: DeltaTable) -> None:
    m = DeltaLookupModel(table, max_abs_log2fc=0.5)
    f = m.factors(next(iter(table.log2fc)), N_GENES)
    assert f.max() <= 2**0.5 + 1e-6
    assert f.min() >= 2**-0.5 - 1e-6


def test_library_size_stays_under_cap(table: DeltaTable, request_: PredictionRequest) -> None:
    m = DeltaLookupModel(table, max_abs_log2fc=12.0, seed=0)
    m.fit([])
    lib = np.asarray(m.predict(request_).X.sum(axis=1)).ravel()
    assert lib.max() <= MAX_COUNTS_PER_CELL


def test_never_emits_controls(table: DeltaTable, request_: PredictionRequest) -> None:
    m = DeltaLookupModel(table, seed=0)
    m.fit([])
    assert CONTROL_LABEL not in set(m.predict(request_).obs[PERT_COL].astype(str))


def test_deterministic(table: DeltaTable, request_: PredictionRequest) -> None:
    a = DeltaLookupModel(table, seed=3)
    b = DeltaLookupModel(table, seed=3)
    a.fit([])
    b.fit([])
    assert (a.predict(request_).X != b.predict(request_).X).nnz == 0


def test_targets_get_different_predictions(table: DeltaTable, request_: PredictionRequest) -> None:
    """pds 的前提：不同擾動的預測必須不一樣。"""
    m = DeltaLookupModel(table, seed=0)
    m.fit([])
    pred = m.predict(request_)
    lab = pred.obs[PERT_COL].astype(str).to_numpy()
    subs = request_.targets
    a = np.asarray(pred[lab == subs[0]].X.sum(axis=0)).ravel()
    b = np.asarray(pred[lab == subs[1]].X.sum(axis=0)).ravel()
    assert not np.array_equal(a, b)


# ── 零值上調 ────────────────────────────────────────────


def test_zero_upregulation_adds_counts(table: DeltaTable, request_: PredictionRequest) -> None:
    """關閉時原本是 0 的基因留在 0；開啟時上調的基因會冒出 counts。"""
    off = DeltaLookupModel(table, seed=0)
    on = DeltaLookupModel(table, allow_zero_upregulation=True, seed=0)
    off.fit([])
    on.fit([])
    a, b = off.predict(request_), on.predict(request_)

    up = np.flatnonzero(off.factors(request_.targets[0], N_GENES) > 1.5)
    assert up.size > 0
    # 開啟後在上調的基因上, 非零的細胞數應該增加
    nz_off = (np.asarray(a[:, up].X.todense()) > 0).sum()
    nz_on = (np.asarray(b[:, up].X.todense()) > 0).sum()
    assert nz_on > nz_off


def test_zero_upregulation_still_satisfies_contract(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    m = DeltaLookupModel(table, allow_zero_upregulation=True, seed=0)
    m.fit([])
    validate_prediction(m.predict(request_), request_)


def test_zero_upregulation_keeps_integers(table: DeltaTable, request_: PredictionRequest) -> None:
    m = DeltaLookupModel(table, allow_zero_upregulation=True, seed=0)
    m.fit([])
    data = m.predict(request_).X.data
    assert np.all(data == np.floor(data))
    assert np.all(data >= 0)


def test_zero_upregulation_does_not_explode_density(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """補值不能把矩陣變稠密 —— 官方有 stored-entries 上限。"""
    off = DeltaLookupModel(table, seed=0)
    on = DeltaLookupModel(table, allow_zero_upregulation=True, seed=0)
    off.fit([])
    on.fit([])
    a, b = off.predict(request_), on.predict(request_)
    assert b.X.nnz < a.X.nnz * 2.0


def test_min_added_counts_threshold_controls_additions(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """門檻拉高就應該補得更少。"""
    low = DeltaLookupModel(table, allow_zero_upregulation=True, min_added_counts=0.01, seed=0)
    high = DeltaLookupModel(table, allow_zero_upregulation=True, min_added_counts=10.0, seed=0)
    low.fit([])
    high.fit([])
    assert low.predict(request_).X.nnz >= high.predict(request_).X.nnz


def test_zero_upregulation_does_not_change_sampled_cells(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """開關這個選項不可以改變抽到哪些對照細胞。

    否則 A/B 比較時, 差異裡會混進「抽到不同細胞」的雜訊 —— 我們就分不出
    改善是來自這個功能還是來自運氣。
    """
    off = DeltaLookupModel(table, seed=0)
    on = DeltaLookupModel(table, allow_zero_upregulation=True, min_added_counts=1e9, seed=0)
    off.fit([])
    on.fit([])
    # 門檻設到天文數字 -> 實際上補不了任何值 -> 兩者應完全相同
    assert (off.predict(request_).X != on.predict(request_).X).nnz == 0
