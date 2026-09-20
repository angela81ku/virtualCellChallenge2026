"""Delta 查表模型與查表建構的測試。用合成的 pseudo-bulk，不需要 357 MB 的公開資料。"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from vcc.contracts import (
    CONTROL_LABEL,
    MAX_COUNTS_PER_CELL,
    N_GENES,
    PERT_COL,
    GeneSpace,
    PredictionRequest,
    validate_prediction,
)
from vcc.data.delta_table import (
    DeltaTable,
    build_delta_table,
    merge_delta_tables,
    perturbation_symbol,
)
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


# ── 反應異質性 ──────────────────────────────────────────


def test_responder_fraction_default_is_all(table: DeltaTable, request_: PredictionRequest) -> None:
    """預設 1.0 必須與舊行為位元相同 —— 否則所有先前的 mock 結果都失效。"""
    a = DeltaLookupModel(table, seed=0)
    b = DeltaLookupModel(table, responder_fraction=1.0, seed=0)
    a.fit([])
    b.fit([])
    assert (a.predict(request_).X != b.predict(request_).X).nnz == 0


def test_responder_fraction_reduces_mean_effect(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """有反應的細胞變少, 擾動的平均效應應該變小。"""
    full = DeltaLookupModel(table, responder_fraction=1.0, seed=0)
    half = DeltaLookupModel(table, responder_fraction=0.5, seed=0)
    full.fit([])
    half.fit([])
    ctrl = np.asarray(request_.basal.X.sum(axis=0)).ravel()
    ctrl = ctrl / ctrl.sum()

    def effect(pred):
        p = np.asarray(pred.X.sum(axis=0)).ravel()
        p = p / p.sum()
        return np.abs(np.log2((p + 1e-6) / (ctrl + 1e-6)))[table.covered_genes].mean()

    assert effect(half.predict(request_)) < effect(full.predict(request_))


def test_responders_keep_full_signal(table: DeltaTable, request_: PredictionRequest) -> None:
    """跟均勻 shrinkage 的差別: 有反應的細胞拿到**完整**的 fold change, 沒反應的
    完全不動 —— 而不是每顆都拿到一半。"""
    m = DeltaLookupModel(table, responder_fraction=0.5, seed=0)
    m.fit([])
    pred = m.predict(request_)
    target = request_.targets[0]
    rows = np.flatnonzero(pred.obs[PERT_COL].astype(str).to_numpy() == target)
    f = m.factors(target, N_GENES)
    down = np.flatnonzero((f < 0.5) & table.covered_genes)[:20]
    assert down.size > 0

    # 跟原始對照細胞比: 有些細胞在下調基因上總量明顯變少 (responder),
    # 有些幾乎沒變 (non-responder) —— 應該呈現雙峰而非全部一致
    basal_mean = np.asarray(request_.basal.X[:, down].sum(axis=1)).ravel().mean()
    per_cell = np.asarray(pred.X[rows][:, down].sum(axis=1)).ravel()
    strongly_down = (per_cell < 0.6 * basal_mean).sum()
    unchanged = (per_cell > 0.85 * basal_mean).sum()
    assert strongly_down > 0 and unchanged > 0


def test_responder_fraction_does_not_change_sampled_cells(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """挑 responder 用獨立 RNG, 不可以改變抽到哪些對照細胞。"""
    a = DeltaLookupModel(table, responder_fraction=1.0, seed=0)
    b = DeltaLookupModel(table, responder_fraction=0.5, seed=0)
    a.fit([])
    b.fit([])
    pa, pb = a.predict(request_), b.predict(request_)
    # 沒被 delta 碰到的基因 (未覆蓋) 兩邊必須完全一致 -> 證明抽的是同一批細胞
    unc = ~table.covered_genes
    assert (pa[:, unc].X != pb[:, unc].X).nnz == 0


def test_responder_fraction_satisfies_contract(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    m = DeltaLookupModel(table, responder_fraction=0.4, seed=0)
    m.fit([])
    validate_prediction(m.predict(request_), request_)


@pytest.mark.parametrize("bad", [0.0, -0.1, 1.5])
def test_responder_fraction_validated(table: DeltaTable, bad: float) -> None:
    with pytest.raises(ValueError, match="responder_fraction"):
        DeltaLookupModel(table, responder_fraction=bad)


# ── 隨機取整 ────────────────────────────────────────────


def test_stochastic_rounding_is_on_by_default(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """2026-09-17 起預設開啟 —— 兩個 holdout 都量到改善, 見模組 docstring。

    在此之前產生的 mock 分數只與 `np.rint` 版本可比, 不要跨版本比絕對值。
    """
    default = DeltaLookupModel(table, seed=0)
    explicit = DeltaLookupModel(table, stochastic_rounding=True, seed=0)
    old = DeltaLookupModel(table, stochastic_rounding=False, seed=0)
    for m in (default, explicit, old):
        m.fit([])
    assert (default.predict(request_).X != explicit.predict(request_).X).nnz == 0
    assert (default.predict(request_).X != old.predict(request_).X).nnz > 0


def test_stochastic_rounding_keeps_integers(table: DeltaTable, request_: PredictionRequest) -> None:
    """提交檔必須是非負整數 —— 隨機取整不能破壞這一點。"""
    model = DeltaLookupModel(table, stochastic_rounding=True, seed=0)
    model.fit([])
    data = sparse.csr_matrix(model.predict(request_).X).data
    assert np.all(data >= 0)
    assert np.array_equal(data, np.rint(data))


def test_stochastic_rounding_preserves_expectation(table: DeltaTable) -> None:
    """隨機取整不應該有系統性偏誤, `np.rint` 有。

    構造一個每格都是 x.5 的情形: rint 會**全部**進位 (banker's rounding 之外的
    numpy 行為是往偶數靠), 隨機取整則期望值守恆。這是整個想法的根據 ——
    真實資料裡低 count 基因的小幅 fold change 會被確定性取整整批抹掉。
    """
    block = sparse.csr_matrix(np.full((400, 50), 3.0, dtype=np.float32))
    factors = np.full(50, 1.15, dtype=np.float32)  # 3 * 1.15 = 3.45
    responders = np.ones(400, dtype=bool)

    det = DeltaLookupModel._apply_factors(block.copy(), factors, responders)
    sto = DeltaLookupModel._apply_factors(
        block.copy(), factors, responders, np.random.default_rng(0)
    )
    want = 3.45
    assert det.data.mean() == 3.0  # 確定性取整: 效應完全消失
    assert abs(sto.data.mean() - want) < 0.02  # 隨機取整: 期望值守恆


def test_stochastic_rounding_does_not_change_sampled_cells(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """開啟它不可以改變抽到哪些對照細胞或哪些細胞有反應。

    用 factor 全 1 的 target 檢查: 這種 target 走不到 `_apply_factors`,
    所以兩邊的 `rng` 狀態必須一致, 抽到的細胞才會相同。
    """
    off = DeltaLookupModel(table, seed=0)
    on = DeltaLookupModel(table, stochastic_rounding=True, seed=0)
    off.fit([])
    on.fit([])
    a, b = off.predict(request_), on.predict(request_)
    unknown = [t for t in request_.targets if t.upper() not in table.log2fc]
    if not unknown:
        pytest.skip("這個 fixture 的 target 全都查得到, 無法用這個方式檢查")
    mask_a = a.obs[PERT_COL].isin(unknown).to_numpy()
    mask_b = b.obs[PERT_COL].isin(unknown).to_numpy()
    assert (sparse.csr_matrix(a.X)[mask_a] != sparse.csr_matrix(b.X)[mask_b]).nnz == 0


# ── 弱效應下限 ──────────────────────────────────────────


def test_min_abs_log2fc_default_is_off(table: DeltaTable, request_: PredictionRequest) -> None:
    """預設 0.0 必須與沒有這個選項時位元相同。"""
    a = DeltaLookupModel(table, seed=0)
    b = DeltaLookupModel(table, min_abs_log2fc=0.0, seed=0)
    a.fit([])
    b.fit([])
    assert (a.predict(request_).X != b.predict(request_).X).nnz == 0


def test_min_abs_log2fc_zeroes_weak_effects(table: DeltaTable) -> None:
    """低於門檻的 log2FC 要變成 factor 1.0（不動），高於的原封不動。"""
    target = next(iter(table.log2fc))
    loose = DeltaLookupModel(table, min_abs_log2fc=0.0, seed=0)
    tight = DeltaLookupModel(table, min_abs_log2fc=0.5, seed=0)
    a = loose.factors(target, N_GENES)
    b = tight.factors(target, N_GENES)

    weak = np.abs(np.log2(a)) < 0.5
    assert np.allclose(b[weak], 1.0)  # 弱的被歸零
    assert np.allclose(b[~weak], a[~weak])  # 強的不變
    assert (b != 1.0).sum() < (a != 1.0).sum()  # 確實變少了


def test_min_abs_log2fc_monotonically_reduces_changed_genes(table: DeltaTable) -> None:
    """門檻越高，被改動的基因越少 —— 這是這個旋鈕唯一的作用。"""
    target = next(iter(table.log2fc))
    counts = [
        (DeltaLookupModel(table, min_abs_log2fc=t, seed=0).factors(target, N_GENES) != 1.0).sum()
        for t in (0.0, 0.25, 0.5, 1.0)
    ]
    assert counts == sorted(counts, reverse=True)


# ── 合併多個來源 ────────────────────────────────────────


def _fake_table(values: dict[str, list[float]], covered: list[bool]) -> DeltaTable:
    return DeltaTable(
        log2fc={k: np.asarray(v, dtype=np.float32) for k, v in values.items()},
        covered_genes=np.asarray(covered, dtype=bool),
        source="fake",
    )


def test_merge_averages_only_over_sources_that_measured_the_gene() -> None:
    """只有一邊量到的基因**不可以被砍半** —— 那是把訊號往 0 拉, 不是平均。"""
    a = _fake_table({"G": [2.0, 2.0, 0.0]}, [True, True, False])
    b = _fake_table({"G": [4.0, 0.0, 6.0]}, [True, False, True])
    m = merge_delta_tables([a, b])

    assert m.log2fc["G"][0] == pytest.approx(3.0)  # 兩邊都有 -> 平均
    assert m.log2fc["G"][1] == pytest.approx(2.0)  # 只有 a 有 -> 用 a, 不打折
    assert m.log2fc["G"][2] == pytest.approx(6.0)  # 只有 b 有 -> 用 b, 不打折
    assert list(m.covered_genes) == [True, True, True]  # 覆蓋取聯集


def test_merge_keeps_targets_present_in_only_one_source() -> None:
    a = _fake_table({"ONLY_A": [1.0, 0.0]}, [True, False])
    b = _fake_table({"ONLY_B": [0.0, 3.0]}, [False, True])
    m = merge_delta_tables([a, b])
    assert set(m.log2fc) == {"ONLY_A", "ONLY_B"}
    assert m.log2fc["ONLY_A"][0] == pytest.approx(1.0)
    assert m.log2fc["ONLY_B"][1] == pytest.approx(3.0)


def test_merge_of_one_table_is_identity() -> None:
    a = _fake_table({"G": [1.5, 0.0]}, [True, False])
    assert merge_delta_tables([a]) is a


def test_merge_rejects_mismatched_gene_spaces() -> None:
    a = _fake_table({"G": [1.0, 0.0]}, [True, False])
    b = _fake_table({"G": [1.0, 0.0, 0.0]}, [True, False, False])
    with pytest.raises(ValueError, match="基因空間"):
        merge_delta_tables([a, b])


def test_merge_can_keep_the_first_sources_coverage() -> None:
    """`expand_coverage=False`: 兩邊都有的就平均, 第二來源獨有的基因丟掉。

    動機(2026-09-20 實測): 全量合併讓 `fid` 改善但 `nmae`/`reach` 變差 ——
    新增覆蓋帶進來的是低品質的幅度估計。鎖住覆蓋可以只拿方向的收益。
    """
    a = _fake_table({"G": [2.0, 2.0, 0.0]}, [True, True, False])
    b = _fake_table({"G": [4.0, 0.0, 6.0]}, [True, False, True])
    m = merge_delta_tables([a, b], expand_coverage=False)

    assert list(m.covered_genes) == [True, True, False]  # 就是 a 的覆蓋
    assert m.log2fc["G"][0] == pytest.approx(3.0)  # 兩邊都有 -> 平均
    assert m.log2fc["G"][1] == pytest.approx(2.0)  # 只有 a -> 沿用
    assert m.log2fc["G"][2] == pytest.approx(0.0)  # 只有 b -> 丟掉, 不動
