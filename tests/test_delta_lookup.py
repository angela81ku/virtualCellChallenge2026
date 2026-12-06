"""Tests for the delta lookup model and table construction. Synthetic pseudo-bulk; no 357 MB public
dataset needed.
"""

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
    """Mimic Replogle pseudo-bulk: 3 controls + 4 perturbations, one of which knocks a known gene
    down.
    """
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
        eff[10:20] *= 0.25  # a known downregulation
        eff[30:40] *= 4.0  # a known upregulation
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


# -- Table construction ---------------------------------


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
    """Genes the source never measured must be 0, never invented."""
    assert table.covered_genes.sum() == 500
    assert not table.covered_genes[500:].any()
    for vec in table.log2fc.values():
        assert np.all(vec[~table.covered_genes] == 0)


def test_known_effects_recovered(table: DeltaTable) -> None:
    """The up- and downregulation put in by hand must come back out, in both direction and size."""
    vec = next(iter(table.log2fc.values()))
    assert np.all(vec[10:20] < -1.0)  # knocked to 0.25x ~ log2 -2
    assert np.all(vec[30:40] > 1.0)  # amplified 4x ~ log2 +2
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
    with pytest.raises(ValueError, match="control rows"):
        build_delta_table(path, gene_space)


# -- The model ------------------------------------------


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
    with pytest.raises(ValueError, match="no delta lookup table"):
        DeltaLookupModel(None).fit([])


def test_unknown_target_is_left_unchanged(table: DeltaTable) -> None:
    """A target with no entry always gets factor = 1 -- better that than a wrong direction."""
    m = DeltaLookupModel(table)
    assert np.all(m.factors("NOT_A_REAL_GENE", N_GENES) == 1.0)


def test_uncovered_genes_unchanged(table: DeltaTable) -> None:
    m = DeltaLookupModel(table)
    f = m.factors(next(iter(table.log2fc)), N_GENES)
    assert np.all(f[~table.covered_genes] == 1.0)
    assert not np.all(f[table.covered_genes] == 1.0)


def test_direction_is_applied(table: DeltaTable, request_: PredictionRequest) -> None:
    """Downregulated genes' totals must really fall, and upregulated ones must rise."""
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
    """The premise of pds: different perturbations must get different predictions."""
    m = DeltaLookupModel(table, seed=0)
    m.fit([])
    pred = m.predict(request_)
    lab = pred.obs[PERT_COL].astype(str).to_numpy()
    subs = request_.targets
    a = np.asarray(pred[lab == subs[0]].X.sum(axis=0)).ravel()
    b = np.asarray(pred[lab == subs[1]].X.sum(axis=0)).ravel()
    assert not np.array_equal(a, b)


# -- Zero upregulation ----------------------------------


def test_zero_upregulation_adds_counts(table: DeltaTable, request_: PredictionRequest) -> None:
    """Off: genes that started at 0 stay at 0. On: upregulated genes gain counts."""
    off = DeltaLookupModel(table, seed=0)
    on = DeltaLookupModel(table, allow_zero_upregulation=True, seed=0)
    off.fit([])
    on.fit([])
    a, b = off.predict(request_), on.predict(request_)

    up = np.flatnonzero(off.factors(request_.targets[0], N_GENES) > 1.5)
    assert up.size > 0
    # Once on, the number of non-zero cells should rise for the upregulated genes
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
    """Filling must not densify the matrix -- the organisers cap stored entries."""
    off = DeltaLookupModel(table, seed=0)
    on = DeltaLookupModel(table, allow_zero_upregulation=True, seed=0)
    off.fit([])
    on.fit([])
    a, b = off.predict(request_), on.predict(request_)
    assert b.X.nnz < a.X.nnz * 2.0


def test_min_added_counts_threshold_controls_additions(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """Raising the threshold should fill less."""
    low = DeltaLookupModel(table, allow_zero_upregulation=True, min_added_counts=0.01, seed=0)
    high = DeltaLookupModel(table, allow_zero_upregulation=True, min_added_counts=10.0, seed=0)
    low.fit([])
    high.fit([])
    assert low.predict(request_).X.nnz >= high.predict(request_).X.nnz


def test_zero_upregulation_does_not_change_sampled_cells(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """Toggling this option must not change which control cells get drawn.

    Otherwise an A/B comparison mixes "different cells" noise into the difference, and we cannot
    tell whether an improvement came from this feature or from luck.
    """
    off = DeltaLookupModel(table, seed=0)
    on = DeltaLookupModel(table, allow_zero_upregulation=True, min_added_counts=1e9, seed=0)
    off.fit([])
    on.fit([])
    # Threshold set astronomically high -> nothing can actually be added -> the two must be
    # identical
    assert (off.predict(request_).X != on.predict(request_).X).nnz == 0


# -- Response heterogeneity ------------------------------


def test_responder_fraction_default_is_all(table: DeltaTable, request_: PredictionRequest) -> None:
    """The default of 1.0 must be bit-identical to the old behaviour -- otherwise every earlier mock
    result is void.
    """
    a = DeltaLookupModel(table, seed=0)
    b = DeltaLookupModel(table, responder_fraction=1.0, seed=0)
    a.fit([])
    b.fit([])
    assert (a.predict(request_).X != b.predict(request_).X).nnz == 0


def test_responder_fraction_reduces_mean_effect(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """With fewer responding cells, the perturbation's mean effect should shrink."""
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
    """The difference from uniform shrinkage: responding cells get the **full** fold change and
    non-responders are untouched -- rather than every cell getting half."""
    m = DeltaLookupModel(table, responder_fraction=0.5, seed=0)
    m.fit([])
    pred = m.predict(request_)
    target = request_.targets[0]
    rows = np.flatnonzero(pred.obs[PERT_COL].astype(str).to_numpy() == target)
    f = m.factors(target, N_GENES)
    down = np.flatnonzero((f < 0.5) & table.covered_genes)[:20]
    assert down.size > 0

    # Against the original control cells: some cells drop clearly in total over the downregulated
    # genes (responders) and some barely move (non-responders) -- it should be bimodal, not uniform
    basal_mean = np.asarray(request_.basal.X[:, down].sum(axis=1)).ravel().mean()
    per_cell = np.asarray(pred.X[rows][:, down].sum(axis=1)).ravel()
    strongly_down = (per_cell < 0.6 * basal_mean).sum()
    unchanged = (per_cell > 0.85 * basal_mean).sum()
    assert strongly_down > 0 and unchanged > 0


def test_responder_fraction_does_not_change_sampled_cells(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """Picking responders uses an independent RNG and must not change which cells are drawn."""
    a = DeltaLookupModel(table, responder_fraction=1.0, seed=0)
    b = DeltaLookupModel(table, responder_fraction=0.5, seed=0)
    a.fit([])
    b.fit([])
    pa, pb = a.predict(request_), b.predict(request_)
    # Genes the delta never touched (uncovered) must be identical on both sides -> proves the same
    # cells were drawn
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


# -- Stochastic rounding --------------------------------


def test_stochastic_rounding_is_on_by_default(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """On by default since 2026-09-17 -- both holdouts measured an improvement, see the module
    docstring.

    Mock scores produced before that are only comparable with the `np.rint` version; do not compare
    absolute values across versions.
    """
    default = DeltaLookupModel(table, seed=0)
    explicit = DeltaLookupModel(table, stochastic_rounding=True, seed=0)
    old = DeltaLookupModel(table, stochastic_rounding=False, seed=0)
    for m in (default, explicit, old):
        m.fit([])
    assert (default.predict(request_).X != explicit.predict(request_).X).nnz == 0
    assert (default.predict(request_).X != old.predict(request_).X).nnz > 0


def test_stochastic_rounding_keeps_integers(table: DeltaTable, request_: PredictionRequest) -> None:
    """Submissions must be non-negative integers -- stochastic rounding must not break that."""
    model = DeltaLookupModel(table, stochastic_rounding=True, seed=0)
    model.fit([])
    data = sparse.csr_matrix(model.predict(request_).X).data
    assert np.all(data >= 0)
    assert np.array_equal(data, np.rint(data))


def test_stochastic_rounding_preserves_expectation(table: DeltaTable) -> None:
    """Stochastic rounding should have no systematic bias, whereas `np.rint` does.

    Construct a case where every entry is x.5: rint rounds **all** of them one way (numpy's
    behaviour outside banker's rounding is towards even), while stochastic rounding conserves the
    expectation. This is the whole basis of the idea -- in real data, small fold changes on
    low-count genes get wiped out wholesale by deterministic rounding.
    """
    block = sparse.csr_matrix(np.full((400, 50), 3.0, dtype=np.float32))
    factors = np.full(50, 1.15, dtype=np.float32)  # 3 * 1.15 = 3.45
    responders = np.ones(400, dtype=bool)

    det = DeltaLookupModel._apply_factors(block.copy(), factors, responders)
    sto = DeltaLookupModel._apply_factors(
        block.copy(), factors, responders, np.random.default_rng(0)
    )
    want = 3.45
    assert det.data.mean() == 3.0  # deterministic rounding: the effect vanishes entirely
    assert abs(sto.data.mean() - want) < 0.02  # stochastic rounding: expectation conserved


def test_stochastic_rounding_does_not_change_sampled_cells(
    table: DeltaTable, request_: PredictionRequest
) -> None:
    """Turning it on must not change which control cells are drawn or which cells respond.

    Checked with a target whose factors are all 1: such a target never reaches `_apply_factors`,
    so both sides' `rng` state must agree for the same cells to be drawn.
    """
    off = DeltaLookupModel(table, seed=0)
    on = DeltaLookupModel(table, stochastic_rounding=True, seed=0)
    off.fit([])
    on.fit([])
    a, b = off.predict(request_), on.predict(request_)
    unknown = [t for t in request_.targets if t.upper() not in table.log2fc]
    if not unknown:
        pytest.skip("every target in this fixture is in the table, so this check does not apply")
    mask_a = a.obs[PERT_COL].isin(unknown).to_numpy()
    mask_b = b.obs[PERT_COL].isin(unknown).to_numpy()
    assert (sparse.csr_matrix(a.X)[mask_a] != sparse.csr_matrix(b.X)[mask_b]).nnz == 0


# -- Weak-effect floor ----------------------------------


def test_min_abs_log2fc_default_is_off(table: DeltaTable, request_: PredictionRequest) -> None:
    """The default of 0.0 must be bit-identical to not having the option at all."""
    a = DeltaLookupModel(table, seed=0)
    b = DeltaLookupModel(table, min_abs_log2fc=0.0, seed=0)
    a.fit([])
    b.fit([])
    assert (a.predict(request_).X != b.predict(request_).X).nnz == 0


def test_min_abs_log2fc_zeroes_weak_effects(table: DeltaTable) -> None:
    """log2FC below the threshold becomes factor 1.0 (no change); above it is untouched."""
    target = next(iter(table.log2fc))
    loose = DeltaLookupModel(table, min_abs_log2fc=0.0, seed=0)
    tight = DeltaLookupModel(table, min_abs_log2fc=0.5, seed=0)
    a = loose.factors(target, N_GENES)
    b = tight.factors(target, N_GENES)

    weak = np.abs(np.log2(a)) < 0.5
    assert np.allclose(b[weak], 1.0)  # the weak ones are zeroed
    assert np.allclose(b[~weak], a[~weak])  # the strong ones are unchanged
    assert (b != 1.0).sum() < (a != 1.0).sum()  # there really are fewer


def test_min_abs_log2fc_monotonically_reduces_changed_genes(table: DeltaTable) -> None:
    """The higher the threshold, the fewer genes are modified -- that is this knob's only job."""
    target = next(iter(table.log2fc))
    counts = [
        (DeltaLookupModel(table, min_abs_log2fc=t, seed=0).factors(target, N_GENES) != 1.0).sum()
        for t in (0.0, 0.25, 0.5, 1.0)
    ]
    assert counts == sorted(counts, reverse=True)


# -- Merging several sources ----------------------------


def _fake_table(values: dict[str, list[float]], covered: list[bool]) -> DeltaTable:
    return DeltaTable(
        log2fc={k: np.asarray(v, dtype=np.float32) for k, v in values.items()},
        covered_genes=np.asarray(covered, dtype=bool),
        source="fake",
    )


def test_merge_averages_only_over_sources_that_measured_the_gene() -> None:
    """A gene measured on only one side **must not be halved** -- that drags signal towards 0, it is
    not averaging.
    """
    a = _fake_table({"G": [2.0, 2.0, 0.0]}, [True, True, False])
    b = _fake_table({"G": [4.0, 0.0, 6.0]}, [True, False, True])
    m = merge_delta_tables([a, b])

    assert m.log2fc["G"][0] == pytest.approx(3.0)  # on both sides -> averaged
    assert m.log2fc["G"][1] == pytest.approx(2.0)  # only a has it -> use a, undiscounted
    assert m.log2fc["G"][2] == pytest.approx(6.0)  # only b has it -> use b, undiscounted
    assert list(m.covered_genes) == [True, True, True]  # coverage is the union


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
    with pytest.raises(ValueError, match="gene-space"):
        merge_delta_tables([a, b])


def test_merge_can_keep_the_first_sources_coverage() -> None:
    """`expand_coverage=False`: average what both sides have, drop genes unique to the second
    source.

    Motivation (measured 2026-09-20): merging everything improved `fid` but worsened `nmae`/`reach`
    --
    the added coverage brought low-quality magnitude estimates with it. Pinning coverage keeps only
    the gain in direction.
    """
    a = _fake_table({"G": [2.0, 2.0, 0.0]}, [True, True, False])
    b = _fake_table({"G": [4.0, 0.0, 6.0]}, [True, False, True])
    m = merge_delta_tables([a, b], expand_coverage=False)

    assert list(m.covered_genes) == [True, True, False]  # exactly a's coverage
    assert m.log2fc["G"][0] == pytest.approx(3.0)  # on both sides -> averaged
    assert m.log2fc["G"][1] == pytest.approx(2.0)  # only a -> carried over
    assert m.log2fc["G"][2] == pytest.approx(0.0)  # only b -> dropped, no change
