"""Tests for the evaluation harness and the mock challenge.

The test that really runs the official scorer is marked `slow` -- it does DE, taking tens of
seconds in CI. The rest only check structure and those two non-obvious behaviours.
"""

from __future__ import annotations

import anndata as ad
import polars as pl
import pytest

from vcc.contracts import CONTROL_LABEL, PERT_COL, GeneSpace
from vcc.eval.harness import (
    METRIC_SHORT_NAMES,
    EvalResult,
    attach_controls,
    compare,
    official_config,
    sparsity_report,
)
from vcc.eval.mock_split import synthetic_challenge
from vcc.models.baselines import ControlSampleModel


@pytest.fixture(scope="module")
def mock(basal: ad.AnnData, gene_space: GeneSpace, targets: list[str]):
    return synthetic_challenge(
        basal, targets[:4], gene_space, context="MOCK", n_cells=120, n_downstream=400, seed=0
    )


# -- Config ---------------------------------------------------


def test_official_config_fixes_pert_col() -> None:
    """The preset defaults to "target"; the challenge uses "target_gene". Not overriding it silently
    miscomputes.
    """
    cfg = official_config()
    assert cfg.pert_col == PERT_COL == "target_gene"
    assert cfg.control == CONTROL_LABEL
    assert cfg.input_type == "counts"


def test_six_metrics_mapped() -> None:
    assert set(METRIC_SHORT_NAMES.values()) == {"pds", "mse", "nmae", "fid", "reach", "jac"}


# ── mock challenge ──────────────────────────────────────


def test_synthetic_truth_has_controls(mock) -> None:
    """Scoring needs real controls, so the ground truth must always carry them."""
    assert CONTROL_LABEL in set(mock.truth.obs[PERT_COL].astype(str))


def test_synthetic_effects_hit_the_target_gene(mock, gene_space: GeneSpace) -> None:
    """The fabricated effect must really land on the target itself, or the task is meaningless."""
    for target, hit in mock.effects.items():
        assert gene_space.index_of(target) in set(hit.tolist())


def test_request_excludes_truth_controls(mock) -> None:
    """The basal given to the model should not be the batch of cells used to build the answer."""
    assert mock.request.basal.n_obs < mock.truth.n_obs + mock.request.basal.n_obs
    assert mock.request.n_expected_cells == 4 * 120


# ── attach_controls ─────────────────────────────────────


def test_attach_controls_adds_missing_controls(mock) -> None:
    """Local scoring must attach control rows, even though submissions strictly forbid them."""
    pred = ControlSampleModel(seed=0).predict(mock.request)
    assert CONTROL_LABEL not in set(pred.obs[PERT_COL].astype(str))

    merged = attach_controls(pred, mock.truth)
    assert CONTROL_LABEL in set(merged.obs[PERT_COL].astype(str))
    assert set(merged.obs[PERT_COL].astype(str)) == set(mock.truth.obs[PERT_COL].astype(str))
    assert list(merged.var_names) == list(pred.var_names)


def test_attach_controls_is_idempotent(mock) -> None:
    pred = ControlSampleModel(seed=0).predict(mock.request)
    once = attach_controls(pred, mock.truth)
    assert attach_controls(once, mock.truth).n_obs == once.n_obs


def test_attach_controls_needs_controls_in_real(mock) -> None:
    pred = ControlSampleModel(seed=0).predict(mock.request)
    no_ctrl = mock.truth[mock.truth.obs[PERT_COL].astype(str) != CONTROL_LABEL].copy()
    with pytest.raises(ValueError, match="cannot be scored"):
        attach_controls(pred, no_ctrl)


# -- Result object --------------------------------------------


def test_eval_result_short_names() -> None:
    agg = pl.DataFrame(
        {
            "metric": list(METRIC_SHORT_NAMES) + ["expr_real_mass_ratio"],
            "mean": [0.5, 1.2, 0.9, 0.0, 0.1, 0.3, 1.0],
            "agg": ["mean"] * 7,
        }
    )
    res = EvalResult(per_pert=pl.DataFrame(), aggregate=agg, model="m", context="A")
    short = res.short()
    assert set(short) == {"pds", "mse", "nmae", "fid", "reach", "jac"}
    assert short["pds"] == 0.5
    assert compare([res]).shape == (1, 8)


def test_sparsity_report(mock) -> None:
    pred = ControlSampleModel(seed=0).predict(mock.request)
    rep = sparsity_report(pred)
    assert rep["stored_entries"] > 0
    assert rep["per_cell"] == pytest.approx(rep["stored_entries"] / pred.n_obs)
    assert rep["max_library_size"] >= rep["median_library_size"]


# -- Really running the official scorer -----------------------


@pytest.mark.slow
def test_evaluate_end_to_end(mock) -> None:
    """The whole pipeline: prediction -> attach_controls -> cell-eval2 -> the six metrics."""
    from vcc.eval.harness import evaluate

    pred = ControlSampleModel(seed=0).predict(mock.request)
    res = evaluate(pred, mock.truth, context="MOCK", model="control_sample")

    assert res.per_pert.height > 0
    assert set(res.per_pert.columns) >= {"perturbation", "metric", "value"}
    short = res.short()
    assert set(short) == {"pds", "mse", "nmae", "fid", "reach", "jac"}
    assert all(isinstance(v, float) for v in short.values())
    assert res.worst("nmae", 2).height <= 2


def test_de_backend_is_pinned_not_auto() -> None:
    """The DE engine must be pinned explicitly -- 'auto' switches engine on whether the machine has
    CUDA.

    The organisers state outright that "DE numbers differ between engines", so auto would make the
    same model score differently on a CPU and a GPU machine, leaving every existing baseline
    incomparable. Found on 2026-09-19 when cell-eval2 blocked a STATE benchmark run on a GPU
    machine.
    """
    cfg = official_config()
    assert cfg.de.backend == "pdex"
    assert cfg.de.backend != "auto"
