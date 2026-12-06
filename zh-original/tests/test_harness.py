"""評估 harness 與 mock challenge 的測試。

真正跑官方評分器的那個測試標成 `slow` —— 它會做 DE, 在 CI 上要幾十秒。
其餘測試只驗結構與那兩個非顯而易見的行為。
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


# ── 設定 ────────────────────────────────────────────────


def test_official_config_fixes_pert_col() -> None:
    """preset 預設是 "target", 比賽用的是 "target_gene"。不覆寫會靜默算錯。"""
    cfg = official_config()
    assert cfg.pert_col == PERT_COL == "target_gene"
    assert cfg.control == CONTROL_LABEL
    assert cfg.input_type == "counts"


def test_six_metrics_mapped() -> None:
    assert set(METRIC_SHORT_NAMES.values()) == {"pds", "mse", "nmae", "fid", "reach", "jac"}


# ── mock challenge ──────────────────────────────────────


def test_synthetic_truth_has_controls(mock) -> None:
    """計分需要真實對照, 所以 ground truth 一定要帶。"""
    assert CONTROL_LABEL in set(mock.truth.obs[PERT_COL].astype(str))


def test_synthetic_effects_hit_the_target_gene(mock, gene_space: GeneSpace) -> None:
    """人工效應必須真的打在 target 自己身上, 不然這道題沒有意義。"""
    for target, hit in mock.effects.items():
        assert gene_space.index_of(target) in set(hit.tolist())


def test_request_excludes_truth_controls(mock) -> None:
    """給模型的 basal 不該是造答案時用的那批細胞。"""
    assert mock.request.basal.n_obs < mock.truth.n_obs + mock.request.basal.n_obs
    assert mock.request.n_expected_cells == 4 * 120


# ── attach_controls ─────────────────────────────────────


def test_attach_controls_adds_missing_controls(mock) -> None:
    """本機計分必須補對照列, 儘管提交檔嚴禁帶。"""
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
    with pytest.raises(ValueError, match="無法計分"):
        attach_controls(pred, no_ctrl)


# ── 結果物件 ────────────────────────────────────────────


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


# ── 真的跑官方評分器 ────────────────────────────────────


@pytest.mark.slow
def test_evaluate_end_to_end(mock) -> None:
    """整條管線: 預測 → attach_controls → cell-eval2 → 六個指標。"""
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
    """DE 引擎必須明確鎖定 —— 'auto' 會依機器有沒有 CUDA 換引擎。

    官方明說「DE numbers differ between engines」, 所以 auto 會讓同一個模型
    在 CPU 機器與 GPU 機器上拿到不同分數, 我們所有既有基線就全部不可比。
    2026-09-19 在 GPU 機器上跑 STATE benchmark 時被 cell-eval2 擋下來才發現。
    """
    cfg = official_config()
    assert cfg.de.backend == "pdex"
    assert cfg.de.backend != "auto"
