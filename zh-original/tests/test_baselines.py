"""Baseline 模型測試。"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pytest

from vcc.contracts import (
    CONTROL_LABEL,
    MAX_COUNTS_PER_CELL,
    PERT_COL,
    GeneSpace,
    PredictionRequest,
    validate_prediction,
)
from vcc.models.baselines import ControlSampleModel, MeanBaseline

MODELS = [MeanBaseline, ControlSampleModel]


@pytest.fixture
def request_(basal: ad.AnnData, gene_space: GeneSpace, targets: list[str]) -> PredictionRequest:
    sub = targets[:4]
    return PredictionRequest(
        context="MOCK",
        basal=basal,
        targets=sub,
        gene_space=gene_space,
        n_cells_per_target={t: 25 for t in sub},
    )


@pytest.mark.parametrize("model_cls", MODELS, ids=lambda c: c.name)
def test_prediction_satisfies_contract(model_cls, request_: PredictionRequest) -> None:
    validate_prediction(model_cls(seed=0).predict(request_), request_)


@pytest.mark.parametrize("model_cls", MODELS, ids=lambda c: c.name)
def test_deterministic(model_cls, request_: PredictionRequest) -> None:
    """同一個 seed 必須產生完全一樣的結果, 不然實驗無法重現。"""
    a = model_cls(seed=7).predict(request_)
    b = model_cls(seed=7).predict(request_)
    assert (a.X != b.X).nnz == 0


@pytest.mark.parametrize("model_cls", MODELS, ids=lambda c: c.name)
def test_seed_changes_output(model_cls, request_: PredictionRequest) -> None:
    a = model_cls(seed=0).predict(request_)
    b = model_cls(seed=1).predict(request_)
    assert (a.X != b.X).nnz > 0


@pytest.mark.parametrize("model_cls", MODELS, ids=lambda c: c.name)
def test_counts_are_integers(model_cls, request_: PredictionRequest) -> None:
    """提交檔要求整數 raw counts, 小數會被退回。"""
    data = model_cls(seed=0).predict(request_).X.data
    assert np.all(data == np.floor(data))
    assert data.dtype == np.float32


@pytest.mark.parametrize("model_cls", MODELS, ids=lambda c: c.name)
def test_never_emits_control_rows(model_cls, request_: PredictionRequest) -> None:
    """含 non-targeting 列的提交會被整份退回。"""
    labels = set(model_cls(seed=0).predict(request_).obs[PERT_COL].astype(str))
    assert CONTROL_LABEL not in labels


@pytest.mark.parametrize("model_cls", MODELS, ids=lambda c: c.name)
def test_library_size_under_cap(model_cls, request_: PredictionRequest) -> None:
    X = model_cls(seed=0).predict(request_).X
    assert np.asarray(X.sum(axis=1)).ravel().max() <= MAX_COUNTS_PER_CELL


@pytest.mark.parametrize("model_cls", MODELS, ids=lambda c: c.name)
def test_cells_are_not_identical(model_cls, request_: PredictionRequest) -> None:
    """400 顆一模一樣的細胞變異數為 0, 分佈類指標會掛掉。"""
    pred = model_cls(seed=0).predict(request_)
    first = pred[pred.obs[PERT_COL].astype(str) == request_.targets[0]]
    assert (first.X[0] != first.X[1]).nnz > 0


def test_mean_baseline_matches_basal_composition(
    basal: ad.AnnData, gene_space: GeneSpace, targets: list[str]
) -> None:
    """MeanBaseline 是 multinomial 重抽樣, pseudobulk 應該貼近 basal。

    用比其他測試多的細胞數 —— 少量細胞的 pseudobulk 抽樣噪音會蓋過要驗的性質
    (100 顆時 r 只有 0.98, 那是樣本數不足不是模型有問題)。
    """
    sub = targets[:4]
    request_ = PredictionRequest(
        context="MOCK",
        basal=basal,
        targets=sub,
        gene_space=gene_space,
        n_cells_per_target={t: 500 for t in sub},
    )
    pred = MeanBaseline(seed=0).predict(request_)
    basal_p = np.asarray(request_.basal.X.sum(axis=0)).ravel()
    pred_p = np.asarray(pred.X.sum(axis=0)).ravel()
    r = np.corrcoef(np.log1p(basal_p / basal_p.sum() * 1e6), np.log1p(pred_p / pred_p.sum() * 1e6))
    assert r[0, 1] > 0.99


def test_control_sample_reuses_real_cells(request_: PredictionRequest) -> None:
    """ControlSampleModel 抽的是真細胞, 每一列都該能在 basal 裡找到。"""
    pred = ControlSampleModel(seed=0).predict(request_)
    basal_rows = {tuple(request_.basal.X[i].indices) for i in range(request_.basal.n_obs)}
    assert all(tuple(pred.X[i].indices) in basal_rows for i in range(0, pred.n_obs, 7))
