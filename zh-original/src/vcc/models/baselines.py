"""Baseline 模型。

今年計分是 reference-scaled: **0 分的定義就是「對每個擾動都預測該 context
的平均譜」**。所以這裡的 baseline 不是「隨便一個爛模型」, 而是所有實驗的
座標原點 —— 沒有它就不知道任何分數是好是壞。

兩個都預測「擾動沒有效應」, 差別在怎麼產生那 400 顆細胞:

  MeanBaseline        從 context 平均表現比例做 multinomial 重抽樣。
                      對應官方 0 分的定義。
  ControlSampleModel  直接從對照細胞有放回抽樣。保留真實的 count 結構
                      (包含 dropout 與細胞週期等潛在異質性)。

哪一個分數高是**經驗問題**, 用 harness 量出來, 不要用猜的。
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from vcc.contracts import PERT_COL, PerturbationModel, PredictionRequest

# 一次產生幾顆細胞。multinomial 會先做出稠密陣列, 批次太大會吃光 8 GB 記憶體
# (batch × 18,533 × 4 bytes)。1,000 顆約 74 MB。
_BATCH = 1_000


def _matrix(adata: ad.AnnData) -> sparse.csr_matrix:
    """取出 .X 並保證是 CSR。AnnData.X 型別上可以是 None, 這裡把它擋掉。"""
    X = adata.X
    if X is None:
        raise ValueError("AnnData.X 是 None —— 沒有表現矩陣可用")
    return sparse.csr_matrix(X)


def _library_sizes(basal: ad.AnnData, n: int, rng: np.random.Generator) -> np.ndarray:
    """從對照細胞的 library size 分佈抽 n 個值。

    不用固定值, 是因為真實資料的定序深度有兩三倍的跨度 (p5 約 6,800、
    p95 約 38,900), 用單一值產生的細胞在分佈類指標上會被扣分。
    """
    obs = np.asarray(_matrix(basal).sum(axis=1)).ravel()
    return rng.choice(obs, size=n, replace=True).astype(np.int64)


def _mean_proportions(basal: ad.AnnData) -> np.ndarray:
    """pseudobulk 的表現比例, 加總為 1。"""
    total = np.asarray(_matrix(basal).sum(axis=0)).ravel().astype(np.float64)
    return total / total.sum()


def _multinomial_counts(
    proportions: np.ndarray, lib_sizes: np.ndarray, rng: np.random.Generator
) -> sparse.csr_matrix:
    """依 proportions 抽樣, 每顆細胞的總 count 等於它的 library size。"""
    blocks = []
    for start in range(0, len(lib_sizes), _BATCH):
        chunk = lib_sizes[start : start + _BATCH]
        # Generator.multinomial 對 n 廣播 —— 逐顆迴圈會慢 30 倍
        dense = rng.multinomial(chunk, proportions)
        blocks.append(sparse.csr_matrix(dense.astype(np.float32)))
    return sparse.vstack(blocks, format="csr")


def _assemble(X: sparse.csr_matrix, request: PredictionRequest, prefix: str) -> ad.AnnData:
    labels = [t for t, k in request.n_cells_per_target.items() for _ in range(k)]
    obs = pd.DataFrame(
        {PERT_COL: pd.Categorical(labels)},
        index=[f"{prefix}_{request.context}_{i:06d}" for i in range(X.shape[0])],
    )
    var = pd.DataFrame(index=list(request.gene_space.genes))
    X.eliminate_zeros()  # explicit zero 也算進官方的 stored-entries 上限
    return ad.AnnData(X, obs=obs, var=var)


class MeanBaseline(PerturbationModel):
    """對每個擾動都預測 context 平均譜 —— 官方 0 分的定義。

    不能真的交出平均值本身: 提交檔要求整數 raw counts, 而平均值是小數。
    所以做 multinomial 重抽樣, 得到整數且帶有真實的抽樣噪音。
    """

    name = "mean_baseline"

    def __init__(self, seed: int = 0) -> None:
        self.seed = seed

    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """zero-shot, 不需要訓練。"""

    def predict(self, request: PredictionRequest) -> ad.AnnData:
        rng = np.random.default_rng(self.seed)
        n = request.n_expected_cells
        X = _multinomial_counts(
            _mean_proportions(request.basal), _library_sizes(request.basal, n, rng), rng
        )
        return _assemble(X, request, "mean")


class ControlSampleModel(PerturbationModel):
    """直接從對照細胞有放回抽樣。

    同樣預測「擾動無效應」, 但保留真實的 count 結構 —— dropout 模式、
    細胞週期階段、guide 之間的殘餘差異都跟著一起來。相對於 MeanBaseline
    的 multinomial 噪音, 這個的細胞間異質性是真的。
    """

    name = "control_sample"

    def __init__(self, seed: int = 0) -> None:
        self.seed = seed

    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """zero-shot, 不需要訓練。"""

    def predict(self, request: PredictionRequest) -> ad.AnnData:
        rng = np.random.default_rng(self.seed)
        n = request.n_expected_cells
        idx = rng.choice(request.basal.n_obs, size=n, replace=True)
        X = _matrix(request.basal)[idx].astype(np.float32)
        return _assemble(X, request, "ctrl")
