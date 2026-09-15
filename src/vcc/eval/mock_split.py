"""本地模擬比賽。

拿不到 validation 的 ground truth, 所以要自己造題。兩種:

`synthetic_challenge`
    只用對照細胞, 人工加上**已知的** knockdown 效應。答案完全可控,
    所以拿來驗證管線本身 —— 指標算得對不對、契約擋不擋得住錯誤格式。
    **它不能用來判斷模型的生物學好壞**, 因為效應是我們自己編的。

`holdout_challenge`
    從公開 Perturb-seq 造題: 某條 cell line 只交出對照細胞, 擾動後的資料
    留著當答案。完全複製官方的 zero-shot 設定。這才是用來做決策的那個。
"""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from vcc.contracts import CONTROL_LABEL, PERT_COL, GeneSpace, PredictionRequest


@dataclass
class MockChallenge:
    """一道本地題目: 給模型的請求, 以及留著的答案。"""

    request: PredictionRequest
    truth: ad.AnnData
    """含對照細胞 —— 計分需要 (見 harness.attach_controls 的說明)。"""

    train: list[ad.AnnData]
    """模型可以用的訓練資料。zero-shot 設定下是空的。"""

    effects: dict[str, np.ndarray] | None = None
    """synthetic 專用: 每個 target 實際被改動的基因索引, 用來核對指標。"""


def synthetic_challenge(
    basal: ad.AnnData,
    targets: list[str],
    gene_space: GeneSpace,
    *,
    context: str = "MOCK",
    n_cells: int = 200,
    n_downstream: int = 300,
    knockdown: float = 0.2,
    seed: int = 0,
) -> MockChallenge:
    """人工造出已知效應的 ground truth。

    每個 target: 抽 n_cells 顆對照細胞, 把 target 自己與 n_downstream 個
    隨機下游基因的 count 乘上 `knockdown` 後取整。這模擬 CRISPRi 的
    直接效應加上次級效應。

    **只用來驗證管線**, 不要拿它的分數推論模型好壞。

    `n_downstream` 預設 300 不是隨手取的: 效應太弱時官方評分器會直接 raise ——

        expr_mse_unbiased_capped_norm: the sum of expr_distance_unbiased ...
        is not positive ... this reference panel carries no measurable
        aggregate effect at this cell depth

    也就是**題目本身不合格**, 不是模型的問題。18,533 個基因裡只動幾十個,
    在 pseudobulk 上量不出來; 真實 CRISPRi 通常影響數百個基因。
    """
    rng = np.random.default_rng(seed)
    if basal.X is None:
        raise ValueError("basal.X 是 None")
    X = sparse.csr_matrix(basal.X)
    idx_of = gene_space.index

    blocks: list[sparse.csr_matrix] = []
    labels: list[str] = []
    effects: dict[str, np.ndarray] = {}

    for target in targets:
        rows = rng.choice(X.shape[0], n_cells, replace=False)
        dense = X[rows].toarray().astype(np.float32)
        hit = np.concatenate(
            [
                [idx_of[target]],
                rng.choice(X.shape[1], n_downstream, replace=False),
            ]
        )
        dense[:, hit] = np.round(dense[:, hit] * knockdown)
        blocks.append(sparse.csr_matrix(dense))
        labels += [target] * n_cells
        effects[target] = hit

    ctrl_rows = rng.choice(X.shape[0], n_cells, replace=False)
    blocks.append(X[ctrl_rows].astype(np.float32))
    labels += [CONTROL_LABEL] * n_cells

    truth = ad.AnnData(
        sparse.vstack(blocks, format="csr"),
        obs=pd.DataFrame(
            {PERT_COL: pd.Categorical(labels)},
            index=[f"truth_{i:06d}" for i in range(len(labels))],
        ),
        var=pd.DataFrame(index=list(gene_space.genes)),
    )

    # 給模型的 basal 用另一批細胞, 避免它「看過答案」
    held = np.setdiff1d(np.arange(X.shape[0]), np.unique(np.concatenate([ctrl_rows])))
    request = PredictionRequest(
        context=context,
        basal=basal[held].copy(),
        targets=list(targets),
        gene_space=gene_space,
        n_cells_per_target={t: n_cells for t in targets},
    )
    return MockChallenge(request=request, truth=truth, train=[], effects=effects)


def holdout_challenge(
    sources: dict[str, ad.AnnData],
    holdout: str,
    gene_space: GeneSpace,
    *,
    n_targets: int | None = None,
    seed: int = 0,
) -> MockChallenge:
    """從公開 Perturb-seq 造 zero-shot 題目。

    `holdout` 那條 cell line 只交出對照細胞當作 basal, 擾動後的資料留著
    當答案; 其餘 cell line 全部給模型當訓練資料。這完全複製官方的設定。
    """
    if holdout not in sources:
        raise KeyError(f"{holdout} 不在 sources 裡: {sorted(sources)}")

    rng = np.random.default_rng(seed)
    truth = sources[holdout]
    labels = truth.obs[PERT_COL].astype(str)

    perts = sorted(set(labels) - {CONTROL_LABEL})
    if n_targets is not None and n_targets < len(perts):
        perts = list(rng.choice(perts, n_targets, replace=False))

    keep = labels.isin([*perts, CONTROL_LABEL]).to_numpy()
    truth = truth[keep].copy()
    labels = truth.obs[PERT_COL].astype(str)

    basal = truth[(labels == CONTROL_LABEL).to_numpy()].copy()
    counts = labels[labels != CONTROL_LABEL].value_counts().to_dict()

    request = PredictionRequest(
        context=holdout,
        basal=basal,
        targets=perts,
        gene_space=gene_space,
        n_cells_per_target={p: int(counts[p]) for p in perts},
    )
    train = [a for name, a in sources.items() if name != holdout]
    return MockChallenge(request=request, truth=truth, train=train)
