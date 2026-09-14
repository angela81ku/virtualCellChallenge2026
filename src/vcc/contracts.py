"""兩人之間的介面契約。改這個檔案需要雙方 review。

全部規格來自官網 /evaluation (2026-09-14 查證)。與去年 (cell-eval) 差異很大,
不要憑 2025 年的經驗推測。

要點:
  - 提交是「一個 h5ad 涵蓋三個 context」, 不是一個 context 一個檔
  - **不含對照細胞** —— 出現 non-targeting 的列會被整份退回
  - .X 必須是 raw counts (非負整數), 不可 log1p / normalize_total
  - 有密度上限與 library size 上限, 兩個都會擋
"""

from __future__ import annotations

import csv
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

# ─────────────────────────────────────────────
# 0. 官方常數
# ─────────────────────────────────────────────

REPO_ROOT = Path(__file__).resolve().parents[2]
REFERENCE_DIR = REPO_ROOT / "data" / "reference"
GENE_NAMES_CSV = REFERENCE_DIR / "gene_names.csv"
PERT_LIST_CSV = REFERENCE_DIR / "pert_counts.csv"

N_GENES = 18_533
N_PERTS = 300
CELLS_PER_PERT = 400
VAL_CONTEXTS = ("A", "B", "C")
TEST_CONTEXTS = ("D", "E", "F")

# 提交檔 = 300 擾動 × 400 cells × 3 contexts。**不含對照細胞**。
CELLS_PER_CONTEXT = N_PERTS * CELLS_PER_PERT          # 120,000
TOTAL_SUBMISSION_CELLS = CELLS_PER_CONTEXT * 3        # 360,000

# .X 的 stored entries 上限 (不是檔案大小上限; explicit zero 也算)
MAX_STORED_ENTRIES = 4_750_000_000                    # 約 13,194 / cell
# 單一細胞跨所有基因的 count 總和上限
MAX_COUNTS_PER_CELL = 1_000_000

PERT_COL = "target_gene"
CONTEXT_COL = "context"
CONTROL_LABEL = "non-targeting"

# 官方限制: 每隊每天 2 次提交 (UTC 午夜換日), 同時只能有 1 次在處理中
SUBMISSIONS_PER_DAY = 2

# 六個計分指標 (cell-eval2 的 vcc2026 profile)。總分 = 6 指標 × 3 context 的
# 未加權平均。每個指標對該 context 做 reference scaling:
#   0 = 與「該 context 平均譜」持平, 1 = 與真實重複實驗持平, 可以 >1 也可以 <0
METRICS = ("pds", "mse", "nmae", "fid", "reach", "jac")


# ─────────────────────────────────────────────
# 1. 基因空間 —— 官方給定, 凍結, 絕不排序
# ─────────────────────────────────────────────


@dataclass(frozen=True)
class GeneSpace:
    """全域基因順序。所有矩陣的 column 都必須照這個順序。

    權威來源是 data/reference/gene_names.csv, 不是官網文件裡的示意圖
    (官網 Var 示意寫 SAMD11/NOC2L/..., 實際下載檔是 TSPAN6/TNMD/DPM1/... —— 以檔案為準,
    並用 `vcc prep` 在本機確認)。任何地方都不要 sorted()。
    """

    genes: tuple[str, ...]

    @classmethod
    def official(cls, path: Path = GENE_NAMES_CSV) -> "GeneSpace":
        with path.open() as fh:
            rows = list(csv.reader(fh))
        assert rows[0] == ["gene_name"], f"非預期的標頭: {rows[0]}"
        genes = tuple(r[0] for r in rows[1:])
        assert len(genes) == N_GENES, f"基因數不符: {len(genes)} != {N_GENES}"
        assert len(set(genes)) == len(genes), "gene_names.csv 有重複基因"
        return cls(genes)

    def __len__(self) -> int:
        return len(self.genes)

    @property
    def index(self) -> dict[str, int]:
        return {g: i for i, g in enumerate(self.genes)}

    def index_of(self, gene: str) -> int:
        return self.genes.index(gene)


def load_target_genes(path: Path = PERT_LIST_CSV) -> list[str]:
    """讀 pert_counts.csv。今年只有 target_gene 一欄, 沒有 n_cells。"""
    with path.open() as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["target_gene"], f"非預期的標頭: {rows[0]}"
    targets = [r[0] for r in rows[1:]]
    assert len(targets) == N_PERTS, f"擾動數不符: {len(targets)} != {N_PERTS}"
    return targets


# ─────────────────────────────────────────────
# 2. 預測請求 —— 模型針對「單一 context」收到的輸入
# ─────────────────────────────────────────────


@dataclass
class PredictionRequest:
    context: str                       # "A"/"B"/"C", 最終測試是 "D"/"E"/"F"
    basal: ad.AnnData                  # non-targeting 對照細胞 (只是輸入, 不可放進提交檔)
    targets: list[str]                 # 300 個要預測的 knockdown 基因
    gene_space: GeneSpace
    n_cells_per_target: dict[str, int] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.n_cells_per_target:
            self.n_cells_per_target = {t: CELLS_PER_PERT for t in self.targets}

    @property
    def n_expected_cells(self) -> int:
        return sum(self.n_cells_per_target.values())


# ─────────────────────────────────────────────
# 3. 模型介面
# ─────────────────────────────────────────────


class PerturbationModel(ABC):
    name: str

    @abstractmethod
    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """用公開資料訓練/擬合。zero-shot 模型可以是 no-op。"""

    @abstractmethod
    def predict(self, request: PredictionRequest) -> ad.AnnData:
        """回傳單一 context 的預測 (120,000 × 18,533, raw counts)。

        必須通過 validate_prediction()。三個 context 的結果最後由
        submit/package.py 串成一個 h5ad 再交給 `vcc prep`。
        """


# ─────────────────────────────────────────────
# 4. 驗證器 —— 在跑 `vcc prep` 之前先在本機擋下來
# ─────────────────────────────────────────────


def _values(X) -> np.ndarray:
    """稀疏矩陣只取非零值, 不要 densify (稠密化 = 26 GB)。"""
    return X.data if sparse.issparse(X) else np.asarray(X).ravel()


def _stored_entries(X) -> int:
    """官方數的是「存下來的值」, explicit zero 也算。"""
    return X.nnz if sparse.issparse(X) else X.size


def _check_matrix(X, label: str) -> None:
    vals = _values(X)
    assert not np.isnan(vals).any(), f"{label}: 含 NaN"
    assert np.isfinite(vals).all(), f"{label}: 含 inf"
    assert (vals >= 0).all(), f"{label}: 含負值"
    assert np.all(vals == np.floor(vals)), (
        f"{label}: .X 必須是整數 raw counts —— 不要 normalize_total / log1p"
    )
    lib = np.asarray(X.sum(axis=1)).ravel()
    assert lib.max() <= MAX_COUNTS_PER_CELL, (
        f"{label}: 有細胞 library size {lib.max():.0f} > {MAX_COUNTS_PER_CELL}"
    )


def validate_prediction(pred: ad.AnnData, request: PredictionRequest) -> None:
    """驗證單一 context 的預測。不符合就 raise AssertionError。"""
    gs = request.gene_space

    assert list(pred.var_names) == list(gs.genes), "基因順序不符 —— 檢查是否被 sort 過"
    assert pred.n_obs == request.n_expected_cells, (
        f"細胞數不符: {pred.n_obs} != {request.n_expected_cells}"
    )
    assert PERT_COL in pred.obs, f"缺少 obs['{PERT_COL}']"

    got = pred.obs[PERT_COL].astype(str)
    assert CONTROL_LABEL not in set(got), (
        f"提交檔不可含 {CONTROL_LABEL} 列 —— 對照細胞只是模型輸入"
    )
    assert set(got) == set(request.targets), "擾動清單不符 —— 多一個少一個都會被退回"
    counts = got.value_counts().to_dict()
    for target, expected in request.n_cells_per_target.items():
        assert counts.get(target, 0) == expected, (
            f"{target}: {counts.get(target, 0)} cells != {expected}"
        )

    _check_matrix(pred.X, f"context {request.context}")


def validate_submission(pred: ad.AnnData, contexts: tuple[str, ...] = VAL_CONTEXTS) -> None:
    """驗證要交給 `vcc prep` 的那一個 h5ad —— 三個 context 串在一起。"""
    gs = GeneSpace.official()
    targets = set(load_target_genes())

    assert list(pred.var_names) == list(gs.genes), "基因順序不符"
    assert pred.n_obs == TOTAL_SUBMISSION_CELLS, (
        f"總細胞數不符: {pred.n_obs} != {TOTAL_SUBMISSION_CELLS}"
    )
    assert CONTEXT_COL in pred.obs, f"缺少 obs['{CONTEXT_COL}']"
    assert PERT_COL in pred.obs, f"缺少 obs['{PERT_COL}']"

    ctx = pred.obs[CONTEXT_COL].astype(str)
    assert set(ctx) == set(contexts), f"context 標籤不符: {sorted(set(ctx))} != {list(contexts)}"

    got = pred.obs[PERT_COL].astype(str)
    assert CONTROL_LABEL not in set(got), f"提交檔不可含 {CONTROL_LABEL} 列"
    for c in contexts:
        sub = got[ctx == c]
        assert set(sub) == targets, f"context {c}: 擾動清單不符"
        vc = sub.value_counts()
        assert (vc == CELLS_PER_PERT).all(), (
            f"context {c}: 每個擾動都必須剛好 {CELLS_PER_PERT} cells"
        )

    stored = _stored_entries(pred.X)
    assert stored <= MAX_STORED_ENTRIES, (
        f"stored entries {stored:,} > 上限 {MAX_STORED_ENTRIES:,} "
        f"({stored / TOTAL_SUBMISSION_CELLS:.0f}/cell, 上限約 13,194/cell) —— "
        "存成稀疏且不要存 explicit zero"
    )
    _check_matrix(pred.X, "submission")
