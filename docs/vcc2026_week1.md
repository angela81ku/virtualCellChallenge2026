# VCC 2026 — 第一週計畫 (Week 1 Plan)

**目標日期**：9/13 → 9/20
**本週唯一的成功標準**：排行榜上出現我們的隊名（分數難看沒關係），且本地能跑出六指標分數。

---

## 0. 本週的思路

七週、兩人、都沒有 DL 經驗。所以第一週**不碰模型**，只做三件事：

1. **提交一次** — 把格式、檔案大小、上傳流程的坑全部在第一週踩完，不要留到 10/22 測試集釋出那天。
2. **建立本地評估迴圈** — 這是整個專案的勝負點（見 §3）。
3. **釘死介面契約** — 之後兩人才能各做各的不互相卡。

> **重要觀念**：Arc 不會給我們 validation 的 ground truth，所以**不能**靠排行榜迭代（次數有限、回饋太慢）。我們必須用公開資料自己造一個「模擬比賽」：拿 Replogle 的 K562 當訓練、RPE1 當「沒見過的細胞系」來測。這件事做成了，後面六週才有意義。

---

## 1. Day 1：兩人同步（半天，一起做）

面對面或視訊，把以下決定當場拍板並寫進 `README.md`：

- [ ] 兩人都到 virtualcellchallenge.org 註冊，確認是同一隊
- [ ] 下載 validation 資料（三條 cell line 的 non-targeting 表現譜 + 標的基因清單）
- [ ] 讀規則頁與 `/evaluation` 頁，**把六個指標的名稱和權重抄進 `docs/metrics.md`**
- [ ] 決定：Python 版本、套件管理器（建議 `uv`）、Git 平台、資料放哪（本機 / 雲端硬碟 / S3）
- [ ] 決定 GPU 來源（Colab Pro / Lambda / 他公司資源 / NVIDIA Brev credits）
- [ ] 建 repo、兩人都 clone 成功
- [ ] 建一個共用的決策紀錄檔 `docs/decisions.md`（每個重大決定一行，附日期與理由）

**溝通節奏**（當場定下來）：
- 每週一次 60 分鐘同步會（建議週日晚上）
- 平時非同步，用 GitHub Issue 溝通，不用聊天軟體討論技術決定
- 任何改到 `contracts.py` 的 PR，兩人都要 review

---

## 2. Repo 結構

```
vcc2026/
├── README.md                    # 環境怎麼裝、指令怎麼跑
├── pyproject.toml               # uv / dependencies
├── Makefile                     # 所有常用指令的唯一入口
├── .gitignore                   # data/ 一定要排除
│
├── configs/
│   ├── data.yaml                # 資料來源、路徑、QC 參數
│   └── model/
│       └── mean_baseline.yaml
│
├── data/                        # ← gitignore，不進版控
│   ├── raw/                     # 原始下載檔，只讀不改
│   ├── interim/                 # 中間產物
│   └── processed/               # 對齊過、可直接餵模型的
│
├── src/vcc/
│   ├── contracts.py         ★   # 介面契約 — 兩人都 import 這個
│   ├── data/
│   │   ├── loaders.py           # 讀 h5ad，回傳符合契約的物件
│   │   ├── harmonize.py         # gene symbol 統一、順序對齊
│   │   └── qc.py                # QC 與 normalization
│   ├── models/
│   │   ├── base.py          ★   # PerturbationModel 抽象類別
│   │   ├── mean_baseline.py     # 直接回傳 basal 平均（最笨 baseline）
│   │   └── delta_baseline.py    # 從公開資料抓 delta 平移
│   ├── eval/
│   │   ├── harness.py       ★   # evaluate() 統一入口
│   │   ├── mock_split.py        # 造「模擬比賽」的 holdout
│   │   └── report.py            # 分數表格 + 錯誤分析圖
│   └── submit/
│       └── package.py           # cell-eval2 prep + 打包成提交檔
│
├── scripts/
│   ├── 01_fetch_public_data.py
│   ├── 02_build_gene_space.py   # 產生全域基因順序，產生後凍結
│   ├── 10_predict.py
│   ├── 20_evaluate_local.py
│   └── 30_make_submission.py
│
├── notebooks/                   # 只放探索，任何邏輯都要搬進 src/
├── docs/
│   ├── decisions.md
│   ├── metrics.md
│   └── datasets.md              # 每個公開資料集的來源、細胞系、擾動數
└── tests/
    ├── test_contracts.py
    └── test_harness.py
```

**兩條規則**
1. `notebooks/` 裡的東西不可被 `src/` import。探索完就搬進 `src/`。
2. `data/raw/` 絕不覆寫。任何處理都寫到 `interim/` 或 `processed/`。

---

## 3. 介面契約 `src/vcc/contracts.py`

這是整個 repo 最重要的檔案。**Day 2 先把它寫完，其他都往後排。**

```python
"""兩人之間的契約。改這個檔案需要雙方 review。"""

from __future__ import annotations
from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path
import anndata as ad
import numpy as np

# ─────────────────────────────────────────────
# 1. 基因空間 — 一旦凍結就不再改
# ─────────────────────────────────────────────

@dataclass(frozen=True)
class GeneSpace:
    """全域基因順序。所有矩陣的 column 都必須照這個順序。"""
    genes: tuple[str, ...]

    @classmethod
    def load(cls, path: Path = Path("data/processed/gene_space.txt")) -> GeneSpace:
        return cls(tuple(path.read_text().split()))

    def __len__(self) -> int:
        return len(self.genes)

    def index_of(self, gene: str) -> int:
        return self.genes.index(gene)


# ─────────────────────────────────────────────
# 2. 預測請求 — 模型收到的全部輸入
# ─────────────────────────────────────────────

@dataclass
class PredictionRequest:
    cell_line: str              # e.g. "HEPG2"
    basal: ad.AnnData           # non-targeting guide 細胞；var 已對齊 GeneSpace
    targets: list[str]          # 要預測 knockdown 的基因（gene symbol）
    n_cells_per_target: dict[str, int]   # 每個 target 要輸出幾顆細胞
    gene_space: GeneSpace


# ─────────────────────────────────────────────
# 3. 模型介面 — 所有模型都長這樣
# ─────────────────────────────────────────────

class PerturbationModel(ABC):
    name: str

    @abstractmethod
    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """用公開資料訓練/擬合。zero-shot 模型可以是 no-op。"""

    @abstractmethod
    def predict(self, request: PredictionRequest) -> ad.AnnData:
        """回傳預測的擾動後表現譜。

        必須滿足：
          - .X          shape = (sum(n_cells_per_target), len(gene_space))
          - .var_names  == gene_space.genes，順序完全一致
          - .obs["target_gene"]  每顆細胞對應的 knockdown 基因
          - dtype float32，非負，無 NaN
        """


# ─────────────────────────────────────────────
# 4. 驗證器 — 提交前一定要通過
# ─────────────────────────────────────────────

def validate_prediction(pred: ad.AnnData, request: PredictionRequest) -> None:
    """不符合契約就 raise。CI 會跑這個。"""
    gs = request.gene_space
    expected_rows = sum(request.n_cells_per_target.values())

    assert list(pred.var_names) == list(gs.genes), "基因順序不符"
    assert pred.n_obs == expected_rows, f"細胞數不符：{pred.n_obs} != {expected_rows}"
    assert "target_gene" in pred.obs, "缺少 obs['target_gene']"
    assert set(pred.obs["target_gene"]) <= set(request.targets), "出現未要求的 target"
    assert not np.isnan(pred.X).any(), "含 NaN"
    assert (pred.X >= 0).all(), "含負值"
```

**這份契約一旦定下**：
- Yueh-Ting 保證產出的資料符合 `PredictionRequest` 的格式
- 工程師保證模型吃這個格式、吐出通過 `validate_prediction` 的東西
- 基因順序凍結後**絕對不改**（改了所有跑過的實驗都作廢）

---

## 4. 評估 harness `src/vcc/eval/harness.py`

```python
"""統一評估入口。兩人跑實驗都用這個，分數才可比。"""

from dataclasses import dataclass
from pathlib import Path
import pandas as pd
import anndata as ad


@dataclass
class EvalResult:
    metrics: dict[str, float]      # 六個官方指標
    aggregate: float               # 聚合分數
    per_perturbation: pd.DataFrame # 每個擾動的分數，用來做錯誤分析
    backend: str                   # "official" | "proxy"
    run_id: str


def evaluate(
    pred: ad.AnnData | Path,
    real: ad.AnnData | Path,
    *,
    backend: str = "official",
    n_threads: int = 8,
    cache_dir: Path = Path(".eval_cache"),
) -> EvalResult:
    """
    backend="official"  用 Arc 的 cell-eval2（慢，但這是真分數）
    backend="proxy"     快速近似版，只在迭代中期用來篩掉明顯爛的方案

    ★ 最終決策一律以 official 為準。proxy 只用來省時間。
    """
    ...


def compare(results: list[EvalResult]) -> pd.DataFrame:
    """多個實驗並排比較，輸出 markdown 表格貼進 PR。"""
    ...
```

**設計重點**
- 回傳 `per_perturbation` 而不只是總分 — 錯誤分析（Yueh-Ting 的主戰場）全靠它
- `backend` 抽象化：官方工具改版時只動 harness 內部，模型端完全不受影響
- 加 `cache_dir`：DE 計算很慢，同樣的輸入不要重算

### 關鍵：模擬比賽 `src/vcc/eval/mock_split.py`

因為拿不到 validation 的 ground truth，本地必須自己造題：

```python
def make_mock_challenge(
    sources: dict[str, ad.AnnData],   # {"K562": ..., "RPE1": ..., "Jurkat": ...}
    holdout_cell_line: str,           # 假裝沒見過的那條
    n_targets: int = 50,
) -> tuple[list[ad.AnnData], PredictionRequest, ad.AnnData]:
    """回傳 (可用的訓練資料, 預測請求, ground truth)。

    holdout 那條 cell line 只交出 non-targeting 細胞，
    擾動後的資料留著當答案 —— 完全複製官方的 zero-shot 設定。
    """
```

有了它，每個想法都能在本地驗證，不用花排行榜額度。**這是第一週最有價值的產出。**

---

## 5. 分工 Checklist

### Yueh-Ting（資料層 + 評估層 owner）

**Day 2–3**
- [ ] 裝 `cell-eval`／`cell-eval2`，跑通官方 tutorial（`cell-eval --help` 確認實際參數，README 為準）
- [ ] 把 `/evaluation` 頁的六個指標抄進 `docs/metrics.md`，每個寫一句「它在懲罰什麼生物學上的錯」
- [ ] 盤點公開資料集，填 `docs/datasets.md`：Replogle K562/RPE1 genome-scale、Tahoe-100M、scBaseCount、2025 VCC 完整資料集

**Day 4–5**
- [ ] 實作 `harmonize.py`：gene symbol 統一（HGNC alias 對照）、決定全域基因順序
- [ ] 跑 `02_build_gene_space.py`，產出 `gene_space.txt` 並**凍結**
- [ ] 下載至少兩條公開 cell line 的 Perturb-seq，做完 QC 存進 `data/processed/`

**Day 6–7**
- [ ] 實作 `mock_split.py`，造出第一個模擬比賽
- [ ] 用 `mean_baseline` 跑一次完整的 `evaluate()`，確認六個指標都跑得出數字
- [ ] 寫一段 200 字的觀察：baseline 在哪些擾動上錯最多？是強效應還是弱效應？

### 工程師（基礎建設 + 訓練層 owner）

**Day 2–3**
- [ ] 建 repo、`pyproject.toml`、`Makefile`、pre-commit（ruff + mypy）
- [ ] 寫 `contracts.py`（與 Yueh-Ting 一起 review 定稿）
- [ ] 寫 `tests/test_contracts.py`，用假資料測 `validate_prediction`
- [ ] 設好 GPU 環境，確認 `torch.cuda.is_available()` 為 True

**Day 4–5**
- [ ] 實作 `mean_baseline.py`（不需要 DL：直接回傳 basal 的平均表現譜）
- [ ] 實作 `harness.py` 的 `official` backend，包住 cell-eval2 的 CLI
- [ ] 加實驗追蹤（W&B 或就用 `results/` 下的 CSV，別過度設計）

**Day 6–7**
- [ ] 實作 `submit/package.py`：預測 → `cell-eval2 prep` → 產出可上傳檔
- [ ] **跑 `30_make_submission.py`，實際上傳一次**
- [ ] 把「從零到提交」的完整指令寫進 `README.md`，並實測一次能否照著跑通

### PyTorch 暖身（兩人各自，每天 30–45 分鐘，不要排在工作時間內）

給沒碰過 DL 的人的最短路徑，**只學會用到的部分**：
1. Tensor 操作、broadcasting、`.to(device)`
2. `Dataset` / `DataLoader`
3. 一個最小的 training loop：forward → loss → `backward()` → `optimizer.step()`
4. `state_dict` 存檔與讀檔

**不要**在第一週學 transformer 架構、attention、自己設計 loss。用得到再學。

---

## 6. 週日同步會議程（60 分鐘）

1. Demo：從指令跑到提交檔（10 分）
2. 看排行榜分數與本地 baseline 分數（5 分）
3. Yueh-Ting 報告錯誤分析觀察（15 分）
4. 決定第二週方向 — 二選一（20 分）：
   - **A**：從 Arc 的 State / Stack 官方實作 fine-tune
   - **B**：先做強的古典統計 baseline（pseudo-bulk + DE priors + delta 平移），有餘力再加 DL
5. 更新 `docs/decisions.md`（10 分）

> 以你們的背景，**建議傾向 B 起步、A 並行試探**。去年的證據顯示古典統計 + 少量學習成分的混合方法很有競爭力，而且 B 這條路你的 scRNA-seq 專業能直接發揮，不必先補完整個 DL 學習曲線。

---

## 7. 本週紅線

- ❌ 不自己設計模型架構
- ❌ 不在 notebook 裡寫任何會被複用的邏輯
- ❌ 不在基因順序凍結前開始跑實驗
- ❌ 不為了追求漂亮的 baseline 分數而延後第一次提交

---

## 待確認

- `/evaluation` 頁上六個指標的確切名稱與權重（Day 1 抄下來）
- 今年的提交工具是 `cell-eval` 還是 `cell-eval2` — 2026 有專屬的 `vcc2026` preset 和 `prep-real-bundle` / `score --real-bundle` 流程，以官方 README 和 `--help` 為準，上面的指令僅供參考
- 排行榜每日提交次數上限
- 團隊註冊是否需要在特定日期前完成
