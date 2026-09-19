"""Delta 查表模型 —— 第一個真的用到外部知識的模型。

## 邏輯

```
對每個 target g:
  1. 從公開資料查出 g 的 knockdown 效應 (log2FC 向量)
  2. 從目標 context 抽真實的對照細胞          ← 提供真實的細胞間異質性
  3. 把 fold change 乘上去、取整數
```

這個組合同時打到兩件事:

- **pds**（佔前段班總分的 49%）: 每個擾動有自己的方向, 不再是 300 個一模一樣的預測
- **DE 三項**: 細胞間變異來自真實細胞, 統計檢定不會失效 ——
  外部分析指出「對所有擾動預測同一平均反應」得 -0.81 正是因為細胞太像

## 兩個刻意的保守設計

**`gene_weights`（按信心縮放）**: 跨細胞株的轉移訊號很弱（實測配對相關性
中位 0.10, 見 `docs/transfer.md`）**但差異極大**（SMG5 是 0.665）。

均勻的 `shrinkage` 對可靠與不可靠的基因一視同仁, 所以只能在 `pds`（要完整幅度）
與 `mse`（要保守）之間二選一 —— mock challenge 的掃描確認了這個取捨。

`gene_weights` 給每個基因自己的係數: 守恆的反應用完整幅度保住 pds/fid,
不守恆的往「不變」拉以救回 mse。見 `data.transfer_confidence`。

**查不到就不動**: 沒有資料的 target（約 29/300）與沒被量到的基因
（約 59%）一律 fold change = 1。寧可預測「不變」也不要猜錯方向。

## 反應異質性（`responder_fraction`）

真實的 CRISPRi 反應是異質的 —— guide 效率不同、細胞狀態不同, 有些細胞
反應強、有些幾乎沒反應。把同一個 delta 套到全部 400 顆細胞上, 等於假設
每顆細胞都被完美 knockdown。

`responder_fraction=0.6` 表示 60% 的細胞套用**完整**的 delta、40% 完全不動。

### 為什麼這跟均勻 shrinkage 不一樣

兩者都讓平均幅度下降, 但:

- **均勻 shrinkage** 把每個基因的 fold change 都拉近 1, 而 counts 是整數,
  所以小幅度變化被 `round()` 吃掉 —— 實測 λ=0.5 時「意圖 vs 實際」的
  log2FC 相關性從 0.776 掉到 0.431
- **反應異質性** 讓有反應的細胞拿到**完整**的 fold change, 訊號不受
  取整數傷害; 只是有反應的細胞比較少

`pds` 用 cosine 距離**完全不看幅度**, 所以平均幅度下降理論上不傷它,
但 `mse`/`nmae` 會受益。這是均勻 shrinkage 做不到的取捨。

**預設 1.0（全部細胞都反應）** —— 值不值得要用 mock 量。

## 隨機取整（`stochastic_rounding`, **預設開啟**）

counts 是整數, 但 `count × fold_change` 不是。原本用 `np.rint`, 那是**有偏的**:
count=3 的基因乘 1.15 得 3.45, 取整回 3 —— 效應完全消失。scRNA-seq 大多數
基因就是低 count, 所以被抹掉的正好是最常見的那些。

隨機取整讓 3.45 有 45% 機率變 4、55% 變 3, 期望值守恆。跨 400 顆細胞聚合後
pseudo-bulk 的 log2FC 就回來了 —— 而四個 DE 指標算的正是聚合後的差異。

實測 (2026-09-17):

| | 意圖 vs 實際 log2FC 相關 | H1 overall | RPE1 overall |
|---|---|---|---|
| `np.rint` | 0.854 | +0.1812 | +0.0844 |
| 隨機取整 | **0.980** | **+0.1857** | **+0.1148** |

兩個譜系不同的 holdout 同向, 改善集中在 `pds` 與 `fid`(看方向的兩個),
`mse` 紋風不動 —— 機制與結果對得上。密度也沒變差
(5,876 vs 5,952 stored/cell, 見 `scripts/08_rounding_check.py`)。

## 弱效應下限（`min_abs_log2fc`, 預設 0.0 = 關閉）

2026-09-19 診斷發現我們**叫出太多顯著基因**: H1 上預測中位 2,078 個、
真實只有 152 個 —— 10 倍。這直接綁住 `jac`(顯著基因集合的 Jaccard):
真實那 152 個就算全抓到, Jaccard 上限也只有 152/2078 ≈ 0.07。

我們交的是 count 矩陣, 顯著性是評分器自己算的 —— 沒有直接的門檻旋鈕。
能間接影響的只有「讓弱效應不要表現成 count 的變化」, 也就是對小的 log2FC
設下限, 低於就當 1.0 (不動)。

取捨很明確: 叫得少會讓 `jac`/`fid` 的上限變高, 但 `reach`(方向對的涵蓋範圍)
會掉。要用 mock 量, 不是用猜的。見 `scripts/09_de_power_check.py`。

## 零值上調（`allow_zero_upregulation`）

fold change 若只做**乘性**套用, **原本是 0 的基因不管 log2FC 多大都會留在 0** ——
但真實的上調本來就該讓原本沒表現的基因冒出 counts。

開啟後, 對 `factor > 1` 的基因額外補上:

    期望增量 = 細胞的 library size × context 的表現比例 × (factor - 1)

只在該細胞原本是 0 的位置補, 且只補期望值夠大的基因, 以免把矩陣變稠密
(官方有 stored-entries 上限)。

預設**關閉** —— 它是否值得要用 mock challenge 量, 不是用猜的。
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from vcc.contracts import (
    MAX_COUNTS_PER_CELL,
    PERT_COL,
    PerturbationModel,
    PredictionRequest,
)
from vcc.data.delta_table import DeltaTable


class DeltaLookupModel(PerturbationModel):
    """查表 + 對真實對照細胞套用 fold change。"""

    name = "delta_lookup"

    def __init__(
        self,
        table: DeltaTable | None = None,
        *,
        shrinkage: float = 1.0,
        gene_weights: np.ndarray | None = None,
        max_abs_log2fc: float = 3.0,
        min_abs_log2fc: float = 0.0,
        responder_fraction: float = 1.0,
        allow_zero_upregulation: bool = False,
        min_added_counts: float = 0.05,
        stochastic_rounding: bool = True,
        seed: int = 0,
    ) -> None:
        self.table = table
        self.shrinkage = shrinkage
        self.gene_weights = gene_weights
        self.max_abs_log2fc = max_abs_log2fc
        self.min_abs_log2fc = min_abs_log2fc
        if not 0.0 < responder_fraction <= 1.0:
            raise ValueError(f"responder_fraction 要在 (0, 1] 之間, 收到 {responder_fraction}")
        self.responder_fraction = responder_fraction
        self.allow_zero_upregulation = allow_zero_upregulation
        self.min_added_counts = min_added_counts
        self.stochastic_rounding = stochastic_rounding
        self.seed = seed

    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """查表在建構時就傳進來了（見 `data.delta_table.build_delta_table`）。

        之後要合併多個公開螢幕時, 加權平均的邏輯會放在這裡。
        """
        if self.table is None:
            raise ValueError("沒有 delta 查表 —— 用 build_delta_table() 建好後傳進建構子")

    def factors(self, target: str, n_genes: int) -> np.ndarray:
        """該 target 的 per-gene 乘法係數。查不到就全 1（不動）。"""
        key = target.upper()
        if self.table is None or key not in self.table.log2fc:
            return np.ones(n_genes, dtype=np.float32)
        lfc = self.table.log2fc[key] * self.shrinkage
        if self.gene_weights is not None:
            if self.gene_weights.shape != lfc.shape:
                raise ValueError(
                    f"gene_weights 長度 {self.gene_weights.shape} 與基因空間 {lfc.shape} 不符"
                )
            lfc = lfc * self.gene_weights
        np.clip(lfc, -self.max_abs_log2fc, self.max_abs_log2fc, out=lfc)
        if self.min_abs_log2fc > 0.0:
            lfc[np.abs(lfc) < self.min_abs_log2fc] = 0.0
        return np.exp2(lfc).astype(np.float32)

    def predict(self, request: PredictionRequest) -> ad.AnnData:
        if self.table is None:
            raise ValueError("尚未 fit")
        if request.basal.X is None:
            raise ValueError("basal.X 是 None")

        rng = np.random.default_rng(self.seed)
        # 補值用**獨立的** RNG —— 否則開關這個選項會改變後續 target 抽到哪些細胞,
        # A/B 比較時差異裡就混進了「抽到不同細胞」的雜訊。
        add_rng = np.random.default_rng(self.seed + 1_000_003)
        # 同理: 挑「哪些細胞有反應」也要獨立的 RNG
        resp_rng = np.random.default_rng(self.seed + 2_000_003)
        # 隨機取整也是。關閉時完全不抽 —— 所以切換這個選項不會改變其他任何抽樣
        round_rng = (
            np.random.default_rng(self.seed + 3_000_003) if self.stochastic_rounding else None
        )
        basal = sparse.csr_matrix(request.basal.X)
        n_genes = basal.shape[1]

        # context 自己的表現比例, 用來估「原本是 0 的基因該冒出多少 counts」
        proportions = None
        if self.allow_zero_upregulation:
            total = np.asarray(basal.sum(axis=0)).ravel().astype(np.float64)
            proportions = total / max(total.sum(), 1.0)

        blocks: list[sparse.csr_matrix] = []
        labels: list[str] = []
        for target in request.targets:
            k = request.n_cells_per_target[target]
            idx = rng.choice(basal.shape[0], size=k, replace=True)
            block = basal[idx].astype(np.float32).tocsr()

            f = self.factors(target, n_genes)
            if not np.allclose(f, 1.0):
                responders = self._pick_responders(k, resp_rng)
                block = self._apply_factors(block, f, responders, round_rng)
                if proportions is not None:
                    block = self._add_zero_upregulation(block, f, proportions, add_rng, responders)

            self._cap_library_size(block)
            blocks.append(block)
            labels.extend([target] * k)

        X = sparse.vstack(blocks, format="csr")
        X.eliminate_zeros()
        obs = pd.DataFrame(
            {PERT_COL: pd.Categorical(labels)},
            index=[f"delta_{request.context}_{i:06d}" for i in range(X.shape[0])],
        )
        var = pd.DataFrame(index=list(request.gene_space.genes))
        return ad.AnnData(X, obs=obs, var=var)

    def _pick_responders(self, n_cells: int, rng: np.random.Generator) -> np.ndarray:
        """哪些細胞對這次 knockdown 有反應。至少留一顆, 否則這個擾動毫無訊號。"""
        if self.responder_fraction >= 1.0:
            return np.ones(n_cells, dtype=bool)
        mask = rng.random(n_cells) < self.responder_fraction
        if not mask.any():
            mask[rng.integers(n_cells)] = True
        return mask

    @staticmethod
    def _apply_factors(
        block: sparse.csr_matrix,
        factors: np.ndarray,
        responders: np.ndarray,
        round_rng: np.random.Generator | None = None,
    ) -> sparse.csr_matrix:
        """只對有反應的細胞乘上係數, 沒反應的原封不動。

        `round_rng` 給定時用**隨機取整**: 3.45 有 45% 機率變 4、55% 變 3。
        `np.rint` 是有偏的 —— count=3 乘 1.15 得 3.45, 取整回 3, 效應完全消失。
        scRNA-seq 大多數基因就是低 count, 被抹掉的正好是最常見的那些。
        實測 (2026-09-17): 意圖 vs 實際的 pseudo-bulk log2FC 相關
        0.854 (rint) -> 0.980 (隨機)。四個 DE 指標算的正是聚合後的差異。
        """
        if responders.all():
            out = block.multiply(factors[None, :]).tocsr()
        else:
            scale = np.where(responders[:, None], 1.0, 0.0)
            hit = block.multiply(factors[None, :]).multiply(scale)
            miss = block.multiply(1.0 - scale)
            out = (hit + miss).tocsr()
        if round_rng is None:
            out.data = np.rint(out.data).astype(np.float32)
        else:
            floor = np.floor(out.data)
            carry = round_rng.random(out.data.shape[0]) < (out.data - floor)
            out.data = (floor + carry).astype(np.float32)
        out.eliminate_zeros()
        return out

    def _add_zero_upregulation(
        self,
        block: sparse.csr_matrix,
        factors: np.ndarray,
        proportions: np.ndarray,
        rng: np.random.Generator,
        responders: np.ndarray | None = None,
    ) -> sparse.csr_matrix:
        """對 factor>1 的基因, 在該細胞原本是 0 的位置補上 Poisson 抽樣的 counts。

        只補期望值 >= `min_added_counts` 的基因 —— 否則會補出一堆 0,
        或把矩陣變稠密撞上官方的 stored-entries 上限。
        """
        gain = np.clip(factors - 1.0, 0.0, None)
        lib = np.asarray(block.sum(axis=1)).ravel()
        if lib.max() <= 0:
            return block

        # 用該 block 的中位 library size 決定哪些基因值得補
        rate_per_cell = proportions * gain * float(np.median(lib))
        cols = np.flatnonzero(rate_per_cell >= self.min_added_counts)
        if cols.size == 0:
            return block

        dense_existing = np.asarray(block[:, cols].todense())
        rates = np.outer(lib, proportions[cols] * gain[cols])
        drawn = rng.poisson(rates).astype(np.float32)
        drawn[dense_existing > 0] = 0.0  # 原本就有值的交給乘法處理
        if responders is not None and not responders.all():
            drawn[~responders] = 0.0  # 沒反應的細胞不該冒出新的 counts
        if not drawn.any():
            return block

        extra = sparse.csr_matrix((block.shape[0], block.shape[1]), dtype=np.float32)
        extra[:, cols] = sparse.csr_matrix(drawn)
        out = (block + extra).tocsr()
        out.eliminate_zeros()
        return out

    @staticmethod
    def _cap_library_size(block: sparse.csr_matrix) -> None:
        """官方上限: 單顆細胞 count 總和 ≤ 1,000,000。放大係數可能撞到。"""
        lib = np.asarray(block.sum(axis=1)).ravel()
        over = lib > MAX_COUNTS_PER_CELL
        if not over.any():
            return
        scale = np.ones_like(lib, dtype=np.float32)
        scale[over] = MAX_COUNTS_PER_CELL / lib[over]
        for row in np.flatnonzero(over):
            lo, hi = block.indptr[row], block.indptr[row + 1]
            block.data[lo:hi] = np.floor(block.data[lo:hi] * scale[row])
