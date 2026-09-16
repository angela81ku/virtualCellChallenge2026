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

**`shrinkage`**: 跨細胞株的轉移訊號很弱（實測配對相關性中位 0.10，
見 `docs/transfer.md`）。直接套用 K562 的完整幅度太激進, 而官方對
**符號錯誤是雙倍懲罰**。`pds` 用 cosine 距離**完全不看幅度**, 所以縮小幅度
不會傷到它, 卻能降低 nmae/mse 的風險。

**查不到就不動**: 沒有資料的 target（約 29/300）與沒被量到的基因
（約 59%）一律 fold change = 1。寧可預測「不變」也不要猜錯方向。

## 已知限制（v1）

fold change 是**乘性**套用在抽到的那顆細胞的 counts 上, 所以
**原本是 0 的基因不管 log2FC 多大都會留在 0**。真實的上調應該能讓
原本沒表現的基因出現 counts。

先不處理, 因為要先用 mock challenge 量出它到底影響多少分 ——
在沒有量測之前增加複雜度是猜測不是工程。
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
        max_abs_log2fc: float = 3.0,
        seed: int = 0,
    ) -> None:
        self.table = table
        self.shrinkage = shrinkage
        self.max_abs_log2fc = max_abs_log2fc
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
        np.clip(lfc, -self.max_abs_log2fc, self.max_abs_log2fc, out=lfc)
        return np.exp2(lfc).astype(np.float32)

    def predict(self, request: PredictionRequest) -> ad.AnnData:
        if self.table is None:
            raise ValueError("尚未 fit")
        if request.basal.X is None:
            raise ValueError("basal.X 是 None")

        rng = np.random.default_rng(self.seed)
        basal = sparse.csr_matrix(request.basal.X)
        n_genes = basal.shape[1]

        blocks: list[sparse.csr_matrix] = []
        labels: list[str] = []
        for target in request.targets:
            k = request.n_cells_per_target[target]
            idx = rng.choice(basal.shape[0], size=k, replace=True)
            block = basal[idx].astype(np.float32).tocsr()

            f = self.factors(target, n_genes)
            if not np.allclose(f, 1.0):
                # 乘上每個基因自己的係數, 再取整數
                block = block.multiply(f[None, :]).tocsr()
                block.data = np.rint(block.data).astype(np.float32)
                block.eliminate_zeros()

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
