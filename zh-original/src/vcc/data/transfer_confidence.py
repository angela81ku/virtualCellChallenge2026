"""逐基因的跨細胞株轉移信心。

## 為什麼需要

實測顯示擾動效應跨細胞株的轉移很弱（配對中位 r=0.103，見 `docs/transfer.md`），
但**差異極大** —— `SMG5` 是 0.665。

均勻的 shrinkage 對可靠與不可靠的基因一視同仁，所以只能在
`pds`（要完整幅度）與 `mse`（要保守）之間二選一。
mock challenge 的掃描確認了這個取捨（見 `docs/results.md`）。

按信心縮放就是給每個基因自己的係數：守恆的反應用完整幅度，
不守恆的往「不變」拉。

## 怎麼算

拿兩條細胞株上都做過的擾動（K562 × RPE1 有 1,714 個共同擾動），
對**每個反應基因**問：

> 「當這些擾動在 K562 裡把這個基因往某個方向推時，
>   在 RPE1 裡也往同方向推嗎？」

那個相關係數就是這個基因的轉移信心。它抓的是
「哪些下游反應在細胞類型之間守恆」，而不是「哪個擾動比較強」。
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from vcc.contracts import GeneSpace
from vcc.data.delta_table import build_delta_table


@dataclass
class GeneConfidence:
    """逐基因的轉移信心，已對齊官方基因空間。"""

    weight: np.ndarray
    """長度 len(gene_space) 的係數。`normalize=True` 時平均為 1（可以 >1）。"""

    estimated: np.ndarray
    """布林遮罩：哪些基因是真的估出來的（其餘用中位數填補）。"""

    n_shared_perturbations: int
    raw_correlation: np.ndarray
    """未經 clip 與 power 的原始相關係數，診斷用。"""

    def summary(self) -> dict[str, float]:
        est = self.raw_correlation[self.estimated]
        return {
            "n_shared_perturbations": float(self.n_shared_perturbations),
            "genes_estimated": float(self.estimated.sum()),
            "median_r": float(np.median(est)) if est.size else float("nan"),
            "frac_r_above_0.2": float((est > 0.2).mean()) if est.size else float("nan"),
            "median_weight": float(np.median(self.weight)),
        }


def build_gene_confidence(
    source_a: Path | str,
    source_b: Path | str,
    gene_space: GeneSpace,
    *,
    power: float = 1.0,
    normalize: bool = True,
    min_perturbations: int = 100,
) -> GeneConfidence:
    """從兩條細胞株的 pseudo-bulk 算逐基因的轉移信心。

    `power` 控制銳利度：0 等於完全不加權（退回現行行為），
    1 是線性，>1 會更嚴厲地壓低低信心的基因。

    `normalize=True`（預設）把權重縮放成**平均為 1** —— 可靠的基因 >1、
    不可靠的 <1，但**總幅度不變**。

    這件事很重要：信心的中位數只有 0.106，直接拿它當係數等於把大部分
    log2FC 縮到十分之一，而 counts 是整數 —— 小幅度變化會被 `round()`
    完全吃掉（實測 λ=0.3 時 pds 掉回隨機水準）。
    我們要的是**重分配**強度，不是整體縮小。
    """
    table_a = build_delta_table(source_a, gene_space)
    table_b = build_delta_table(source_b, gene_space)

    shared = sorted(set(table_a.log2fc) & set(table_b.log2fc))
    if len(shared) < min_perturbations:
        raise ValueError(f"共同擾動只有 {len(shared)} 個，不足 {min_perturbations}")

    A = np.stack([table_a.log2fc[p] for p in shared])  # (擾動, 基因)
    B = np.stack([table_b.log2fc[p] for p in shared])

    # 兩邊都真的量到的基因才有信心可言
    estimated = table_a.covered_genes & table_b.covered_genes

    # 逐「基因」跨擾動算相關 —— 問的是「這個反應基因守不守恆」
    a = A - A.mean(axis=0, keepdims=True)
    b = B - B.mean(axis=0, keepdims=True)
    num = (a * b).sum(axis=0)
    den = np.sqrt((a * a).sum(axis=0) * (b * b).sum(axis=0))
    r = np.divide(num, den, out=np.zeros_like(num), where=den > 1e-12)
    r[~estimated] = np.nan

    # 負相關代表「反向」而不是「可信」—— 一律壓到 0，
    # 官方對符號錯誤是雙倍懲罰，寧可不動
    clipped = np.clip(np.nan_to_num(r, nan=0.0), 0.0, 1.0)
    weight = clipped**power if power != 1.0 else clipped

    # 沒估到的基因用中位數填補：我們不知道，但也沒理由特別悲觀
    if estimated.any():
        weight[~estimated] = float(np.median(weight[estimated]))

    if normalize:
        mean_w = float(weight[estimated].mean()) if estimated.any() else float(weight.mean())
        if mean_w > 1e-9:
            weight = weight / mean_w

    return GeneConfidence(
        weight=weight.astype(np.float32),
        estimated=estimated,
        n_shared_perturbations=len(shared),
        raw_correlation=r.astype(np.float32),
    )
