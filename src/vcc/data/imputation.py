"""補上 delta 查表沒有涵蓋的基因。

## 為什麼

消融實驗顯示**基因覆蓋率是主要槓桿**（見 `docs/results.md`）——
把 Replogle 表的基因遮掉一半, overall 在兩個 holdout 上都腰斬, 而且在 100%
處毫無飽和跡象。Replogle 只量了 K562 裡有表現的 8,246 個基因, 所以我們的
查表只覆蓋 **7,681 / 18,533（41%）**, 其餘 59% 一律預測「不變」。

沒有現成資料能補那 59%（Replogle 的單細胞版基因數與 pseudo-bulk 相同）。
所以改用**插補**: 用有 delta 的基因去預測沒 delta 的基因。

## 怎麼做

需要一份**同時量到兩類基因**的擾動資料當老師（目前只有 2025 VCC 的 H1,
18,080 個基因 × 150 個擾動）。對每個未覆蓋的基因 u:

1. 在老師資料裡, 算 u 與每個已覆蓋基因 c 在各擾動之間的相關係數
2. 取相關性最強的 k 個當鄰居（候選很多, 所以這一步一定會挑進假鄰居）
3. 對這 k 個鄰居解 **ridge 回歸**, 得到係數

推論時: `log2fc[u] = Σ β_c · log2fc[c]`

第 3 步用 ridge 而不是直接拿相關係數當權重, 是因為第 2 步是從幾千個候選裡
挑前 k 名 —— 純隨機也能挑出 |r|≈0.4 的假鄰居（多重比較）, 拿相關係數當權重
等於把那些噪音原封不動加進預測。ridge 會依它們對殘差的實際貢獻壓低係數。

**這是一個真的從資料學出來的元件**, 不是規則。所以它的驗證必須用
holdout 的擾動（`fit_perturbations` / 測試擾動要分開）, 否則就是在自我應驗。

## 已知的泛化風險

老師資料是 H1（胚胎幹細胞）, 但要套用的是 Jurkat / HeLa / 頭頸鱗癌。
基因與基因之間的共同反應結構有多少是跨細胞類型守恆的, **我們無法用手上的
資料驗證** —— RPE1 沒量到那些基因, 所以它當不了第二個 holdout。

這一點必須誠實面對: H1 上的改善是**上界**。
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class GeneImputer:
    """把未覆蓋基因表示成已覆蓋基因的加權組合。"""

    targets: np.ndarray
    """要補的基因在基因空間中的索引。"""

    neighbours: np.ndarray
    """(n_targets, k) 每個目標基因的鄰居索引（都是已覆蓋的基因）。"""

    weights: np.ndarray
    """(n_targets, k) ridge 回歸解出的係數。"""

    source: str
    n_fit_perturbations: int

    def __len__(self) -> int:
        return len(self.targets)

    def apply(self, log2fc: np.ndarray) -> np.ndarray:
        """回傳補過未覆蓋基因的新向量。原本有值的位置不動。"""
        out = log2fc.astype(np.float32, copy=True)
        out[self.targets] = (log2fc[self.neighbours] * self.weights).sum(axis=1)
        return out


def _zscore(mat: np.ndarray) -> np.ndarray:
    """逐欄標準化, 常數欄回傳 0（那種基因沒有可用的訊號）。"""
    centred = mat - mat.mean(axis=0, keepdims=True)
    norm = np.sqrt((centred**2).sum(axis=0))
    return np.divide(centred, norm, out=np.zeros_like(centred), where=norm > 1e-9)


def build_gene_imputer(
    teacher: dict[str, np.ndarray],
    covered: np.ndarray,
    *,
    fit_perturbations: list[str] | None = None,
    k: int = 30,
    ridge_alpha: float = 1.0,
    source: str = "?",
) -> GeneImputer:
    """從老師資料學出「已覆蓋基因 → 未覆蓋基因」的對應。

    `teacher` 是 擾動 -> 長度 len(gene_space) 的 log2FC 向量, 沒量到的位置為 NaN。
    `covered` 是 delta 查表真的有值的基因遮罩。
    `fit_perturbations` 限定只用哪些擾動來學 —— **驗證時務必傳入**, 否則
    測試用的擾動會洩漏進對應關係裡。

    `ridge_alpha` 是正則化強度。H1 只有 150 個擾動而候選鄰居有數千個,
    挑前 k 名必然混進假鄰居, 所以正則化是必要的而不是可選的。
    """
    names = sorted(teacher) if fit_perturbations is None else sorted(fit_perturbations)
    missing = [n for n in names if n not in teacher]
    if missing:
        raise ValueError(f"老師資料缺少這些擾動: {missing[:5]}")
    if len(names) < 10:
        raise ValueError(f"擾動數太少學不出東西: {len(names)}")

    mat = np.stack([teacher[n] for n in names])  # (擾動, 基因)
    measured = ~np.isnan(mat).any(axis=0)
    src = np.flatnonzero(measured & covered)  # 可以當鄰居的
    dst = np.flatnonzero(measured & ~covered)  # 要補的
    if src.size == 0 or dst.size == 0:
        raise ValueError(f"老師資料對不上: 可用鄰居 {src.size}, 待補 {dst.size}")

    zs = _zscore(mat[:, src])
    zd = _zscore(mat[:, dst])
    corr = zd.T @ zs  # (待補, 鄰居) 的相關係數

    k = min(k, src.size)
    order = np.argsort(-np.abs(corr), axis=1)[:, :k]
    neigh_idx = src[order]

    # 逐基因解 ridge: β = (XᵀX + αI)⁻¹ Xᵀy
    X = np.transpose(mat[:, neigh_idx], (1, 0, 2))  # (待補, 擾動, k)
    y = mat[:, dst].T[:, :, None]  # (待補, 擾動, 1)
    xtx = np.einsum("npk,npj->nkj", X, X)
    xty = np.einsum("npk,npj->nkj", X, y)[:, :, 0]
    xtx += ridge_alpha * np.eye(k, dtype=xtx.dtype)[None, :, :]
    beta = np.linalg.solve(xtx, xty[:, :, None])[:, :, 0]

    return GeneImputer(
        targets=dst,
        neighbours=neigh_idx,
        weights=beta.astype(np.float32),
        source=source,
        n_fit_perturbations=len(names),
    )


def impute_table(log2fc: dict[str, np.ndarray], imputer: GeneImputer) -> dict[str, np.ndarray]:
    """把插補套用到整張 delta 查表。"""
    return {k: imputer.apply(v) for k, v in log2fc.items()}
