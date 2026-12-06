"""學「擾動效應如何隨細胞株改變」, 而不是假設它守恆。

## 為什麼需要這個

六個「在 K562 查表上做事後調整」的想法全部失敗（見 `docs/results.md`）,
瓶頸都是同一個數字: 跨細胞株的轉移只有 r≈0.09–0.12。

那些方法的共同假設是**效應守恆** —— 把 K562 量到的 fold change 直接搬到
目標 context。但這正是比賽說它不成立的地方:

> two contexts might respond differently to the same knockout,
> **which is the point of the Challenge**

## 模型

四條細胞株（K562 / RPE1 / Jurkat / HepG2）共用 ~2,000 個 essential 擾動,
展開成 12 個有序配對。對每個基因 g, 用所有配對的資料擬合:

    effect_Y[p,g]  ≈  α_g · effect_X[p,g]
                   +  β_g · Δbase[g]
                   +  γ_g · effect_X[p,g] · Δbase[g]
                   +  δ_g

其中 `Δbase[g] = baseline_Y[g] − baseline_X[g]`（log1p CPM 之差）——
**這是 zero-shot 時唯一拿得到的 context 資訊**, 因為官方會給目標 context
的對照細胞。

`α_g=1, β_g=γ_g=δ_g=0` 就退化成現行的「直接照抄」。這個性質有測試鎖住。

## ⚠️ 為什麼預設只用會隨擾動變動的項

完整模型有兩個**與擾動無關**的項: `β_g·Δbase[g]` 和截距 `δ_g`。
對同一個目標 context, 它們對每個擾動都是同一個常數, 所以會給 300 個擾動的
效應向量加上同一大塊共同成分 —— 而 `pds` 是用 cosine 距離**互相比較**擾動,
共同成分會讓它們彼此變像, 辨別力直接崩掉。

實測: 保留那兩項時 H1 的 `pds` 從 0.537 掉到 0.142–0.175。

所以 `perturbation_terms_only=True`（預設）只用

    adapted[g] = e[g] · (α_g + γ_g · Δbase[g])

也就是**逐基因、隨 context 變化的縮放係數** —— 「這個基因的效應轉移到這個
context 時剩多少」。那才是有意義的部分。

## ⚠️ 為什麼一定要 `preserve_magnitude`

最小平方在相關性只有 r≈0.10 時的**正確**答案是「把效應縮到約 0.1 倍」——
實測 α 中位數 0.130、99.2% 的基因 α<0.5。但那會摧毀分數:
`pds` 完全不看幅度, 而 counts 是整數, 均勻縮小會讓小幅度變化被 `round()`
吃光（λ 掃描已經證實）。

**模型最佳化的是 log2FC 的 MSE, 比賽問的卻是方向。** 所以
`preserve_magnitude=True`（預設）會把適應後的效應重新正規化回原本的幅度,
只保留模型學到的**相對**差異（哪些基因轉移得多、基線如何調節）,
丟掉那個有害的全域縮放。

## 逐基因而非全域

每個基因有 12 × ~2,000 = 約 24,000 個訓練樣本、4 個參數 —— 非常充足。
逐基因是必要的: 核心機器的反應在細胞株間守恆（α 接近 1）, 細胞類型專一的
基因則否（α 接近 0）, 用單一組全域係數會把兩者平均掉。
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from vcc.data.cell_lines import CellLineData

N_FEATURES = 4  # effect_X, Δbase, 交互作用, 截距


@dataclass
class ContextAdapter:
    """逐基因的 context 適應係數。"""

    coefficients: np.ndarray
    """(n_genes, 4) 依序為 α（效應）、β（基線差）、γ（交互）、δ（截距）。"""

    fitted: np.ndarray
    """布林遮罩: 哪些基因真的擬合過。其餘退化成直接照抄。"""

    n_pairs: int
    n_perturbations: int
    lines: tuple[str, ...]

    def summary(self) -> dict[str, float]:
        a = self.coefficients[self.fitted]
        return {
            "genes_fitted": float(self.fitted.sum()),
            "median_alpha": float(np.median(a[:, 0])),
            "frac_alpha_below_half": float((a[:, 0] < 0.5).mean()),
            "median_abs_gamma": float(np.median(np.abs(a[:, 2]))),
        }

    def adapt(
        self,
        effect: np.ndarray,
        base_source: np.ndarray,
        base_target: np.ndarray,
        *,
        preserve_magnitude: bool = True,
        perturbation_terms_only: bool = True,
    ) -> np.ndarray:
        """把來源線的效應改寫成目標 context 的效應。

        沒擬合到的基因原封不動 —— 沒有根據就不要亂改。
        `preserve_magnitude` 見類別說明: 關掉會讓最小平方的全域縮放摧毀 `pds`。
        """
        delta = np.nan_to_num(base_target - base_source, nan=0.0)
        e = np.nan_to_num(effect, nan=0.0)
        a, b, g, d = (self.coefficients[:, i] for i in range(N_FEATURES))
        if perturbation_terms_only:
            out = e * (a + g * delta)
        else:
            out = a * e + b * delta + g * e * delta + d

        if preserve_magnitude:
            m = self.fitted & (np.abs(e) > 1e-6)
            if m.any():
                scale = np.abs(e[m]).mean() / max(float(np.abs(out[m]).mean()), 1e-9)
                out = out * scale

        return np.where(self.fitted, out, e).astype(np.float32)


def fit_context_adapter(
    lines: list[CellLineData],
    *,
    perturbations: list[str],
    genes: np.ndarray,
    ridge_alpha: float = 1.0,
) -> ContextAdapter:
    """用所有有序配對擬合逐基因的適應係數。

    `perturbations` 與 `genes` 要先取所有線的交集（見 `cell_lines` 的
    `shared_perturbations` / `shared_genes`）。
    """
    if len(lines) < 2:
        raise ValueError(f"至少要兩條細胞株, 收到 {len(lines)}")
    if len(perturbations) < 50:
        raise ValueError(f"共同擾動太少: {len(perturbations)}")

    n_genes = len(genes)
    idx = np.flatnonzero(genes)
    stacks = {ln.name: np.stack([ln.log2fc[p] for p in perturbations])[:, idx] for ln in lines}

    xs: list[np.ndarray] = []
    ys: list[np.ndarray] = []
    for src in lines:
        for tgt in lines:
            if src.name == tgt.name:
                continue
            e = stacks[src.name]
            y = stacks[tgt.name]
            delta = np.nan_to_num(tgt.baseline[idx] - src.baseline[idx], nan=0.0)
            d = np.broadcast_to(delta, e.shape)
            xs.append(np.stack([e, d, e * d, np.ones_like(e)], axis=-1))
            ys.append(y)

    X = np.concatenate(xs, axis=0)  # (樣本, 基因, 4)
    Y = np.concatenate(ys, axis=0)  # (樣本, 基因)
    ok = np.isfinite(Y) & np.isfinite(X).all(axis=-1)
    X = np.where(ok[..., None], X, 0.0)
    Y = np.where(ok, Y, 0.0)

    # 逐基因解 ridge, 全部向量化
    xtx = np.einsum("sgf,sgh->gfh", X, X)
    xty = np.einsum("sgf,sg->gf", X, Y)
    xtx += ridge_alpha * np.eye(N_FEATURES)[None, :, :]
    beta = np.linalg.solve(xtx, xty[:, :, None])[:, :, 0]

    coef = np.zeros((n_genes, N_FEATURES), dtype=np.float32)
    coef[:, 0] = 1.0  # 沒擬合到的退化成直接照抄
    fitted = np.zeros(n_genes, dtype=bool)
    enough = ok.sum(axis=0) >= 50
    coef[idx[enough]] = beta[enough].astype(np.float32)
    fitted[idx[enough]] = True

    return ContextAdapter(
        coefficients=coef,
        fitted=fitted,
        n_pairs=len(xs),
        n_perturbations=len(perturbations),
        lines=tuple(ln.name for ln in lines),
    )
