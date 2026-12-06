"""統一評估入口。兩人跑實驗都用這個, 分數才可比。

用官方的 `cell-eval2` (與 Arc 線上計分同一套程式碼), 不自己重寫六個指標 ——
自作的近似版會在關鍵時刻誤導決策。

## 兩個非顯而易見的坑 (2026-09-14 實測)

1. **preset 的 `pert_col` 預設是 `"target"`, 但比賽提交檔用 `"target_gene"`。**
   不覆寫不會報錯, 只會算出無意義的分數。

2. **本機計分時, 預測必須帶對照列 —— 儘管提交檔嚴禁帶。**
   `cell_eval2.io.validate_pair` 要求兩邊的擾動集合完全相同。Arc 那邊顯然是
   在計分前才把真實對照併進來。`attach_controls()` 就是做這件事。
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import anndata as ad
import numpy as np
import polars as pl
from cell_eval2 import (
    EvalConfig,
    aggregate_metrics,
    aggregate_metrics_wide,
    build_generic_baseline,
    compute_metrics,
    score_metrics,
)
from scipy import sparse

from vcc.contracts import CONTROL_LABEL, PERT_COL

PRESET = "vcc2026"

#: 官方 profile 展開後的原始指標名 -> 六個計分指標的短名。
#: 其餘 (expr_mse_unbiased / expr_distance_unbiased / expr_real_mass_ratio)
#: 是 mse 的中間量, 不單獨計分。
METRIC_SHORT_NAMES = {
    "pds_cosine": "pds",
    "expr_mse_unbiased_capped_norm": "mse",
    "de_wilcoxon_lfc_nmae": "nmae",
    "de_wilcoxon_direction_fidelity_yield_raw": "fid",
    "de_wilcoxon_direction_reach_raw": "reach",
    "de_wilcoxon_sig_jaccard": "jac",
}


#: DE 引擎。**明確鎖定, 不用 'auto'。**
#:
#: `auto` 會依機器有沒有 CUDA 換引擎, 而官方明說「DE numbers differ between
#: engines」—— 同一個模型在 CPU 機器與 GPU 機器上會拿到不同分數, 我們所有既有
#: 的基線就全部不可比。2026-09-19 在 GPU 機器上被這個擋下來才發現。
DE_BACKEND: Literal["pdex"] = "pdex"


def official_config(**overrides: object) -> EvalConfig:
    """官方 vcc2026 設定, 已修正 `pert_col` 並鎖定 DE 引擎。"""
    cfg = EvalConfig.from_preset(PRESET)
    cfg = dataclasses.replace(cfg, de=dataclasses.replace(cfg.de, backend=DE_BACKEND))
    return dataclasses.replace(cfg, pert_col=PERT_COL, **overrides)  # type: ignore[arg-type]


def attach_controls(pred: ad.AnnData, real: ad.AnnData, *, pert_col: str = PERT_COL) -> ad.AnnData:
    """把 real 的對照細胞併到 pred 後面, 讓兩邊的擾動集合一致。

    只在**本機計分**時用。提交檔含對照列會被整份退回。
    設定是 `control_source="real"`, 所以對照側的數值本來就取自 real ——
    這裡併進來的是同一批細胞, 不會改變分數的定義。
    """
    if CONTROL_LABEL in set(pred.obs[pert_col].astype(str)):
        return pred

    mask = real.obs[pert_col].astype(str) == CONTROL_LABEL
    if not mask.any():
        raise ValueError(f"real 裡沒有 {CONTROL_LABEL} 細胞, 無法計分")

    ctrl = real[mask.to_numpy()].copy()
    ctrl.obs_names = [f"attached_ctrl_{i}" for i in range(ctrl.n_obs)]
    merged = ad.concat([pred, ctrl], join="outer", index_unique=None)
    merged.var = pred.var.copy()
    return merged


def baseline_reference(real: ad.AnnData, config: EvalConfig | None = None):
    """算出「對每個擾動都預測 context 平均譜」的那條基準線, 也就是官方的 0 分點。

    很慢 (小規模 mock 約 40 秒), 而且**同一份 ground truth 只需要算一次** ——
    把回傳值傳給 `evaluate(..., baseline=...)` 重複使用。
    """
    cfg = config if config is not None else official_config()
    return build_generic_baseline(real, config=cfg)


@dataclass
class EvalResult:
    """一次評估的完整結果。"""

    per_pert: pl.DataFrame
    """長格式 (perturbation, metric, value) —— 錯誤分析的主要素材。"""

    aggregate: pl.DataFrame
    """每個指標在整個 panel 上的聚合值（原始尺度）。"""

    scored: pl.DataFrame | None = None
    """相對 baseline 的分數, 與排行榜同尺度。需要傳入 `baseline`。"""

    context: str | None = None
    model: str | None = None
    meta: dict[str, object] = field(default_factory=dict)

    @property
    def overall(self) -> float | None:
        """六個指標的未加權平均, 對應排行榜的 Overall。沒有 baseline 就是 None。

        **這是唯一該拿來比較模型的數字。** 六個原始值方向不同、尺度不同,
        用肉眼比較會得出錯誤結論。
        """
        if self.scored is None:
            return None
        row = self.scored.filter(pl.col("metric") == "avg_score")
        return float(row["from_baseline"][0]) if row.height else None

    def scored_metrics(self) -> dict[str, float]:
        """逐指標的 baseline-relative 分數, 用短名。"""
        if self.scored is None:
            return {}
        vals = dict(zip(self.scored["metric"], self.scored["from_baseline"], strict=True))
        return {
            short: float(vals[full]) for full, short in METRIC_SHORT_NAMES.items() if full in vals
        }

    def short(self) -> dict[str, float]:
        """六個計分指標的聚合值, 用短名。缺的指標不會出現在結果裡。"""
        # aggregate_metrics 的欄位是 metric / mean / agg —— 值在 "mean", "agg" 是方法名
        col = "mean" if "mean" in self.aggregate.columns else "value"
        rows = dict(zip(self.aggregate["metric"], self.aggregate[col], strict=True))
        return {
            short: float(rows[full]) for full, short in METRIC_SHORT_NAMES.items() if full in rows
        }

    def worst(self, metric: str, n: int = 15) -> pl.DataFrame:
        """某個指標上表現最差的 n 個擾動。metric 可用短名或完整名。"""
        full = next((f for f, s in METRIC_SHORT_NAMES.items() if s == metric), metric)
        return (
            self.per_pert.filter(pl.col("metric") == full).sort("value", descending=False).head(n)
        )


def evaluate(
    pred: ad.AnnData | Path,
    real: ad.AnnData | Path,
    *,
    context: str | None = None,
    model: str | None = None,
    config: EvalConfig | None = None,
    auto_attach_controls: bool = True,
    baseline: object | None = None,
) -> EvalResult:
    """用官方 vcc2026 profile 評估一次預測。

    傳入 `baseline`（來自 `baseline_reference()`）就會一併算出
    **與排行榜同尺度**的分數與 `overall` —— 那是唯一該拿來比較模型的數字。
    """
    cfg = config if config is not None else official_config()
    pred_ad = ad.read_h5ad(pred) if isinstance(pred, Path) else pred
    real_ad = ad.read_h5ad(real) if isinstance(real, Path) else real

    if auto_attach_controls:
        pred_ad = attach_controls(pred_ad, real_ad, pert_col=cfg.pert_col)

    per_pert = compute_metrics(pred_ad, real_ad, config=cfg)
    scored = None
    if baseline is not None:
        scored = score_metrics(aggregate_metrics_wide(per_pert), baseline.agg)  # type: ignore[attr-defined]
    return EvalResult(
        per_pert=per_pert,
        aggregate=aggregate_metrics(per_pert),
        scored=scored,
        context=context,
        model=model,
        meta={
            "n_pred_cells": int(pred_ad.n_obs),
            "n_real_cells": int(real_ad.n_obs),
            "preset": PRESET,
            "pert_col": cfg.pert_col,
        },
    )


def compare(results: list[EvalResult], *, scaled: bool = True) -> pl.DataFrame:
    """多個實驗並排比較。輸出可直接貼進 PR。

    有 baseline 時預設輸出**與排行榜同尺度**的分數並附上 `overall`;
    `scaled=False` 則輸出原始指標值。
    """
    rows = []
    for r in results:
        row: dict[str, object] = {"model": r.model or "?"}
        use_scaled = scaled and r.scored is not None
        if use_scaled:
            row["overall"] = r.overall
            row.update(r.scored_metrics())
        else:
            row["context"] = r.context or "?"
            row.update(r.short())
        rows.append(row)
    return pl.DataFrame(rows)


def sparsity_report(pred: ad.AnnData) -> dict[str, float]:
    """提交前的體積檢查 —— 官方擋的是 stored entries 不是檔案大小。"""
    if pred.X is None:
        raise ValueError("AnnData.X 是 None")
    X = sparse.csr_matrix(pred.X)
    stored = X.nnz
    lib = np.asarray(X.sum(axis=1)).ravel()
    return {
        "stored_entries": float(stored),
        "per_cell": float(stored / pred.n_obs),
        "max_library_size": float(lib.max()),
        "median_library_size": float(np.median(lib)),
    }
