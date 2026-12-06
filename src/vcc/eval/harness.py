"""The single evaluation entry point. Both of us run experiments through this so scores compare.

Uses the official `cell-eval2` (the same code Arc scores with online) rather than
reimplementing the six metrics -- a homemade approximation would mislead us at the worst moment.

## Two non-obvious traps (measured 2026-09-14)

1. **The preset's `pert_col` defaults to `"target"`, but challenge submissions use
   `"target_gene"`.**
   Not overriding it raises no error; it just computes a meaningless score.

2. **Local scoring requires the prediction to carry control rows -- even though the submission
   file strictly forbids them.** `cell_eval2.io.validate_pair` requires identical perturbation
   sets on both sides. Arc evidently merges the real controls in just before scoring.
   `attach_controls()` does exactly that.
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

#: Raw metric names from the expanded official profile -> short names of the six scoring metrics.
#: The rest (expr_mse_unbiased / expr_distance_unbiased / expr_real_mass_ratio) are
#: intermediates of mse and are not scored on their own.
METRIC_SHORT_NAMES = {
    "pds_cosine": "pds",
    "expr_mse_unbiased_capped_norm": "mse",
    "de_wilcoxon_lfc_nmae": "nmae",
    "de_wilcoxon_direction_fidelity_yield_raw": "fid",
    "de_wilcoxon_direction_reach_raw": "reach",
    "de_wilcoxon_sig_jaccard": "jac",
}


#: The DE engine. **Pinned explicitly; never 'auto'.**
#:
#: `auto` switches engine depending on whether the machine has CUDA, and the organisers state
#: outright that "DE numbers differ between engines" -- the same model would score differently on
#: a CPU and a GPU machine, making every existing baseline incomparable. Found on 2026-09-19
#: when cell-eval2 blocked us on a GPU machine.
DE_BACKEND: Literal["pdex"] = "pdex"


def official_config(**overrides: object) -> EvalConfig:
    """The official vcc2026 config, with `pert_col` corrected and the DE engine pinned."""
    cfg = EvalConfig.from_preset(PRESET)
    cfg = dataclasses.replace(cfg, de=dataclasses.replace(cfg.de, backend=DE_BACKEND))
    return dataclasses.replace(cfg, pert_col=PERT_COL, **overrides)  # type: ignore[arg-type]


def attach_controls(pred: ad.AnnData, real: ad.AnnData, *, pert_col: str = PERT_COL) -> ad.AnnData:
    """Append real's control cells to pred so both sides have the same perturbation set.

    For **local scoring only**. A submission containing control rows is rejected outright.
    The config is `control_source="real"`, so the control side's values come from real anyway --
    what gets merged in here is the same batch of cells, and does not change the score's definition.
    """
    if CONTROL_LABEL in set(pred.obs[pert_col].astype(str)):
        return pred

    mask = real.obs[pert_col].astype(str) == CONTROL_LABEL
    if not mask.any():
        raise ValueError(f"real has no {CONTROL_LABEL} cells, so it cannot be scored")

    ctrl = real[mask.to_numpy()].copy()
    ctrl.obs_names = [f"attached_ctrl_{i}" for i in range(ctrl.n_obs)]
    merged = ad.concat([pred, ctrl], join="outer", index_unique=None)
    merged.var = pred.var.copy()
    return merged


def baseline_reference(real: ad.AnnData, config: EvalConfig | None = None):
    """Compute the baseline that predicts the context mean profile for every perturbation: the
    official 0 point.

    Slow (about 40 s on a small mock), and **only needs computing once per ground truth** --
    pass the return value to `evaluate(..., baseline=...)` to reuse it.
    """
    cfg = config if config is not None else official_config()
    return build_generic_baseline(real, config=cfg)


@dataclass
class EvalResult:
    """The complete result of one evaluation."""

    per_pert: pl.DataFrame
    """Long format (perturbation, metric, value) -- the main material for error analysis."""

    aggregate: pl.DataFrame
    """Each metric aggregated over the whole panel (raw scale)."""

    scored: pl.DataFrame | None = None
    """Scores relative to the baseline, on the leaderboard's scale. Requires `baseline` to be
    passed.
    """

    context: str | None = None
    model: str | None = None
    meta: dict[str, object] = field(default_factory=dict)

    @property
    def overall(self) -> float | None:
        """The unweighted mean of the six metrics, matching the leaderboard's Overall. None without
        a baseline.

        **This is the only number that should be used to compare models.** The six raw values
        point in different directions and sit on different scales; eyeballing them misleads.
        """
        if self.scored is None:
            return None
        row = self.scored.filter(pl.col("metric") == "avg_score")
        return float(row["from_baseline"][0]) if row.height else None

    def scored_metrics(self) -> dict[str, float]:
        """Per-metric baseline-relative scores, under the short names."""
        if self.scored is None:
            return {}
        vals = dict(zip(self.scored["metric"], self.scored["from_baseline"], strict=True))
        return {
            short: float(vals[full]) for full, short in METRIC_SHORT_NAMES.items() if full in vals
        }

    def short(self) -> dict[str, float]:
        """Aggregated values of the six scoring metrics, under the short names. Missing metrics are
        absent.
        """
        # aggregate_metrics' columns are metric / mean / agg -- the value is in "mean"; "agg" is the
        # method name
        col = "mean" if "mean" in self.aggregate.columns else "value"
        rows = dict(zip(self.aggregate["metric"], self.aggregate[col], strict=True))
        return {
            short: float(rows[full]) for full, short in METRIC_SHORT_NAMES.items() if full in rows
        }

    def worst(self, metric: str, n: int = 15) -> pl.DataFrame:
        """The n worst-performing perturbations on a metric. `metric` takes a short or full name."""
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
    """Evaluate one prediction with the official vcc2026 profile.

    Passing `baseline` (from `baseline_reference()`) also computes the scores **on the
    leaderboard's scale** and `overall` -- the only number that should be used to compare models.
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
    """Compare several experiments side by side. The output can be pasted straight into a PR.

    With a baseline, the default output is on **the leaderboard's scale** plus `overall`;
    `scaled=False` outputs the raw metric values instead.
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
    """Pre-submission size check -- the organisers cap stored entries, not file size."""
    if pred.X is None:
        raise ValueError("AnnData.X is None")
    X = sparse.csr_matrix(pred.X)
    stored = X.nnz
    lib = np.asarray(X.sum(axis=1)).ravel()
    return {
        "stored_entries": float(stored),
        "per_cell": float(stored / pred.n_obs),
        "max_library_size": float(lib.max()),
        "median_library_size": float(np.median(lib)),
    }
