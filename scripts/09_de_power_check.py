#!/usr/bin/env python3
"""Do we call more significant genes than the real data, or fewer?

Motivation: `reach` / `jac` depend on how many genes pass Wilcoxon's significance threshold, and
that depends on the predicted cells' cell-to-cell variation -- less variation = more power = more
genes called. Experiment 3 tried the "more heterogeneous" direction (responder_fraction < 1) and
got monotonically worse, down to -0.130; **the other direction was never tried**.

But before touching the noise we need to know which way to move. `jac` is the Jaccard of the
significant gene sets -- calling too many or too few both hurt. So measure first:

    de_wilcoxon_nsig_counts_pred   how many we call
    de_wilcoxon_nsig_counts_real   how many the real data calls

  - pred < real -> underpowered, lowering noise might help
  - pred > real -> already calling too many, lowering noise makes it worse, route closed
  - pred ~ real -> no headroom

These two metrics are **not in the vcc2026 profile** (which has only 10), so they get added here.
Adding diagnostic metrics does not change the values of the six scoring metrics.

    uv run python scripts/09_de_power_check.py \
        --holdout /data/public/vcc2025_h1_training.h5ad --n-targets 60

⚠️ Needs a single-cell holdout and a large-memory machine.
"""

from __future__ import annotations

import argparse
import sys
from importlib import import_module
from pathlib import Path

import numpy as np
import polars as pl
from cell_eval2 import compute_metrics

from vcc.contracts import GeneSpace
from vcc.data.delta_table import build_delta_table
from vcc.eval.harness import attach_controls, official_config
from vcc.models.delta_lookup import DeltaLookupModel

sys.path.insert(0, str(Path(__file__).parent))
build_mock = import_module("04_mock_challenge").build_mock

#: The profile's 10, plus these two diagnostic counts.
DIAGNOSTIC = ("de_wilcoxon_nsig_counts_pred", "de_wilcoxon_nsig_counts_real")


def summarise(frame: pl.DataFrame, label: str) -> None:
    col = next(c for c in ("target", "target_gene", "perturbation") if c in frame.columns)
    wide = frame.filter(pl.col("metric").is_in(list(DIAGNOSTIC))).pivot(
        values="value", index=col, on="metric"
    )
    pred = wide[DIAGNOSTIC[0]].to_numpy().astype(float)
    real = wide[DIAGNOSTIC[1]].to_numpy().astype(float)
    keep = np.isfinite(pred) & np.isfinite(real)
    pred, real = pred[keep], real[keep]
    ratio = pred / np.clip(real, 1, None)

    print(f"\n── {label} ({len(pred)} perturbations) ──")
    print(
        f"  significant genes called by prediction  median {np.median(pred):8,.0f}   p5-p95 "
        f"{np.percentile(pred, 5):,.0f}-{np.percentile(pred, 95):,.0f}"
    )
    print(
        f"  called by the real data                 median {np.median(real):8,.0f}   p5-p95 "
        f"{np.percentile(real, 5):,.0f}-{np.percentile(real, 95):,.0f}"
    )
    print(f"  pred/real ratio                         median {np.median(ratio):8.3f}")
    print(
        f"    perturbations calling fewer than real  {(ratio < 1).sum():4d} / "
        f"{len(ratio)}  ({(ratio < 1).mean():.0%})"
    )
    if np.median(ratio) < 0.8:
        print("  -> underpowered, **lowering the predicted cells' noise might help**")
    elif np.median(ratio) > 1.25:
        print("  -> already calling too many; lowering noise only makes it worse. Route closed")
    else:
        print("  -> already aligned, no headroom")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--holdout", type=Path, required=True)
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument("--n-targets", type=int, default=60)
    ap.add_argument("--cells-per-target", type=int, default=150)
    ap.add_argument("--n-control", type=int, default=4000)
    ap.add_argument(
        "--min-abs-log2fc",
        type=float,
        nargs="+",
        default=[0.0],
        help="weak-effect floor values to sweep. Aim to bring the pred/real ratio back near 1",
    )
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    gene_space = GeneSpace.official()
    table = build_delta_table(args.k562, gene_space)
    print(f"K562 lookup table: {len(table):,} perturbations")

    request, truth = build_mock(
        args.holdout,
        gene_space,
        set(table.log2fc),
        n_targets=args.n_targets,
        cells_per_target=args.cells_per_target,
        n_control=args.n_control,
        seed=args.seed,
    )

    config = official_config(metrics=list(DIAGNOSTIC))
    for lo in args.min_abs_log2fc:
        model = DeltaLookupModel(table, min_abs_log2fc=lo, seed=args.seed)
        model.fit([])
        pred = attach_controls(model.predict(request), truth)
        summarise(
            compute_metrics(pred, truth, config=config),
            f"{args.holdout.stem}  min|lfc|={lo:g}",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
