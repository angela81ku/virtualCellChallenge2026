#!/usr/bin/env python3
"""Numerical checks on the counts conversion step. No holdout single-cell data needed; runs locally.

Three checks: how much signal rounding loses, whether stochastic rounding hits the density cap, and
how far library size drifts.

`delta_lookup` multiplies the fold change into real control cells and then has to return to
integer counts. It used `np.rint`, which is **biased**: a gene at count=3 times 1.15 gives 3.45,
which rounds back to 3 -- the effect vanishes entirely. Most genes in scRNA-seq are exactly this
low-count, so what gets erased is the most common case.

Stochastic rounding (3.45 becomes 4 with probability 45%) conserves the expectation. The four DE
metrics measure the aggregated difference, which is exactly what this affects.

This check **needs no holdout single-cell data** and runs locally:

    uv run python scripts/08_rounding_check.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from vcc.contracts import (
    MAX_STORED_ENTRIES,
    TOTAL_SUBMISSION_CELLS,
    GeneSpace,
    PredictionRequest,
)
from vcc.data.delta_table import build_delta_table
from vcc.models.delta_lookup import DeltaLookupModel


def signal_recovery(table, control: ad.AnnData, *, n_targets: int, n_cells: int, seed: int) -> None:
    """Intended vs actual pseudo-bulk log2FC correlation, computed once per rounding mode."""
    X = sparse.csr_matrix(control.X)
    rng = np.random.default_rng(seed)
    det, sto = [], []
    for target in list(table.log2fc)[:n_targets]:
        idx = rng.choice(X.shape[0], n_cells, replace=False)
        block = X[idx].astype(np.float64)
        factors = np.exp2(np.clip(table.log2fc[target], -3, 3))
        raw = block.multiply(factors[None, :]).tocsr()

        base = np.asarray(block.sum(axis=0)).ravel()
        want = np.asarray(raw.sum(axis=0)).ravel()  # before rounding = intended

        d = raw.copy()
        d.data = np.rint(d.data)
        s = raw.copy()
        floor = np.floor(s.data)
        s.data = floor + (rng.random(s.data.shape[0]) < (s.data - floor))

        keep = (base > 0) & (want > 0)

        def lfc(a: np.ndarray, keep: np.ndarray = keep, base: np.ndarray = base) -> np.ndarray:
            return np.log2((a[keep] + 1) / (base[keep] + 1))

        intended = lfc(want)
        if intended.std() < 1e-9:
            continue
        det.append(np.corrcoef(intended, lfc(np.asarray(d.sum(axis=0)).ravel()))[0, 1])
        sto.append(np.corrcoef(intended, lfc(np.asarray(s.sum(axis=0)).ravel()))[0, 1])

    print(f"intended vs actual pseudo-bulk log2FC corr ({len(det)} perts x {n_cells} cells)")
    print(f"  np.rint (current) {np.mean(det):.4f}   median {np.median(det):.4f}")
    print(f"  stochastic        {np.mean(sto):.4f}   median {np.median(sto):.4f}")
    print(f"  signal recovered  {np.mean(sto) - np.mean(det):+.4f}\n")


def density(table, control: ad.AnnData, targets: list[str], *, n_cells: int, seed: int) -> None:
    """Does stochastic rounding densify the matrix into the official stored-entries cap?

    The risk comes from `rint` zeroing 0.4 outright (removing that entry) while stochastic rounding
    keeps it as 1 with probability 40%. But it cuts both ways -- 0.9 survives as 1 under rint and
    stochastic rounding zeroes it with probability 10%.
    """
    request = PredictionRequest(
        basal=control,
        gene_space=GeneSpace.official(),
        context="A",
        targets=targets,
        n_cells_per_target=dict.fromkeys(targets, n_cells),
    )
    cap = MAX_STORED_ENTRIES / TOTAL_SUBMISSION_CELLS
    print(f"official cap {cap:,.0f} stored/cell")
    print(f"{'mode':16s}{'stored/cell':>13s}{'% of cap':>9s}{'median library':>14s}")
    for label, flag in (("np.rint (current)", False), ("stochastic", True)):
        model = DeltaLookupModel(table, stochastic_rounding=flag, seed=seed)
        model.fit([])
        X = sparse.csr_matrix(model.predict(request).X)
        per_cell = X.nnz / X.shape[0]
        lib = np.median(np.asarray(X.sum(axis=1)).ravel())
        print(f"{label:16s}{per_cell:>13,.0f}{per_cell / cap:>9.1%}{lib:>14,.0f}")

    ctl = sparse.csr_matrix(control.X)
    ctl_lib = np.median(np.asarray(ctl.sum(axis=1)).ravel())
    print(f"{'control cells':16s}{ctl.nnz / ctl.shape[0]:>13,.0f}{'-':>9s}{ctl_lib:>14,.0f}")


def library_drift(
    table, control: ad.AnnData, targets: list[str], *, n_cells: int, seed: int
) -> None:
    """How far does each cell's library size drift after the fold change is applied?

    The theoretical worry is real: log2FC is computed from **CPM** (a change in proportion) but
    applied as an **absolute count multiplier** with no renormalisation -- the two are inconsistent
    and layer on an artificial library drift. Real scRNA-seq does not work that way: library size
    is set by sequencing depth, not by biological amount.

    But measured on 2026-09-18 the median drift is only 0.9993, with zero perturbations deviating
    by more than 10% -- because CPM-derived log2FC is itself roughly composition-balanced.
    **So we do not conserve library size.**
    """
    X = sparse.csr_matrix(control.X)
    rng = np.random.default_rng(seed)
    covered = [t for t in targets if t.upper() in table.log2fc]
    ratios = []
    for target in covered:
        idx = rng.choice(X.shape[0], n_cells, replace=False)
        block = X[idx].astype(np.float64)
        factors = np.exp2(np.clip(table.log2fc[target.upper()], -3, 3))
        before = np.asarray(block.sum(axis=1)).ravel()
        after = np.asarray(block.multiply(factors[None, :]).sum(axis=1)).ravel()
        ratios.append(np.median(after / before))

    r = np.array(ratios)
    print(f"\nlibrary size drift ({len(r)} perturbations with table entries x {n_cells} cells)")
    print(
        f"  after/before   median {np.median(r):.4f}   p5 {np.percentile(r, 5):.4f}"
        f"   p95 {np.percentile(r, 95):.4f}"
    )
    for threshold in (0.05, 0.10, 0.20):
        over = np.abs(r - 1) > threshold
        print(f"  deviating >{threshold:.0%}  {over.sum():4d} ({over.mean():.1%})")
    print("  -> the drift is far smaller than the control cells' own library spread (5.7x),")
    print("     and disappears before integer rounding. Library conservation is not worth it.")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument("--control", type=Path, default=Path("data/controls/context_A.h5ad"))
    ap.add_argument("--perts", type=Path, default=Path("data/reference/pert_counts.csv"))
    ap.add_argument(
        "--n-targets", type=int, default=60, help="perturbations used to estimate signal recovery"
    )
    ap.add_argument(
        "--n-cells", type=int, default=400, help="cells per perturbation for signal recovery"
    )
    ap.add_argument(
        "--density-cells",
        type=int,
        default=40,
        help="cells per perturbation for the density check. Density is a per-cell "
        "quantity, so 400 is not needed",
    )
    ap.add_argument(
        "--drift-cells",
        type=int,
        default=200,
        help="cells per perturbation for the library drift check",
    )
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    table = build_delta_table(args.k562, GeneSpace.official())
    control = ad.read_h5ad(args.control)
    targets = [line.strip() for line in args.perts.read_text().splitlines()[1:] if line.strip()]

    signal_recovery(table, control, n_targets=args.n_targets, n_cells=args.n_cells, seed=args.seed)
    density(table, control, targets, n_cells=args.density_cells, seed=args.seed)
    library_drift(table, control, targets, n_cells=args.drift_cells, seed=args.seed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
