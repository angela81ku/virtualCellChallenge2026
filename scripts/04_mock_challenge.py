#!/usr/bin/env python3
"""Local mock challenge: train on K562 -> test on RPE1.

An exact replica of the official zero-shot setup --
RPE1 hands over only its control cells as basal, and the perturbed cells are kept as the answer.

This is the only way to compare models **without spending leaderboard quota**, and it is
the project's whole iteration loop.

    uv run python scripts/04_mock_challenge.py --n-targets 40

Memory: RPE1 single-cell is 8.7 GB. Using backed mode we read only the rows we need, so the
peak is roughly the size of the subset rather than the whole file.
"""

from __future__ import annotations

import argparse
import gc
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
from scipy import sparse

from vcc.contracts import CONTROL_LABEL, PERT_COL, GeneSpace, PredictionRequest
from vcc.data.delta_table import build_delta_table, merge_delta_tables, perturbation_symbol
from vcc.data.transfer_confidence import build_gene_confidence
from vcc.eval.harness import baseline_reference, compare, evaluate
from vcc.models.baselines import ControlSampleModel
from vcc.models.delta_lookup import DeltaLookupModel


def find_pert_column(obs: pd.DataFrame) -> str:
    """Replogle single-cell files name the perturbation column differently across versions; try
    each.
    """
    for cand in ("gene", "gene_transcript", "perturbation", "target_gene", "guide_identity"):
        if cand in obs.columns:
            return cand
    raise ValueError(f"no perturbation column found; obs has: {list(obs.columns)}")


def build_mock(
    path: Path,
    gene_space: GeneSpace,
    known: set[str],
    *,
    n_targets: int,
    cells_per_target: int,
    n_control: int,
    seed: int,
    targets: list[str] | None = None,
) -> tuple[PredictionRequest, ad.AnnData]:
    """Build (prediction request, ground truth) from a holdout single-cell file.

    When `targets` is given, that list is used instead of sampling -- for experiments that need to
    control the panel composition (e.g. `06_tf_subset_scores.py` matching the official
    panel's 21% TFs).
    `n_targets` is ignored when targets is given.
    """
    rng = np.random.default_rng(seed)
    backed = ad.read_h5ad(path, backed="r")
    col = find_pert_column(backed.obs)
    print(f"  perturbation column: {col!r}   {backed.n_obs:,} cells x {backed.n_vars:,} genes")

    # Perturbation symbols must map back to **the official gene space's original casing**.
    # Upper-casing
    # everything makes names like C16orf86 fail to match at scoring time, so the scorer never
    # excludes
    # the perturbed gene's own row -- which the organisers warn **inflates the score**.
    canonical = {g.upper(): g for g in gene_space.genes}
    labels = backed.obs[col].astype(str)
    sym = labels.map(
        lambda x: canonical.get(
            (perturbation_symbol(x) or x).upper(), (perturbation_symbol(x) or x).upper()
        )
    )
    is_ctrl = labels.str.lower().str.contains("non-targeting|control", regex=True)

    # Keep only perturbations that are in the K562 lookup table and have enough cells -- otherwise
    # the task cannot distinguish "the model cannot do it" from "the answer has no signal"
    counts = sym[~is_ctrl].value_counts()
    usable = [s for s in counts.index if s in known and counts[s] >= cells_per_target]
    if targets is not None:
        missing = sorted(set(targets) - set(usable))
        if missing:
            raise ValueError(
                f"{len(missing)} of the given targets are unavailable, e.g. {missing[:5]}"
            )
        chosen = sorted(targets)
        n_targets = len(chosen)
    else:
        if len(usable) < n_targets:
            raise ValueError(f"only {len(usable)} usable perturbations, fewer than {n_targets}")
        chosen = sorted(rng.choice(usable, n_targets, replace=False))

    # Read only the rows we need into memory
    rows, out_labels = [], []
    for t in chosen:
        idx = np.flatnonzero((sym == t).to_numpy() & ~is_ctrl.to_numpy())
        idx = rng.choice(idx, cells_per_target, replace=False)
        rows.append(np.sort(idx))
        out_labels.extend([t] * cells_per_target)

    ctrl_idx = np.flatnonzero(is_ctrl.to_numpy())
    n_ctrl = min(n_control, len(ctrl_idx))
    ctrl_idx = np.sort(rng.choice(ctrl_idx, n_ctrl, replace=False))
    rows.append(ctrl_idx)
    out_labels.extend([CONTROL_LABEL] * n_ctrl)

    take = np.concatenate(rows)
    print(f"  took {len(take):,} cells ({n_targets} perts x {cells_per_target} + {n_ctrl} ctrl)")
    sub = backed[take].to_memory()
    del backed
    gc.collect()

    # Align to the official gene space: fill what we have, pad the rest with 0
    src = [str(g).upper() for g in sub.var.get("gene_name", sub.var_names)]
    pos = {g.upper(): i for i, g in enumerate(gene_space.genes)}
    pairs = [(i, pos[g]) for i, g in enumerate(src) if g in pos]
    si = np.asarray([i for i, _ in pairs])
    di = np.asarray([j for _, j in pairs])
    print(f"  gene alignment: {len(pairs):,}/{len(gene_space):,}")

    X = sparse.csr_matrix(sub.X)[:, si]
    aligned = sparse.csr_matrix((X.shape[0], len(gene_space)), dtype=np.float32)
    aligned[:, di] = X
    aligned = aligned.tocsr()
    aligned.eliminate_zeros()

    obs = pd.DataFrame(
        {PERT_COL: pd.Categorical(out_labels)},
        index=[f"rpe1_{i:06d}" for i in range(aligned.shape[0])],
    )
    truth = ad.AnnData(aligned, obs=obs, var=pd.DataFrame(index=list(gene_space.genes)))
    del sub, X
    gc.collect()

    basal = truth[np.asarray(out_labels) == CONTROL_LABEL].copy()
    request = PredictionRequest(
        context=path.stem,
        basal=basal,
        targets=list(chosen),
        gene_space=gene_space,
        n_cells_per_target={t: cells_per_target for t in chosen},
    )
    return request, truth


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--holdout",
        "--rpe1",
        dest="holdout",
        type=Path,
        default=Path("data/public/rpe1_raw_singlecell.h5ad"),
        help="single-cell data to treat as the 'unseen cell line'",
    )
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument(
        "--no-expand-coverage",
        action="store_true",
        help="when merging, pin gene coverage to the first source -- take the gain in "
        "direction without the added coverage",
    )
    ap.add_argument(
        "--extra-source",
        type=Path,
        nargs="+",
        default=[],
        help="an extra pseudo-bulk source, averaged **per gene** with --k562 "
        "(see merge_delta_tables)",
    )
    ap.add_argument("--n-targets", type=int, default=40)
    ap.add_argument("--cells-per-target", type=int, default=150)
    ap.add_argument("--n-control", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument(
        "--shrinkage",
        type=float,
        nargs="+",
        default=[1.0],
        help="delta scaling coefficient; pass several to sweep",
    )
    ap.add_argument(
        "--min-abs-log2fc",
        type=float,
        nargs="+",
        default=[],
        help="weak-effect floor values to sweep. log2FC below the threshold is "
        "treated as 1.0 (no change)",
    )
    ap.add_argument(
        "--stochastic-rounding",
        action="store_true",
        help="also run a delta_lookup with stochastic rounding, side by side with the rint version",
    )
    ap.add_argument(
        "--skip-control-sample",
        action="store_true",
        help="skip the control_sample baseline, saving one evaluation",
    )
    ap.add_argument(
        "--confidence-source",
        type=Path,
        help="a second cell line's pseudo-bulk, used to compute per-gene transfer confidence",
    )
    ap.add_argument(
        "--confidence-power",
        type=float,
        nargs="+",
        default=[1.0],
        help="sharpness of the confidence weights; pass several to sweep",
    )
    args = ap.parse_args()

    gene_space = GeneSpace.official()

    print("building the delta lookup table")
    t = time.time()
    tables = [build_delta_table(args.k562, gene_space)]
    print(
        f"  {args.k562.name}: {len(tables[0]):,} perturbations / "
        f"{int(tables[0].covered_genes.sum()):,} genes"
    )
    for extra in args.extra_source:
        tables.append(build_delta_table(extra, gene_space))
        print(
            f"  {extra.name}: {len(tables[-1]):,} perturbations / "
            f"{int(tables[-1].covered_genes.sum()):,} genes"
        )
    table = merge_delta_tables(tables, expand_coverage=not args.no_expand_coverage)
    if len(tables) > 1:
        print(f"  after merging: {len(table):,} perts / {int(table.covered_genes.sum()):,} genes")
    print(f"  {time.time() - t:.1f}s")

    print("\nbuilding the task from RPE1 single-cell")
    # **The panel must use the first source's perturbation set.** build_mock samples the panel from
    # "perturbations present in the table", and the merged table has more of them -- using
    # set(table.log2fc) directly would give "K562 only" and "K562+CD4" **different panels**, mixing
    # a change in panel composition into the difference. The first A/B round on 2026-09-20 hit this.
    request, truth = build_mock(
        args.holdout,
        gene_space,
        set(tables[0].log2fc),
        n_targets=args.n_targets,
        cells_per_target=args.cells_per_target,
        n_control=args.n_control,
        seed=args.seed,
    )

    print("\ncomputing the baseline reference (the official 0 point, about 40 s, computed once)")
    t = time.time()
    base = baseline_reference(truth)
    print(f"  done in {time.time() - t:.0f}s")

    models: list = [] if args.skip_control_sample else [ControlSampleModel(seed=args.seed)]
    for sh in args.shrinkage:
        m = DeltaLookupModel(table, shrinkage=sh, seed=args.seed)
        m.name = f"delta_lookup(λ={sh:g})"
        models.append(m)

    for lo in args.min_abs_log2fc:
        m = DeltaLookupModel(table, min_abs_log2fc=lo, seed=args.seed)
        m.name = f"delta(min|lfc|={lo:g})"
        models.append(m)

    if args.stochastic_rounding:
        # Same seed, and rounding uses an independent RNG -- so it draws exactly the same cells as
        # the lambda=1 version above. The only difference between them is the rounding method.
        m = DeltaLookupModel(table, stochastic_rounding=True, seed=args.seed)
        m.name = "delta+stochastic_rounding"
        models.append(m)

    if args.confidence_source is not None:
        print(f"\ncomputing transfer confidence: {args.k562.name} x {args.confidence_source.name}")
        for power in args.confidence_power:
            conf = build_gene_confidence(args.k562, args.confidence_source, gene_space, power=power)
            info = conf.summary()
            print(
                f"  power={power:g}  shared perturbations {info['n_shared_perturbations']:.0f}"
                f" | estimated {info['genes_estimated']:.0f} genes"
                f" | median r {info['median_r']:+.3f}"
                f" | median weight {info['median_weight']:.3f}"
            )
            m = DeltaLookupModel(table, gene_weights=conf.weight, seed=args.seed)
            m.name = f"delta+conf(p={power:g})"
            models.append(m)
    results = []
    for m in models:
        m.fit([])
        t = time.time()
        pred = m.predict(request)
        dt_p = time.time() - t
        t = time.time()
        res = evaluate(pred, truth, context=request.context, model=m.name, baseline=base)
        results.append(res)
        ov = res.overall
        print(
            f"\n{m.name}: predict {dt_p:.1f}s / evaluate {time.time() - t:.0f}s   overall {ov:+.4f}"
            if ov is not None
            else ""
        )
        for k, v in res.scored_metrics().items():
            print(f"    {k:6s} {v:+.4f}")
        del pred
        gc.collect()

    print("\n=== side by side (baseline-relative, on the leaderboard's scale) ===")
    with pl.Config(tbl_width_chars=150, tbl_cols=-1):
        print(compare(results).sort("overall", descending=True))
    print("\n=== raw metric values (for diagnostics) ===")
    with pl.Config(tbl_width_chars=150, tbl_cols=-1):
        print(compare(results, scaled=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
