#!/usr/bin/env python3
"""Is there any headroom left for the current model on TF targets?

On 2026-09-17 we measured that TF perturbations transfer across cell lines significantly worse
than non-TFs (median r 0.041 vs 0.099, `scripts/05_tf_transfer.py`). The next question is:
**should the model use different parameters for TFs?**

In a delta lookup table, the only way to express "less confidence in this perturbation" is to
shrink its log2FC. And uniform shrinkage has already been swept -- the smaller lambda, the
monotonically worse pds/nmae/fid/reach (`docs/decisions.md`). So ask a more basic question first:

    what does the current model score on those 62 TFs?

  - already ~0 or negative -> no headroom; shrinking only makes it more negative, this route is
  closed
  - unexpectedly decent     -> the reasoning above is flawed and worth revisiting

The method is to split the per-perturbation metrics into TF / non-TF and reference-scale each
side **separately** against the same baseline, giving subset scores on the leaderboard's scale.

    uv run python scripts/06_tf_subset_scores.py \
        --holdout /data/public/rpe1_raw_singlecell.h5ad

⚠️ Needs a single-cell holdout (8-15 GB) and about 32 GB of RAM -- run it on the cloud
machine, not locally.

⚠️ `pds` is a within-panel ranking, and the per-perturbation values are computed **against the
    full panel**. The subset aggregate here is a conditional mean over those rows, not a
    recomputation with a TF-only panel -- the latter answers a different question ("how hard is
    it among TFs only"), and we want the former.
"""

from __future__ import annotations

import argparse
import gc
import sys
import time
from importlib import import_module
from pathlib import Path

import anndata as ad
import numpy as np
import polars as pl
from cell_eval2 import aggregate_metrics_wide, score_metrics

from vcc.contracts import GeneSpace
from vcc.data.delta_table import build_delta_table, perturbation_symbol
from vcc.data.gene_classes import composition, is_transcription_factor
from vcc.eval.harness import METRIC_SHORT_NAMES, baseline_reference, evaluate
from vcc.models.delta_lookup import DeltaLookupModel

# build_mock lives in 04. If a third script needs it, it should move into src/vcc/eval/; with two,
# borrow it.
sys.path.insert(0, str(Path(__file__).parent))
build_mock = import_module("04_mock_challenge").build_mock


def build_panel(
    path: Path,
    gene_space: GeneSpace,
    known: set[str],
    *,
    cells_per_target: int,
    tf_fraction: float,
    rng: np.random.Generator,
) -> list[str]:
    """Pick a panel: **every TF**, plus non-TFs sampled to a given proportion.

    Why not a random panel: TFs are only 1.5% of the holdout's usable perturbations, so sampling
    200 at random yields 3 TFs -- no statistical power.

    Why not a balanced 50/50: `pds` is a **within-panel ranking**, so panel composition changes the
    difficulty. TFs are 20.7% of the official 300 targets, so match about 21% here too -- giving the
    TF rows the same competitive structure as the real challenge.
    """
    backed = ad.read_h5ad(path, backed="r")
    col = next(
        (c for c in ("gene", "gene_transcript", "perturbation", "target_gene") if c in backed.obs),
        backed.obs.columns[0],
    )
    canonical = {g.upper(): g for g in gene_space.genes}
    labels = backed.obs[col].astype(str)
    sym = labels.map(
        lambda x: canonical.get(
            (perturbation_symbol(x) or x).upper(), (perturbation_symbol(x) or x).upper()
        )
    )
    is_ctrl = labels.str.lower().str.contains("non-targeting|control", regex=True)
    counts = sym[~is_ctrl].value_counts()
    usable = [s for s in counts.index if s in known and counts[s] >= cells_per_target]
    del backed

    tf = sorted(s for s in usable if is_transcription_factor(s))
    non_tf = sorted(s for s in usable if not is_transcription_factor(s))
    if not tf:
        raise ValueError("this holdout has no TFs at all; pick another one")

    # n_tf / (n_tf + n_non) = tf_fraction  ->  n_non = n_tf * (1/f - 1)
    n_non = min(len(non_tf), round(len(tf) * (1.0 / tf_fraction - 1.0)))
    picked_non = sorted(rng.choice(non_tf, n_non, replace=False).tolist())
    panel = sorted(tf + picked_non)
    print(f"  usable perturbations {len(usable):,}  (TF {len(tf)} / non-TF {len(non_tf):,})")
    print(f"  panel of {len(panel)}: TF {len(tf)} ({len(tf) / len(panel):.1%}) + non-TF {n_non}")
    return panel


def pert_column(frame: pl.DataFrame) -> str:
    """Name of the perturbation column in the per-perturbation table. It varies across cell-eval2
    versions; try each.
    """
    for cand in ("target", "target_gene", "perturbation", "pert"):
        if cand in frame.columns:
            return cand
    raise ValueError(f"no perturbation column found; available: {frame.columns}")


def subset_scores(
    user: pl.DataFrame, base: pl.DataFrame, keep: set[str], col: str
) -> dict[str, float]:
    """Restrict both sides to the perturbations in `keep`, then compute reference-scaled scores.

    The baseline must be re-aggregated over **the same subset** -- dividing the subset's user values
    by a full-panel baseline mismatches the denominator and the number means nothing.
    """
    u = user.filter(pl.col(col).is_in(list(keep)))
    b = base.filter(pl.col(col).is_in(list(keep)))
    if u.height == 0 or b.height == 0:
        return {}
    scored = score_metrics(aggregate_metrics_wide(u), aggregate_metrics_wide(b))
    vals = dict(zip(scored["metric"], scored["from_baseline"], strict=True))
    out = {short: float(vals[full]) for full, short in METRIC_SHORT_NAMES.items() if full in vals}
    if "avg_score" in vals:
        out["overall"] = float(vals["avg_score"])
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--holdout",
        type=Path,
        required=True,
        help="single-cell data to treat as the 'unseen cell line' (H1 hESC or RPE1)",
    )
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument(
        "--tf-fraction",
        type=float,
        default=0.21,
        help="proportion of TFs in the panel. Defaults to the official 300 targets' 20.7%%",
    )
    ap.add_argument("--cells-per-target", type=int, default=150)
    ap.add_argument("--n-control", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    gene_space = GeneSpace.official()

    print("building the K562 delta lookup table")
    t = time.time()
    table = build_delta_table(args.k562, gene_space)
    print(f"  {len(table):,} perturbations  {time.time() - t:.1f}s")

    print(f"\npicking a panel from {args.holdout.name}")
    panel = build_panel(
        args.holdout,
        gene_space,
        set(table.log2fc),
        cells_per_target=args.cells_per_target,
        tf_fraction=args.tf_fraction,
        rng=np.random.default_rng(args.seed),
    )

    print("\nbuilding the task")
    request, truth = build_mock(
        args.holdout,
        gene_space,
        set(table.log2fc),
        n_targets=len(panel),
        cells_per_target=args.cells_per_target,
        n_control=args.n_control,
        seed=args.seed,
        targets=panel,
    )

    print("\ncomputing the baseline reference (the official 0 point)")
    t = time.time()
    base = baseline_reference(truth)
    print(f"  done in {time.time() - t:.0f}s")

    model = DeltaLookupModel(table, shrinkage=1.0, seed=args.seed)
    model.name = "delta_lookup(λ=1)"
    model.fit([])
    pred = model.predict(request)
    res = evaluate(pred, truth, context=request.context, model=model.name, baseline=base)
    del pred
    gc.collect()

    col = pert_column(res.per_pert)
    base_pert = base.results
    base_col = pert_column(base_pert)
    if base_col != col:
        base_pert = base_pert.rename({base_col: col})

    targets = [str(x) for x in res.per_pert[col].unique().to_list()]
    comp = composition(targets)
    tf = {t for t in targets if is_transcription_factor(t)}
    non_tf = set(targets) - tf
    print(f"\ntask has {comp['total']} targets: TF {len(tf)} / non-TF {len(non_tf)}")
    if len(tf) < 15:
        print("⚠️ too few TFs, the subset scores are untrustworthy. Raise --n-targets and re-run")

    rows = []
    for name, keep in (("all", set(targets)), ("TF", tf), ("non-TF", non_tf)):
        s = subset_scores(res.per_pert, base_pert, keep, col)
        if s:
            rows.append({"subset": name, "n": len(keep), **s})

    order = ["subset", "n", "overall", *METRIC_SHORT_NAMES.values()]
    out = pl.DataFrame(rows).select([c for c in order if c in rows[0]])
    print("\n" + str(out))
    print(
        "\nreading: if the TFs' overall is already ~0 or negative -> there is no headroom,\n"
        "      and shrinking TFs only makes it more negative "
        "(magnitude is not where the points go, direction is)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
