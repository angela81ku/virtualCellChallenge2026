#!/usr/bin/env python3
"""Generate a complete submission file (three contexts, 360,000 x 18,533).

    uv run python scripts/30_make_submission.py --model control_sample
    uv run python scripts/30_make_submission.py --model mean --contexts A

Produces submissions/<model>.h5ad, then package and check it with the official CLI:

    vcc prep submissions/<model>.h5ad -g data/controls/gene_names.csv \
        --perts data/controls/pert_counts.csv --dry-run

Memory: generated context by context and written block by block, so the peak is about one
context's basal (~2 GB), not the 17 GB of the whole submission.
"""

from __future__ import annotations

import argparse
import functools
import time
from pathlib import Path

import scanpy as sc

from vcc.contracts import (
    CELLS_PER_PERT,
    VAL_CONTEXTS,
    GeneSpace,
    PredictionRequest,
    load_target_genes,
    validate_prediction,
)
from vcc.data.delta_table import build_delta_table
from vcc.models.baselines import ControlSampleModel, MeanBaseline
from vcc.models.delta_lookup import DeltaLookupModel
from vcc.submit.package import SubmissionWriter, check_caps, context_label

MODELS = {
    "control_sample": ControlSampleModel,
    "mean": MeanBaseline,
    "delta_lookup": DeltaLookupModel,
}

# This takes ten-odd minutes. When not on a tty Python buffers stdout, so all the progress sits in
# the buffer and you cannot tell whether it is still running or stuck.
print = functools.partial(print, flush=True)  # noqa: A001


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=sorted(MODELS), default="control_sample")
    ap.add_argument("--data-dir", type=Path, default=Path("data/controls"))
    ap.add_argument("--out-dir", type=Path, default=Path("submissions"))
    ap.add_argument("--contexts", default=",".join(VAL_CONTEXTS))
    ap.add_argument("--cells-per-pert", type=int, default=CELLS_PER_PERT)
    ap.add_argument(
        "--perts",
        type=Path,
        help="target list CSV. **Always specify this in the final phase** -- the "
        "default is the validation phase's 300",
    )
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument(
        "--delta-source",
        type=Path,
        help="pseudo-bulk for delta_lookup (e.g. Replogle K562 gwps)",
    )
    ap.add_argument("--shrinkage", type=float, default=1.0)
    args = ap.parse_args()

    contexts = [c.strip() for c in args.contexts.split(",") if c.strip()]
    gene_space = GeneSpace.official()
    # **The final phase's 300 targets differ from the validation phase's** (measured 2026-11-05:
    # only 129 overlap).
    # load_target_genes() defaults to data/reference/pert_counts.csv, which is the validation
    # phase's.
    # Without --perts you generate predictions against the old list and vcc prep rejects them.
    targets = load_target_genes(args.perts) if args.perts else load_target_genes()
    if args.model == "delta_lookup":
        if args.delta_source is None:
            raise SystemExit("delta_lookup needs --delta-source pointing at a pseudo-bulk file")
        print(f"building the delta lookup table: {args.delta_source}")
        table = build_delta_table(args.delta_source, gene_space)
        cov = table.coverage(targets)
        print(
            f"  {len(table):,} perts | targets {cov['targets_covered']}/{cov['targets_total']}"
            f" ({cov['target_fraction']:.0%}) | gene coverage {cov['genes_covered']:,}"
            f"/{cov['genes_total']:,} ({cov['gene_fraction']:.0%})"
        )
        model = DeltaLookupModel(table, shrinkage=args.shrinkage, seed=args.seed)
    else:
        model = MODELS[args.model](seed=args.seed)
    model.fit([])

    out = args.out_dir / f"{args.model}.h5ad"
    print(
        f"model {model.name} | contexts {contexts} | {len(targets)} targets "
        f"× {args.cells_per_pert} cells"
    )

    started = time.time()
    with SubmissionWriter(out, gene_space) as writer:
        for name in contexts:
            t = time.time()
            basal = sc.read_h5ad(args.data_dir / f"context_{name}.h5ad")

            # Read the context label from the control file, never type the string -- swapping labels
            # is
            # the most expensive mistake here, and the score will not tell you it happened
            label = context_label(basal)
            if label != name:
                raise ValueError(f"context_{name}.h5ad is labelled {label!r}")

            request = PredictionRequest(
                context=label,
                basal=basal,
                targets=targets,
                gene_space=gene_space,
                n_cells_per_target={t_: args.cells_per_pert for t_ in targets},
            )
            pred = model.predict(request)
            validate_prediction(pred, request)
            writer.add(pred, context=label)
            print(f"  {label}: {pred.n_obs:,} cells  {time.time() - t:.0f}s")
            del basal, pred

    stats = writer.stats
    print(f"\n{out}  {stats['file_mb']:,.0f} MB  ({time.time() - started:.0f}s)")
    print(f"  cells          {stats['n_obs']:,.0f}  (cap 400,000)")
    print(f"  stored entries {stats['stored_entries']:,.0f}  (cap 4,750,000,000)")
    print(f"  per cell       {stats['per_cell']:,.0f}  (cap about 13,200)")
    print(f"  max library    {stats['max_library_size']:,.0f}  (cap 1,000,000)")

    problems = check_caps(stats)
    if problems:
        print("\n✗ over the official caps:")
        for p in problems:
            print(f"    {p}")
        return 1
    print("\n✓ all within the caps. Next step:")
    print(
        f"    vcc prep {out} -g {args.data_dir}/gene_names.csv "
        f"--perts {args.data_dir}/pert_counts.csv --dry-run"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
