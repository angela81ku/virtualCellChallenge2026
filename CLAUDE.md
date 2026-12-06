# VCC 2026 — project context for Claude

Read this before starting work on any machine, in any session.
**Conversations disappear; this file does not.**

> This repository was originally written in Traditional Chinese and was
> translated to English in full. The Chinese originals are kept in
> [`zh-original/`](zh-original/ABOUT.md) — reference only, and unchanged apart from
> the redactions that folder's ABOUT.md lists.

## What this is

Arc Institute [Virtual Cell Challenge 2026](https://virtualcellchallenge.org/).
A two-person team, seven weeks. **Engineering discipline and readability matter
as much as the score does**: a result nobody can follow is worth less than a
smaller result that is diagnosed all the way down.

- 2026-08-20 validation set released (contexts A/B/C) — downloaded
- **2026-10-22 final test set released (D/E/F) — the final ranking only looks at this**
- 2026-11-05 final submission deadline

## Things never to do

1. **Do not `sorted()` the genes.** The official order is Ensembl annotation
   order (TSPAN6, TNMD, DPM1, …), not alphabetical. The authoritative source is
   `data/reference/gene_names.csv`.
2. **Do not put control cells in the submission file.** Any `non-targeting` row
   → the whole submission is rejected. The downloaded control cells are
   **model input only**.
3. **Do not `log1p` / `normalize_total` the submission matrix.** Scoring happens
   in counts space; `.X` must be non-negative integer raw counts.
4. **Do not touch `data/controls/`.** 631 MB of official raw files: read-only,
   never version controlled.
5. **Do not waste submission quota.** Two per team per day (rolls over at UTC
   midnight).

## Submission spec (verified on the official site's /evaluation page 2026-09-14, not guesswork)

One h5ad covering all three contexts, **360,000 × 18,533**
(300 perturbations × 400 cells × 3 contexts).

- `obs["target_gene"]`: gene symbol (`ADNP`), not the construct id (`ADNP-1`)
- `obs["context"]`: A/B/C (D/E/F in the final phase)
- stored entries ≤ 4,750,000,000 (about 13,194/cell); explicit zeros count too
- per-cell count total ≤ 1,000,000
- **total cell count ≤ 400,000** (the panel is exactly 360,000)
- Generate the submission with `scripts/30_make_submission.py`. **It must stream
  to disk** — roughly 17 GB uncompressed, which will not fit in memory on an
  8 GB machine. Measured: gzip-1 brings it down to 5 GB for only 2.7 minutes more.

### ⚠️ Packaging the submission needs a large-memory machine (measured peak 17.7 GiB)

Measured 2026-09-15. Generating the h5ad is fine (streamed write, peak 0.63 GB),
and `vcc prep --dry-run` passes everything. But when prep actually has to write
the `.vcc`:

    This prediction has 2,086,123,310 stored entries (5,795 per cell);
    packaging it may need about 22 GiB of RAM, more than the ~8 GiB total
    on this machine. `vcc prep` may be killed by the OS with no error message.

`vcc prep` has no streaming or low-memory mode (nothing in `--help`).

**Do not work around this by lowering density.** Fitting into 8 GB would mean
cutting expressed genes per cell from 5,795 to about 1,580 — that is not a
modelling choice, it is crippling the prediction (it would look like a third of
the sequencing depth). The official density ceiling is 13,200/cell, which means
Arc expects submissions to be exactly this dense.

**Verified working on AWS `r6i.2xlarge` (61 GB RAM) on 2026-09-16:**

| | dry-run | real packaging |
|---|---|---|
| Peak RSS | 17.7 GiB | **17.7 GiB** |
| Wall time | 1:16 | **2:46** |
| Output | — | `.vcc`, 3.1 GB |

The official warning estimated 22 GiB; the real figure is 17.7 GiB — **still 3.5×
what is available on the Mac (about 5 GiB)**.

The whole pipeline on EC2: 631 MB download in 4 s / submission generated in 4:24 /
prep in 2:46. The same seed produces a bit-identical h5ad on the Mac and on EC2
(both 4,953 MB, 2,086,123,310 stored entries).

→ For environment setup see [`docs/aws_setup.md`](docs/aws_setup.md).

### The most expensive possible mistake: swapping the context labels

Straight from the official CLI guide — the label decides which held-out dataset a
cell is compared against, and getting it wrong means "every metric degrades
towards random, **which looks like a weak model rather than a bug**". On top of
that, `vcc prep` can verify that all three contexts are present but **cannot
detect that A and B have been swapped**.

→ Always read the context out of the control file with
`submit.package.context_label(control)`. Never type the string yourself. The
final phase is D/E/F; do not carry A/B/C over to it.

### CLI

The package is called **`vcc-cli`** (`vcc` on PyPI is Varnish Custom Counters,
and installing that one is a real nuisance to undo):

```bash
uv tool install vcc-cli          # the command is still called vcc
vcc login --token-stdin          # API key from portal → Account → Credentials
vcc prep pred.h5ad -g data/controls/gene_names.csv \
    --perts data/controls/pert_counts.csv --dry-run    # validate only, write nothing
vcc submit pred.vcc -m "model v3" --wait
```

`prep`'s `-p` is `--pert-col` (a column name), **not** `--perts` (the perturbation
list) — the two are very easy to confuse. prep fixes gene order automatically,
but blocks every other spec violation.

## Local scoring (`src/vcc/eval/harness.py`)

Use the official `cell-eval2` `vcc2026` preset; do not reimplement the metrics.
Three traps found by measurement:

1. **The preset's `pert_col` defaults to `"target"`; the challenge uses
   `"target_gene"`.** Not overriding it raises no error — it just silently
   computes a meaningless score. Use `official_config()`.
2. **Local scoring requires the prediction to carry control rows — even though
   the submission file strictly forbids them.** `cell_eval2.io.validate_pair`
   requires both sides to have identical perturbation sets. Use
   `attach_controls()`.
3. **`pdex` is required, not a speed option.** Without it cell-eval2 falls back
   to scanpy for DE, and the organisers state outright that "DE numbers differ
   between engines" — local scores would not match the leaderboard.
   **Since 2026-09-19 `official_config()` pins `de.backend="pdex"` explicitly**
   (with a test guarding it). The default `"auto"` switches engine depending on
   whether the machine has CUDA — running the same model on a GPU machine would
   give a different score and make every existing baseline incomparable. We only
   found this when cell-eval2 blocked us on a GPU machine.

The mock challenge's effect has to be strong enough (`n_downstream` defaults to
300). When it is too weak the scorer raises "this reference panel carries no
measurable aggregate effect" — that means **the task itself is invalid**, not
that the model is bad.

## Scoring

`cell-eval2`'s `vcc2026` profile, six metrics: `pds` `mse` `nmae` `fid` `reach`
`jac` (one for expression, one for discrimination, **four hitting differential
expression**). The perturbed gene's own row is excluded throughout.

**Reference-scaled, which is this year's most important design decision:**

```
0 = level with that context's mean profile      1 = level with a real replicate experiment
```

The total is the **unweighted mean of 18 numbers**: 6 metrics × 3 contexts.

- **Submitting the mean profile scores 0 by definition** → `mean_baseline` is the
  origin of the coordinate system, not "a bad baseline"
- Negative scores are normal, not a bug. 1.0 is not a ceiling; five of the
  metrics are unbounded above
- Never read the score as "% correct"
- Validation and final-phase scores are **not comparable** (different cell lines,
  different panel, and `pds` is a within-panel ranking)

## Data

Code is version controlled; data is not. Specify the path via `configs/data.yaml`
or `VCC_DATA_DIR`.

The identity of the three contexts (confirmed 2026-09-16 by whole-transcriptome
comparison against HPA's 1,206 cell lines — not an official announcement, but the
evidence is strong):

| Context | Identity | rho |
|---|---|---|
| **A** | **Jurkat** (T-cell leukaemia) | 0.888 |
| **B** | **HeLa** (cervical cancer, HPV+) | 0.860 |
| **C** | **Head and neck squamous cell carcinoma** (closest to CAL-33) | 0.853 |

Pseudobulk correlation between contexts is only 0.75–0.84. See
`docs/context_identity.md` for details.
**Re-run `scripts/02_identify_contexts.py` the moment D/E/F are released.**

Full inventory in `docs/data_inventory.md`. To regenerate:
`python scripts/00_inspect_controls.py`

## Development

```bash
uv sync --all-extras
uv run pytest tests/ -q      # does not need the 631 MB of data
uv run ruff check .
```

- `src/vcc/contracts.py` is the most important file in the repo. PRs that change
  it need **review from both of us** (see CODEOWNERS)
- `notebooks/` must not be imported by `src/`. Once exploration is done, move the
  code into `src/`
- PRs come from two laptops (macOS + Windows) → **always use `pathlib`**, never
  hard-code separators
- Write major decisions into `docs/decisions.md`, with the date and the reasoning

## Tool choices

Prefer tools that are both what the challenge needs and standard in the field:
**scanpy / anndata / pertpy / scvi-tools / decoupler**.
Do not pile up foundation-model buzzwords we cannot explain.
