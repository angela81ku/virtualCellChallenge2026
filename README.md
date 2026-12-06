# VCC 2026

Arc Institute [Virtual Cell Challenge 2026](https://virtualcellchallenge.org/).

| Date | Event |
|---|---|
| 2026-08-20 | Validation set released (contexts A/B/C) — downloaded |
| 2026-10-22 | **Final test set released (contexts D/E/F) — the final ranking only looks at this** |

> This repository was originally written in Traditional Chinese and has been
> translated to English in full. The Chinese originals are preserved in
> [`zh-original/`](zh-original/ABOUT.md) for reference, unchanged apart from the
> redactions that folder's ABOUT.md lists.

## Environment

We use [uv](https://docs.astral.sh/uv/). The Python version comes from
`.python-version` (3.12) and is identical locally and in CI; `uv.lock` pins the
exact versions of 662 packages.

```bash
uv sync --all-extras
```

That one line, with no manual activation. Prefix every later command with
`uv run`:

```bash
uv run pytest tests/ -q
uv run python scripts/00_inspect_controls.py
```

If you do not have uv yet (no Xcode and no admin rights needed):

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh          # macOS / Linux
powershell -c "irm https://astral.sh/uv/install.ps1|iex"  # Windows
```

### VS Code

`Cmd/Ctrl+Shift+P` → `Python: Select Interpreter` → pick `.venv`.

**Explore with `# %%`-format .py files, not .ipynb** — see
`notebooks/01_explore_controls.py`. Each `# %%` is a cell, so you can run cell by
cell with figures shown alongside, but the file is plain Python: git diffs stay
clean and two people editing the same file will not conflict.

If you really do need .ipynb, run this once per machine so outputs are stripped
automatically on commit:

```bash
uv run nbstripout --install
```

## Data

The official validation files (631 MB) go in `data/controls/`, **not version
controlled**:

```
data/controls/
├── context_A.h5ad     18,400 cells × 18,533 genes, raw counts
├── context_B.h5ad
├── context_C.h5ad
├── gene_names.csv     18,533 genes = the official gene space
├── pert_counts.csv    the 300 target genes to predict
└── manifest.json
```

The three small files are also copied into `data/reference/` (**which is**
version controlled), so a fresh clone can run `pytest` without downloading
631 MB.

Inventory results and every number: **[`docs/data_inventory.md`](docs/data_inventory.md)**

To regenerate the inventory:

```bash
python scripts/00_inspect_controls.py
```

## Three things that must be remembered

1. **Gene order is Ensembl annotation order, not alphabetical.** Never `sorted()`
   anywhere. The official `gene_names.csv` *is* the frozen gene space; we do not
   build our own.
2. **The submission is one h5ad covering three contexts, 360,000 × 18,533, with
   no control cells.** A stray `non-targeting` row → the whole submission is
   rejected. `.X` is raw counts and must not be log1p'd.
3. **The 400 cells for a perturbation must not be identical.** What we predict is
   a distribution, not a mean profile.

## Interface contract

[`src/vcc/contracts.py`](src/vcc/contracts.py) is the most important file in this
repository. Changing it needs review from both of us.

```bash
pytest tests/ -q     # 9 tests, no h5ad needed
```

## Layout

```
configs/             # data sources, model hyperparameters
data/reference/      # small official reference files (version controlled)
data/controls/       # official h5ad (not version controlled)
docs/                # inventory, decision log, metric definitions
scripts/             # runnable pipeline steps, ordered by number
src/vcc/
├── contracts.py  ★  # the interface contract
├── data/            # loaders, harmonize, qc
├── models/          # baselines and models
├── eval/            # harness, mock_split, report
└── submit/          # cell-eval prep packaging
tests/
zh-original/         # frozen Chinese originals (reference only)
```

Rules: `notebooks/` must not be imported by `src/`; `data/controls/` is never
overwritten.

Data paths live in `configs/data.yaml` and can be overridden with the
`VCC_DATA_DIR` environment variable — the two laptops having different paths does
not matter.

## Workflow

**Nothing is automatic except CI.** All git steps are manual.

```
┌─ Laptop (editor) ────────────────────────────┐
│  Edit code in VS Code                        │
│  uv run pytest        quick local check      │
│  git push ────────────────┐                  │
└───────────────────────────│──────────────────┘
                            ↓
              ┌─ GitHub (the one source of truth) ───┐
              │  Code only. No data, no              │
              │  submission files.                   │
              │  CI runs on push ← the only          │
              │  automatic thing in the project      │
              └────────────│─────────────────────────┘
                           │ git pull (manual!)
                           ↓
┌─ EC2 r6i.2xlarge (compute) ──────────────────┐
│  ~/virtualCellChallenge2026/   code          │
│  /data/controls/    631 MB     official data │
│  /data/submissions/            output        │
│                                              │
│  ssh in from the laptop to run commands.     │
│  The laptop is only a screen and keyboard;   │
│  all the compute happens here.               │
└──────────────────────────│───────────────────┘
                           │ vcc submit
                           ↓
                   Arc's servers → leaderboard
```

### ⚠️ `git pull` before running anything on EC2

This is the easiest thing to get wrong: you edit on the laptop and push, but EC2
is still on the old version. **The results you get are from the old code, with no
warning whatsoever.**

### Do not edit code on EC2

That machine uses a **read-only deploy key**, so it cannot push. Anything edited
there never gets back to GitHub and is lost on the next `git pull` or reboot. Make
changes on the laptop.

(The read-only key is deliberate: if the machine is ever compromised, the attacker
cannot modify the repository.)

### What lives where

| | GitHub | Laptop | EC2 |
|---|---|---|---|
| Code | ✅ | ✅ | ✅ |
| Official data, 631 MB | ❌ | ✅ | ✅ |
| Submission files (GB-scale) | ❌ | — | ✅ |
| API token | ❌ | ❌ | ✅ |

Data stays out of git: it is too large, and `vcc datasets download` re-fetches it
in 4 seconds. **Anything that can be regenerated does not need version control.**

### Day-to-day rhythm

```bash
# Laptop
uv run pytest tests/ -q
git commit -am "..." && git push

# EC2
ssh -i ~/.ssh/vcc-team.pem ubuntu@<Public IPv4 DNS>
cd ~/virtualCellChallenge2026 && git pull        # ← do not forget this
uv run python scripts/30_make_submission.py --data-dir /data/controls --out-dir /data/submissions
vcc prep ... && vcc submit ...
exit
```

When you are done, go back to the console and hit **Stop instance** (forgetting
for a week costs about $84).

## Documents

| File | Contents |
|---|---|
| [`CLAUDE.md`](CLAUDE.md) | Project context, the five red lines, the verified submission spec — **read this first before picking the project up** |
| [`docs/aws_setup.md`](docs/aws_setup.md) | **Step-by-step cloud machine setup** — from opening an account to passing acceptance checks |
| [`docs/infra_requirements.md`](docs/infra_requirements.md) | Why these specs: the measurements behind 64 GB RAM, and the requirements per phase |
| [`docs/data_inventory.md`](docs/data_inventory.md) | Official data inventory, the cell-line inference for the three contexts, the six metrics |
| [`docs/results.md`](docs/results.md) | **Score and analysis for every submission** |
| [`docs/negative_results.md`](docs/negative_results.md) | **Seven rejected modelling ideas**, each with its mechanistic diagnosis and methodological lesson |
| [`docs/decisions.md`](docs/decisions.md) | One line per major decision, with date and reasoning |
| [`docs/vcc2026_week1.md`](docs/vcc2026_week1.md) | The original week-one plan |
| [`zh-original/ABOUT.md`](zh-original/ABOUT.md) | The frozen Chinese originals of every translated file |

## To do

- [x] ~~The six official metrics~~ → `docs/data_inventory.md#scoring-the-six-metrics` (pds/mse/nmae/fid/reach/jac, unweighted mean)
- [x] ~~Install the `vcc` CLI and do a real `vcc prep` run~~ done; three submissions have gone through it, see `docs/results.md`
- [x] ~~`docs/datasets.md`: inventory public Perturb-seq data~~ done, including the sources that turned out not to be usable
- [x] ~~`eval/mock_split.py`: build a local mock challenge from public data~~ done; every experiment since was validated on it without spending leaderboard quota
- [x] ~~Get a first submission all the way through~~ done 2026-09-16; the final-phase submission went in 2026-11-05
