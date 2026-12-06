# VCC 2026 — Week 1 Plan

**Target dates**: 9/13 → 9/20
**The only success criterion this week**: our team name appears on the leaderboard (an ugly
score is fine), and we can produce the six metric scores locally.

---

## 0. The thinking behind this week

Seven weeks, two people, neither with DL experience. So week one **does not touch modelling** --
it does three things only:

1. **Submit once** -- hit every pitfall in format, file size and the upload flow during week one,
   rather than saving them for the day the test set is released on 10/22.
2. **Build the local evaluation loop** -- this is where the project is won or lost (see §3).
3. **Nail down the interface contract** -- so the two of us can then work independently without
   blocking each other.

> **Important idea**: Arc will not give us the validation ground truth, so we **cannot** iterate
> via the leaderboard (too few attempts, feedback too slow). We have to build our own "mock
> challenge" from public data: train on Replogle's K562 and test on RPE1 as the "unseen cell
> line". Only once that works do the following six weeks mean anything.

---

## 1. Day 1: get in sync (half a day, done together)

In person or on a call, settle the following on the spot and write them into `README.md`:

- [ ] Both of us register at virtualcellchallenge.org and confirm we are on the same team
- [ ] Download the validation data (three cell lines' non-targeting expression profiles + the target gene list)
- [ ] Read the rules page and the `/evaluation` page, and **copy the six metrics' names and weights into `docs/metrics.md`**
- [ ] Decide: Python version, package manager (`uv` suggested), git platform, where the data lives (local / cloud drive / S3)
- [ ] Decide where the GPU comes from (Colab Pro / Lambda / another company's resources / NVIDIA Brev credits)
- [ ] Create the repo and have both of us clone it successfully
- [ ] Create a shared decision log, `docs/decisions.md` (one line per major decision, with date and reasoning)

**Communication rhythm** (settle it now):
- One 60-minute sync per week (Sunday evening suggested)
- Asynchronous otherwise, communicating via GitHub Issues; no technical decisions in chat apps
- Any PR touching `contracts.py` needs review from both of us

---

## 2. Repo layout

```
vcc2026/
├── README.md                    # how to install the environment, how to run the commands
├── pyproject.toml               # uv / dependencies
├── Makefile                     # the single entry point for every common command
├── .gitignore                   # data/ must be excluded
│
├── configs/
│   ├── data.yaml                # data sources, paths, QC parameters
│   └── model/
│       └── mean_baseline.yaml
│
├── data/                        # <- gitignored, not version controlled
│   ├── raw/                     # original downloads, read-only
│   ├── interim/                 # intermediate artefacts
│   └── processed/               # aligned and ready to feed a model
│
├── src/vcc/
│   ├── contracts.py         ★   # the interface contract -- both of us import this
│   ├── data/
│   │   ├── loaders.py           # read h5ad, return objects conforming to the contract
│   │   ├── harmonize.py         # unify gene symbols, align order
│   │   └── qc.py                # QC and normalization
│   ├── models/
│   │   ├── base.py          ★   # the PerturbationModel abstract class
│   │   ├── mean_baseline.py     # return basal's mean directly (the dumbest baseline)
│   │   └── delta_baseline.py    # take deltas from public data and shift
│   ├── eval/
│   │   ├── harness.py       ★   # the single evaluate() entry point
│   │   ├── mock_split.py        # build the "mock challenge" holdout
│   │   └── report.py            # score tables + error analysis figures
│   └── submit/
│       └── package.py           # cell-eval2 prep + packaging into a submission file
│
├── scripts/
│   ├── 01_fetch_public_data.py
│   ├── 02_build_gene_space.py   # generate the global gene order, frozen once produced
│   ├── 10_predict.py
│   ├── 20_evaluate_local.py
│   └── 30_make_submission.py
│
├── notebooks/                   # exploration only; any logic moves into src/
├── docs/
│   ├── decisions.md
│   ├── metrics.md
│   └── datasets.md              # each public dataset's source, cell line, perturbation count
└── tests/
    ├── test_contracts.py
    └── test_harness.py
```

**Two rules**
1. Nothing in `notebooks/` may be imported by `src/`. Once exploration is done, move it into `src/`.
2. Never overwrite `data/raw/`. Any processing writes to `interim/` or `processed/`.

---

## 3. The interface contract, `src/vcc/contracts.py`

This is the most important file in the repo. **Finish it on Day 2; everything else waits.**

```python
"""The contract between the two of us. Changing this file needs both reviews."""

from __future__ import annotations
from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path
import anndata as ad
import numpy as np

# ─────────────────────────────────────────────
# 1. Gene space -- frozen once fixed
# ─────────────────────────────────────────────

@dataclass(frozen=True)
class GeneSpace:
    """The global gene order. Every matrix's columns must follow it."""
    genes: tuple[str, ...]

    @classmethod
    def load(cls, path: Path = Path("data/processed/gene_space.txt")) -> GeneSpace:
        return cls(tuple(path.read_text().split()))

    def __len__(self) -> int:
        return len(self.genes)

    def index_of(self, gene: str) -> int:
        return self.genes.index(gene)


# ─────────────────────────────────────────────
# 2. Prediction request -- everything the model receives
# ─────────────────────────────────────────────

@dataclass
class PredictionRequest:
    cell_line: str              # e.g. "HEPG2"
    basal: ad.AnnData           # non-targeting guide cells; var already aligned to GeneSpace
    targets: list[str]          # genes whose knockdown to predict (gene symbols)
    n_cells_per_target: dict[str, int]   # how many cells to output per target
    gene_space: GeneSpace


# ─────────────────────────────────────────────
# 3. Model interface -- every model looks like this
# ─────────────────────────────────────────────

class PerturbationModel(ABC):
    name: str

    @abstractmethod
    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """Train/fit on public data. Zero-shot models may make this a no-op."""

    @abstractmethod
    def predict(self, request: PredictionRequest) -> ad.AnnData:
        """Return the predicted post-perturbation expression profile.

        Must satisfy:
          - .X          shape = (sum(n_cells_per_target), len(gene_space))
          - .var_names  == gene_space.genes, in exactly that order
          - .obs["target_gene"]  the knockdown gene for each cell
          - dtype float32, non-negative, no NaN
        """


# ─────────────────────────────────────────────
# 4. Validator -- must pass before submitting
# ─────────────────────────────────────────────

def validate_prediction(pred: ad.AnnData, request: PredictionRequest) -> None:
    """Raise if the contract is not met. CI runs this."""
    gs = request.gene_space
    expected_rows = sum(request.n_cells_per_target.values())

    assert list(pred.var_names) == list(gs.genes), "gene order mismatch"
    assert pred.n_obs == expected_rows, f"cell count mismatch: {pred.n_obs} != {expected_rows}"
    assert "target_gene" in pred.obs, "missing obs['target_gene']"
    assert set(pred.obs["target_gene"]) <= set(request.targets), "an unrequested target appeared"
    assert not np.isnan(pred.X).any(), "contains NaN"
    assert (pred.X >= 0).all(), "contains negative values"
```

**Once this contract is settled**:
- Yueh-Ting guarantees the data produced conforms to `PredictionRequest`'s format
- The engineer guarantees the model consumes that format and emits something that passes
  `validate_prediction`
- Once the gene order is frozen it is **never changed** (changing it voids every experiment run
  so far)

---

## 4. The evaluation harness, `src/vcc/eval/harness.py`

```python
"""The single evaluation entry point. Both of us run experiments through this so scores compare."""

from dataclasses import dataclass
from pathlib import Path
import pandas as pd
import anndata as ad


@dataclass
class EvalResult:
    metrics: dict[str, float]      # the six official metrics
    aggregate: float               # the aggregate score
    per_perturbation: pd.DataFrame # per-perturbation scores, for error analysis
    backend: str                   # "official" | "proxy"
    run_id: str


def evaluate(
    pred: ad.AnnData | Path,
    real: ad.AnnData | Path,
    *,
    backend: str = "official",
    n_threads: int = 8,
    cache_dir: Path = Path(".eval_cache"),
) -> EvalResult:
    """
    backend="official"  uses Arc's cell-eval2 (slow, but this is the real score)
    backend="proxy"     a fast approximation, used mid-iteration only to filter out obvious duds

    * Final decisions always go by official. proxy exists only to save time.
    """
    ...


def compare(results: list[EvalResult]) -> pd.DataFrame:
    """Compare several experiments side by side, outputting a markdown table to paste into a PR."""
    ...
```

**Design points**
- Return `per_perturbation`, not just the total -- error analysis (Yueh-Ting's main ground)
  depends entirely on it
- Abstract the `backend`: when the official tool changes, only the harness' internals move and
  the model side is untouched
- Add `cache_dir`: DE computation is slow, so do not recompute identical inputs

### The key piece: the mock challenge, `src/vcc/eval/mock_split.py`

Since the validation ground truth is unavailable, we have to build our own task locally:

```python
def make_mock_challenge(
    sources: dict[str, ad.AnnData],   # {"K562": ..., "RPE1": ..., "Jurkat": ...}
    holdout_cell_line: str,           # the one we pretend not to have seen
    n_targets: int = 50,
) -> tuple[list[ad.AnnData], PredictionRequest, ad.AnnData]:
    """Return (usable training data, the prediction request, the ground truth).

    The holdout cell line hands over only its non-targeting cells, and the perturbed data is
    kept as the answer -- an exact replica of the official zero-shot setup.
    """
```

With it, every idea can be validated locally without spending leaderboard quota.
**This is week one's most valuable output.**

---

## 5. Division of work checklist

### Yueh-Ting (owner of the data layer + evaluation layer)

**Days 2-3**
- [ ] Install `cell-eval`/`cell-eval2` and get the official tutorial running (check the real
      arguments with `cell-eval --help`; the README is authoritative)
- [ ] Copy the `/evaluation` page's six metrics into `docs/metrics.md`, writing one sentence each
      on "what biological error it penalises"
- [ ] Inventory the public datasets and fill in `docs/datasets.md`: Replogle K562/RPE1
      genome-scale, Tahoe-100M, scBaseCount, the full 2025 VCC dataset

**Days 4-5**
- [ ] Implement `harmonize.py`: unify gene symbols (an HGNC alias mapping) and fix the global gene order
- [ ] Run `02_build_gene_space.py`, produce `gene_space.txt` and **freeze it**
- [ ] Download Perturb-seq for at least two public cell lines, QC them, and store them in `data/processed/`

**Days 6-7**
- [ ] Implement `mock_split.py` and build the first mock challenge
- [ ] Run a full `evaluate()` with `mean_baseline` and confirm all six metrics produce numbers
- [ ] Write a 200-word observation: which perturbations does the baseline get most wrong? Strong
      effects or weak ones?

### The engineer (owner of infrastructure + the training layer)

**Days 2-3**
- [ ] Set up the repo, `pyproject.toml`, `Makefile`, pre-commit (ruff + mypy)
- [ ] Write `contracts.py` (finalised in review with Yueh-Ting)
- [ ] Write `tests/test_contracts.py`, testing `validate_prediction` with fake data
- [ ] Set up the GPU environment and confirm `torch.cuda.is_available()` is True

**Days 4-5**
- [ ] Implement `mean_baseline.py` (no DL needed: return basal's mean expression profile directly)
- [ ] Implement `harness.py`'s `official` backend, wrapping cell-eval2's CLI
- [ ] Add experiment tracking (W&B, or just CSVs under `results/` -- do not over-engineer)

**Days 6-7**
- [ ] Implement `submit/package.py`: prediction → `cell-eval2 prep` → an uploadable file
- [ ] **Run `30_make_submission.py` and actually upload once**
- [ ] Write the complete "from zero to submission" commands into `README.md`, and test once that
      they can be followed through

### PyTorch warm-up (each of us, 30-45 minutes a day, not scheduled inside work hours)

The shortest path for someone who has never touched DL, **learning only the parts we will use**:
1. Tensor operations, broadcasting, `.to(device)`
2. `Dataset` / `DataLoader`
3. A minimal training loop: forward → loss → `backward()` → `optimizer.step()`
4. Saving and loading a `state_dict`

**Do not** learn transformer architectures, attention, or designing your own loss in week one.
Learn them when they are needed.

---

## 6. Sunday sync agenda (60 minutes)

1. Demo: from command line to submission file (10 min)
2. Look at the leaderboard score and the local baseline score (5 min)
3. Yueh-Ting reports the error analysis observations (15 min)
4. Decide week two's direction -- one of two (20 min):
   - **A**: fine-tune from Arc's official State / Stack implementation
   - **B**: build a strong classical statistical baseline first (pseudo-bulk + DE priors + delta
     shifting), adding DL if there is capacity
5. Update `docs/decisions.md` (10 min)

> Given your backgrounds, **leaning towards starting with B while exploring A in parallel is
> recommended**. Last year's evidence shows that classical statistics mixed with a small learned
> component is very competitive, and route B lets your scRNA-seq expertise apply directly without
> first climbing the whole DL learning curve.

---

## 7. This week's red lines

- ❌ Do not design your own model architecture
- ❌ Do not write any reusable logic inside a notebook
- ❌ Do not start running experiments before the gene order is frozen
- ❌ Do not delay the first submission in pursuit of a nicer baseline score

---

## To confirm

- The exact names and weights of the six metrics on the `/evaluation` page (copy them down on Day 1)
- Whether this year's submission tool is `cell-eval` or `cell-eval2` -- 2026 has a dedicated
  `vcc2026` preset and a `prep-real-bundle` / `score --real-bundle` flow, so go by the official
  README and `--help`; the commands above are only indicative
- The daily submission limit on the leaderboard
- Whether team registration must be completed by a particular date
