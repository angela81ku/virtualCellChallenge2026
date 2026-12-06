"""The interface contract between the two of us. Changing this file needs both reviews.

Every spec here comes from the official site's /evaluation page (verified 2026-09-14). It
differs a lot from last year (cell-eval); do not extrapolate from 2025 experience.

Key points:
  - The submission is "one h5ad covering three contexts", not one file per context
  - **No control cells** -- any non-targeting row rejects the whole submission
  - .X must be raw counts (non-negative integers); no log1p / normalize_total
  - There is a density cap and a library-size cap, and both are enforced
"""

from __future__ import annotations

import csv
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

# ─────────────────────────────────────────────
# 0. Official constants
# ─────────────────────────────────────────────

REPO_ROOT = Path(__file__).resolve().parents[2]
REFERENCE_DIR = REPO_ROOT / "data" / "reference"
GENE_NAMES_CSV = REFERENCE_DIR / "gene_names.csv"
PERT_LIST_CSV = REFERENCE_DIR / "pert_counts.csv"

N_GENES = 18_533
N_PERTS = 300
CELLS_PER_PERT = 400
VAL_CONTEXTS = ("A", "B", "C")
TEST_CONTEXTS = ("D", "E", "F")

# Submission = 300 perturbations x 400 cells x 3 contexts. **No control cells.**
CELLS_PER_CONTEXT = N_PERTS * CELLS_PER_PERT  # 120,000
TOTAL_SUBMISSION_CELLS = CELLS_PER_CONTEXT * 3  # 360,000

# Cap on total cells in a submission. The 2026 panel is exactly 360,000, so you only hit
# this by adding extra cells.
MAX_SUBMISSION_CELLS = 400_000

# Cap on stored entries in .X (not a file-size cap; explicit zeros count too)
MAX_STORED_ENTRIES = 4_750_000_000  # about 13,194 / cell
# Cap on the total count for a single cell across all genes
MAX_COUNTS_PER_CELL = 1_000_000

PERT_COL = "target_gene"
CONTEXT_COL = "context"
CONTROL_LABEL = "non-targeting"

# Official limit: 2 submissions per team per day (rolls over at UTC midnight), 1 in flight at a time
SUBMISSIONS_PER_DAY = 2

# The six scoring metrics (cell-eval2's vcc2026 profile). The total is the unweighted mean of
# 6 metrics x 3 contexts. Each metric is reference-scaled against its own context:
#   0 = level with "that context's mean profile", 1 = level with a real replicate; >1 and <0 are
# both possible
METRICS = ("pds", "mse", "nmae", "fid", "reach", "jac")


# ─────────────────────────────────────────────
# 1. Gene space -- given by the organisers, frozen, never sorted
# ─────────────────────────────────────────────


@dataclass(frozen=True)
class GeneSpace:
    """The global gene order. Every matrix's columns must follow it.

    The authoritative source is data/reference/gene_names.csv, not the illustration in the
    official docs (the site's Var example shows SAMD11/NOC2L/..., while the real download is
    TSPAN6/TNMD/DPM1/... -- trust the file, and confirm locally with `vcc prep`).
    Never sorted(), anywhere.
    """

    genes: tuple[str, ...]

    @classmethod
    def official(cls, path: Path = GENE_NAMES_CSV) -> GeneSpace:
        with path.open() as fh:
            rows = list(csv.reader(fh))
        assert rows[0] == ["gene_name"], f"unexpected header: {rows[0]}"
        genes = tuple(r[0] for r in rows[1:])
        assert len(genes) == N_GENES, f"gene count mismatch: {len(genes)} != {N_GENES}"
        assert len(set(genes)) == len(genes), "gene_names.csv contains duplicate genes"
        return cls(genes)

    def __len__(self) -> int:
        return len(self.genes)

    @property
    def index(self) -> dict[str, int]:
        return {g: i for i, g in enumerate(self.genes)}

    def index_of(self, gene: str) -> int:
        return self.genes.index(gene)


def load_target_genes(path: Path = PERT_LIST_CSV) -> list[str]:
    """Read pert_counts.csv. This year it has only a target_gene column, no n_cells."""
    with path.open() as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["target_gene"], f"unexpected header: {rows[0]}"
    targets = [r[0] for r in rows[1:]]
    assert len(targets) == N_PERTS, f"perturbation count mismatch: {len(targets)} != {N_PERTS}"
    return targets


# ─────────────────────────────────────────────
# 2. Prediction request -- what a model receives for a single context
# ─────────────────────────────────────────────


@dataclass
class PredictionRequest:
    context: str  # "A"/"B"/"C"; "D"/"E"/"F" in the final test
    basal: ad.AnnData  # non-targeting control cells (input only, never in the submission)
    targets: list[str]  # the 300 knockdown genes to predict
    gene_space: GeneSpace
    n_cells_per_target: dict[str, int] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.n_cells_per_target:
            self.n_cells_per_target = {t: CELLS_PER_PERT for t in self.targets}

    @property
    def n_expected_cells(self) -> int:
        return sum(self.n_cells_per_target.values())


# ─────────────────────────────────────────────
# 3. Model interface
# ─────────────────────────────────────────────


class PerturbationModel(ABC):
    name: str

    @abstractmethod
    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """Train/fit on public data. Zero-shot models may make this a no-op."""

    @abstractmethod
    def predict(self, request: PredictionRequest) -> ad.AnnData:
        """Return the prediction for a single context (120,000 x 18,533, raw counts).

        Must pass validate_prediction(). The three contexts' results are finally concatenated
        into one h5ad by submit/package.py and handed to `vcc prep`.
        """


# ─────────────────────────────────────────────
# 4. Validators -- catch problems locally, before running `vcc prep`
# ─────────────────────────────────────────────


def _values(X) -> np.ndarray:
    """Take only the non-zero values of a sparse matrix; never densify (dense = 26 GB)."""
    return X.data if sparse.issparse(X) else np.asarray(X).ravel()


def _stored_entries(X) -> int:
    """The organisers count "entries that were stored"; explicit zeros count too."""
    return X.nnz if sparse.issparse(X) else X.size


def _check_matrix(X, label: str) -> None:
    vals = _values(X)
    assert not np.isnan(vals).any(), f"{label}: contains NaN"
    assert np.isfinite(vals).all(), f"{label}: contains inf"
    assert (vals >= 0).all(), f"{label}: contains negative values"
    assert np.all(vals == np.floor(vals)), (
        f"{label}: .X must be integer raw counts -- do not normalize_total / log1p"
    )
    lib = np.asarray(X.sum(axis=1)).ravel()
    assert lib.max() <= MAX_COUNTS_PER_CELL, (
        f"{label}: a cell has library size {lib.max():.0f} > {MAX_COUNTS_PER_CELL}"
    )


def validate_prediction(pred: ad.AnnData, request: PredictionRequest) -> None:
    """Validate a single context's prediction. Raises AssertionError if it does not conform."""
    gs = request.gene_space

    assert list(pred.var_names) == list(gs.genes), (
        "gene order mismatch -- check whether it was sorted"
    )
    assert pred.n_obs == request.n_expected_cells, (
        f"cell count mismatch: {pred.n_obs} != {request.n_expected_cells}"
    )
    assert PERT_COL in pred.obs, f"missing obs['{PERT_COL}']"

    got = pred.obs[PERT_COL].astype(str)
    assert CONTROL_LABEL not in set(got), (
        f"submissions must not contain {CONTROL_LABEL} rows -- control cells are model input only"
    )
    assert set(got) == set(request.targets), (
        "perturbation list mismatch -- one extra or one missing is a rejection"
    )
    counts = got.value_counts().to_dict()
    for target, expected in request.n_cells_per_target.items():
        assert counts.get(target, 0) == expected, (
            f"{target}: {counts.get(target, 0)} cells != {expected}"
        )

    _check_matrix(pred.X, f"context {request.context}")


def validate_submission(pred: ad.AnnData, contexts: tuple[str, ...] = VAL_CONTEXTS) -> None:
    """Validate the single h5ad that goes to `vcc prep` -- all three contexts concatenated."""
    gs = GeneSpace.official()
    targets = set(load_target_genes())

    assert list(pred.var_names) == list(gs.genes), "gene order mismatch"
    assert pred.n_obs == TOTAL_SUBMISSION_CELLS, (
        f"total cell count mismatch: {pred.n_obs} != {TOTAL_SUBMISSION_CELLS}"
    )
    assert CONTEXT_COL in pred.obs, f"missing obs['{CONTEXT_COL}']"
    assert PERT_COL in pred.obs, f"missing obs['{PERT_COL}']"

    ctx = pred.obs[CONTEXT_COL].astype(str)
    assert set(ctx) == set(contexts), (
        f"context label mismatch: {sorted(set(ctx))} != {list(contexts)}"
    )

    got = pred.obs[PERT_COL].astype(str)
    assert CONTROL_LABEL not in set(got), f"submissions must not contain {CONTROL_LABEL} rows"
    for c in contexts:
        sub = got[ctx == c]
        assert set(sub) == targets, f"context {c}: perturbation list mismatch"
        vc = sub.value_counts()
        assert (vc == CELLS_PER_PERT).all(), (
            f"context {c}: every perturbation must have exactly {CELLS_PER_PERT} cells"
        )

    stored = _stored_entries(pred.X)
    assert stored <= MAX_STORED_ENTRIES, (
        f"stored entries {stored:,} > cap {MAX_STORED_ENTRIES:,} "
        f"({stored / TOTAL_SUBMISSION_CELLS:.0f}/cell, cap about 13,194/cell) -- "
        "store it sparse and do not store explicit zeros"
    )
    _check_matrix(pred.X, "submission")
