"""The delta lookup model -- the first model that actually uses external knowledge.

## The logic

```
for each target g:
  1. look up g's knockdown effect in public data (a log2FC vector)
  2. draw real control cells from the target context     <- supplies real cell-to-cell heterogeneity
  3. multiply the fold change in and round to integers
```

This combination hits two things at once:

- **pds** (49% of the leading teams' total): every perturbation gets its own direction,
  instead of 300 identical predictions
- **the three DE metrics**: cell-to-cell variation comes from real cells, so the statistical
  tests do not break down -- outside analysis attributes the -0.81 of "predict one mean response
  for every perturbation" precisely to the cells being too alike

## Two deliberately conservative choices

**`gene_weights` (scaling by confidence)**: cross-cell-line transfer signal is weak (measured
paired correlation median 0.10, see `docs/transfer.md`) **but the spread is enormous** (SMG5 is
0.665).

Uniform `shrinkage` treats reliable and unreliable genes alike, forcing a choice between `pds`
(wants full magnitude) and `mse` (wants to be conservative) -- a mock-challenge sweep confirmed the
trade-off.

`gene_weights` gives each gene its own coefficient: conserved responses keep full magnitude to
protect pds/fid, non-conserved ones are pulled towards "no change" to rescue mse.
See `data.transfer_confidence`.

**No entry means no change**: targets with no data (about 29/300) and genes that were never
measured (about 59%) all get fold change = 1. Better to predict "no change" than the
wrong direction.

## Response heterogeneity (`responder_fraction`)

Real CRISPRi response is heterogeneous -- guide efficiency and cell state differ, so some cells
respond strongly and others barely at all. Applying the same delta to all 400 cells assumes
every cell was perfectly knocked down.

`responder_fraction=0.6` means 60% of cells get the **full** delta and 40% are untouched.

### Why this differs from uniform shrinkage

Both lower the mean magnitude, but:

- **Uniform shrinkage** pulls every gene's fold change towards 1, and since counts are integers
  the small changes get eaten by `round()` -- measured, at lambda=0.5 the "intended vs actual"
  log2FC correlation falls from 0.776 to 0.431
- **Response heterogeneity** gives the responding cells the **full** fold change, so the signal
  is not damaged by rounding; there are simply fewer responding cells

`pds` uses cosine distance and **ignores magnitude entirely**, so a lower mean magnitude should
not hurt it in theory, while `mse`/`nmae` benefit. Uniform shrinkage cannot make that trade.

**Defaults to 1.0 (every cell responds)** -- whether it is worth it has to be measured on a mock.

## Stochastic rounding (`stochastic_rounding`, **on by default**)

Counts are integers but `count x fold_change` is not. We used `np.rint`, which is **biased**: a
gene at count=3 times 1.15 gives 3.45, which rounds back to 3 -- the effect vanishes entirely.
Most genes in scRNA-seq are exactly this low-count, so what gets erased is the most common case.

Stochastic rounding makes 3.45 become 4 with probability 45% and 3 with 55%, conserving the
expectation. Aggregated over 400 cells the pseudo-bulk log2FC comes back -- and the four DE
metrics measure exactly that aggregated difference.

Measured (2026-09-17):

| | intended vs actual log2FC corr | H1 overall | RPE1 overall |
|---|---|---|---|
| `np.rint` | 0.854 | +0.1812 | +0.0844 |
| stochastic rounding | **0.980** | **+0.1857** | **+0.1148** |

Two holdouts from different lineages move the same way, the gain concentrates in `pds` and
`fid` (the two that look at direction), and `mse` does not budge -- mechanism and result agree.
Density did not get worse either (5,876 vs 5,952 stored/cell, see `scripts/08_rounding_check.py`).

## Weak-effect floor (`min_abs_log2fc`, default 0.0 = off)

A 2026-09-19 diagnosis found we **call far too many significant genes**: a median of 2,078
predicted on H1 against only 152 real -- 10x. That directly caps `jac` (Jaccard of the
significant gene sets): even catching all 152 real ones bounds Jaccard at 152/2078 ~ 0.07.

We submit a count matrix and the scorer computes significance itself -- there is no direct
threshold knob. The only indirect lever is "stop weak effects showing up as count changes",
i.e. put a floor on small log2FC values and treat anything below it as 1.0 (no change).

The trade-off is clear: calling fewer raises the ceiling on `jac`/`fid`, but `reach` (coverage
of correct directions) drops. Measure it on a mock, do not guess. See
`scripts/09_de_power_check.py`.

## Zero upregulation (`allow_zero_upregulation`)

If the fold change is applied **multiplicatively** only, **a gene that started at 0 stays at 0
no matter how large its log2FC** -- but real upregulation should make unexpressed genes appear.

With this on, genes with `factor > 1` get an extra contribution:

    expected increment = cell library size x context expression proportion x (factor - 1)

Added only where that cell was originally 0, and only for genes whose expectation is large
enough, to avoid densifying the matrix (the organisers cap stored entries).

**Off by default** -- whether it is worth it has to be measured on a mock challenge, not guessed.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from vcc.contracts import (
    MAX_COUNTS_PER_CELL,
    PERT_COL,
    PerturbationModel,
    PredictionRequest,
)
from vcc.data.delta_table import DeltaTable


class DeltaLookupModel(PerturbationModel):
    """Look up the table and apply the fold change to real control cells."""

    name = "delta_lookup"

    def __init__(
        self,
        table: DeltaTable | None = None,
        *,
        shrinkage: float = 1.0,
        gene_weights: np.ndarray | None = None,
        max_abs_log2fc: float = 3.0,
        min_abs_log2fc: float = 0.0,
        responder_fraction: float = 1.0,
        allow_zero_upregulation: bool = False,
        min_added_counts: float = 0.05,
        stochastic_rounding: bool = True,
        seed: int = 0,
    ) -> None:
        self.table = table
        self.shrinkage = shrinkage
        self.gene_weights = gene_weights
        self.max_abs_log2fc = max_abs_log2fc
        self.min_abs_log2fc = min_abs_log2fc
        if not 0.0 < responder_fraction <= 1.0:
            raise ValueError(f"responder_fraction must be in (0, 1], got {responder_fraction}")
        self.responder_fraction = responder_fraction
        self.allow_zero_upregulation = allow_zero_upregulation
        self.min_added_counts = min_added_counts
        self.stochastic_rounding = stochastic_rounding
        self.seed = seed

    def fit(self, train_sources: list[ad.AnnData]) -> None:
        """The lookup table is passed in at construction (see `data.delta_table.build_delta_table`).

        When several public screens get merged later, the weighted-average logic will live here.
        """
        if self.table is None:
            raise ValueError(
                "no delta lookup table -- build one with build_delta_table() "
                "and pass it to the constructor"
            )

    def factors(self, target: str, n_genes: int) -> np.ndarray:
        """Per-gene multiplicative factors for this target. All 1 (no change) if it is not in the
        table.
        """
        key = target.upper()
        if self.table is None or key not in self.table.log2fc:
            return np.ones(n_genes, dtype=np.float32)
        lfc = self.table.log2fc[key] * self.shrinkage
        if self.gene_weights is not None:
            if self.gene_weights.shape != lfc.shape:
                raise ValueError(
                    f"gene_weights length {self.gene_weights.shape} does not match "
                    f"the gene space {lfc.shape}"
                )
            lfc = lfc * self.gene_weights
        np.clip(lfc, -self.max_abs_log2fc, self.max_abs_log2fc, out=lfc)
        if self.min_abs_log2fc > 0.0:
            lfc[np.abs(lfc) < self.min_abs_log2fc] = 0.0
        return np.exp2(lfc).astype(np.float32)

    def predict(self, request: PredictionRequest) -> ad.AnnData:
        if self.table is None:
            raise ValueError("not fitted yet")
        if request.basal.X is None:
            raise ValueError("basal.X is None")

        rng = np.random.default_rng(self.seed)
        # Use an **independent** RNG for the added counts -- otherwise toggling this option would
        # change which cells later targets draw, mixing "different cells" noise into an A/B
        # comparison.
        add_rng = np.random.default_rng(self.seed + 1_000_003)
        # Likewise: picking "which cells respond" needs its own RNG
        resp_rng = np.random.default_rng(self.seed + 2_000_003)
        # And stochastic rounding. When off it draws nothing -- so toggling it changes no other
        # sampling
        round_rng = (
            np.random.default_rng(self.seed + 3_000_003) if self.stochastic_rounding else None
        )
        basal = sparse.csr_matrix(request.basal.X)
        n_genes = basal.shape[1]

        # The context's own expression proportions, to estimate "how many counts a gene at 0 should
        # gain"
        proportions = None
        if self.allow_zero_upregulation:
            total = np.asarray(basal.sum(axis=0)).ravel().astype(np.float64)
            proportions = total / max(total.sum(), 1.0)

        blocks: list[sparse.csr_matrix] = []
        labels: list[str] = []
        for target in request.targets:
            k = request.n_cells_per_target[target]
            idx = rng.choice(basal.shape[0], size=k, replace=True)
            block = basal[idx].astype(np.float32).tocsr()

            f = self.factors(target, n_genes)
            if not np.allclose(f, 1.0):
                responders = self._pick_responders(k, resp_rng)
                block = self._apply_factors(block, f, responders, round_rng)
                if proportions is not None:
                    block = self._add_zero_upregulation(block, f, proportions, add_rng, responders)

            self._cap_library_size(block)
            blocks.append(block)
            labels.extend([target] * k)

        X = sparse.vstack(blocks, format="csr")
        X.eliminate_zeros()
        obs = pd.DataFrame(
            {PERT_COL: pd.Categorical(labels)},
            index=[f"delta_{request.context}_{i:06d}" for i in range(X.shape[0])],
        )
        var = pd.DataFrame(index=list(request.gene_space.genes))
        return ad.AnnData(X, obs=obs, var=var)

    def _pick_responders(self, n_cells: int, rng: np.random.Generator) -> np.ndarray:
        """Which cells respond to this knockdown. Keep at least one, or the perturbation has no
        signal at all.
        """
        if self.responder_fraction >= 1.0:
            return np.ones(n_cells, dtype=bool)
        mask = rng.random(n_cells) < self.responder_fraction
        if not mask.any():
            mask[rng.integers(n_cells)] = True
        return mask

    @staticmethod
    def _apply_factors(
        block: sparse.csr_matrix,
        factors: np.ndarray,
        responders: np.ndarray,
        round_rng: np.random.Generator | None = None,
    ) -> sparse.csr_matrix:
        """Multiply the factors into the responding cells only; leave the rest untouched.

        When `round_rng` is given, use **stochastic rounding**: 3.45 becomes 4 with probability 45%,
        3 with 55%.
        `np.rint` is biased -- count=3 times 1.15 gives 3.45, rounds back to 3, and the effect
        vanishes.
        Most genes in scRNA-seq are exactly this low-count, so what gets erased is the most common
        case.
        Measured (2026-09-17): intended vs actual pseudo-bulk log2FC correlation
        0.854 (rint) -> 0.980 (stochastic). The four DE metrics measure exactly that aggregated
        difference.
        """
        if responders.all():
            out = block.multiply(factors[None, :]).tocsr()
        else:
            scale = np.where(responders[:, None], 1.0, 0.0)
            hit = block.multiply(factors[None, :]).multiply(scale)
            miss = block.multiply(1.0 - scale)
            out = (hit + miss).tocsr()
        if round_rng is None:
            out.data = np.rint(out.data).astype(np.float32)
        else:
            floor = np.floor(out.data)
            carry = round_rng.random(out.data.shape[0]) < (out.data - floor)
            out.data = (floor + carry).astype(np.float32)
        out.eliminate_zeros()
        return out

    def _add_zero_upregulation(
        self,
        block: sparse.csr_matrix,
        factors: np.ndarray,
        proportions: np.ndarray,
        rng: np.random.Generator,
        responders: np.ndarray | None = None,
    ) -> sparse.csr_matrix:
        """For genes with factor>1, add Poisson-sampled counts where that cell was originally 0.

        Only genes with an expectation >= `min_added_counts` are filled -- otherwise it would add a
        pile of zeros, or densify the matrix into the official stored-entries cap.
        """
        gain = np.clip(factors - 1.0, 0.0, None)
        lib = np.asarray(block.sum(axis=1)).ravel()
        if lib.max() <= 0:
            return block

        # Use the block's median library size to decide which genes are worth filling
        rate_per_cell = proportions * gain * float(np.median(lib))
        cols = np.flatnonzero(rate_per_cell >= self.min_added_counts)
        if cols.size == 0:
            return block

        dense_existing = np.asarray(block[:, cols].todense())
        rates = np.outer(lib, proportions[cols] * gain[cols])
        drawn = rng.poisson(rates).astype(np.float32)
        drawn[dense_existing > 0] = (
            0.0  # positions that already had a value are left to the multiplication
        )
        if responders is not None and not responders.all():
            drawn[~responders] = 0.0  # cells that did not respond should not gain new counts
        if not drawn.any():
            return block

        extra = sparse.csr_matrix((block.shape[0], block.shape[1]), dtype=np.float32)
        extra[:, cols] = sparse.csr_matrix(drawn)
        out = (block + extra).tocsr()
        out.eliminate_zeros()
        return out

    @staticmethod
    def _cap_library_size(block: sparse.csr_matrix) -> None:
        """Official cap: per-cell count total <= 1,000,000. An amplifying factor can hit it."""
        lib = np.asarray(block.sum(axis=1)).ravel()
        over = lib > MAX_COUNTS_PER_CELL
        if not over.any():
            return
        scale = np.ones_like(lib, dtype=np.float32)
        scale[over] = MAX_COUNTS_PER_CELL / lib[over]
        for row in np.flatnonzero(over):
            lo, hi = block.indptr[row], block.indptr[row + 1]
            block.data[lo:hi] = np.floor(block.data[lo:hi] * scale[row])
