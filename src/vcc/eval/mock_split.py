"""Local mock challenges.

We cannot get the validation ground truth, so we have to build our own tasks. Two kinds:

`synthetic_challenge`
    Control cells only, with a **known** knockdown effect added by hand. The answer is fully
    controlled, so this validates the pipeline itself -- whether the metrics compute correctly
    and whether the contract blocks malformed output.
    **It cannot judge a model's biology**, because we invented the effect ourselves.

`holdout_challenge`
    Build a task from public Perturb-seq: one cell line hands over only its control cells, and
    the perturbed data is kept as the answer. An exact replica of the official zero-shot setup.
    This is the one decisions are made on.
"""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from vcc.contracts import CONTROL_LABEL, PERT_COL, GeneSpace, PredictionRequest


@dataclass
class MockChallenge:
    """One local task: the request given to the model, plus the withheld answer."""

    request: PredictionRequest
    truth: ad.AnnData
    """Includes control cells -- scoring needs them (see the note on harness.attach_controls)."""

    train: list[ad.AnnData]
    """Training data the model may use. Empty in the zero-shot setup."""

    effects: dict[str, np.ndarray] | None = None
    """synthetic only: the gene indices actually modified per target, for checking the metrics."""


def synthetic_challenge(
    basal: ad.AnnData,
    targets: list[str],
    gene_space: GeneSpace,
    *,
    context: str = "MOCK",
    n_cells: int = 200,
    n_downstream: int = 300,
    knockdown: float = 0.2,
    seed: int = 0,
) -> MockChallenge:
    """Fabricate a ground truth with known effects.

    Per target: draw n_cells control cells, then multiply the counts of the target itself and of
    n_downstream random downstream genes by `knockdown` and round. This mimics CRISPRi's direct
    effect plus secondary effects.

    **For pipeline validation only**; do not infer model quality from its scores.

    The `n_downstream` default of 300 is not arbitrary: when the effect is too weak the
    official scorer raises outright --

        expr_mse_unbiased_capped_norm: the sum of expr_distance_unbiased ...
        is not positive ... this reference panel carries no measurable
        aggregate effect at this cell depth

    which means **the task itself is invalid**, not that the model is bad. Moving only a few dozen
    of 18,533 genes is not measurable in pseudobulk; real CRISPRi usually affects hundreds.
    """
    rng = np.random.default_rng(seed)
    if basal.X is None:
        raise ValueError("basal.X is None")
    X = sparse.csr_matrix(basal.X)
    idx_of = gene_space.index

    blocks: list[sparse.csr_matrix] = []
    labels: list[str] = []
    effects: dict[str, np.ndarray] = {}

    for target in targets:
        rows = rng.choice(X.shape[0], n_cells, replace=False)
        dense = X[rows].toarray().astype(np.float32)
        hit = np.concatenate(
            [
                [idx_of[target]],
                rng.choice(X.shape[1], n_downstream, replace=False),
            ]
        )
        dense[:, hit] = np.round(dense[:, hit] * knockdown)
        blocks.append(sparse.csr_matrix(dense))
        labels += [target] * n_cells
        effects[target] = hit

    ctrl_rows = rng.choice(X.shape[0], n_cells, replace=False)
    blocks.append(X[ctrl_rows].astype(np.float32))
    labels += [CONTROL_LABEL] * n_cells

    truth = ad.AnnData(
        sparse.vstack(blocks, format="csr"),
        obs=pd.DataFrame(
            {PERT_COL: pd.Categorical(labels)},
            index=[f"truth_{i:06d}" for i in range(len(labels))],
        ),
        var=pd.DataFrame(index=list(gene_space.genes)),
    )

    # Give the model a different batch of cells as basal, so it cannot "have seen the answer"
    held = np.setdiff1d(np.arange(X.shape[0]), np.unique(np.concatenate([ctrl_rows])))
    request = PredictionRequest(
        context=context,
        basal=basal[held].copy(),
        targets=list(targets),
        gene_space=gene_space,
        n_cells_per_target={t: n_cells for t in targets},
    )
    return MockChallenge(request=request, truth=truth, train=[], effects=effects)


def holdout_challenge(
    sources: dict[str, ad.AnnData],
    holdout: str,
    gene_space: GeneSpace,
    *,
    n_targets: int | None = None,
    seed: int = 0,
) -> MockChallenge:
    """Build a zero-shot task from public Perturb-seq.

    The `holdout` cell line hands over only its control cells as basal and keeps the perturbed
    data as the answer; every other cell line goes to the model as training data. This replicates
    the official setup exactly.
    """
    if holdout not in sources:
        raise KeyError(f"{holdout} is not in sources: {sorted(sources)}")

    rng = np.random.default_rng(seed)
    truth = sources[holdout]
    labels = truth.obs[PERT_COL].astype(str)

    perts = sorted(set(labels) - {CONTROL_LABEL})
    if n_targets is not None and n_targets < len(perts):
        perts = list(rng.choice(perts, n_targets, replace=False))

    keep = labels.isin([*perts, CONTROL_LABEL]).to_numpy()
    truth = truth[keep].copy()
    labels = truth.obs[PERT_COL].astype(str)

    basal = truth[(labels == CONTROL_LABEL).to_numpy()].copy()
    counts = labels[labels != CONTROL_LABEL].value_counts().to_dict()

    request = PredictionRequest(
        context=holdout,
        basal=basal,
        targets=perts,
        gene_space=gene_space,
        n_cells_per_target={p: int(counts[p]) for p in perts},
    )
    train = [a for name, a in sources.items() if name != holdout]
    return MockChallenge(request=request, truth=truth, train=train)
