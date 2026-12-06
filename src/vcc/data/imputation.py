"""Fill in the genes the delta lookup table does not cover.

## Why

Ablation shows **gene coverage is the main lever** (see `docs/results.md`): masking half of
the Replogle table's genes halves overall on both holdouts, with no sign of saturation at
100%. Replogle only measured the 8,246 genes expressed in K562, so our lookup table covers
only **7,681 / 18,533 (41%)** and predicts "no change" for the other 59%.

No existing dataset can fill that 59% (Replogle's single-cell version has the same gene count
as the pseudo-bulk). So we **impute** instead: predict the genes without a delta from the ones that
have one.

## How

This needs perturbation data that **measured both groups of genes** as the teacher (currently
only 2025 VCC's H1: 18,080 genes x 150 perturbations). For every uncovered gene u:

1. In the teacher data, correlate u with every covered gene c across perturbations
2. Take the k strongest as neighbours (there are many candidates, so this step will pick up false
neighbours)
3. Solve a **ridge regression** over those k neighbours to get the coefficients

At inference: `log2fc[u] = sum of beta_c * log2fc[c]`

Step 3 uses ridge rather than the correlations themselves as weights, because step 2 picks
the top k out of several thousand candidates -- pure chance produces false neighbours at
|r|~0.4 (multiple comparisons), and correlation weights would add that noise to the
prediction untouched. Ridge shrinks them by their actual contribution to the residual.

**This is a component genuinely learned from data**, not a rule. So its validation must use
held-out perturbations (`fit_perturbations` and the test perturbations must be disjoint),
otherwise it is self-fulfilling.

## Known generalisation risk

The teacher data is H1 (embryonic stem cells), but it gets applied to Jurkat / HeLa / head
and neck squamous carcinoma. How much of the gene-gene co-response structure is conserved
across cell types **we cannot validate with the data we have** -- RPE1 did not measure those
genes, so it cannot serve as a second holdout.

This has to be faced honestly: the improvement measured on H1 is an **upper bound**.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class GeneImputer:
    """Express uncovered genes as a weighted combination of covered ones."""

    targets: np.ndarray
    """Indices, in gene space, of the genes to fill in."""

    neighbours: np.ndarray
    """(n_targets, k) neighbour indices per target gene (all covered genes)."""

    weights: np.ndarray
    """(n_targets, k) coefficients solved by ridge regression."""

    source: str
    n_fit_perturbations: int

    def __len__(self) -> int:
        return len(self.targets)

    def apply(self, log2fc: np.ndarray) -> np.ndarray:
        """Return a new vector with the uncovered genes filled in. Positions that already had a
        value are untouched.
        """
        out = log2fc.astype(np.float32, copy=True)
        out[self.targets] = (log2fc[self.neighbours] * self.weights).sum(axis=1)
        return out


def _zscore(mat: np.ndarray) -> np.ndarray:
    """Standardise per column; constant columns return 0 (such a gene carries no usable signal)."""
    centred = mat - mat.mean(axis=0, keepdims=True)
    norm = np.sqrt((centred**2).sum(axis=0))
    return np.divide(centred, norm, out=np.zeros_like(centred), where=norm > 1e-9)


def build_gene_imputer(
    teacher: dict[str, np.ndarray],
    covered: np.ndarray,
    *,
    fit_perturbations: list[str] | None = None,
    k: int = 30,
    ridge_alpha: float = 1.0,
    source: str = "?",
) -> GeneImputer:
    """Learn the "covered genes -> uncovered genes" mapping from the teacher data.

    `teacher` maps perturbation -> a log2FC vector of length len(gene_space), NaN where not
    measured.
    `covered` is the mask of genes the delta lookup table actually has values for.
    `fit_perturbations` restricts which perturbations are used to learn -- **always pass it when
    validating**, otherwise the test perturbations leak into the mapping.

    `ridge_alpha` is the regularisation strength. H1 has only 150 perturbations against several
    thousand candidate neighbours, so taking the top k inevitably mixes in false neighbours,
    """
    names = sorted(teacher) if fit_perturbations is None else sorted(fit_perturbations)
    missing = [n for n in names if n not in teacher]
    if missing:
        raise ValueError(f"teacher data is missing these perturbations: {missing[:5]}")
    if len(names) < 10:
        raise ValueError(f"too few perturbations to learn anything: {len(names)}")

    mat = np.stack([teacher[n] for n in names])  # (perturbations, genes)
    measured = ~np.isnan(mat).any(axis=0)
    src = np.flatnonzero(measured & covered)  # usable as neighbours
    dst = np.flatnonzero(measured & ~covered)  # to be filled in
    if src.size == 0 or dst.size == 0:
        raise ValueError(
            f"teacher data does not line up: {src.size} usable neighbours, {dst.size} to fill"
        )

    zs = _zscore(mat[:, src])
    zd = _zscore(mat[:, dst])
    corr = zd.T @ zs  # (to fill, neighbours) correlations

    k = min(k, src.size)
    order = np.argsort(-np.abs(corr), axis=1)[:, :k]
    neigh_idx = src[order]

    # Solve ridge per gene: beta = (XtX + alpha*I)^-1 Xty
    X = np.transpose(mat[:, neigh_idx], (1, 0, 2))  # (to fill, perturbations, k)
    y = mat[:, dst].T[:, :, None]  # (to fill, perturbations, 1)
    xtx = np.einsum("npk,npj->nkj", X, X)
    xty = np.einsum("npk,npj->nkj", X, y)[:, :, 0]
    xtx += ridge_alpha * np.eye(k, dtype=xtx.dtype)[None, :, :]
    beta = np.linalg.solve(xtx, xty[:, :, None])[:, :, 0]

    return GeneImputer(
        targets=dst,
        neighbours=neigh_idx,
        weights=beta.astype(np.float32),
        source=source,
        n_fit_perturbations=len(names),
    )


def impute_table(log2fc: dict[str, np.ndarray], imputer: GeneImputer) -> dict[str, np.ndarray]:
    """Apply the imputation to a whole delta lookup table."""
    return {k: imputer.apply(v) for k, v in log2fc.items()}
