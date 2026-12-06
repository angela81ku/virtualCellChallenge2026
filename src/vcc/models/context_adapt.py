"""Learn "how a perturbation effect changes with cell line" rather than assuming it is conserved.

## Why this is needed

All six ideas that "post-hoc adjust the K562 lookup table" failed (see `docs/results.md`), and
the bottleneck was always the same number: cross-cell-line transfer is only r~0.09-0.12.

Their shared assumption is that **the effect is conserved** -- carry the fold change measured in
K562 straight over to the target context. But that is exactly what the challenge says is false:

> two contexts might respond differently to the same knockout,
> **which is the point of the Challenge**

## The model

The four cell lines (K562 / RPE1 / Jurkat / HepG2) share ~2,000 essential perturbations, which
expand into 12 ordered pairs. For each gene g, fit over all pairs:

    effect_Y[p,g]  ≈  α_g · effect_X[p,g]
                   +  β_g · Δbase[g]
                   +  γ_g · effect_X[p,g] · Δbase[g]
                   +  δ_g

where `Delta base[g] = baseline_Y[g] - baseline_X[g]` (difference of log1p CPM) --
**this is the only context information available zero-shot**, because the organisers give us the
target context's control cells.

`alpha_g=1, beta_g=gamma_g=delta_g=0` degenerates to the current "copy it straight over".
A test locks that property.

## ⚠️ Why only the perturbation-varying terms are used by default

The full model has two terms that are **independent of the perturbation**: `beta_g*Delta base[g]`
and the intercept `delta_g`. For a given target context they are the same constant for every
perturbation, so they add one large shared component to all 300 effect vectors -- and `pds`
compares perturbations **against each other** with cosine distance, so a shared component makes
them resemble one another and discrimination collapses outright.

Measured: keeping those two terms drops H1's `pds` from 0.537 to 0.142-0.175.

So `perturbation_terms_only=True` (the default) uses only

    adapted[g] = e[g] · (α_g + γ_g · Δbase[g])

that is, a **per-gene, context-varying scaling coefficient** -- "how much of this gene's effect
survives the move to this context". That is the part that means something.

## ⚠️ Why `preserve_magnitude` is mandatory

At a correlation of only r~0.10, the **correct** least-squares answer is "shrink the effect to
about 0.1x" -- measured median alpha 0.130, with 99.2% of genes at alpha<0.5. But that destroys
the score: `pds` ignores magnitude entirely, and counts are integers, so uniform shrinkage lets
`round()` eat small changes (the lambda sweep already confirmed this).

**The model optimises MSE of log2FC, but the challenge asks about direction.** So
`preserve_magnitude=True` (the default) renormalises the adapted effect back to its original
magnitude, keeping only the **relative** differences the model learned (which genes transfer
more, how the baseline modulates it) and discarding that harmful global scaling.

## Per gene, not global

Each gene has 12 x ~2,000 = about 24,000 training samples for 4 parameters -- plenty. Per-gene
is necessary: core machinery responses are conserved across cell lines (alpha near 1) while
cell-type-specific genes are not (alpha near 0), and one global coefficient set would average them
away.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from vcc.data.cell_lines import CellLineData

N_FEATURES = 4  # effect_X, Delta base, interaction, intercept


@dataclass
class ContextAdapter:
    """Per-gene context adaptation coefficients."""

    coefficients: np.ndarray
    """(n_genes, 4) in order: alpha (effect), beta (baseline difference), gamma (interaction), delta
    (intercept).
    """

    fitted: np.ndarray
    """Boolean mask: which genes were actually fitted. The rest degenerate to copying straight over.
    """

    n_pairs: int
    n_perturbations: int
    lines: tuple[str, ...]

    def summary(self) -> dict[str, float]:
        a = self.coefficients[self.fitted]
        return {
            "genes_fitted": float(self.fitted.sum()),
            "median_alpha": float(np.median(a[:, 0])),
            "frac_alpha_below_half": float((a[:, 0] < 0.5).mean()),
            "median_abs_gamma": float(np.median(np.abs(a[:, 2]))),
        }

    def adapt(
        self,
        effect: np.ndarray,
        base_source: np.ndarray,
        base_target: np.ndarray,
        *,
        preserve_magnitude: bool = True,
        perturbation_terms_only: bool = True,
    ) -> np.ndarray:
        """Rewrite a source line's effect as the target context's effect.

        Genes that were not fitted are left untouched -- do not change what you have no basis for.
        For `preserve_magnitude` see the class docstring: turning it off lets least squares'
        global scaling destroy `pds`.
        """
        delta = np.nan_to_num(base_target - base_source, nan=0.0)
        e = np.nan_to_num(effect, nan=0.0)
        a, b, g, d = (self.coefficients[:, i] for i in range(N_FEATURES))
        if perturbation_terms_only:
            out = e * (a + g * delta)
        else:
            out = a * e + b * delta + g * e * delta + d

        if preserve_magnitude:
            m = self.fitted & (np.abs(e) > 1e-6)
            if m.any():
                scale = np.abs(e[m]).mean() / max(float(np.abs(out[m]).mean()), 1e-9)
                out = out * scale

        return np.where(self.fitted, out, e).astype(np.float32)


def fit_context_adapter(
    lines: list[CellLineData],
    *,
    perturbations: list[str],
    genes: np.ndarray,
    ridge_alpha: float = 1.0,
) -> ContextAdapter:
    """Fit the per-gene adaptation coefficients over all ordered pairs.

    `perturbations` and `genes` must already be intersected across all lines (see `cell_lines`'
    `shared_perturbations` / `shared_genes`).
    """
    if len(lines) < 2:
        raise ValueError(f"at least two cell lines are required, got {len(lines)}")
    if len(perturbations) < 50:
        raise ValueError(f"too few shared perturbations: {len(perturbations)}")

    n_genes = len(genes)
    idx = np.flatnonzero(genes)
    stacks = {ln.name: np.stack([ln.log2fc[p] for p in perturbations])[:, idx] for ln in lines}

    xs: list[np.ndarray] = []
    ys: list[np.ndarray] = []
    for src in lines:
        for tgt in lines:
            if src.name == tgt.name:
                continue
            e = stacks[src.name]
            y = stacks[tgt.name]
            delta = np.nan_to_num(tgt.baseline[idx] - src.baseline[idx], nan=0.0)
            d = np.broadcast_to(delta, e.shape)
            xs.append(np.stack([e, d, e * d, np.ones_like(e)], axis=-1))
            ys.append(y)

    X = np.concatenate(xs, axis=0)  # (samples, genes, 4)
    Y = np.concatenate(ys, axis=0)  # (samples, genes)
    ok = np.isfinite(Y) & np.isfinite(X).all(axis=-1)
    X = np.where(ok[..., None], X, 0.0)
    Y = np.where(ok, Y, 0.0)

    # Solve ridge per gene, fully vectorised
    xtx = np.einsum("sgf,sgh->gfh", X, X)
    xty = np.einsum("sgf,sg->gf", X, Y)
    xtx += ridge_alpha * np.eye(N_FEATURES)[None, :, :]
    beta = np.linalg.solve(xtx, xty[:, :, None])[:, :, 0]

    coef = np.zeros((n_genes, N_FEATURES), dtype=np.float32)
    coef[:, 0] = 1.0  # genes that were not fitted degenerate to copying straight over
    fitted = np.zeros(n_genes, dtype=bool)
    enough = ok.sum(axis=0) >= 50
    coef[idx[enough]] = beta[enough].astype(np.float32)
    fitted[idx[enough]] = True

    return ContextAdapter(
        coefficients=coef,
        fitted=fitted,
        n_pairs=len(xs),
        n_perturbations=len(perturbations),
        lines=tuple(ln.name for ln in lines),
    )
