"""Context adaptation model tests. Synthesise four cell lines with known scaling relationships."""

from __future__ import annotations

import numpy as np
import pytest

from vcc.data.cell_lines import CellLineData, shared_genes, shared_perturbations
from vcc.models.context_adapt import ContextAdapter, fit_context_adapter

N_GENES = 150
N_PERTS = 300


@pytest.fixture(scope="module")
def synthetic_lines() -> list[CellLineData]:
    """Four lines. The first 75 genes' effects are perfectly conserved; the last 75 scale linearly
    with the baseline difference.
    """
    rng = np.random.default_rng(0)
    truth = rng.normal(0, 1.0, size=(N_PERTS, N_GENES))
    perts = [f"P{i:04d}" for i in range(N_PERTS)]

    lines = []
    for name in ["A", "B", "C", "D"]:
        base = rng.uniform(0.5, 4.0, size=N_GENES).astype(np.float32)
        eff = truth.copy()
        # Second half: effect strength is proportional to the line's own baseline
        eff[:, 75:] = truth[:, 75:] * base[75:]
        eff += rng.normal(0, 0.02, size=eff.shape)
        table = {p: eff[i].astype(np.float32) for i, p in enumerate(perts)}
        lines.append(
            CellLineData(
                name=name,
                log2fc=table,
                baseline=base,
                measured=np.ones(N_GENES, dtype=bool),
            )
        )
    return lines


@pytest.fixture(scope="module")
def adapter(synthetic_lines) -> ContextAdapter:
    return fit_context_adapter(
        synthetic_lines,
        perturbations=shared_perturbations(synthetic_lines),
        genes=shared_genes(synthetic_lines),
    )


def test_uses_all_ordered_pairs(adapter: ContextAdapter) -> None:
    """Four lines should expand into 12 ordered pairs."""
    assert adapter.n_pairs == 12
    assert adapter.lines == ("A", "B", "C", "D")


def test_conserved_genes_get_alpha_near_one(adapter: ContextAdapter) -> None:
    """For genes whose effect is conserved, alpha should be near 1 and the interaction near 0."""
    a = adapter.coefficients[:75]
    assert abs(np.median(a[:, 0]) - 1.0) < 0.15
    assert np.median(np.abs(a[:, 2])) < 0.15


def test_scaling_genes_get_nonzero_interaction(adapter: ContextAdapter) -> None:
    """For genes whose effect scales with the baseline, the interaction term must be learned."""
    conserved = np.median(np.abs(adapter.coefficients[:75, 2]))
    scaling = np.median(np.abs(adapter.coefficients[75:, 2]))
    assert scaling > 3 * conserved


def test_adapt_beats_copying(synthetic_lines, adapter: ContextAdapter) -> None:
    """The core property: the learned model must beat "copy it straight over"."""
    src, tgt = synthetic_lines[0], synthetic_lines[1]
    perts = shared_perturbations(synthetic_lines)[:50]

    def err(fn):
        return np.mean([np.abs(fn(src.log2fc[p]) - tgt.log2fc[p]).mean() for p in perts])

    copied = err(lambda e: e)
    adapted = err(lambda e: adapter.adapt(e, src.baseline, tgt.baseline))
    assert adapted < copied


def test_unfitted_genes_fall_back_to_copying(synthetic_lines) -> None:
    """Genes that were not fitted must be left untouched -- do not change what you have no basis
    for.
    """
    lines = [CellLineData(x.name, x.log2fc, x.baseline, x.measured.copy()) for x in synthetic_lines]
    genes = shared_genes(lines)
    genes[-20:] = False  # pretend the last 20 genes were never measured
    ad = fit_context_adapter(lines, perturbations=shared_perturbations(lines), genes=genes)
    assert not ad.fitted[-20:].any()
    e = np.arange(N_GENES, dtype=np.float32)
    out = ad.adapt(e, lines[0].baseline, lines[1].baseline)
    assert np.array_equal(out[-20:], e[-20:])


def test_nan_inputs_do_not_propagate(synthetic_lines, adapter: ContextAdapter) -> None:
    src, tgt = synthetic_lines[0], synthetic_lines[1]
    e = src.log2fc["P0000"].copy()
    e[:10] = np.nan
    base = tgt.baseline.copy()
    base[20:30] = np.nan
    assert np.isfinite(adapter.adapt(e, src.baseline, base)).all()


def test_requires_two_lines(synthetic_lines) -> None:
    with pytest.raises(ValueError, match="at least two"):
        fit_context_adapter(
            synthetic_lines[:1],
            perturbations=shared_perturbations(synthetic_lines),
            genes=shared_genes(synthetic_lines),
        )


def test_requires_enough_perturbations(synthetic_lines) -> None:
    with pytest.raises(ValueError, match="too few shared"):
        fit_context_adapter(
            synthetic_lines, perturbations=["P0000"], genes=shared_genes(synthetic_lines)
        )


def test_shared_helpers(synthetic_lines) -> None:
    assert len(shared_perturbations(synthetic_lines)) == N_PERTS
    assert shared_genes(synthetic_lines).all()
