"""Imputation module tests. Synthetic data -- with a known relationship between covered and
uncovered genes.
"""

from __future__ import annotations

import numpy as np
import pytest

from vcc.data.imputation import build_gene_imputer, impute_table

N_GENES = 200
N_COVERED = 120
N_PERTS = 80


@pytest.fixture(scope="module")
def synthetic():
    """Uncovered gene = some covered gene x a fixed multiple + a little noise. Imputation should
    recover that multiple.
    """
    rng = np.random.default_rng(0)
    covered = np.zeros(N_GENES, dtype=bool)
    covered[:N_COVERED] = True

    base = rng.normal(0, 1.0, size=(N_PERTS, N_COVERED))
    # The i-th uncovered gene corresponds to the i-th covered gene, multiple 2.0
    n_missing = N_GENES - N_COVERED
    miss = base[:, :n_missing] * 2.0 + rng.normal(0, 0.05, size=(N_PERTS, n_missing))

    mat = np.hstack([base, miss]).astype(np.float32)
    teacher = {f"P{i:03d}": mat[i] for i in range(N_PERTS)}
    return teacher, covered, n_missing


def test_learns_known_relationship(synthetic) -> None:
    teacher, covered, n_missing = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    assert len(imp) == n_missing

    # The imputed values should be close to the truth
    probe = teacher["P000"].copy()
    truth = probe[~covered].copy()
    probe[~covered] = 0.0
    filled = imp.apply(probe)[~covered]
    assert np.corrcoef(filled, truth)[0, 1] > 0.95


def test_does_not_touch_covered_genes(synthetic) -> None:
    teacher, covered, _ = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    v = teacher["P001"]
    assert np.array_equal(imp.apply(v)[covered], v[covered])


def test_neighbours_are_all_covered(synthetic) -> None:
    """Neighbours may only be picked from covered genes -- otherwise it uses information it does not
    have.
    """
    teacher, covered, _ = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    assert covered[imp.neighbours].all()


def test_fit_perturbations_limits_training(synthetic) -> None:
    """Validation must be able to restrict learning to a subset of perturbations, or the test
    perturbations leak.
    """
    teacher, covered, _ = synthetic
    subset = sorted(teacher)[:40]
    imp = build_gene_imputer(teacher, covered, fit_perturbations=subset, k=5)
    assert imp.n_fit_perturbations == 40


def test_rejects_unknown_perturbation(synthetic) -> None:
    teacher, covered, _ = synthetic
    with pytest.raises(ValueError, match="missing"):
        build_gene_imputer(teacher, covered, fit_perturbations=["NOPE"] * 20, k=5)


def test_rejects_too_few_perturbations(synthetic) -> None:
    teacher, covered, _ = synthetic
    with pytest.raises(ValueError, match="too few"):
        build_gene_imputer(teacher, covered, fit_perturbations=sorted(teacher)[:5], k=5)


def test_ridge_suppresses_spurious_neighbours(synthetic) -> None:
    """Picking the top k out of several thousand candidates inevitably mixes in false neighbours
    (multiple comparisons). The true neighbour's coefficient must clearly exceed the false ones,
    or the noise gets added to the prediction untouched."""
    teacher, covered, _ = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    # In the synthetic data, the i-th uncovered gene's true neighbour is the i-th covered gene
    real = imp.neighbours[0] == 0
    assert real.any()
    assert np.abs(imp.weights[0][real]).max() > 3 * np.abs(imp.weights[0][~real]).max()


def test_stronger_ridge_shrinks_coefficients(synthetic) -> None:
    teacher, covered, _ = synthetic
    weak = build_gene_imputer(teacher, covered, k=20, ridge_alpha=0.1)
    strong = build_gene_imputer(teacher, covered, k=20, ridge_alpha=1000.0)
    assert np.abs(strong.weights).mean() < np.abs(weak.weights).mean()


def test_unmeasured_genes_are_left_alone(synthetic) -> None:
    """Genes the teacher data never measured cannot be imputation targets -- there is nothing to
    learn from.
    """
    teacher, covered, _ = synthetic
    teacher = {k: v.copy() for k, v in teacher.items()}
    for v in teacher.values():
        v[-10:] = np.nan
    imp = build_gene_imputer(teacher, covered, k=5)
    assert not np.isin(np.arange(N_GENES - 10, N_GENES), imp.targets).any()


def test_impute_table_covers_all_entries(synthetic) -> None:
    teacher, covered, _ = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    table = {"A": np.zeros(N_GENES, np.float32), "B": np.ones(N_GENES, np.float32)}
    out = impute_table(table, imp)
    assert set(out) == {"A", "B"}
    assert out["A"].shape == (N_GENES,)
