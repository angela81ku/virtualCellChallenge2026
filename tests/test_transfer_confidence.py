"""Per-gene transfer confidence tests. Two synthetic pseudo-bulks; no public data needed."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from vcc.contracts import GeneSpace
from vcc.data.transfer_confidence import build_gene_confidence

N_SRC_GENES = 400
N_PERTS = 200

#: The first 100 genes agree on both sides (conserved); the rest are independent noise (not
#: conserved)
N_CONSERVED = 100


def _write_bulk(path: Path, gene_space: GeneSpace, effects: np.ndarray, seed: int) -> None:
    """Write a (perturbation, gene) effect matrix out in Replogle-format pseudo-bulk."""
    rng = np.random.default_rng(seed)
    base = rng.uniform(50, 500, size=N_SRC_GENES)
    ctrl = np.stack([base * rng.uniform(0.98, 1.02, size=N_SRC_GENES) for _ in range(5)])
    pert = base[None, :] * np.exp2(effects)

    X = np.vstack([ctrl, pert]).astype(np.float32)
    names = [f"{900 + i}_non-targeting_non-targeting_non-targeting" for i in range(5)]
    names += [f"{i}_PERT{i:04d}_P1P2_ENSG{i:09d}" for i in range(effects.shape[0])]
    ad.AnnData(
        X,
        obs=pd.DataFrame(
            {"num_cells_filtered": [500] * len(names), "fold_expr": [0.2] * len(names)},
            index=names,
        ),
        var=pd.DataFrame(
            {"gene_name": list(gene_space.genes[:N_SRC_GENES])},
            index=[f"ENSG{i:011d}" for i in range(N_SRC_GENES)],
        ),
    ).write_h5ad(path)


@pytest.fixture(scope="module")
def pair(tmp_path_factory, gene_space: GeneSpace) -> tuple[Path, Path]:
    rng = np.random.default_rng(0)
    shared = rng.normal(0, 1.0, size=(N_PERTS, N_CONSERVED))
    a = np.hstack([shared, rng.normal(0, 1.0, size=(N_PERTS, N_SRC_GENES - N_CONSERVED))])
    b = np.hstack([shared, rng.normal(0, 1.0, size=(N_PERTS, N_SRC_GENES - N_CONSERVED))])
    d = tmp_path_factory.mktemp("conf")
    _write_bulk(d / "a.h5ad", gene_space, a, seed=1)
    _write_bulk(d / "b.h5ad", gene_space, b, seed=2)
    return d / "a.h5ad", d / "b.h5ad"


def test_conserved_genes_score_higher(pair, gene_space: GeneSpace) -> None:
    """The genes set up as conserved must have clearly higher confidence than the noise genes."""
    c = build_gene_confidence(*pair, gene_space, normalize=False)
    r = c.raw_correlation
    conserved = np.nanmedian(r[:N_CONSERVED])
    noise = np.nanmedian(r[N_CONSERVED:N_SRC_GENES])
    assert conserved > 0.8, conserved
    assert abs(noise) < 0.2, noise


def test_shape_and_range(pair, gene_space: GeneSpace) -> None:
    c = build_gene_confidence(*pair, gene_space, normalize=False)
    assert c.weight.shape == (len(gene_space),)
    assert c.weight.dtype == np.float32
    assert c.weight.min() >= 0.0
    assert c.weight.max() <= 1.0
    assert c.n_shared_perturbations == N_PERTS


def test_negative_correlation_clipped_to_zero(pair, gene_space: GeneSpace) -> None:
    """A negative correlation means inverted, not trustworthy -- the scorer double-punishes sign
    errors.
    """
    c = build_gene_confidence(*pair, gene_space, normalize=False)
    neg = c.raw_correlation[c.estimated] < 0
    assert neg.any(), "the test data should contain some negatively correlated genes"
    assert np.all(c.weight[c.estimated][neg] == 0.0)


def test_normalize_gives_mean_one(pair, gene_space: GeneSpace) -> None:
    """Normalisation redistributes magnitude, it does not shrink overall -- otherwise round() eats
    it.
    """
    c = build_gene_confidence(*pair, gene_space, normalize=True)
    assert c.weight[c.estimated].mean() == pytest.approx(1.0, abs=1e-4)
    assert c.weight.max() > 1.0


def test_power_zero_disables_weighting(pair, gene_space: GeneSpace) -> None:
    c = build_gene_confidence(*pair, gene_space, power=0.0, normalize=False)
    assert np.allclose(c.weight, 1.0)


def test_higher_power_sharpens(pair, gene_space: GeneSpace) -> None:
    lo = build_gene_confidence(*pair, gene_space, power=1.0, normalize=False)
    hi = build_gene_confidence(*pair, gene_space, power=3.0, normalize=False)
    mid = lo.estimated & (lo.weight > 0.05) & (lo.weight < 0.95)
    assert np.all(hi.weight[mid] <= lo.weight[mid] + 1e-6)


def test_unestimated_genes_get_median(pair, gene_space: GeneSpace) -> None:
    """Genes the source never measured have no confidence to speak of; fill with the median, not 0
    or 1.
    """
    c = build_gene_confidence(*pair, gene_space, normalize=False)
    assert not c.estimated[N_SRC_GENES:].any()
    filled = np.unique(c.weight[~c.estimated])
    assert filled.size == 1
    assert filled[0] == pytest.approx(np.median(c.weight[c.estimated]), abs=1e-6)


def test_requires_enough_shared_perturbations(pair, gene_space: GeneSpace) -> None:
    with pytest.raises(ValueError, match="fewer than"):
        build_gene_confidence(*pair, gene_space, min_perturbations=N_PERTS + 1)


def test_model_applies_weights(pair, gene_space: GeneSpace, targets: list[str]) -> None:
    """After the weights are applied, low-confidence genes' log2FC must be shrunk."""
    from vcc.data.delta_table import build_delta_table
    from vcc.models.delta_lookup import DeltaLookupModel

    table = build_delta_table(pair[0], gene_space)
    conf = build_gene_confidence(*pair, gene_space, normalize=False)
    key = next(iter(table.log2fc))

    plain = DeltaLookupModel(table)
    weighted = DeltaLookupModel(table, gene_weights=conf.weight)
    fp = np.log2(plain.factors(key, len(gene_space)))
    fw = np.log2(weighted.factors(key, len(gene_space)))

    low = conf.estimated & (conf.weight < 0.2) & (np.abs(fp) > 0.1)
    assert low.any()
    assert np.all(np.abs(fw[low]) < np.abs(fp[low]))


def test_model_rejects_wrong_weight_shape(pair, gene_space: GeneSpace) -> None:
    from vcc.data.delta_table import build_delta_table
    from vcc.models.delta_lookup import DeltaLookupModel

    table = build_delta_table(pair[0], gene_space)
    m = DeltaLookupModel(table, gene_weights=np.ones(10, dtype=np.float32))
    with pytest.raises(ValueError, match="does not match"):
        m.factors(next(iter(table.log2fc)), len(gene_space))
