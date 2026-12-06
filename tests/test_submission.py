"""Submission packaging tests. All small synthetic data; never touches the 631 MB official files."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from vcc.contracts import (
    CONTEXT_COL,
    CONTROL_LABEL,
    MAX_COUNTS_PER_CELL,
    MAX_STORED_ENTRIES,
    N_GENES,
    PERT_COL,
    GeneSpace,
    PredictionRequest,
)
from vcc.models.baselines import ControlSampleModel
from vcc.submit.package import SubmissionWriter, check_caps, context_label


@pytest.fixture
def request_(basal: ad.AnnData, gene_space: GeneSpace, targets: list[str]) -> PredictionRequest:
    sub = targets[:5]
    return PredictionRequest(
        context="A",
        basal=basal,
        targets=sub,
        gene_space=gene_space,
        n_cells_per_target={t: 20 for t in sub},
    )


# -- Context labels -------------------------------------------


def test_context_label_reads_from_control(basal: ad.AnnData) -> None:
    """The label is read from the control file, not typed by hand -- swapping it is the most
    expensive and most invisible mistake.
    """
    tagged = basal.copy()
    tagged.obs[CONTEXT_COL] = pd.Categorical(["B"] * basal.n_obs)
    assert context_label(tagged) == "B"


def test_context_label_rejects_missing_column(basal: ad.AnnData) -> None:
    with pytest.raises(ValueError, match=CONTEXT_COL):
        context_label(basal)


def test_context_label_rejects_mixed(basal: ad.AnnData) -> None:
    mixed = basal.copy()
    half = basal.n_obs // 2
    mixed.obs[CONTEXT_COL] = pd.Categorical(["A"] * half + ["B"] * (basal.n_obs - half))
    with pytest.raises(ValueError, match="multiple contexts"):
        context_label(mixed)


# -- Writing the file -----------------------------------------


def test_writes_readable_h5ad(
    tmp_path: Path, request_: PredictionRequest, gene_space: GeneSpace
) -> None:
    out = tmp_path / "sub.h5ad"
    pred = ControlSampleModel(seed=0).predict(request_)
    with SubmissionWriter(out, gene_space) as w:
        w.add(pred, context="A")

    back = ad.read_h5ad(out)
    assert back.n_obs == pred.n_obs
    assert back.n_vars == N_GENES
    assert list(back.var_names) == list(gene_space.genes)
    assert set(back.obs[CONTEXT_COL].astype(str)) == {"A"}
    assert set(back.obs[PERT_COL].astype(str)) == set(request_.targets)
    assert np.all(back.X.data == np.floor(back.X.data))


def test_multiple_contexts_keep_their_labels(
    tmp_path: Path, request_: PredictionRequest, gene_space: GeneSpace
) -> None:
    """Three contexts merged into one file; no cell's label may shift position."""
    out = tmp_path / "sub.h5ad"
    pred = ControlSampleModel(seed=0).predict(request_)
    with SubmissionWriter(out, gene_space) as w:
        for ctx in ("A", "B", "C"):
            w.add(pred, context=ctx)

    back = ad.read_h5ad(out)
    ctx = back.obs[CONTEXT_COL].astype(str).to_numpy()
    assert back.n_obs == 3 * pred.n_obs
    assert list(dict.fromkeys(ctx)) == ["A", "B", "C"]
    for i, name in enumerate(("A", "B", "C")):
        block = ctx[i * pred.n_obs : (i + 1) * pred.n_obs]
        assert set(block) == {name}


def test_blocks_do_not_corrupt_rows(
    tmp_path: Path, request_: PredictionRequest, gene_space: GeneSpace, monkeypatch
) -> None:
    """With a tiny block size, the block-by-block matrix must equal writing it in one go."""
    import vcc.submit.package as pkg

    pred = ControlSampleModel(seed=0).predict(request_)
    monkeypatch.setattr(pkg, "BLOCK", 7)
    out = tmp_path / "sub.h5ad"
    with pkg.SubmissionWriter(out, gene_space) as w:
        w.add(pred, context="A")

    back = ad.read_h5ad(out)
    assert (back.X != pred.X).nnz == 0


def test_rejects_control_rows(
    tmp_path: Path, request_: PredictionRequest, gene_space: GeneSpace
) -> None:
    pred = ControlSampleModel(seed=0).predict(request_)
    pred.obs[PERT_COL] = [CONTROL_LABEL] + list(pred.obs[PERT_COL].astype(str)[1:])
    with pytest.raises(ValueError, match="must not contain"):
        with SubmissionWriter(tmp_path / "sub.h5ad", gene_space) as w:
            w.add(pred, context="A")


def test_rejects_wrong_gene_order(
    tmp_path: Path, request_: PredictionRequest, gene_space: GeneSpace
) -> None:
    pred = ControlSampleModel(seed=0).predict(request_)
    pred.var_names = sorted(pred.var_names)
    with pytest.raises(ValueError, match="gene order"):
        with SubmissionWriter(tmp_path / "sub.h5ad", gene_space) as w:
            w.add(pred, context="A")


def test_failed_write_leaves_no_file(
    tmp_path: Path, request_: PredictionRequest, gene_space: GeneSpace
) -> None:
    """A half-finished submission is worse than none -- it gets uploaded by mistake."""
    out = tmp_path / "sub.h5ad"
    pred = ControlSampleModel(seed=0).predict(request_)
    pred.var_names = sorted(pred.var_names)
    with pytest.raises(ValueError):
        with SubmissionWriter(out, gene_space) as w:
            w.add(pred, context="A")
    assert not out.exists()


# -- Cap checks -----------------------------------------------


def test_check_caps_passes_clean_stats() -> None:
    assert (
        check_caps(
            {
                "n_obs": 360_000.0,
                "stored_entries": 2.2e9,
                "max_library_size": 50_000.0,
            }
        )
        == []
    )


@pytest.mark.parametrize(
    ("field", "value", "needle"),
    [
        ("n_obs", 400_001.0, "total cells"),
        ("stored_entries", float(MAX_STORED_ENTRIES + 1), "stored entries"),
        ("max_library_size", float(MAX_COUNTS_PER_CELL + 1), "library size"),
    ],
)
def test_check_caps_flags_violations(field: str, value: float, needle: str) -> None:
    stats = {"n_obs": 360_000.0, "stored_entries": 2.2e9, "max_library_size": 50_000.0}
    stats[field] = value
    problems = check_caps(stats)
    assert len(problems) == 1
    assert needle in problems[0]
