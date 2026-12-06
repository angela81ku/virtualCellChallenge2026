#!/usr/bin/env python3
"""Is STATE's architecture better than our lookup table?

**This script answers the architecture question only, not the usability question.** Arc's
pretrained checkpoint (`arcinstitute/ST-HVG-Replogle`) uses `pert_rep: onehot` with a vocabulary
of 2,024 Replogle essential genes -- **zero overlap** with the official 300 targets, so it cannot
be used to submit. What it can do is sit next to `delta_lookup` on our RPE1 mock and answer
"is it worth training our own".

The comparison is like for like:

  delta_lookup         source = K562 gwps          never saw RPE1
  STATE zeroshot/rpe1  trained on K562+Jurkat+HepG2  RPE1 held out entirely

Neither has seen RPE1 and both have K562. Same panel, same control cells, same official scorer.

## Two asymmetries to keep in mind

1. **STATE only outputs 2,000 HVGs** (`output_space: gene`); the other 16,533 genes are filled
   with control values. This is a **conservative lower bound** -- training our own we could set
   `output_space: all`.
2. Only **1,877** of those 2,000 HVGs are inside the official gene space. The other 123 are padded
   with 0 on input and dropped on output. That is not us being lazy -- the real challenge only
   gives control cells in the official 18,533 dimensions, so those 123 are unavailable anyway.
   This is therefore exactly the **real condition**.

    uv run python scripts/10_state_benchmark.py \
        --holdout /data/public/rpe1_raw_singlecell.h5ad \
        --model-dir /data/state/zeroshot_rpe1

⚠️ Needs a GPU machine and arc-state.
"""

from __future__ import annotations

import argparse
import pickle
import subprocess
import sys
import tempfile
from importlib import import_module
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from vcc.contracts import CONTROL_LABEL, PERT_COL, GeneSpace
from vcc.data.delta_table import build_delta_table
from vcc.eval.harness import baseline_reference, compare, evaluate
from vcc.models.delta_lookup import DeltaLookupModel

sys.path.insert(0, str(Path(__file__).parent))
build_mock = import_module("04_mock_challenge").build_mock


def load_vocab(model_dir: Path) -> tuple[list[str], set[str]]:
    """The 2,000 HVGs the model knows (ordered) and its 2,024 perturbations."""
    import torch

    with (model_dir / "var_dims.pkl").open("rb") as handle:
        dims = pickle.load(handle)
    hvg = [str(g) for g in dims["gene_names"]]
    perts = {
        str(p).upper() for p in torch.load(model_dir / "pert_onehot_map.pt", weights_only=False)
    }
    return hvg, perts


def to_hvg(counts: sparse.csr_matrix, gene_space: GeneSpace, hvg: list[str]) -> np.ndarray:
    """counts -> normalize_total -> log1p -> take the HVGs (in the model's order).

    Follows what `state tx preprocess_train` does (`_preprocess_train.py:46-55`):
    without a target_sum, `sc.pp.normalize_total` uses **the median of per-cell count totals**.
    """
    totals = np.asarray(counts.sum(axis=1)).ravel()
    target = float(np.median(totals[totals > 0]))
    scaled = counts.multiply((target / np.clip(totals, 1e-9, None))[:, None]).tocsr()
    dense = np.log1p(scaled.toarray().astype(np.float32))

    pos = {g.upper(): i for i, g in enumerate(gene_space.genes)}
    out = np.zeros((dense.shape[0], len(hvg)), dtype=np.float32)
    found = [(j, pos[g.upper()]) for j, g in enumerate(hvg) if g.upper() in pos]
    out[:, [j for j, _ in found]] = dense[:, [i for _, i in found]]
    return out, target, [j for j, _ in found], [i for _, i in found]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--holdout", type=Path, required=True)
    ap.add_argument("--model-dir", type=Path, required=True)
    ap.add_argument("--k562", type=Path, default=Path("data/public/K562_gwps_raw_bulk.h5ad"))
    ap.add_argument("--state-bin", type=Path, default=Path.home() / ".local/bin/state")
    ap.add_argument("--n-targets", type=int, default=60)
    ap.add_argument("--cells-per-target", type=int, default=150)
    ap.add_argument("--n-control", type=int, default=4000)
    ap.add_argument(
        "--cell-line", default="rpe1", help="must match the string in cell_type_onehot_map"
    )
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workdir", type=Path, default=None)
    args = ap.parse_args()

    work = args.workdir or Path(tempfile.mkdtemp(prefix="state_bench_"))
    work.mkdir(parents=True, exist_ok=True)
    gene_space = GeneSpace.official()
    hvg, vocab = load_vocab(args.model_dir)
    print(f"model vocabulary: {len(hvg)} HVGs / {len(vocab)} perturbations")

    table = build_delta_table(args.k562, gene_space)
    shared = sorted(set(table.log2fc) & vocab)
    print(f"table ∩ model vocabulary = {len(shared):,} perturbations (panel must come from here)")

    request, truth = build_mock(
        args.holdout,
        gene_space,
        set(shared),
        n_targets=args.n_targets,
        cells_per_target=args.cells_per_target,
        n_control=args.n_control,
        seed=args.seed,
    )
    targets = list(request.targets)

    # ── STATE's input ─────────────────────────────────────
    basal = sparse.csr_matrix(request.basal.X)
    rng = np.random.default_rng(args.seed + 7_000_003)
    pick = {
        t: rng.choice(basal.shape[0], request.n_cells_per_target[t], replace=True) for t in targets
    }
    n_ctrl = min(args.n_control, basal.shape[0])
    ctrl_idx = rng.choice(basal.shape[0], n_ctrl, replace=False)

    rows = np.concatenate([np.concatenate([pick[t] for t in targets]), ctrl_idx])
    labels = [t for t in targets for _ in range(request.n_cells_per_target[t])] + [
        CONTROL_LABEL
    ] * n_ctrl
    block = basal[rows]
    X_hvg, target_sum, hvg_cols, space_cols = to_hvg(block, gene_space, hvg)
    print(
        f"HVG alignment: {len(hvg_cols)}/{len(hvg)} inside the official gene space "
        "(the rest padded with 0 on input, dropped on output)"
    )

    lib = np.asarray(block.sum(axis=1)).ravel()
    state_in = ad.AnnData(
        sparse.csr_matrix((len(rows), len(hvg)), dtype=np.float32),
        obs=pd.DataFrame(
            {
                "gene": pd.Categorical(labels),
                "cell_line": pd.Categorical([args.cell_line] * len(rows)),
                "gem_group": pd.Categorical(["1"] * len(rows)),
            },
            index=[f"c{i:07d}" for i in range(len(rows))],
        ),
        var=pd.DataFrame(index=hvg),
    )
    state_in.obsm["X_hvg"] = X_hvg
    # anndata refuses by default to write a pandas ArrowStringArray index, and infer writes our obs
    # out as-is -- without forcing object dtype, inference finishes and only then blows up on the
    # write.
    state_in.obs.index = state_in.obs.index.astype(object)
    state_in.var.index = state_in.var.index.astype(object)
    in_path, out_path = work / "state_in.h5ad", work / "state_out.h5ad"
    state_in.write_h5ad(in_path)
    print(f"wrote {in_path}  ({len(rows):,} cells)")

    # ── Inference ─────────────────────────────────────────
    cmd = [
        str(args.state_bin),
        "tx",
        "infer",
        "--model-dir",
        str(args.model_dir),
        "--checkpoint",
        str(args.model_dir / "checkpoints" / "final.ckpt"),
        "--adata",
        str(in_path),
        "--pert-col",
        "gene",
        "--celltype-col",
        "cell_line",
        "--embed-key",
        "X_hvg",
        "--output",
        str(out_path),
    ]
    print("\n$ " + " ".join(cmd))
    subprocess.run(cmd, check=True)

    # ── Back to counts ───────────────────────────────────
    pred_hvg = np.asarray(ad.read_h5ad(out_path).obsm["X_hvg"])
    counts = np.expm1(pred_hvg[:, hvg_cols]) * (lib / max(target_sum, 1e-9))[:, None]
    full = block.toarray().astype(np.float32)  # genes with no prediction keep their control values
    full[:, space_cols] = np.clip(counts, 0.0, None)
    floor = np.floor(full)
    full = floor + (np.random.default_rng(args.seed).random(full.shape) < (full - floor))

    keep = np.array([lab != CONTROL_LABEL for lab in labels])
    state_pred = ad.AnnData(
        sparse.csr_matrix(full[keep].astype(np.float32)),
        obs=pd.DataFrame(
            {PERT_COL: pd.Categorical([lab for lab in labels if lab != CONTROL_LABEL])},
            index=[f"state_{i:06d}" for i in range(int(keep.sum()))],
        ),
        var=pd.DataFrame(index=list(gene_space.genes)),
    )

    # ── Scoring ───────────────────────────────────────────
    print("\ncomputing the baseline reference")
    base = baseline_reference(truth)
    results = []
    for name, pred in (("STATE zeroshot", state_pred), ("delta_lookup", None)):
        if pred is None:
            model = DeltaLookupModel(table, seed=args.seed)
            model.fit([])
            pred = model.predict(request)
        results.append(evaluate(pred, truth, context=request.context, model=name, baseline=base))
        print(f"  {name}: overall {results[-1].overall:+.4f}")
    print("\n" + str(compare(results)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
