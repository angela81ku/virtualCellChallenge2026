#!/usr/bin/env python3
"""STATE 的架構比我們的查表好嗎？

**這支只回答架構問題, 不回答可用性問題。** Arc 的預訓練 checkpoint
(`arcinstitute/ST-HVG-Replogle`) 用 `pert_rep: onehot`, 詞彙表是 2,024 個
Replogle essential 基因 —— 與官方 300 個標的**零重疊**, 所以它不能用來提交。
它能做的是在我們的 RPE1 mock 上跟 `delta_lookup` 並排, 回答「值不值得自己訓練」。

比較是對等的:

  delta_lookup      來源 = K562 gwps          沒看過 RPE1
  STATE zeroshot/rpe1  訓練 = K562+Jurkat+HepG2   RPE1 整條 holdout

兩邊都沒看過 RPE1, 都有 K562。同一個 panel、同一批對照細胞、同一個官方計分器。

## 兩個要記住的不對等

1. **STATE 只輸出 2,000 個 HVG**(`output_space: gene`), 其餘 16,533 個基因
   用對照值填。這是**保守下界** —— 自己訓練時可設 `output_space: all`。
2. 2,000 個 HVG 裡只有 **1,877** 在官方基因空間內。另外 123 個在輸入端補 0、
   在輸出端丟掉。這不是我們偷懶 —— 真實比賽只給官方 18,533 維的對照細胞,
   那 123 個本來就拿不到。所以這正是**真實條件**。

    uv run python scripts/10_state_benchmark.py \
        --holdout /data/public/rpe1_raw_singlecell.h5ad \
        --model-dir /data/state/zeroshot_rpe1

⚠️ 需要 GPU 機器與 arc-state。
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
    """模型認得的 2,000 個 HVG（有序）與 2,024 個擾動。"""
    import torch

    with (model_dir / "var_dims.pkl").open("rb") as handle:
        dims = pickle.load(handle)
    hvg = [str(g) for g in dims["gene_names"]]
    perts = {
        str(p).upper() for p in torch.load(model_dir / "pert_onehot_map.pt", weights_only=False)
    }
    return hvg, perts


def to_hvg(counts: sparse.csr_matrix, gene_space: GeneSpace, hvg: list[str]) -> np.ndarray:
    """counts -> normalize_total -> log1p -> 取 HVG（模型的順序）。

    照 `state tx preprocess_train` 的做法（`_preprocess_train.py:46-55`）:
    `sc.pp.normalize_total` 不給 target_sum 時用**每顆細胞 count 總和的中位數**。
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
    ap.add_argument("--cell-line", default="rpe1", help="要跟 cell_type_onehot_map 裡的字串一致")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workdir", type=Path, default=None)
    args = ap.parse_args()

    work = args.workdir or Path(tempfile.mkdtemp(prefix="state_bench_"))
    work.mkdir(parents=True, exist_ok=True)
    gene_space = GeneSpace.official()
    hvg, vocab = load_vocab(args.model_dir)
    print(f"模型詞彙: {len(hvg)} 個 HVG / {len(vocab)} 個擾動")

    table = build_delta_table(args.k562, gene_space)
    shared = sorted(set(table.log2fc) & vocab)
    print(f"查表 ∩ 模型詞彙 = {len(shared):,} 個擾動（panel 只能從這裡挑，才公平）")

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

    # ── STATE 的輸入 ──────────────────────────────────────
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
    print(f"HVG 對齊: {len(hvg_cols)}/{len(hvg)} 在官方基因空間內（其餘輸入補 0、輸出丟掉）")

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
    # anndata 預設拒絕寫 pandas 的 ArrowStringArray 索引, 而 infer 會把我們的
    # obs 原樣寫出去 —— 不強制成 object dtype 的話推論跑完才在寫檔那步炸掉。
    state_in.obs.index = state_in.obs.index.astype(object)
    state_in.var.index = state_in.var.index.astype(object)
    in_path, out_path = work / "state_in.h5ad", work / "state_out.h5ad"
    state_in.write_h5ad(in_path)
    print(f"寫出 {in_path}  ({len(rows):,} cells)")

    # ── 推論 ──────────────────────────────────────────────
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

    # ── 還原成 counts ────────────────────────────────────
    pred_hvg = np.asarray(ad.read_h5ad(out_path).obsm["X_hvg"])
    counts = np.expm1(pred_hvg[:, hvg_cols]) * (lib / max(target_sum, 1e-9))[:, None]
    full = block.toarray().astype(np.float32)  # 沒預測到的基因保持對照值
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

    # ── 評分 ──────────────────────────────────────────────
    print("\n算 baseline 基準線")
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
