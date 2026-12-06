"""把多條細胞株的 Perturb-seq 統一成 (log2FC 表, 基線表現) 的形式。

四條線（K562 / RPE1 / Jurkat / HepG2）共用同一批 ~2,000 個 essential 擾動,
那是學「效應如何隨細胞株改變」的訓練網格。見 `docs/transfer.md`。
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from vcc.contracts import GeneSpace

CONTROL_TAGS = ("non-targeting", "control")


def _is_control(name: str) -> bool:
    low = str(name).lower()
    return any(tag in low for tag in CONTROL_TAGS)


@dataclass
class CellLineData:
    """一條細胞株的擾動效應與基線狀態, 都對齊官方基因空間。"""

    name: str
    log2fc: dict[str, np.ndarray]
    """擾動 symbol -> 長度 len(gene_space) 的向量, 沒量到的位置為 NaN。"""

    baseline: np.ndarray
    """對照細胞的 log1p(CPM), 沒量到的位置為 NaN。**zero-shot 時唯一拿得到的 context 資訊。**"""

    measured: np.ndarray
    """布林遮罩: 這條線實際量到哪些基因。"""

    def __len__(self) -> int:
        return len(self.log2fc)


def _assemble(
    cats: np.ndarray,
    cpm: np.ndarray,
    n_cells: np.ndarray,
    src_idx: np.ndarray,
    dst_idx: np.ndarray,
    gene_space: GeneSpace,
    name: str,
    min_cells: int,
) -> CellLineData:
    is_ctrl = np.array([_is_control(c) for c in cats])
    if not is_ctrl.any():
        raise ValueError(f"{name}: 找不到對照細胞")
    control = cpm[is_ctrl].mean(axis=0)
    lfc = np.log2((cpm + 1) / (control + 1))

    measured = np.zeros(len(gene_space), dtype=bool)
    measured[dst_idx] = True
    table: dict[str, np.ndarray] = {}
    for i, cat in enumerate(cats):
        if is_ctrl[i] or n_cells[i] < min_cells or cat in table:
            continue
        v = np.full(len(gene_space), np.nan, dtype=np.float32)
        v[dst_idx] = lfc[i, src_idx]
        table[cat] = v

    base = np.full(len(gene_space), np.nan, dtype=np.float32)
    base[dst_idx] = np.log1p(control[src_idx])
    return CellLineData(name=name, log2fc=table, baseline=base, measured=measured)


def _gene_mapping(source_genes: list[str], gene_space: GeneSpace) -> tuple[np.ndarray, np.ndarray]:
    """**兩邊都轉大寫再比對** —— 官方空間有 301 個像 C1orf112 的混合大小寫名稱。"""
    pos = {g.upper(): i for i, g in enumerate(gene_space.genes)}
    pairs = [(i, pos[g.upper()]) for i, g in enumerate(source_genes) if g.upper() in pos]
    if not pairs:
        raise ValueError("基因符號與官方空間沒有交集")
    return np.array([i for i, _ in pairs]), np.array([j for _, j in pairs])


def load_pseudobulk_line(
    path: Path | str, gene_space: GeneSpace, *, name: str, min_cells: int = 25
) -> CellLineData:
    """讀 Replogle 格式的 pseudo-bulk（每列一個擾動）。"""
    adata = ad.read_h5ad(path)
    X = np.asarray(adata.X, dtype=np.float64)
    cpm = X / np.clip(X.sum(axis=1, keepdims=True), 1e-9, None) * 1e6
    cats = np.array(
        [str(n).split("_")[1] if len(str(n).split("_")) >= 2 else str(n) for n in adata.obs_names]
    )
    # 對照列的 symbol 欄位就是 'non-targeting'
    n_cells = adata.obs["num_cells_filtered"].to_numpy()
    src, dst = _gene_mapping([str(g) for g in adata.var["gene_name"]], gene_space)
    return _assemble(cats, cpm, n_cells, src, dst, gene_space, name, min_cells)


def load_singlecell_line(
    path: Path | str,
    gene_space: GeneSpace,
    *,
    name: str,
    pert_col: str = "gene",
    min_cells: int = 25,
) -> CellLineData:
    """讀單細胞檔並就地聚合成 pseudo-bulk。

    用稀疏指示矩陣做 group-by sum, **不 densify** —— 26 萬 × 8,882 的矩陣
    攤開會吃掉 9 GB。
    """
    adata = ad.read_h5ad(path)
    labels = adata.obs[pert_col].astype(str).str.upper().to_numpy()
    X = sparse.csr_matrix(adata.X)
    cats, inverse = np.unique(labels, return_inverse=True)
    group = sparse.csr_matrix(
        (np.ones(len(inverse)), (inverse, np.arange(len(inverse)))),
        shape=(len(cats), len(inverse)),
    )
    totals = (group @ X).toarray().astype(np.float64)
    cpm = totals / np.clip(totals.sum(axis=1, keepdims=True), 1e-9, None) * 1e6
    n_cells = np.bincount(inverse, minlength=len(cats))
    names = [str(v) for v in adata.var.get("gene_name", adata.var_names)]
    src, dst = _gene_mapping(names, gene_space)
    return _assemble(cats, cpm, n_cells, src, dst, gene_space, name, min_cells)


def shared_perturbations(lines: list[CellLineData]) -> list[str]:
    """所有線都有的擾動。"""
    common: set[str] | None = None
    for line in lines:
        keys = set(line.log2fc)
        common = keys if common is None else (common & keys)
    return sorted(common or set())


def shared_genes(lines: list[CellLineData]) -> np.ndarray:
    """所有線都量到的基因。"""
    mask = np.ones(len(lines[0].measured), dtype=bool)
    for line in lines:
        mask &= line.measured
    return mask
