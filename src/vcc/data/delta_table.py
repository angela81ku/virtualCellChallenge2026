"""從公開 Perturb-seq 的 pseudo-bulk 建 delta 查表。

「knockdown 基因 g 會讓每個基因往哪個方向動多少」—— 這是我們唯一能從外部
取得的擾動知識。官方資料裡完全沒有（見 `CLAUDE.md`）。

資料來源: Replogle et al. 2022 的 **pseudo-bulk**（357 MB），不是單細胞
（65.8 GB）。查表只需要每個擾動的平均表現譜。
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np

from vcc.contracts import GeneSpace

CONTROL_TAG = "non-targeting"


#: obs index 形如 '0_A1BG_P1_ENSG00000121410'
def perturbation_symbol(name: str) -> str | None:
    parts = str(name).split("_")
    return parts[1].upper() if len(parts) >= 2 else None


@dataclass
class DeltaTable:
    """每個 target 的 log2 fold change，已對齊到官方基因空間。"""

    log2fc: dict[str, np.ndarray]
    """target symbol -> 長度 len(gene_space) 的向量。沒量到的基因為 0。"""

    covered_genes: np.ndarray
    """布林遮罩：哪些基因在來源資料裡真的被量到。"""

    source: str

    def __len__(self) -> int:
        return len(self.log2fc)

    def coverage(self, targets: list[str]) -> dict[str, float]:
        hit = sum(t.upper() in self.log2fc for t in targets)
        return {
            "targets_covered": hit,
            "targets_total": len(targets),
            "target_fraction": hit / max(len(targets), 1),
            "genes_covered": int(self.covered_genes.sum()),
            "genes_total": len(self.covered_genes),
            "gene_fraction": float(self.covered_genes.mean()),
        }


def build_delta_table(
    path: Path | str,
    gene_space: GeneSpace,
    *,
    min_cells: int = 25,
    max_fold_expr: float = 1.0,
    pseudocount: float = 1.0,
) -> DeltaTable:
    """讀 Replogle pseudo-bulk，算 log2FC 並對齊到官方基因空間。

    `max_fold_expr` 預設 **1.0（不過濾）**。實測顯示嚴格過濾 knockdown 效率
    不會提升跨細胞株的轉移訊號，只會損失覆蓋率 —— 見 `docs/transfer.md`。
    """
    path = Path(path)
    adata = ad.read_h5ad(path)
    X = np.asarray(adata.X, dtype=np.float64)
    X = X / np.clip(X.sum(axis=1, keepdims=True), 1e-9, None) * 1e6  # CPM

    names = [str(n) for n in adata.obs_names]
    is_ctrl = np.array([CONTROL_TAG in n.lower() for n in names])
    if not is_ctrl.any():
        raise ValueError(f"{path.name} 裡找不到 {CONTROL_TAG} 對照列")
    control = X[is_ctrl].mean(axis=0)

    keep = (
        (~is_ctrl)
        & (adata.obs["num_cells_filtered"].to_numpy() >= min_cells)
        & (adata.obs["fold_expr"].to_numpy() <= max_fold_expr)
    )

    # 來源基因 -> 官方基因空間的位置。
    # **兩邊都轉大寫再比對**: 官方空間有 301 個像 C1orf112 的混合大小寫名稱,
    # 只把來源轉大寫會把它們全部弄丟。
    src_genes = [str(g).upper() for g in adata.var["gene_name"]]
    pos = {g.upper(): i for i, g in enumerate(gene_space.genes)}
    pairs = [(i, pos[g]) for i, g in enumerate(src_genes) if g in pos]
    if not pairs:
        raise ValueError(f"{path.name} 的基因與官方基因空間沒有交集")
    src_idx = np.asarray([i for i, _ in pairs])
    dst_idx = np.asarray([j for _, j in pairs])

    covered = np.zeros(len(gene_space), dtype=bool)
    covered[dst_idx] = True

    table: dict[str, np.ndarray] = {}
    for row_i in np.flatnonzero(keep):
        sym = perturbation_symbol(names[row_i])
        if sym is None or sym in table:  # 同一基因多把 guide 取第一個
            continue
        lfc = np.log2((X[row_i, src_idx] + pseudocount) / (control[src_idx] + pseudocount))
        vec = np.zeros(len(gene_space), dtype=np.float32)
        vec[dst_idx] = lfc.astype(np.float32)
        table[sym] = vec

    return DeltaTable(log2fc=table, covered_genes=covered, source=path.name)
