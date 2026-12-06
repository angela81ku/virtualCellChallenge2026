"""從公開 Perturb-seq 的 pseudo-bulk 建 delta 查表。

「knockdown 基因 g 會讓每個基因往哪個方向動多少」—— 這是我們唯一能從外部
取得的擾動知識。官方資料裡完全沒有（見 `CLAUDE.md`）。

資料來源: Replogle et al. 2022 的 **pseudo-bulk**（357 MB），不是單細胞
（65.8 GB）。查表只需要每個擾動的平均表現譜。
"""

from __future__ import annotations

from collections.abc import Sequence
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


def merge_delta_tables(tables: Sequence[DeltaTable], *, expand_coverage: bool = True) -> DeltaTable:
    """把多份查表合成一份, **逐基因**平均。

    2026-09-20 加。動機是發現我們對官方 300 個標的其實只有 K562 一條線:

        K562 gwps    ∩ 官方 300 = 272
        RPE1 / Nadig ∩ 官方 300 = 0

    轉移 r≈0.10 表示單一來源的估計很吵, 平均獨立來源是最基本的變異縮減。

    ## 為什麼是逐基因而不是整條向量平均

    每個來源量到的基因不同 (K562 gwps 蓋官方空間的 41%, CD4 蓋 ~53%)。
    整條平均的話, **只有一邊量到的基因會被砍半** —— 那不是平均, 是把訊號
    往 0 拉。所以每個基因只在真的量到它的來源之間平均:

        merged[g] = Σ_i log2fc_i[g]·covered_i[g] / Σ_i covered_i[g]

    只有一個來源有的 target 就直接沿用該來源, 不打折。

    ## `expand_coverage=False`

    2026-09-20 實測: 全量合併 K562+CD4 讓 `fid` 兩邊都明顯改善(平均獨立來源
    確實讓方向更可靠), 但 `nmae`/`reach` 兩邊都變差。機制是覆蓋從 7,681 個基因
    跳到 17,964 —— 多出的一萬個**只有 CD4 一個來源**, 而 CD4 是原代 T 細胞 +
    探針式定序, 幅度估計對癌細胞株不準。

    `expand_coverage=False` 把覆蓋鎖在**第一個來源**的基因上: 兩邊都量到的
    就平均(拿方向的收益), 其餘來源獨有的基因丟掉(避開幅度的損失)。
    對第一個來源而言這是純粹的「精煉」, 覆蓋率不變。
    """
    if not tables:
        raise ValueError("沒有東西可以合併")
    if len(tables) == 1:
        return tables[0]

    n_genes = len(tables[0].covered_genes)
    for t in tables:
        if len(t.covered_genes) != n_genes:
            raise ValueError("各來源的基因空間長度不同 —— 先對齊到同一個 GeneSpace")

    if expand_coverage:
        covered = np.zeros(n_genes, dtype=bool)
        for t in tables:
            covered |= t.covered_genes
    else:
        covered = tables[0].covered_genes.copy()

    merged: dict[str, np.ndarray] = {}
    for target in {k for t in tables for k in t.log2fc}:
        total = np.zeros(n_genes, dtype=np.float64)
        weight = np.zeros(n_genes, dtype=np.float64)
        for t in tables:
            vec = t.log2fc.get(target)
            if vec is None:
                continue
            mask = t.covered_genes.astype(np.float64)
            total += np.asarray(vec, dtype=np.float64) * mask
            weight += mask
        vec = np.divide(total, weight, out=np.zeros(n_genes), where=weight > 0)
        vec[~covered] = 0.0  # 鎖住覆蓋時, 範圍外的基因一律「不動」
        merged[target] = vec.astype(np.float32)

    return DeltaTable(
        log2fc=merged,
        covered_genes=covered,
        source=" + ".join(t.source for t in tables),
    )
