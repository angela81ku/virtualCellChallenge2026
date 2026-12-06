# %% [markdown]
# # 對照資料探索：context A / B / C
#
# 官方 validation 對照資料（2026-08-20 釋出）。每個 context 18,400 顆
# non-targeting 細胞 × 18,533 個基因，raw counts。
#
# **這是 `# %%` 格式的 .py，不是 .ipynb** —— 在 VS Code 裡每個 `# %%` 就是一個 cell，
# 可以逐格執行、圖表顯示在旁邊，但檔案是純 Python，git diff 乾淨、不會 conflict。
#
# 規則（見 `CLAUDE.md`）：這裡只做探索。任何會被重複使用的邏輯都要搬進 `src/vcc/`。
#
# ⚠️ **8 GB RAM 注意**：三個 context 同時載入約 6 GB。以下刻意設計成
# 「逐一載入 → 抽出摘要 → 立刻釋放」，任何時刻記憶體只有一個 context。

# %%
import gc
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

from vcc.contracts import CELLS_PER_PERT, VAL_CONTEXTS, GeneSpace, load_target_genes
from vcc.plotting import setup_matplotlib

sc.settings.verbosity = 0
sns.set_theme(style="ticks")
print("中文字型:", setup_matplotlib() or "找不到, 圖表中文會是方塊")

DATA = Path("data/controls")
FIGDIR = Path("reports/figures")
FIGDIR.mkdir(parents=True, exist_ok=True)

gene_space = GeneSpace.official()
targets = load_target_genes()
gidx = gene_space.index
PALETTE = dict(zip(VAL_CONTEXTS, sns.color_palette("Set2", 3), strict=True))


def kde(values, ax, ctx):
    """三個 context 疊在同一張圖, 顏色固定。"""
    sns.kdeplot(values, ax=ax, label=ctx, color=PALETTE[ctx], fill=True, alpha=0.15)


print(f"{len(gene_space)} 基因 / {len(targets)} 個 target / 每個擾動要交 {CELLS_PER_PERT} 顆細胞")

# %% [markdown]
# ## 逐一載入，只留下摘要
#
# 每個 context 抽出：每顆細胞的 UMI 與偵測基因數、每根 guide 的中位 UMI、
# 全基因的 pseudobulk CPM。這些加起來不到 1 MB，`adata` 隨即釋放。

# %%
qc: dict[str, pd.DataFrame] = {}
guide: dict[str, pd.Series] = {}
cpm: dict[str, np.ndarray] = {}

for ctx in VAL_CONTEXTS:
    adata = sc.read_h5ad(DATA / f"context_{ctx}.h5ad")
    assert list(adata.var_names) == list(gene_space.genes), f"{ctx}: 基因順序不符"

    qc[ctx] = pd.DataFrame(
        {
            "total_counts": np.asarray(adata.X.sum(axis=1)).ravel(),
            "n_genes": np.asarray((adata.X > 0).sum(axis=1)).ravel(),
            "ntc_id": adata.obs["ntc_id"].to_numpy(),
        }
    )
    guide[ctx] = qc[ctx].groupby("ntc_id", observed=True)["total_counts"].median()

    total = np.asarray(adata.X.sum(axis=0)).ravel()
    cpm[ctx] = total / total.sum() * 1e6

    nnz = adata.X.nnz
    print(
        f"{ctx}: {adata.n_obs:,} cells × {adata.n_vars:,} genes | "
        f"稀疏度 {1 - nnz / (adata.n_obs * adata.n_vars):.3f} | "
        f"UMI 中位數 {qc[ctx]['total_counts'].median():,.0f} | "
        f"{qc[ctx]['ntc_id'].nunique()} 根 guide"
    )
    del adata
    gc.collect()

# %% [markdown]
# ## QC：三個 context 的細胞品質很接近
#
# 官方顯然做過抽樣平衡 —— UMI 中位數都在 20,000 附近。

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 3.6))
for ctx in VAL_CONTEXTS:
    kde(qc[ctx]["total_counts"], axes[0], ctx)
    kde(qc[ctx]["n_genes"], axes[1], ctx)
axes[0].set(xlabel="UMI / cell", ylabel="密度", title="定序深度")
axes[1].set(xlabel="偵測到的基因數 / cell", ylabel="", title="基因覆蓋")
for ax in axes:
    ax.legend(title="context")
sns.despine()
plt.tight_layout()
plt.savefig(FIGDIR / "qc_distributions.png", dpi=140)

print(
    pd.DataFrame(
        {
            "UMI 中位數": {c: qc[c]["total_counts"].median() for c in VAL_CONTEXTS},
            "基因數中位數": {c: qc[c]["n_genes"].median() for c in VAL_CONTEXTS},
            "UMI p5": {c: qc[c]["total_counts"].quantile(0.05) for c in VAL_CONTEXTS},
            "UMI p95": {c: qc[c]["total_counts"].quantile(0.95) for c in VAL_CONTEXTS},
        }
    )
    .round(0)
    .astype(int)
)

# %% [markdown]
# ## 46 根 non-targeting guide 之間有批次結構嗎？
#
# 如果 guide 之間差很多，之後從對照抽 400 顆細胞就要考慮**分層抽樣**，
# 不能單純隨機抽。

# %%
fig, axes = plt.subplots(1, 3, figsize=(13, 3.2), sharey=True)
for ax, ctx in zip(axes, VAL_CONTEXTS, strict=True):
    v = guide[ctx].sort_values().to_numpy()
    ax.bar(range(len(v)), v, color=PALETTE[ctx])
    spread = v.max() / v.min()
    ax.set(xlabel="NTC guide（依中位 UMI 排序）", title=f"{ctx}　最高/最低 = {spread:.2f}×")
axes[0].set_ylabel("median UMI")
sns.despine()
plt.tight_layout()
plt.savefig(FIGDIR / "guide_batch.png", dpi=140)

for ctx in VAL_CONTEXTS:
    v = guide[ctx]
    cv = v.std() / v.mean()
    print(f"{ctx}: guide 中位 UMI {v.min():,.0f}–{v.max():,.0f}（變異係數 {cv:.3f}）")

# %% [markdown]
# ## 三個 context 差多遠？
#
# 這決定了「跨 context 遷移」到底是不是實質問題。

# %%
log_cpm = {c: np.log1p(cpm[c]) for c in VAL_CONTEXTS}
corr = pd.DataFrame(
    [[np.corrcoef(log_cpm[a], log_cpm[b])[0, 1] for b in VAL_CONTEXTS] for a in VAL_CONTEXTS],
    index=list(VAL_CONTEXTS),
    columns=list(VAL_CONTEXTS),
)

fig, axes = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={"width_ratios": [1, 1.4]})
sns.heatmap(
    corr,
    annot=True,
    fmt=".3f",
    cmap="RdYlBu_r",
    vmin=0.7,
    vmax=1.0,
    square=True,
    ax=axes[0],
    cbar_kws={"label": "Pearson r"},
)
axes[0].set_title("pseudobulk log1p(CPM) 相關性")

axes[1].scatter(log_cpm["B"], log_cpm["C"], s=1, alpha=0.08, color="tab:purple", rasterized=True)
axes[1].plot([0, 11], [0, 11], "k--", lw=0.8)
axes[1].set(
    xlabel="context B  log1p(CPM)",
    ylabel="context C  log1p(CPM)",
    title=f"最相似的一對 B vs C（r = {corr.loc['B', 'C']:.3f}）",
)
sns.despine(ax=axes[1])
plt.tight_layout()
plt.savefig(FIGDIR / "context_similarity.png", dpi=140)

# %% [markdown]
# ## 這三條是什麼細胞？
#
# Cell line 名稱官方不公開（只給 A/B/C 代號），但表現譜會說話。

# %%
MARKERS = {
    "T 細胞": ["CD3D", "CD3E", "LCK", "ZAP70", "TRBC1", "DNTT"],
    "上皮 / 間質": ["KRT7", "KRT8", "KRT17", "VIM", "FOLR1", "CDKN2A"],
    "鱗狀 / 基底": ["KRT5", "KRT13", "KRT15", "TP63", "COL17A1", "IRF6"],
    "紅血球系": ["HBG1", "HBG2", "GATA1", "GYPA"],
    "肝細胞": ["ALB", "APOA1", "TTR", "HNF4A"],
    "Y 染色體": ["RPS4Y1", "DDX3Y", "UTY", "EIF1AY", "KDM5D"],
}
rows, labels = [], []
for group, genes in MARKERS.items():
    for g in genes:
        if g in gidx:
            rows.append([np.log10(cpm[c][gidx[g]] + 1) for c in VAL_CONTEXTS])
            labels.append(f"{g}　（{group}）")

fig, ax = plt.subplots(figsize=(6.5, 0.32 * len(labels) + 1))
sns.heatmap(
    pd.DataFrame(rows, index=labels, columns=list(VAL_CONTEXTS)),
    cmap="rocket_r",
    annot=False,
    ax=ax,
    cbar_kws={"label": "log10(CPM + 1)"},
)
ax.set_title("marker 基因表現")
plt.tight_layout()
plt.savefig(FIGDIR / "markers.png", dpi=140)

for group, genes in MARKERS.items():
    vals = {c: max(cpm[c][gidx[g]] for g in genes if g in gidx) for c in VAL_CONTEXTS}
    print(f"{group:12s} 最高 CPM  " + "  ".join(f"{c} {vals[c]:7.0f}" for c in VAL_CONTEXTS))

# %% [markdown]
# ## 300 個 target 的本底表現
#
# 本底表現低的基因，knockdown 之後訊號也弱 —— 那些是最難預測的題。

# %%
tidx = np.array([gidx[t] for t in targets])
tcpm = pd.DataFrame({c: cpm[c][tidx] for c in VAL_CONTEXTS}, index=targets)

fig, axes = plt.subplots(1, 2, figsize=(11, 3.6))
for ctx in VAL_CONTEXTS:
    kde(np.log10(tcpm[ctx] + 0.1), axes[0], ctx)
axes[0].set(xlabel="log10(CPM + 0.1)", ylabel="密度", title="300 個 target 的本底表現")
axes[0].legend(title="context")

hardest = tcpm.min(axis=1).nsmallest(12)[::-1]
axes[1].barh(range(len(hardest)), hardest.to_numpy(), color="tab:red", alpha=0.7)
axes[1].set_yticks(range(len(hardest)), hardest.index, fontsize=8)
axes[1].set(xlabel="三個 context 中的最低 CPM", title="最難預測的 12 個 target")
sns.despine()
plt.tight_layout()
plt.savefig(FIGDIR / "target_expression.png", dpi=140)

print(tcpm.describe().loc[["50%", "min", "max"]].round(1))
print(f"\n任一 context < 1 CPM 的 target: {(tcpm < 1).any(axis=1).sum()} 個")
print(f"三個 context 皆 < 1 CPM 的 target: {(tcpm < 1).all(axis=1).sum()} 個 ← 沒有免費的題")

# %% [markdown]
# ## 結論
#
# 1. **三個 context 的細胞品質幾乎一致**（UMI 中位數都在 20,000 附近）——
#    分數差異不會來自定序深度。
# 2. **但生物學上差很遠**（pseudobulk 相關性僅 0.75–0.84）。
#    跨 context 遷移是這個比賽的真問題，不是形式上的。
# 3. **A = T 細胞株（男性）、B = 上皮（女性）、C = 鱗狀上皮（男性）**。
#    公開 Perturb-seq 以 K562 / RPE1 為主，B 和 C 這種上皮系稀缺 ——
#    這會直接影響訓練資料的選擇。
# 4. **沒有「本來就不表現」的免費題**：300 個 target 在三個 context 都
#    低於 1 CPM 的數量是 0。
