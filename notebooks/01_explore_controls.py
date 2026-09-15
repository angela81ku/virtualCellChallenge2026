# %% [markdown]
# # 對照資料探索
#
# **這是 `# %%` 格式的 .py，不是 .ipynb** —— 在 VS Code 裡每個 `# %%` 就是一個 cell，
# 可以逐格執行、圖表顯示在旁邊，但檔案是純 Python，git diff 乾淨、不會 conflict。
#
# 規則（見 `CLAUDE.md`）：這裡只做探索。任何會被重複使用的邏輯都要搬進 `src/vcc/`。
#
# 執行前：`uv sync --all-extras`，然後在 VS Code 右下角選 `.venv` 當 interpreter。

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
import seaborn as sns

from vcc.contracts import CELLS_PER_PERT, GeneSpace, load_target_genes
from vcc.plotting import setup_matplotlib

sc.settings.verbosity = 1
sns.set_theme(style="ticks")
print("中文字型:", setup_matplotlib() or "找不到, 圖表中文會是方塊")

DATA = Path("data/controls")  # 或設環境變數 VCC_DATA_DIR
gene_space = GeneSpace.official()
targets = load_target_genes()
print(f"{len(gene_space)} genes, {len(targets)} targets, 每個擾動要交 {CELLS_PER_PERT} cells")

# %% [markdown]
# ## 載入一個 context
#
# ⚠️ **8 GB RAM 注意**：一個 context 約佔 0.5–2 GB。不要同時開三個。
# 換 context 前先 `del adata` 或直接 Restart Kernel。

# %%
adata = sc.read_h5ad(DATA / "context_A.h5ad")
adata

# %%
# 契約檢查：var 順序必須與官方一致（絕對不要 sort）
assert list(adata.var_names) == list(gene_space.genes)
print("✓ 基因順序與 gene_names.csv 一致")

# %% [markdown]
# ## 基本 QC
#
# `.X` 是 raw counts（非負整數）。提交檔也必須是 counts space —— 不要 log1p。

# %%
adata.obs["total_counts"] = np.asarray(adata.X.sum(axis=1)).ravel()
adata.obs["n_genes"] = np.asarray((adata.X > 0).sum(axis=1)).ravel()

fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
sns.histplot(adata.obs["total_counts"], bins=60, ax=axes[0])
axes[0].set(xlabel="UMI / cell", title=f"median = {adata.obs['total_counts'].median():.0f}")
sns.histplot(adata.obs["n_genes"], bins=60, ax=axes[1], color="tab:orange")
axes[1].set(xlabel="detected genes / cell", title=f"median = {adata.obs['n_genes'].median():.0f}")
sns.despine()
plt.tight_layout()

# %% [markdown]
# ## 46 個 non-targeting guide 之間有批次結構嗎？
#
# 如果 guide 之間差異很大，之後從對照抽 400 顆細胞的策略就要考慮分層抽樣。

# %%
per_guide = adata.obs.groupby("ntc_id", observed=True)["total_counts"].median().sort_values()
fig, ax = plt.subplots(figsize=(9, 3))
ax.bar(range(len(per_guide)), per_guide.to_numpy())
ax.set(
    xlabel="NTC guide (依中位 UMI 排序)",
    ylabel="median UMI",
    title=f"guide 間中位 UMI 範圍 {per_guide.min():.0f}–{per_guide.max():.0f}",
)
sns.despine()
plt.tight_layout()

# %% [markdown]
# ## 300 個 target 的本底表現
#
# 本底表現低的基因，knockdown 之後訊號也弱 —— 這些是最難預測的。

# %%
cpm = np.asarray(adata.X.sum(axis=0)).ravel()
cpm = cpm / cpm.sum() * 1e6
idx = {g: i for i, g in enumerate(gene_space.genes)}
target_cpm = np.array([cpm[idx[t]] for t in targets])

fig, ax = plt.subplots(figsize=(6, 3.5))
sns.histplot(np.log10(target_cpm + 0.1), bins=40, ax=ax)
ax.set(
    xlabel="log10(CPM + 0.1)",
    title=f"300 個 target 的本底表現 (中位 {np.median(target_cpm):.1f} CPM)",
)
sns.despine()
plt.tight_layout()

print("表現最低的 10 個 target（最難預測）：")
for i in np.argsort(target_cpm)[:10]:
    print(f"  {targets[i]:12s} {target_cpm[i]:7.2f} CPM")

# %% [markdown]
# ## 換 context 前先釋放記憶體

# %%
del adata
import gc

gc.collect()
