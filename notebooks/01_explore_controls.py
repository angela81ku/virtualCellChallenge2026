# %% [markdown]
# # Control data exploration: contexts A / B / C
#
# The official validation control data (released 2026-08-20). Each context is 18,400
# non-targeting cells x 18,533 genes, raw counts.
#
# **This is a `# %%`-format .py, not an .ipynb** -- in VS Code each `# %%` is a cell, so you can
# run cell by cell with figures alongside, while the file stays plain Python: clean git diffs, no
# conflicts.
#
# Rule (see `CLAUDE.md`): exploration only here. Any logic that gets reused must move into
# `src/vcc/`.
#
# ⚠️ **8 GB RAM warning**: loading all three contexts at once takes about 6 GB. What follows is
# deliberately "load one -> extract a summary -> release immediately", so only one context is ever
# in memory.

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
print("CJK font:", setup_matplotlib() or "none found; CJK text in figures will be tofu boxes")

DATA = Path("data/controls")
FIGDIR = Path("reports/figures")
FIGDIR.mkdir(parents=True, exist_ok=True)

gene_space = GeneSpace.official()
targets = load_target_genes()
gidx = gene_space.index
PALETTE = dict(zip(VAL_CONTEXTS, sns.color_palette("Set2", 3), strict=True))


def kde(values, ax, ctx):
    """All three contexts on one axes, with fixed colours."""
    sns.kdeplot(values, ax=ax, label=ctx, color=PALETTE[ctx], fill=True, alpha=0.15)


print(f"{len(gene_space)} genes / {len(targets)} targets / {CELLS_PER_PERT} cells/perturbation")

# %% [markdown]
# ## Load one at a time, keep only the summary
#
# Per context we extract: UMI and detected-gene count per cell, median UMI per guide, and the
# whole-gene pseudobulk CPM. Together under 1 MB, and `adata` is released straight after.

# %%
qc: dict[str, pd.DataFrame] = {}
guide: dict[str, pd.Series] = {}
cpm: dict[str, np.ndarray] = {}

for ctx in VAL_CONTEXTS:
    adata = sc.read_h5ad(DATA / f"context_{ctx}.h5ad")
    assert list(adata.var_names) == list(gene_space.genes), f"{ctx}: gene order mismatch"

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
        f"sparsity {1 - nnz / (adata.n_obs * adata.n_vars):.3f} | "
        f"median UMI {qc[ctx]['total_counts'].median():,.0f} | "
        f"{qc[ctx]['ntc_id'].nunique()} guides"
    )
    del adata
    gc.collect()

# %% [markdown]
# ## QC: cell quality is very similar across the three contexts
#
# The organisers evidently balanced the sampling -- median UMI sits around 20,000 for all of them.

# %%
fig, axes = plt.subplots(1, 2, figsize=(11, 3.6))
for ctx in VAL_CONTEXTS:
    kde(qc[ctx]["total_counts"], axes[0], ctx)
    kde(qc[ctx]["n_genes"], axes[1], ctx)
axes[0].set(xlabel="UMI / cell", ylabel="density", title="sequencing depth")
axes[1].set(xlabel="genes detected / cell", ylabel="", title="gene coverage")
for ax in axes:
    ax.legend(title="context")
sns.despine()
plt.tight_layout()
plt.savefig(FIGDIR / "qc_distributions.png", dpi=140)

print(
    pd.DataFrame(
        {
            "median UMI": {c: qc[c]["total_counts"].median() for c in VAL_CONTEXTS},
            "median genes": {c: qc[c]["n_genes"].median() for c in VAL_CONTEXTS},
            "UMI p5": {c: qc[c]["total_counts"].quantile(0.05) for c in VAL_CONTEXTS},
            "UMI p95": {c: qc[c]["total_counts"].quantile(0.95) for c in VAL_CONTEXTS},
        }
    )
    .round(0)
    .astype(int)
)

# %% [markdown]
# ## Is there batch structure among the 46 non-targeting guides?
#
# If the guides differ a lot, then drawing 400 cells from the controls later needs **stratified**
# sampling rather than plain random sampling.

# %%
fig, axes = plt.subplots(1, 3, figsize=(13, 3.2), sharey=True)
for ax, ctx in zip(axes, VAL_CONTEXTS, strict=True):
    v = guide[ctx].sort_values().to_numpy()
    ax.bar(range(len(v)), v, color=PALETTE[ctx])
    spread = v.max() / v.min()
    ax.set(
        xlabel="NTC guide (ordered by median UMI)", title=f"{ctx}  highest/lowest = {spread:.2f}x"
    )
axes[0].set_ylabel("median UMI")
sns.despine()
plt.tight_layout()
plt.savefig(FIGDIR / "guide_batch.png", dpi=140)

for ctx in VAL_CONTEXTS:
    v = guide[ctx]
    cv = v.std() / v.mean()
    print(
        f"{ctx}: guide median UMI {v.min():,.0f}-{v.max():,.0f} (coefficient of variation {cv:.3f})"
    )

# %% [markdown]
# ## How far apart are the three contexts?
#
# This decides whether "cross-context transfer" is a real problem at all.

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
axes[0].set_title("pseudobulk log1p(CPM) correlation")

axes[1].scatter(log_cpm["B"], log_cpm["C"], s=1, alpha=0.08, color="tab:purple", rasterized=True)
axes[1].plot([0, 11], [0, 11], "k--", lw=0.8)
axes[1].set(
    xlabel="context B  log1p(CPM)",
    ylabel="context C  log1p(CPM)",
    title=f"the most similar pair, B vs C (r = {corr.loc['B', 'C']:.3f})",
)
sns.despine(ax=axes[1])
plt.tight_layout()
plt.savefig(FIGDIR / "context_similarity.png", dpi=140)

# %% [markdown]
# ## What kind of cells are these three?
#
# The organisers do not publish the cell-line names (only the A/B/C codes), but the expression
# profiles talk.

# %%
MARKERS = {
    "T cell": ["CD3D", "CD3E", "LCK", "ZAP70", "TRBC1", "DNTT"],
    "epithelial / mesenchymal": ["KRT7", "KRT8", "KRT17", "VIM", "FOLR1", "CDKN2A"],
    "squamous / basal": ["KRT5", "KRT13", "KRT15", "TP63", "COL17A1", "IRF6"],
    "erythroid": ["HBG1", "HBG2", "GATA1", "GYPA"],
    "hepatocyte": ["ALB", "APOA1", "TTR", "HNF4A"],
    "Y chromosome": ["RPS4Y1", "DDX3Y", "UTY", "EIF1AY", "KDM5D"],
}
rows, labels = [], []
for group, genes in MARKERS.items():
    for g in genes:
        if g in gidx:
            rows.append([np.log10(cpm[c][gidx[g]] + 1) for c in VAL_CONTEXTS])
            labels.append(f"{g}  ({group})")

fig, ax = plt.subplots(figsize=(6.5, 0.32 * len(labels) + 1))
sns.heatmap(
    pd.DataFrame(rows, index=labels, columns=list(VAL_CONTEXTS)),
    cmap="rocket_r",
    annot=False,
    ax=ax,
    cbar_kws={"label": "log10(CPM + 1)"},
)
ax.set_title("marker gene expression")
plt.tight_layout()
plt.savefig(FIGDIR / "markers.png", dpi=140)

for group, genes in MARKERS.items():
    vals = {c: max(cpm[c][gidx[g]] for g in genes if g in gidx) for c in VAL_CONTEXTS}
    print(f"{group:24s} highest CPM  " + "  ".join(f"{c} {vals[c]:7.0f}" for c in VAL_CONTEXTS))

# %% [markdown]
# ## Basal expression of the 300 targets
#
# A gene with low basal expression gives a weak signal after knockdown -- those are the hardest to
# predict.

# %%
tidx = np.array([gidx[t] for t in targets])
tcpm = pd.DataFrame({c: cpm[c][tidx] for c in VAL_CONTEXTS}, index=targets)

fig, axes = plt.subplots(1, 2, figsize=(11, 3.6))
for ctx in VAL_CONTEXTS:
    kde(np.log10(tcpm[ctx] + 0.1), axes[0], ctx)
axes[0].set(
    xlabel="log10(CPM + 0.1)", ylabel="density", title="basal expression of the 300 targets"
)
axes[0].legend(title="context")

hardest = tcpm.min(axis=1).nsmallest(12)[::-1]
axes[1].barh(range(len(hardest)), hardest.to_numpy(), color="tab:red", alpha=0.7)
axes[1].set_yticks(range(len(hardest)), hardest.index, fontsize=8)
axes[1].set(
    xlabel="lowest CPM across the three contexts", title="the 12 hardest targets to predict"
)
sns.despine()
plt.tight_layout()
plt.savefig(FIGDIR / "target_expression.png", dpi=140)

print(tcpm.describe().loc[["50%", "min", "max"]].round(1))
print(f"\ntargets below 1 CPM in any context: {(tcpm < 1).any(axis=1).sum()}")
print(f"targets below 1 CPM in all three contexts: {(tcpm < 1).all(axis=1).sum()} <- no free ones")

# %% [markdown]
# ## Conclusions
#
# 1. **Cell quality is nearly identical across the three contexts** (median UMI around 20,000 for
#    all) -- score differences will not come from sequencing depth.
# 2. **But biologically they are far apart** (pseudobulk correlation only 0.75-0.84).
#    Cross-context transfer is this challenge's real problem, not a formality.
# 3. **A = a T-cell line (male), B = epithelial (female), C = squamous epithelium (male)**.
#    Public Perturb-seq is dominated by K562 / RPE1, and epithelial lines like B and C are scarce --
#    which directly affects the choice of training data.
# 4. **There are no free "already unexpressed" questions**: the number of the 300 targets below
#    1 CPM in all three contexts is 0.
