# Validation data inventory (checked 2026-09-13)

Source: the virtualcellchallenge.org validation set, released 2026-08-20.
The raw files live in `data/controls/` (**not version controlled**, 631 MB). The small
reference files are copied into `data/reference/` and tracked.

## Files

| File | Size | Contents |
|---|---|---|
| `context_A.h5ad` | 225 MB | 18,400 cells x 18,533 genes |
| `context_B.h5ad` | 211 MB | same |
| `context_C.h5ad` | 226 MB | same |
| `gene_names.csv` | 119 KB | 18,533 gene symbols = **the official gene space** |
| `pert_counts.csv` | 1.9 KB | the 300 target genes to predict (**one column only, no n_cells**) |
| `manifest.json` | 715 B | official metadata |

## h5ad structure

- `X` = **raw counts** (float32 but all integers, min=1), not normalized
- `obs`: `context` (single value), `target_gene` (all `non-targeting`), `ntc_id` (46 guides x 400 cells each)
- `var_names` matches `gene_names.csv` **word for word and order for order** (in all three contexts)
- `layers` / `obsm` / `uns` are **all empty**; there is no extra metadata
- Median UMI/cell: A 20,109 / B 19,946 / C 20,034
- Sparsity: A 0.678 / B 0.702 / C 0.683 (→ a non-zero fraction of about 0.32)

## Gene space

`gene_names.csv` is ordered by **the original Ensembl ID annotation order** (TSPAN6 → TNMD →
DPM1 → SCYL3 = ENSG00000000003/5/419/457, ...), **not alphabetically**.

→ We do not need to build our own gene space; use the official file, frozen. Never `sorted()`
anywhere.

## What kind of cells the three contexts are

Pearson between contexts on pseudobulk log1p(CPM): **A–B 0.78 / A–C 0.75 / B–C 0.84**
→ the three lines are far apart, so cross-context transfer is a real problem.

Inferred from marker expression (CPM, not an official announcement):

| Context | Call | Evidence |
|---|---|---|
| **A** | T-cell line, male (looks like Jurkat) | CD3D 943, CD3E 759, LCK 429, ZAP70, TRBC1, DNTT, IKZF1; Y genes present |
| **B** | Epithelial/mesenchymal, female (looks like HeLa) | KRT7 2554, KRT8 2533, KRT17 1536, VIM 6132, FOLR1, CDKN2A high; **no Y genes at all** |
| **C** | Squamous epithelium / basal keratinocyte, male | KRT5, KRT13, KRT15, TP63, COL17A1, IRF6, CSTA; VIM only 2 CPM (extremely epithelial) |

**What this means for choosing public training data**: Replogle's K562/RPE1 resemble none of
the three. Epithelial lines (B/C) are especially scarce in public Perturb-seq -- this has to be
faced squarely when choosing datasets.

## Basal expression of the 300 targets

All 300 are inside the 18,533-gene space (300/300).

| Context | Median CPM | <1 CPM | <5 CPM | >100 CPM |
|---|---|---|---|---|
| A | 58.3 | 1 | 1 | 107 |
| B | 43.1 | 2 | 5 | 71 |
| C | 44.3 | 0 | 6 | 78 |

**Targets below 1 CPM in all three contexts: 0** -- there are no free questions where the gene
is unexpressed to begin with and the knockdown does nothing.

## Submission spec (verified on the official /evaluation page 2026-09-14)

**Our earlier inference from the manifest was wrong.** `ground_truth_cells: 138400` is the
**answer** Arc holds (including controls), not what we submit.

- **One h5ad covering three contexts**, not one file per context
- **No control cells** -- a `non-targeting` row rejects the whole submission. The downloaded
  control cells are **model input only**
- Shape = **360,000 x 18,533** (300 perturbations x 400 cells x 3 contexts)
- `obs["target_gene"]`: gene symbol (`ADNP`), not the construct id (`ADNP-1`)
- `obs["context"]`: reuse the downloaded file's label -- A/B/C in the validation phase, D/E/F in the final phase
- The perturbation list must match `pert_counts.csv` **exactly**; one extra or one missing is a rejection
- Exactly **400 cells** per perturbation per context
- `.X` must be **raw counts**: non-negative, integer, finite. **No `normalize_total` / `log1p`**
  (scoring happens in counts space)
- **stored entries <= 4,750,000,000** (about 13,194/cell). This is a density cap, not a
  file-size cap, and explicit zeros count. A dense array = 6,671,880,000 = 1.40x the cap, over
  the limit on its own
- **Per-cell count total <= 1,000,000** (`max_counts_per_cell`)

The tool is the **`vcc` CLI** (not last year's cell-eval):

```bash
vcc prep prediction.h5ad -g gene_names.csv --perts pert_counts.csv -o prediction.vcc
vcc submit prediction.vcc -m "my model v3" --wait
vcc skill install       # installs the skill for Claude Code; re-run after every CLI upgrade
```

`.vcc` is an outer format wrapping the h5ad. `vcc prep` validates locally, so problems surface
within seconds instead of after a multi-GB upload.

**Two submissions per team per day** (rolling over at UTC midnight), with only one in flight at
a time. Only runs that actually reach scoring count; ones blocked on a format error do not.

### One inconsistency to verify

The Var illustration on the official /evaluation page shows
`[SAMD11, NOC2L, KLHL17, PLEKHN1, ...]` (genomic position order), but the `gene_names.csv` we
downloaded and all three h5ad files' `var_names` are `[TSPAN6, TNMD, DPM1, SCYL3, ...]`
(Ensembl ID order).

The page's own text says "in the order given by gene_names.csv" → **trust the file**; the
illustration is presumably just stale. But confirm `vcc prep` does not complain on the first run.

## Scoring: the six metrics

Computed by **cell-eval2**'s `vcc2026` profile. **The perturbed gene's own row is excluded from
all six metrics** (reporting that "the knocked-down gene really went down" is an experimental
premise, not a prediction).

| Short | Metric | What it penalises |
|---|---|---|
| `pds` | Perturbation discrimination | Whether the predicted effect is closer to its own true effect than to another perturbation's. Ranks against the full panel by cosine distance and looks at where the truth lands |
| `mse` | Expression accuracy | Squared distance between predicted and true expression profiles, after subtracting the sampling floor caused by finite cell counts, then normalised by the true effect size. **One ratio for the whole panel**, not per perturbation |
| `nmae` | DE log-FC accuracy | Normalised MAE of log2 fold change over the genes the reference calls significant. Looks at whether the **effect size** is right, not just the direction |
| `fid` | DE direction fidelity | Among the genes the prediction calls significant, the fraction whose direction agrees with the truth (the truth side need not be significant). **Weighted by yield**, so calling only a handful accurately is not enough |
| `reach` | DE direction reach | Orders the reference's significant genes by "the prediction's own confidence" and finds the deepest cut at which direction agreement stays above a threshold, divided by the reference's own significant count |
| `jac` | DE significance overlap | Jaccard of the gene sets both sides call DE. The denominator is the union, so **over-calling is penalised** |

One for expression, one for discrimination, **four all hitting differential expression**.

### Reference scaling -- this is the year's most important design decision

Each metric is scaled **within its own context** against two measured points:

```
0  = level with "that context's mean profile" (predicting the same mean for every perturbation)
1  = level with a real replicate experiment (the mean of five disjoint half-splits of the real data)
>1 = better than a real replicate experiment
<0 = worse than the context mean
```

**The total is the unweighted mean of 18 numbers: 6 metrics x 3 contexts.** It is not weighted
by perturbation count or cohort size.

Practical implications:

- **1.0 is not a ceiling, and this is not a percentage.** Only `mse` is bounded on both sides
  (0-1); the other five are unbounded above
- **Negative scores are normal**, not errors. Four of the metrics are also unbounded below, to
  differing depths
- Never read the score as "% correct"
- **The meaning of a baseline has changed**: submitting the context mean profile scores 0 by
  definition. So `mean_baseline` is not "a bad baseline", it is **the origin of the score's
  coordinate system**
- Validation and final-phase scores are **not comparable** (different cell lines, a different
  panel, and `pds` is a within-panel ranking). A final score below the validation score does
  not mean the model got worse

## Local performance, measured (M1, 8 GB RAM)

| Operation | Time | Peak memory |
|---|---|---|
| Load one context's sparse matrix | 2.6s | 0.49 GB |
| CPM normalize + log1p | 3.2s | 1.34 GB |
| Per-gene mean + variance | 2.5s | — |
| Peak across the whole run | | **1.94 GB / 8 GB** |

→ The M1 handles classical statistical baselines with room to spare. **The real bottleneck is
disk** (18 GB left, 91% full), which has to be dealt with before downloading Replogle
genome-scale (50-100 GB).
