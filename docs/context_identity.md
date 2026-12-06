# Which three cell lines are A / B / C

> 2026-09-16. The organisers only give anonymous codes, but **a control cell's expression
> profile *is* that cell line's identity**. Comparing it against the Human Protein Atlas'
> 1,206 cell lines is enough.
>
> To re-run: `uv run python scripts/02_identify_contexts.py --hpa rna_celline.tsv`
> **Re-run this the moment the final test set (D/E/F) is released.**

## Results

| Context | Identity | rho | Lead over second place |
|---|---|---|---|
| **A** | **Jurkat** (T-cell leukaemia) | 0.888 | +0.014 → second place is also Jurkat |
| **B** | **HeLa** (cervical cancer, HPV+) | 0.860 | **+0.188** |
| **C** | **CAL-33** (head and neck squamous cell carcinoma) | 0.853 | +0.067 |

### context A = Jurkat

```
 1. Jurkat E6.1      0.8883  <-
 2. JURKAT           0.8746
 3. PF-382           0.7344
```

HPA holds **two independent Jurkat records**, and they take first and second place -- an
internal validation of the method itself. Third place, PF-382 (another T-ALL line), drops to
0.734.

### context B = HeLa

```
 1. HeLa             0.8604  <-
 2. SiHa             0.6727
```

A lead of 0.19, the cleanest of the three. Second place SiHa is also an HPV-positive cervical
cancer, which is biologically sensible.

### context C = head and neck squamous cell carcinoma

```
 1. CAL-33           0.8525  <-     head and neck SCC
 2. CAL-27           0.7853        head and neck SCC
 3. PE/CA-PJ15       0.7655        oral SCC
 4. PE/CA-PJ34       0.7590        oral SCC
 5. KYSE-510         0.7430        oesophageal SCC
 6. BICR 56          0.7412        head and neck SCC
 7. BICR 22          0.7409        head and neck SCC
 8. HSC-4            0.7385        oral SCC
```

**All eight top hits are squamous cell carcinomas.** Even if it is not exactly CAL-33, the
tissue type is settled.

## Method

- Data: [HPA `rna_celline.tsv`](https://www.proteinatlas.org/download/tsv/rna_celline.tsv.zip)
  (196 MB, no registration needed)
- Uses only **the 3,000 genes that vary most between cell lines** -- the whole transcriptome
  gets flooded by housekeeping genes and every pair of lines looks alike
- **Spearman** rather than Pearson: HPA is bulk RNA-seq while ours is 10x single-cell
  pseudobulk, and cross-platform bias is systematic, so comparing ranks only is safer
- Runs in about a minute (Mac M1)

## What this means for strategy

| Context | Matching public perturbation data |
|---|---|
| **A** Jurkat | ✅ `datlinger_2017` *is* Jurkat; `shifrut_2018` is CD8 T cells |
| **B** HeLa | ⚠️ some CRISPR screens exist, on a smaller scale |
| **C** HNSCC | ❌ **almost certainly no large-scale Perturb-seq** |

**C will be the hardest context**, and we know that now rather than waiting for the scores.

Outside analysis puts effect consistency across cell types at only 0.016-0.037, against
0.25-0.33 within a type (see `results.md`). So:

- A has a chance at **ten times** the signal strength using Jurkat data
- C can only rely on cross-type transfer and is expected to be the weakest
- When merging several public screens, the weights should be adjusted by "tissue similarity to
  the target context"

## Earlier guesses vs what is now confirmed

The early guesses came from marker genes (see `data_inventory.md`):

| | Guess | Confirmed |
|---|---|---|
| A | T-cell line, male, "looks like Jurkat" | ✅ **it is Jurkat** |
| B | Epithelial, female, "looks like HeLa" | ✅ **it is HeLa** |
| C | Squamous epithelium, male | ➕ **head and neck SCC** (markers cannot show the tissue of origin) |

The marker guesses got A and B right, but could only say "squamous epithelium" for C. The
whole-transcriptome comparison additionally gives the **tissue of origin**, and that is exactly
what decides whether matching data exists.
