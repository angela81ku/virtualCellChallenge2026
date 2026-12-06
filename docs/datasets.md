# Public Perturb-seq dataset inventory

> First written 2026-09-16, **substantially revised 2026-09-21**. It exists to answer one
> question: **which public datasets have measured the 300 targets we need to predict?**
>
> ⚠️ Two of the first version's conclusions were later refuted by our own measurements; see
> [What we actually measured later](#what-we-actually-measured-later-2026-09-20) and
> [Dataset count is not the main lever](#dataset-count-is-not-the-main-lever).

## Conclusions first

| Dataset | Perturbed genes | Overlap with the 300 targets |
|---|---|---|
| Replogle **K562 genome-wide** | ~6,800 (the paper says ~9,866) | **214 / 300 (71%)** ✅ |
| Replogle K562 **essential** | 1,907 | **0 / 300 (0%)** ❌ |
| Replogle RPE1 **essential** | 2,021 | **0 / 300 (0%)** ❌ |

**Arc evidently avoided the essential panel deliberately.** The check comes out at 0 in both
directions -- not one of our targets is in it, and not one Replogle essential gene is in our list.

That makes sense: if the targets all sat in the most commonly used public dataset, the challenge
would degenerate into a lookup.

> Harmonizome shows 6,793 genes for genome-wide while the paper says ~9,866 -- it has probably
> filtered out non-significant signatures. So the **real overlap can only be >= 71%**.

**Correction (2026-09-20, measured directly)**: after downloading the pseudo-bulk and comparing
properly, K562 genome-wide is **272 / 300 (91%)**, not 214. The number in the table above comes
from Harmonizome's thresholded signatures and underestimates it.

### What this means for the download plan

- ❌ **Do not download the essential subsets** (K562 + RPE1, about 11 GB) -- completely useless
  for a lookup table
- ✅ **Do download K562 genome-wide** (30-50 GB) -- a 250 GB EBS volume holds it

This refutes `infra_requirements.md`'s early claim that "genome-wide is unnecessary".

## How we checked

No raw data download needed. Harmonizome has processed perturbation signatures, and each gene
set's name is formatted `<id>_<GENE>_<guides>`:

```bash
curl -s "https://maayanlab.cloud/Harmonizome/api/1.0/dataset/<dataset-name>" \
  | python3 -c "import json,sys; ..."
```

The signatures themselves (a logFC vector per knockdown) are also on Harmonizome, and **that is
exactly what a delta lookup table needs** -- worth evaluating whether they can be used directly,
saving a 30-50 GB download.

## Candidate datasets (`pertpy` has built-in loaders)

`pertpy.data` has 56 loaders. The ones relevant here (human, genetic perturbation):

| Loader | Cell line | Mechanism | Notes |
|---|---|---|---|
| `replogle_2022_k562_gwps` | K562 | **CRISPRi** | **the main one**, 71% overlap |
| `replogle_2022_k562_essential` | K562 | CRISPRi | 0% overlap, skip |
| `replogle_2022_rpe1` | RPE1 | CRISPRi | 0% overlap, skip |
| `datlinger_2017` | **Jurkat** | CRISPR KO | context A is quite likely Jurkat |
| `shifrut_2018` | CD8 T cells | CRISPR KO | also a T-cell lineage |
| `frangieh_2021` | melanoma | Perturb-CITE-seq | 750 perturbations |
| `papalexi_2021` | THP-1 | ECCITE-seq | myeloid |
| `tian_2021_crispri` | neurons | CRISPRi | 374 gRNAs |
| `norman_2019` | K562 | CRISPRa | the opposite mechanism, but has double perturbations |
| `adamson_2016_*` | K562 | CRISPRi | UPR-related, small scale |
| `dixit_2016` | K562 | CRISPR KO | early data, small scale |

There is also the 2025 VCC H1 hESC dataset (the organisers state plainly it may be used).

---

## Which Replogle file to download: **pseudo-bulk, not single-cell**

Figshare has 12 files for the same paper. The key difference:

| File | Size |
|---|---|
| `K562_gwps_raw_bulk_01.h5ad` | **0.37 GB** <- the one we want |
| `K562_gwps_raw_singlecell_01.h5ad` | 65.83 GB |
| `K562_essential_*_bulk` | 0.08 GB (but 0% overlap, skip) |
| `rpe1_*_bulk` | 0.10 GB (but 0% overlap, skip) |

**A 178x difference.** A delta lookup table only needs "each perturbation's mean expression
profile", which is the pseudo-bulk. We do not need the single-cell heterogeneity -- that can come
from **the target context's own control cells** (`ControlSampleModel` already does this).

→ **This step does not need EC2.** 357 MB processes fine on the Mac.

```bash
curl -sL -o data/public/K562_gwps_raw_bulk.h5ad   https://ndownloader.figshare.com/files/35774443
```

### Contents

```
AnnData  11,258 perturbations x 8,246 genes
obs: fold_expr (knockdown efficiency), num_cells_filtered, control_expr, ...
var: gene_name (symbol), indexed by Ensembl ID
```

| Measurement | Value | Meaning |
|---|---|---|
| **Perturbation overlap** | **271 / 300 (90%)** | nine tenths of the targets have a table entry |
| **Gene overlap** | **7,590 / 18,533 (41%)** | only four tenths of the output vector can be filled with a delta; the rest predict "no change" |
| Knockdown efficiency | median `fold_expr` **0.155** | the target gene is knocked down to 15.5%, and 84% of perturbations cut it at least in half |

**41% gene coverage is the main limitation**, but it may not matter much for `pds` -- that
measures direction, and four tenths with real signal is enough to tell 300 perturbations apart.
The impact on `nmae`/`mse` is larger.

Replogle only measured genes expressed in K562, so the 10,943 uncovered ones are mostly
low-expression genes, which probably do not move much in our contexts either.

## Harmonizome's signatures are not good enough (ruled out)

We tried using the Harmonizome API as the delta table, to save the raw data download. The
conclusion is no:

- Only **thresholded +/-1**, not continuous logFC → useless for `nmae`/`mse`
- A median of about 210 genes (1.1% of 18,533), but with enormous variance --
  `MTM1` has just 1 and `PAPOLA` has 555
- The up/down ratio is about 85:15, which is unusual for a CRISPRi knockdown; the source of this
  is unclear

Those 20 minutes were not wasted though: they gave the first overlap estimate, and **this was
done before deciding whether to download 30-50 GB**.

## scPerturb (one-stop harmonised collection)

[scPerturb](https://scperturb.org) (Zenodo `13350497`, 54 files, 43 GB) harmonises 44+
single-cell perturbation datasets into one format. Listing the files with the Zenodo API shows
everything without downloading.

The ones useful to us:

| File | Cell line | Size | Overlap with the 300 targets | Use |
|---|---|---|---|---|
| `NadigOConner2024_jurkat` | **Jurkat** (= context A) | 1.29 GB | **0%** (essential panel) | measure transfer, learn conservation |
| `NadigOConner2024_hepg2` | HepG2 | 0.85 GB | 0% | same, as a fourth line |
| `ReplogleWeissman2022_K562_gwps` | K562 | 8.81 GB | 89% | the same data as on Figshare |
| `JoungZhang2023_atlas` | hESC, TF **overexpression** | 5.80 GB | not checked | the opposite direction, not used for now |

The four-line transfer matrix is in `transfer.md`.

## To do

- [ ] Compute the 300-target overlap for every candidate in the table above (also via Harmonizome or metadata, no downloads needed)
- [x] ~~Evaluate Harmonizome's signatures~~ not good enough (thresholded +/-1, a median of only 210 genes)
- [x] ~~Which Replogle file to download~~ **pseudo-bulk, 357 MB**, not the 65.8 GB single-cell version
- [x] ~~Confirm whether context A really is Jurkat~~ **it is** (rho 0.888). B=HeLa, C=head and neck SCC. See `context_identity.md`
- [x] ~~Jurkat matching data~~ Nadig 2024 Jurkat: 0% target overlap, but it lets us measure K562→Jurkat transfer = +0.089 (comparable to RPE1)
- [ ] Find a HeLa CRISPR screen -- matching data for B
- [ ] Head and neck SCC almost certainly has no large-scale Perturb-seq → C can only rely on cross-type transfer
- [x] ~~The 86 targets not covered by genome-wide~~ there are actually only 28. CD4 covers 27 of
      them, but adding it did not improve the score (see below)
- [x] ~~Find a HeLa CRISPR screen~~ no public genome-scale CRISPRi exists
- [ ] If we can get an accession for the KOLF2.1J iPSC atlas, evaluate it again (a better prior than CD4, though not a high one)

## What we actually measured later (2026-09-20)

### For the official 300 targets, our lookup table is effectively a single cell line

We only discovered this on 9/20, and it invalidates every earlier "multi-source" experiment:

| Data | ∩ official 300 |
|---|---|
| K562 gwps | **272** |
| RPE1 / Nadig Jurkat / Nadig HepG2 | **0** |

The four-line transfer matrix and the four-line consensus experiments were all done on **other**
perturbations. For the 272 targets we actually submit, the delta values have only ever come from
the one K562 line.

### Found and processed GSE314342 (CD4+ T cell genome-scale CRISPRi)

| | |
|---|---|
| Scale | 12,748 genes / 33.4M cells / CRISPRi |
| **∩ official 300** | **297** (270 averageable with K562, 27 are new coverage) |
| Processing | all 94 Rest files succeeded, assigning 9.29M/11.49M (80.9%) |
| Script | `scripts/11_build_cd4_table.py` |

### But both variants were rejected once added

|  | H1 | RPE1 |
|---|---|---|
| K562 only | **+0.1707** | **+0.0974** |
| + CD4 (full merge) | +0.1626 | +0.1021 |
| + CD4 (pinned coverage) | +0.1411 | +0.0898 |

The criterion is "both holdouts must improve". The first rose on one side and fell on the other;
the second fell on both. Detailed mechanisms in `decisions.md` and `negative_results.md`.

## Dataset count is not the main lever

**The first version closed by quoting outside analysis: "a weighted average of six screens ->
rank 45, so dataset count is the main lever." Our own measurements refuted that.**

After adding an independent source with higher coverage (297 vs 272) and larger scale, the score
**did not improve**. The reason is that `pds` is a **within-panel ranking** -- it rewards "are
the 300 predictions distinguishable from each other", not "how accurate each prediction is".
Adding a source makes each estimate more accurate, but does not guarantee more discrimination.

This is the same mechanism we saw in the context adaptation and weak-effect floor experiments
(all three times, `pds` dominated the result).

→ **Before investing in more data, ask "will this increase discrimination between
perturbations?", not "will this make the estimates more accurate?"**

## Also investigated and inapplicable (2026-09-20 to 21)

| Source | Why not |
|---|---|
| `arcinstitute/Perturb-Sapiens` | cytokine/drug perturbations, not CRISPR knockdown |
| `arcinstitute/State-Parse-Filtered` | PBMC, 367 GB, wrong perturbation type |
| **VIPerturb-seq** (bioRxiv 2026.02.12.705613) | **K562** again + 10x Flex -- not a new cell line. We already have K562 gwps, and adding more only reduces technical noise, while the bottleneck is biological cross-cell-line transfer |
| **KOLF2.1J iPSC atlas** (Nat Biotech 2026, `10.1038/s41587-026-03199-w`) | **the best candidate** (a cell line + standard 10x HT 3' chemistry + 11,739 genes), but **no public download location can be found**: the preprint's Data Availability says only "available via P.M.", PMID 42386990 has no GEO link, and it is not in any of CZ CELLxGENE's 393 collections |
| hPSC cross-background CRISPRi map (Cell Genomics 2025) | no accession found |
| trans-eQTL / GWAS / JAX QTL Viewer | see "the filter for new tools" in `negative_results.md` |

**Conclusion: there is currently no second dataset that is "a cancer cell line + genome-scale
CRISPRi + publicly downloadable".** The iPSC atlas is the only candidate matching on both cell
type and sequencing chemistry, but the files are unobtainable (either ask the authors, or read
the published version's Data Availability from an institution with a subscription).
