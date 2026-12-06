# How much of a perturbation effect survives across cell lines

> 2026-09-16. This is the premise of the whole delta lookup strategy.
> To re-run: `uv run python scripts/03_measure_transfer.py`

## Method

Replogle knocked down the same batch of genes in **K562** and in **RPE1**. For every shared
perturbation, compare its log2FC vector between the two cell lines (each relative to its own
non-targeting controls).

**The mismatched control is mandatory.** "Paired correlation = 0.10" on its own cannot tell
weak signal from noise, so we also compute gene A in K562 vs gene B in RPE1 (random pairing).
The gap between the two is the real signal.

Scale: 1,714 shared perturbations x 7,093 shared measured genes.

## Results

| | Median | Mean | IQR |
|---|---|---|---|
| **Matched** (same gene) | **+0.1032** | +0.1277 | [+0.051, +0.187] |
| **Mismatched** (random) <- control | +0.0199 | +0.0329 | [-0.008, +0.063] |
| **Gap** | **+0.0832** | | |

**35.5%** of perturbations exceed the 95th percentile of the mismatched control.

### Reading

**The signal is weak but real**, and about a third of perturbations transfer meaningfully.
One source is not enough; several screens need merging -- consistent with the outside
analysis' conclusion.

## What transfers best is the core machinery

```
SMG5    +0.665     nonsense-mediated decay
GEMIN5  +0.548     snRNP assembly
UPF2    +0.544     nonsense-mediated decay
HSPA9   +0.483     mitochondrial chaperone
INTS3   +0.483     Integrator complex
CASC3   +0.475     exon junction complex
DBR1    +0.470     lariat debranching
DHX15   +0.467     splicing
INTS8   +0.456     Integrator complex
MED19   +0.455     Mediator complex
```

**Every one is core RNA processing, splicing or transcription machinery.** That makes sense --
knocking out core machinery produces a stereotyped response (stress, translational arrest) that
is conserved across cell types. Cell-type-specific regulators do not transfer.

→ **A possible strategy**: transfer quality is predictable from gene function. Trust the lookup
table for knockdowns of core machinery, and be conservative for cell-type-specific genes
(predict no change, avoiding the double penalty for a sign error).

## A hypothesis that was refuted

Outside analysis says "consistency across cell types is 0.016-0.037", which is **almost exactly
our mismatched control** (0.020-0.033), while our matched value is 0.103 -- five times higher.

I had assumed the difference came from QC -- that we filter out knockdowns that did not take.
**Measurement proved that wrong**:

| `max_fold_expr` | 1.0 (no filter) | 0.8 | 0.5 | 0.3 | 0.15 |
|---|---|---|---|---|---|
| Perturbations | 2,003 | 1,948 | 1,714 | 1,316 | 666 |
| Matched - mismatched | +0.0805 | +0.0798 | +0.0832 | +0.0844 | +0.0846 |

The gap holds steady at 0.08. The reason for the discrepancy is unknown; they may be measuring
a different statistic.

**But the test gave a more useful answer**:

> **Do not filter hard on knockdown efficiency.** Going from 2,003 down to 666 perturbations
> did not improve the signal at all, and cost two thirds of the coverage.

## Implications for the model

1. The lookup table is viable, but **the signal from K562 alone is weak** -- expect to land
   somewhere near the rank 167 the outside analysis mentions
2. **Do not filter hard on knockdown efficiency**; coverage matters more than purity
3. Core-machinery perturbations are trustworthy; cell-type-specific genes need caution
4. The next thing to measure: **adding a second and third dataset, does the gap move above 0.08**


---

# Pairwise transfer matrix across four cell lines (2026-09-17)

scPerturb has **Nadig & O'Connor 2024**'s Jurkat and HepG2 Perturb-seq. Overlap with our 300
targets is **0%** (it uses the same panel as Replogle essential), **but it makes four cell lines
share the same batch of ~2,000 perturbations** -- exactly the structure needed to measure
"conservation across cell types".

| Pair | Matched median | Mismatched median | **Gap** | Shared perturbations |
|---|---|---|---|---|
| K562 – RPE1 | +0.098 | +0.019 | **+0.080** | 2,003 |
| **K562 – JURKAT** | +0.099 | +0.010 | **+0.089** | 2,122 |
| K562 – HEPG2 | +0.083 | +0.014 | **+0.069** | 1,936 |
| RPE1 – JURKAT | +0.089 | +0.014 | **+0.075** | 1,939 |
| RPE1 – HEPG2 | +0.120 | +0.029 | **+0.091** | 1,796 |
| JURKAT – HEPG2 | +0.064 | +0.007 | **+0.056** | 1,901 |

## Three conclusions

**① Our RPE1 mock is a fair proxy.** K562→Jurkat (context A's actual cell line) is +0.089,
nearly identical to K562→RPE1's +0.080. Conclusions from the mock can safely be carried to A.

**② "Find a closer cell type" pays no dividend at this level.** All six pairs land in
0.056-0.091, with no pair clearly closer than another. What transfers is a small block of core
responses shared by all cells, largely independent of lineage distance. This refutes the
expectation that "Jurkat data would give ten times the signal" -- at least on the essential
panel.

**③ Four lines give "scaling by confidence" a chance to work.** Two lines only learn the
private relationship between K562 and RPE1 (which failed on H1); a consensus over four lines
and six pairwise relationships has a chance of learning what is genuinely conserved. It can be
validated on H1 (a fifth, entirely independent line).

## Method

Jurkat / HepG2 are single-cell, aggregated to pseudo-bulk with a sparse indicator matrix for the
group-by sum (263k x 8,882 without densifying), then CPM and log2FC against the controls;
K562 / RPE1 use the pseudo-bulk from Figshare. Each pair uses only genes measured on both sides.
The mismatched control uses a random permutation.
