# Seven negative results

2026-09-16 · Seven modelling ideas tried in two days; all seven rejected locally.

The best model is still the simplest version, written on day one: one log2FC lookup table
computed from public Perturb-seq, applied to real control cells
(`src/vcc/models/delta_lookup.py`).

The seven ideas were not random stabs -- each had a clear biological rationale. But each was
blocked by the same thing: **perturbation effects are conserved across cell lines only at
r~0.10**. At that signal-to-noise ratio, any method that needs to "estimate a quantity first,
then use it to correct something" has an estimation error larger than the signal it is trying to
correct.

There are three reasons to write this down:

- These seven experiments **spent no official submission quota at all** (only 2 per team per
  day). What made that possible was a local evaluation loop that had been validated first.
- One of the ideas scored **positive** on the first holdout and flipped negative on another.
  That is the fingerprint of data leakage, not noise. With only one holdout it would have been
  treated as an improvement and submitted.
- Negative results tell us what not to do next. All seven were inside the same model family and
  all hit the same wall -- the conclusion is to change model family, not to keep tuning this one.

---

## 1. The evaluation loop

Seven experiments, zero official quota spent. This is the one piece of engineering here that
genuinely worked, so it goes first.

A team can submit twice a day, and validation scores are not comparable with final-phase scores
(different cell lines, a different panel, and `pds` is a within-panel ranking). Treating
submissions as an experimental instrument simply does not work. So we built a local simulated
challenge first (`scripts/04_mock_challenge.py`):

1. Take one of the four cell lines with public Perturb-seq out as the holdout
2. Build a delta lookup table from the remaining three
3. Predict the holdout's 300 perturbations
4. Use the holdout's real data as the answer and hand it to `cell-eval2`'s `vcc2026` preset

The key is that step 4 uses **the same official scorer with the same preset**, not metrics we
reimplemented (see `src/vcc/eval/harness.py` and the three traps recorded in CLAUDE.md). A full
evaluation takes about 40 seconds.

### Two independent holdouts

Not one, two: **H1 hESC** (from the public 2025 VCC data) and **RPE1**. The two lines are far
apart in lineage, so a method that genuinely captures conserved biological signal should improve
both.

That control later blocked a mistake outright. **A method that gains on RPE1 and loses on H1 is
showing the fingerprint of data leakage** -- what it learned is the private structure of the cell
lines used to build the table, not a general rule. That is exactly how negative result #1 was
exposed.

### Validating that the local loop is trustworthy

If local scores do not track the leaderboard, none of this means anything. We followed two real
submissions:

| Model | Local expectation | Online `overall` | Rank |
|---|---|---|---|
| `control_sample` | clearly negative | -0.3143 | 884 |
| `delta_lookup` | clear improvement, `pds` / `fid` / `reach` up | **+0.0272** | **530** |

The local simulation **got the direction of all three metrics right**. The absolute values do not
match (local H1 is +0.1418 against only +0.0272 online) -- because the online contexts are three
more adherent cell lines. But the local loop's job is **ranking**, not predicting absolute
scores, and for that it is good enough.

---

## 2. The baseline: the delta lookup table

All seven rejected ideas were modifications of this model. Its logic comes first, or the failures
below make no sense.

It does not learn. It is a table plus a multiplication:

1. **Build the table (offline)** -- compute pseudo-bulk from public Perturb-seq, and for each
   knocked-down gene compute the transcriptome-wide log2FC vector it causes (relative to the
   non-targeting controls in the same batch). Average over several cell lines.
2. **Predict (online)** -- sample 400 cells with replacement from the official control cells and
   multiply each cell gene-wise by `2^log2FC`, then round back to integer counts.

Two choices here are deliberate. First, the substrate is **real control cells**, not resampling
from a mean profile -- dropout patterns, library size distribution and latent cell-cycle
heterogeneity are all real, and only the perturbation effect is applied on top. Second, what is
predicted is a ratio rather than an absolute expression level, so the target cell line's baseline
expression is respected automatically.

The assumption behind this model is a single sentence: **knocking down the same gene produces
conserved downstream effects across different cell lines**. All seven failed experiments were
attempts to relax that sentence -- into "partially conserved", "conditionally conserved", or
"derivable from the context". None succeeded.

Current parameters: `shrinkage = 1.0` (no shrinkage), `max_abs_log2fc = 3.0` (clipping extremes
only), and no gene filtering. Every additional knob was tried and turned back to its default.

---

## 3. The seven negative results

All measured on the clean H1 hESC holdout, with `delta_lookup`'s `overall` of **+0.1418** as the
baseline. The numbers in the table are changes relative to that baseline.

| # | Idea | H1 change | Diagnosis |
|---|---|---|---|
| 1 | Confidence scaling (2 cell lines) | -0.0032 | data leakage |
| 2 | Forbid upregulation of zero-expression genes | -0.0009 | noise |
| 3 | Response heterogeneity | -0.013 … -0.130 | targeting an unwinnable metric |
| 4 | Confidence scaling (4 cell lines) | +0.0015 | the confidence itself cannot be estimated |
| 5 | Guide averaging | -0.0012 | no material to average |
| 6 | Gene imputation | -0.00002 | errors multiply |
| 7 | Context adaptation | -0.013 | objective mismatch |

Only one of the seven is positive, and +0.0015 is below the noise floor.

### 1. Confidence scaling (2 cell lines) -- it learned private structure

**Idea**: not every gene's effect is equally trustworthy. If a gene responds consistently in K562
and RPE1, trust it; if not, shrink its prediction towards 0. Use each gene's cross-cell-line
correlation as the weight.

**Result**: gains on the RPE1 holdout. **-0.0032** on H1.

**Mechanism**: the weights were computed from K562 and RPE1, and RPE1 is itself one of the
holdouts. So what it learned is structure shared by those two lines that does not extend to a
third. This is textbook leakage, and its fingerprint is very specific: **the two holdouts give
opposite rankings**. With only one holdout, this idea would have been treated as an improvement
and submitted.

### 2. Forbid upregulation of zero-expression genes -- noise

**Idea**: a gene at count 0 in a control cell is still 0 after multiplying by `2^log2FC`, but
rounding gives it a chance of being pushed to 1. Forbid expression appearing out of nowhere.

**Result**: **-0.0009**.

**Mechanism**: that difference is smaller than the fluctuation from changing the random seed. It
is not a failed idea, it is an idea **with no effect** -- worth recording because it looks very
much like it ought to work.

### 3. Response heterogeneity -- it targeted an unwinnable metric

**Idea**: in real CRISPRi not every cell is knocked down. Some escape and look like controls. So
apply the effect to only some cells and leave the rest untouched, making the prediction's
cell-to-cell variation more like the real data.

**Result**: dialling `responder_fraction` from 1.0 down to 0.3, the score falls monotonically,
**-0.013 to -0.130**.

**Mechanism**: the idea is biologically right, but what it tries to improve is `mse`, and `mse`
is the only one of the six metrics bounded to [0, 1]. Measured, it is **0.0 throughout**, no
matter the setting -- its denominator is the cell-to-cell variation of a real replicate
experiment, and that variation is so large that no cell-level modelling reaches the threshold.
Meanwhile, having fewer cells carry the effect directly dilutes the pseudo-bulk log2FC and drags
all four DE metrics down. **Paying a price to rescue a metric that is structurally immovable.**

### 4. Confidence scaling (4 cell lines) -- the confidence itself cannot be estimated

**Idea**: idea #1 failed because the confidence came from only two lines. Four lines should let
us estimate the genuinely conserved part.

**Result**: **+0.0015**. The direction is right, but the magnitude is inside the noise.

**Mechanism**: four lines did eliminate the leakage (this time both holdouts move together). But
the conserved signal's own strength is only **r~0.12**. Allocating weights by a quantity at
r~0.12 means the weights' own estimation error is as large as the signal they are meant to
correct. This is the same shape as nine tenths of the failures that follow.

### 5. Guide averaging -- no material to average

**Idea**: the same target gene often has several sgRNAs. Averaging them cancels off-target
effects and guide-efficiency differences.

**Result**: H1 **-0.0012**, RPE1 **-0.012**.

**Mechanism**: we counted first -- only **8% of target genes actually have more than one guide**.
"Averaging" does nothing for the other 92%, while those 8% get modified and the rest do not,
creating an inconsistent scale within the panel. `pds` is a within-panel ranking and is very
sensitive to that inconsistency.
**Check the population size before writing code; this experiment need not have been run.**

### 6. Gene imputation -- errors multiply

**Idea**: the lookup table covers only 41% of the official 18,533 genes, and the rest can only
predict "no effect". Use gene-gene co-expression to infer the uncovered genes from the covered
ones. Ridge regression, with each target gene's top-k correlated covered genes as features
(`src/vcc/data/imputation.py`).

**Result**: coverage 41% → 98%. Score change **-0.00002**.

**Mechanism**: this is the clearest of the seven. The source genes' own cross-cell-line
conservation is only **r = 0.123**, and the imputed genes come out at **r = 0.014** (theoretical
ceiling 0.334). Two uncertainties multiply: the co-expression relationship is imperfect to begin
with, and multiplying it by an already-weak source signal gives something indistinguishable
from 0. **Raising coverage from 41% to 98% is a beautiful number that means nothing.**

### 7. Context adaptation -- objective mismatch

**Idea**: instead of assuming the effect is conserved, **learn how the effect changes with cell
line**. A four-term linear model per gene: `alpha*e + beta*Delta base + gamma*e*Delta base +
delta`, where `e` is the source effect and `Delta base` is the baseline expression difference
between target and source cell line. Fit by least squares across three lines
(`src/vcc/models/context_adapt.py`).

**Result**: **-0.013**. Three versions were tried (all four terms, `preserve_magnitude`, and
keeping only the perturbation-dependent terms) and all were negative.

**Mechanism**: least squares minimises squared error of log2FC, but `pds` is completely
insensitive to magnitude. The two objectives are inconsistent and pull in opposite directions:

- The fitted `alpha` has a median of only **0.130**, with **99.2% of genes at `alpha` < 0.5**.
  Least squares discovered that "make the effect smaller" reduces squared error -- helpful for
  `nmae`, entirely wasted on `pds`.
- The `beta*Delta base` and `delta` terms are **independent of the perturbation** -- they add the
  same vector to all 300 perturbations. Once added, every prediction shifts in the same
  direction, all their pairwise cosine distances shrink, and `pds`' discrimination collapses
  outright.

Removing those two terms and keeping only `e*(alpha + gamma*Delta base)` recovered some of the
score, but still could not beat "no adaptation".

---

## 4. The one number running through all of it

The seven failures look independent, but they hit the same wall. We first measured pairwise
transfer between the four cell lines: use line A's log2FC directly as the prediction for line B
and measure `overall` (`scripts/03_measure_transfer.py`).

**All twelve off-diagonal combinations land between 0.056 and 0.091.**

More important than the absolute value is how **flat** that result is:

- K562 → Jurkat (both suspension-growing haematopoietic cells) is **+0.089**.
- Cross-lineage combinations (haematopoietic → epithelial) sit in the same range.

Lineage proximity pays no dividend. That refutes a very natural intuition -- we had assumed we
needed source cell lines close in lineage to the target context. We do not. It also means that
using RPE1 and H1 hESC as holdouts is fair: they are just as far from the real challenge contexts.

Stated as a correlation: when the same gene is knocked down, the downstream effect vectors of two
cell lines correlate at only **r ~ 0.10**. That is the wall. Details in `docs/transfer.md`.

### How that number explains all seven failures

Five of the seven ideas (1, 2, 4, 6, 7) have exactly the same shape:
**estimate an extra quantity first, then use it to correct the prediction**.

But that "extra quantity" can only be estimated from the same r~0.10 data. The confidence
weights, the regression coefficient `alpha`, the co-expression neighbours -- all three. The
estimation error ends up the same order of magnitude as the signal it is meant to correct, so the
expected improvement is 0 while the noise is real.

There is one more independent piece of evidence: **three different weight derivations --
cross-cell-line correlation, least-squares coefficients, co-expression regression -- all produce
improvements of ~ 0**. Three independent routes converging on the same conclusion is not an
implementation problem; the signal is not in the data.

### So what does work?

The same tooling measured a control experiment: artificially lower the lookup table's gene
coverage. H1's `overall` falls from **0.142** at full coverage all the way to **0.018** at a tenth
of it.

So coverage really is the bottleneck -- but it is **actually measured** coverage. That explains
experiment #6 exactly: imputation pulled coverage from 41% to 98% and the score did not move,
because what imputation produces is not measurement, it is inference.

**It makes the next step very clear: progress needs more real measured perturbation data, not
more statistics squeezed out of the data we have.**

---

## 5. What we learned methodologically

Four things. The first two are experimental design; the last two are engineering discipline.

### Leakage's fingerprint is "the two holdouts give opposite rankings"

Leakage does not make a score look suspicious, it makes it look **good**. Idea #1 was a clean
improvement on RPE1, with no warning sign whatsoever.

What caught it was not any check, it was **a second holdout from a different lineage**. One
holdout can only tell you the score; two can tell you whether the score extends. The extra time
spent (downloading 15.5 GB of 2025 data, aligning gene spaces across years) was the
highest-return investment of those two days.

### A/B comparisons must isolate their random numbers

In the first implementation, sampling cells, adding noise and picking responders all shared one
`Generator`. Turning on one option changed every subsequent draw -- so part of the difference you
measure is the option and part is **drawing different cells**. When the difference is only of
order 0.001 to begin with, that contamination is larger than the signal.

The fix is three independent RNGs (`seed`, `seed + 1_000_003`, `seed + 2_000_003`) plus a test:
**with an option turned off, the output matrix must be bit-identical to the baseline**. That test
later caught two accidental behaviour changes.

### Confirm you are optimising what the scorer looks at

Failures #3 and #7 are the same kind: the implementation was completely correct and they really
did improve their objective. The objective was just the wrong one.

- Response heterogeneity improves cell-to-cell variation structure → feeds `mse` → `mse` is
  structurally stuck at 0.0.
- Context adaptation minimises squared error of log2FC → feeds `nmae` → but `pds` is completely
  insensitive to magnitude, and the constant terms collapse `pds`' discrimination outright.

Writing down "which metric will this change reach, and what is that metric now" first would have
made both experiments unnecessary.

### Verify code changes by behaviour, not by text

Two real casualties:

- When adding a `--confidence-source` argument, a string replacement failed silently (a
  formatting tool had already rewritten that text). The import and the usage went in; the
  argparse entry did not. `grep` gave a false positive -- because the same string appeared
  elsewhere. **Run `--help`, do not `grep`.**
- Gene name casing. The official gene space has **301 mixed-case names like `C1orf112`**, and a
  direct comparison drops them silently. What caught it was a test asserting `498 != 500`. The
  official scorer only warns about genes it cannot resolve, and states plainly that this "CAN
  inflate its score" -- so local scores would be biased upwards, which is harder to notice than
  an error.

---

## Appendix: STATE (2026-09-19)

After the seven rejections, the remaining big question was whether to change model family. Once
the GPU quota was approved we measured it, and the answer is **no**.

### Two independent blockers

**One, the pretrained checkpoint cannot be submitted.** Arc's `arcinstitute/ST-HVG-Replogle` uses
`pert_rep: onehot`, with a vocabulary of 2,024 Replogle essential genes:

| | |
|---|---|
| RPE1 single-cell ∩ vocabulary | 2,022 / 2,394 ✅ |
| **official 300 ∩ vocabulary** | **0** ❌ |
| official 300 ∩ K562 gwps | 272 ✅ |

The config's `replogle_nogwps_v2` shows it deliberately excluded K562 gwps during training -- and
that is the only dataset covering the official targets. A one-hot has no vector at all for an
unseen perturbation: it is not predicting badly, it cannot predict. This is the same design as
the zero overlap between the three public single-cell datasets and the official 300.

**Two, it loses the architecture benchmark badly.** Running the `zeroshot/rpe1` checkpoint (which
saw K562+Jurkat+HepG2 during training, with RPE1 held out entirely) on our RPE1 mock, on equal
information terms with `delta_lookup`:

| Metric | STATE zeroshot | delta_lookup |
|---|---|---|
| **overall** | **-0.0135** | **+0.1310** |
| `pds` | +0.077 | **+0.492** |
| `nmae` | -0.371 | **+0.036** |
| `reach` | -0.114 | **+0.073** |
| `fid` | **+0.297** | +0.177 |
| `jac` | **+0.031** | +0.008 |
| `mse` | 0 | 0 |

`overall` is negative -- worse than submitting the context mean profile.

### But the result is not one-sided

STATE **wins** on two DE metrics. The reading: **it captures "which genes move and in which
direction" but not "which perturbation is which".** `pds` is a within-panel ranking, and 0.077
means the predictions it produces for different perturbations are too similar. That is consistent
with the onehot representation -- the model memorises each perturbation via its one-hot, and when
generalising to a new context the distinction between perturbations collapses.

Three asymmetries work against STATE (so -0.0135 is a lower bound): it outputs only 2,000 HVGs,
only 1,877 of which are inside the official gene space, and it is an off-the-shelf checkpoint
rather than one tuned for this task. Training our own would do better -- but getting from -0.0135
past +0.131 is not a matter of tuning, and `pds` at 0.077 says the problem lies in the core
design choice of perturbation representation.

### It also caught a real risk in passing

`cell-eval2`'s `de.backend` defaults to `"auto"`: gpudge with CUDA, pdex without. The organisers
state outright that "DE numbers differ between engines". **If it had switched silently on a GPU
machine, every number today would be incomparable with the existing baselines, invisibly.** It
chose to refuse to run rather than fall back, and that saved us once.
`official_config()` now pins `pdex`, with a test guarding it.

---

## 6. Next steps

The seven rejections point at one conclusion: **this model family is tuned out**. Its assumption
is "the effect is conserved", and conservation is only r~0.10. Adding more weights and correction
terms to the table has an expected improvement of 0.

Three routes remain, in priority order:

| Route | Rationale | Risk |
|---|---|---|
| More real measured perturbation cell lines in the lookup table | the coverage ablation is the only variable where we measured a large effect (0.142 vs 0.018) | coverage is already high, with diminishing marginal returns |
| Change model family (fine-tune a pretrained model like State) | stops assuming conservation and learns the cross-context mapping from data | needs a GPU and a separate toolchain (Python 3.11, NVIDIA drivers). *Written 2026-09-17; the quota came through on 2026-09-19 and this was measured -- see the appendix* |
| Keep the current model and invest the time in the repo and documentation | a set of negative results diagnosed to their mechanism is worth more than rank 530 | the ranking will not move again |

### Could multi-omics (scRNA + scATAC) help?

The conclusion first: **almost certainly not under this challenge's setup**, and the failure would
have exactly the shape of experiment #6. Three reasons, the first of which is decisive:

1. **The target cell line's ATAC is unavailable at test time.** The D/E/F released on 10/22 come
   with scRNA control cells only. A feature that cannot be computed at prediction time is
   unusable no matter how informative it is. The only way round is "predict ATAC from RNA" --
   which is the imputation experiment again, with one more layer of multiplied error.
2. **Most of what ATAC would provide, the baseline RNA already provides.** Genes with closed
   chromatin are not expressed. And "the target cell line's baseline expression" is exactly the
   `Delta base` of experiment #7 -- already tried, and negative.
3. **The bottleneck is not "which genes can be regulated" but "the downstream effect vector after
   regulation".** ATAC has something to say about the former and nothing about the latter. Four of
   the six scoring metrics measure the latter.

If we still wanted to try, the only defensible use is improving the **source side** of the delta
table with public paired multiome (e.g. distinguishing genuinely direct regulation from secondary
effects). But the measured bottleneck is in transfer, not in the source table's quality, so this
is a low-expected-value investment.

### What about TF perturbation tools like CellOracle?

Also no, and for a harder reason than the ATAC route -- **TF targets are the worst-transferring
subset of the whole panel**.

First, count the 300 targets' composition (`scripts/05_tf_transfer.py`):

| Category | Count | Share |
|---|---|---|
| Sequence-specific TF | 62 | 21% |
| Chromatin / transcriptional co-factor | 44 | 15% |
| Neither | 194 | **65%** |

TFs are not the majority. And **39 of those 62 (63%) are ZNF / ZKSCAN / ZBTB zinc fingers**
(ZNF16, ZNF670, ZNF714, ...) -- the KRAB-ZNF family, precisely the group with the least complete
motifs in JASPAR / CIS-BP and the least characterised regulons. CellOracle's base GRN is built by
motif scanning and is essentially empty for this group. Only the remaining 24 are the E2F1 /
FOXO4 / STAT6 / TEAD4 sort with good motifs.

**The decisive measurement: TF perturbations transfer across cell lines significantly worse than
non-TFs.**

The K562 x RPE1 pseudo-bulks share 2,003 perturbations; correlating the two log2FC vectors one by
one:

| Group | n | Median r | Mean r | Fraction with r > 0.2 |
|---|---|---|---|---|
| TF | 31 | **0.041** | 0.062 | **3.2%** |
| non-TF | 1,972 | **0.099** | 0.119 | **19.5%** |

Mann-Whitney U, p = 0.00046. Median difference -0.058.

The direction makes sense: a TF's regulon is cell-type-specific by definition -- which genes it
regulates depends on which enhancers are open. Knockdowns of metabolic, ribosomal or proteostasis
genes instead trigger a more generic stress response, and so transfer better.

Three inferences:

1. **The TF subset is the hardest 21%, not the easiest.** A TF-specific model works on exactly
   the least transferable block of the panel. n=31 is on the small side, but the direction is
   clear and significant.
2. **All 62 of those TFs already have measured effects in the Replogle K562 genome-wide screen**
   (272 of all 300 do, 91%). What CellOracle would **infer** with a GRN is exactly what we have
   **already measured**. Experiment #6 already proved that inference adds nothing to measurement
   in this task.
3. **CellOracle's output type is wrong too.** It predicts the direction a cell state shifts in
   embedding space, designed for developmental identity transitions; the challenge wants log2FC
   for each of 18,533 genes. And internally it is ridge propagation over a GRN -- the same
   mathematical shape as experiment #7, whose failure was objective mismatch, not implementation.

The same base-GRN problem applies as well: CellOracle needs the target cell type's scATAC, and
D/E/F give only scRNA.

### Follow-up measurement: so should TFs get different parameters?

Since TFs transfer worse, the natural next step is "shrink TFs' log2FC". The idea deserves to be
taken seriously, because it **escapes the main cause of death of the previous five failures**:
TF / non-TF is an external annotation, not estimated from r~0.10 data, so it carries no estimation
error and cannot leak.

Pre-registered criteria (written down before running):

- TFs' `overall` is already ~0 or negative → no headroom, scaling only makes it more negative,
  this route is closed
- TFs are unexpectedly decent → the reasoning above is flawed and worth revisiting

**H1 cannot run this** -- its intersection with the lookup table is only 131 perturbations, of
which just 5 are TFs. We used RPE1 / Jurkat / HepG2 instead (three lines sharing the same
perturbation library). RPE1 is clean here: the model uses only the K562 lookup table and RPE1 took
no part in any training.

The panel's composition deliberately matches the official TF share (20.7%) rather than being
balanced 50/50 -- `pds` is a within-panel ranking, so composition changes the difficulty, and the
TF rows need to face the same competitive structure as in the real challenge.

| Holdout | Panel | TF `overall` | non-TF `overall` | Diff | TF `pds` | non-TF `pds` |
|---|---|---|---|---|---|---|
| RPE1 | 20 TF / 75 non-TF | 0.065 | 0.072 | -0.007 | 0.234 | 0.285 |
| Jurkat | 21 TF / 79 non-TF | 0.162 | 0.236 | **-0.074** | 0.493 | 0.566 |
| HepG2 | 17 TF / 64 non-TF | 0.086 | 0.131 | **-0.044** | 0.424 | 0.479 |

**All three lines agree in direction**, consistent with the transfer measurement (TF r=0.041 vs
non-TF 0.099).

**But the pre-registered criterion was not met.** TFs are not ~0 -- all three lines are clearly
positive, with `pds` between 0.23 and 0.49. The model does capture real signal on TFs, just less
than on non-TFs.

So the conclusion is still "do not add this parameter", but for a stronger reason:

1. **Scaling would discard signal that is genuinely there.** The TF rows are not near 0, and
   pushing them towards 0 deletes effective predictions.
2. **`pds` is insensitive to magnitude, so scaling could never rescue it** -- and `pds` is one of
   the places TFs lag most.

One bias that makes the gap look larger than it is should be noted: the scorer reports that a few
targets' names cannot be mapped back to genes (RPE1 5/95, Jurkat 9/100, HepG2 6/81), and those
rows **inflate their own scores**. The unresolved list is almost entirely ribosomal and
mitochondrial ribosomal genes (ALDOA, FAU, MRPL*, MRPS*, RPS6) -- **all in the non-TF group**. So
the real TF / non-TF gap is somewhat smaller than the table's numbers. The direction is unaffected
(all three lines agree); the magnitude should be discounted.

### A filter for new tools

On 2026-09-17 we asked five "would tool X help" questions in one day. Every one could be rejected
before writing code, via two gatekeeping questions:

1. **When D/E/F are released, can its required input be computed?** (only scRNA control cells are given)
2. **Which of the six metrics does its output reach, and what does that metric measure?** (four
   measure the direction of trans effects)

| Tool / data | The question it answers | Where it is blocked |
|---|---|---|
| scATAC / multiome | which regions are open | D/E/F have no ATAC; the baseline RNA already holds most of the information (experiment 7's `Delta base`, negative) |
| CellOracle | where a cell state moves after a TF perturbation | covers only TFs (21%); TFs are the **worst**-transferring subset; the 62 TFs already have measured effects |
| seq2func (Enformer / Borzoi / AlphaGenome) | DNA sequence → its own expression (cis) | the authors' own words: sequence-only models cannot capture trans effects -- which is the entire task |
| trans-eQTL (eQTLGen and similar) | trans effects of natural variation | whole-blood bulk → cancer cell line is still cross-context; effect magnitudes differ by 1-2 orders of magnitude; none of the 28 uncovered targets is a TF |
| GWAS Catalog | variant → trait | no expression readout, so no direction vector can be produced |
| JAX QTL Viewer | mouse DO/CC tissue eQTL | a different species, with every other problem stacked on top |
| Nadig Jurkat / HepG2, Replogle RPE1 single-cell | real CRISPRi in the same cell line (context A *is* Jurkat) | **zero overlap with the official 300 targets** (all three share the same essential library) -- blocked by the data, not the biology |

The last row is the most worth remembering: that is the strongest form of the idea (the same cell
line, not a nearby lineage), and it is killed dead by Arc's target selection. The zero overlap
between three public single-cell datasets and the official 300 is not a coincidence, it is the
task's design.

The three below were actually investigated, not merely reasoned about.

#### trans-eQTL: a case where I predicted wrong and the data corrected me

The error first: I predicted that "none of the 28 uncovered targets will have a trans-band".
**Wrong.** After downloading eQTLGen's significant trans-eQTLs (59,787 records, 3,853 SNPs →
6,297 trans genes), measured:

**20 of the 28 have a significant trans-eQTL SNP within +/-1Mb.** The biggest bands are not small
-- TDRD7 114 genes, PSMB9 89, TMEM79 49, NICN1 45, HEATR6 34. The signal really is there.

What actually blocks it is the next layer: a SNP within +/-1Mb does not mean this gene is the
mediator. The number of protein-coding genes in the same window:

| Target | SNP | trans band | Genes within +/-1Mb | Attribution prior |
|---|---|---|---|---|
| TDRD7 | rs10820606 | 114 | 16 | **6.2%** |
| HEATR6 | rs7212590 | 34 | 24 | 4.2% |
| MAPK7 | rs34848191 | 20 | 23 | 4.3% |
| NICN1 | rs2013208 | 45 | 56 | 1.8% |
| TMEM79 | rs6684514 | 49 | 56 | 1.8% |
| PSMB9 | rs28383314 | 89 | 100 | **1.0%** |

PSMB9 needs particular care: it is in the chr6 MHC region, the most crowded and most pleiotropic
location in the genome, and an 89-gene band there is almost certainly HLA-driven.

Widening to all 300 targets (`scripts/07_trans_eqtl_check.py`), the attribution problem produces
a proof of itself:

| Target | SNP | trans band | Genes within +/-1Mb | Attribution prior |
|---|---|---|---|---|
| TAF15 | rs10512472 | 288 | 48 | 2.1% |
| TARBP2 | rs35979828 | 265 | 47 | 2.1% |
| **DEAF1** | **rs505404** | 176 | 47 | 2.1% |
| **AP2A2** | **rs505404** | 176 | 47 | 2.1% |

**DEAF1 and AP2A2 are the same SNP.** Two of our own targets land on the same locus, competing
for the same 176-gene trans-band. Nothing in the data can say which one it is -- and they are
different genes, whose real downstream effects will not be the same. Sending both the same vector
means at least one is wrong. (232/300 targets have a significant trans-eQTL within +/-1Mb, so
collisions like this are not rare.)

**LD is not the main problem** (also contrary to my original guess): checking 1000G EUR,
rs10820606 has only 7 variants at r²>=0.8. The ambiguity comes from **gene density**, not
haplotype block size.

There is also a hard limitation in the README: eQTLGen tested only **10,317 trait-associated
SNPs** (GWAS Catalog + Immunobase + Astle), not the whole genome. So which of our targets are
covered depends on "that position happening to be a GWAS hit for some disease" -- unrelated to
"whether this gene has a trans regulon".

The cost of guessing the wrong mediator is not "no signal", it is **a confidently wrong
direction**: pinning a neighbour's 114 genes on TDRD7 makes `pds` pay double for a wrong
direction, and `fid` counts the error rate directly. **Worse than predicting "no effect".**

#### QTL Viewer + Skelly 2020: mediation solves one gap of four

The JAX QTL Viewer has mediation analysis -- exactly the right answer to the "cannot attribute to
a gene" problem above, so it was worth checking properly. Of its 11 datasets, 10 are live tissue
(heart, kidney, bone, islet, liver, hippocampus, striatum, ...) and only `Skelly_mESC_DO` is
cultured cells.

Reading the original paper (Skelly et al. 2020, Cell Stem Cell, PMC7484384):

| Item | Number |
|---|---|
| DO mESC cell lines | 170 |
| eQTLs (LOD>7.6) | 6,589, covering 5,853 genes |
| **trans-eQTL hotspots** | **5** (13 including caQTL) |
| Mediators identified by mediation | **Lifr, Exosc8, Steap2, Duxf3** |

**170 cell lines, one Cell Stem Cell paper, a genome-wide scan → 4 "gene → trans band"
relationships.** We need 300. And the intersection of those 4 with the official 300 targets is
**the empty set**.

The most beautiful of those mediators is `Lifr` (CRISPR allele swap, luciferase, ChIP and colony
assay all done) -- but **LIF/STAT3 is the core pathway of mouse naive pluripotency, and human
primed hESCs do not rely on it** (humans use FGF/Activin). The paper itself only goes as far as
"higher *LIFR* expression **may be** a feature of naive hESCs", with no human validation.

**The best-evidenced regulatory link in this data does not operate the same way in human cells.**
That is not a data quality problem -- it is a concrete case of "a conserved gene does not mean
conserved regulatory wiring". Internal corroboration: K562→Jurkat wiring transfer, same species
and same lineage, is also only 0.089.

So mediation solved just one of the four gaps:

| Gap | Did mediation solve it |
|---|---|
| 1. The left-hand side is a SNP, not a gene | ✅ solved |
| 2. A few % magnitude vs 80%, lifelong compensated vs acute | ❌ untouched |
| 3. The wrong cells | ❌ **worse** (cross-species, 10 of 11 are tissue) |
| 4. Coverage | ❌ reduced to 4 mediators, two orders of magnitude below the imputation experiment |

#### seq2func: the authors wrote the rejection themselves

Benchmarking four models (Enformer / Borzoi / NTv3 / AlphaGenome) on K562 enhancer CRISPRi, the
best, AlphaGenome, reaches Pearson r = 0.67 (Fulco) / 0.45 (Gasperini). The authors' own words:

> Part of any measured enhancer effect is downstream of these indirect (trans) effects,
> which a sequence-only model...can't capture

The "trans effects a sequence-only model cannot capture" *are* the entire challenge. The authors
also state plainly that "None of these numbers say anything about how the models would do on cell
types under-represented in training", and K562 is heavily over-represented in their training data.

The sentence running through all of it: **every one of these tools starts from "properties of the
gene itself" (sequence, motif, chromatin, TF identity), while the challenge's difficulty is "how
trans effects change with cell type".** Only one kind of data actually counts -- Perturb-seq in
human cell lines covering these 300 targets.

**The way to validate is not to write code first.** At least two of the seven failures (guide
averaging, imputation) could have been rejected in advance by a ten-minute population statistic
or ceiling estimate. When any new idea arrives, ask two questions first: can this feature be
computed on D/E/F? Which metric does it reach, and what is that metric now?
