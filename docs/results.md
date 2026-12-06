# Submission log

One line per submission. Scores are only comparable **within the same anchor set** -- once Arc
changes versions, old scores cannot be compared directly.

| Date | Model | Overall | pds | mse | nmae | fid | reach | jac | Rank | Anchor |
|---|---|---|---|---|---|---|---|---|---|---|
| 2026-09-16 | `control_sample` | **-0.3143** | -0.065 | 0 | -0.007 | **-1.721** | -0.012 | -0.083 | 884 | `val-r4` |
| 2026-09-16 | `delta_lookup` lambda=1.0 | **+0.0272** | **+0.386** | 0 | -0.012 | -0.264 | +0.075 | -0.021 | **530** | `val-r4` |
| 2026-09-17 | `delta_lookup` lambda=1.0 **+ stochastic rounding** | **+0.0499** | **+0.409** | 0 | **+0.034** | **-0.212** | +0.090 | -0.021 | **530** | `val-r4` |

Entries `mN1v8N7mqXgpSvPSwxGh` / `aNs0vYZT7XI5CtBhdAlS` / `saZaVwHgqYMJzK97keUy` ·
panel `vcc2026-val-1` · partition `val`

---

## 2026-09-16 · control_sample baseline

The first submission. The point was to hit every pitfall in the process and establish a score
coordinate system, not to chase a ranking.

### What it verified

- **The unweighted mean of the six equals -0.3143, exactly matching the official Overall** → our
  understanding of the scoring is correct
- `mse` is exactly **0** → confirming its lower bound is 0 (the only one of the six bounded on
  both sides)
- `fid` **-1.721** → close to the floor the official docs mention (about -1.9)

### Key finding: the score is almost entirely determined by `fid`

| | |
|---|---|
| `fid`'s share of all the negative score | **91%** |
| Mean of the other five | -0.033 (essentially at baseline) |
| Fixing only `fid` to 0, nothing else | Overall → **-0.028**, an 11x improvement |

### Why

`control_sample` samples every perturbation from **the same pool** of control cells, so the DE it
computes is all sampling noise -- the "significant genes" it calls are all false positives, with
directions roughly half right and half wrong.

`fid`'s definition is precisely "among the genes the prediction calls significant, the fraction
whose direction is correct", and it is **weighted by yield**. Random directions ~ 50% correct →
straight to near the floor.

### What this means for the next step

For a model near baseline, **the score is almost entirely determined by "do you dare call
significant genes, and are the calls accurate"**, not by the precision of expression prediction.
That echoes the metrics' composition: four of the six hit differential expression.

**Week two's first target should be `fid`**, not expression MSE.

### Process, measured

| Step | Time |
|---|---|
| Generate the submission (EC2, 8 vCPU) | 4:24 |
| `vcc prep` packaging | 2:46 (peak 17.7 GiB) |
| Upload 3.1 GiB | 4:15 (12.3 MiB/s) |
| Scoring at Arc | about 10 minutes |

Upload bandwidth (12.3 MiB/s) is an order of magnitude slower than download (157 MiB/s).
If we later want shorter iterations, reducing prediction density shortens the upload directly --
the official cap is 13,200/cell and we are currently at 5,795.


---

# Leaderboard analysis (2026-09-16)

After looking at the leaderboard's top 10, **week two's target changed from `fid` to `pds`**.
The derivation follows.

## Where first place's score comes from

| Metric | Score | Share of total |
|---|---|---|
| **pds** | **+0.827** | **49.3%** |
| reach | +0.335 | 20.0% |
| nmae | +0.246 | 14.7% |
| mse | +0.220 | 13.1% |
| fid | +0.030 | 1.8% |
| jac | +0.019 | 1.1% |

## The top 10's range on each metric

```
pds     +0.719 ~ +0.827      us -0.065
reach   +0.217 ~ +0.335      us -0.012
mse     +0.150 ~ +0.354      us +0.000
nmae    +0.132 ~ +0.281      us -0.007
fid     -0.022 ~ +0.039      us -1.721
jac     +0.012 ~ +0.046      us -0.083
```

**Nobody scores on `fid` or `jac`** -- second place's `fid` is -0.022 and third's is -0.003.
For these two metrics, the "1 = a real replicate experiment" line is essentially unreachable, and
the ceiling sits around 0.

## So "target fid" was wrong

Fixing `fid` merely **stops the self-harm**; it does not score:

| Scenario | Overall |
|---|---|
| As things stand | -0.314 |
| Fix only `fid` to 0 | **-0.028** (still below baseline, 0.253 off tenth place) |
| Get only `pds` to 0.75 | -0.179 |
| **Both** | **+0.108** (close to the leading group) |

Taking `fid` from -1.72 to 0 is worth +0.29, but that is filling in a hole we dug ourselves.
**The real score is in `pds`.**

## Why `pds` is attackable

> Whether the predicted effect is closer to its own true effect than to another perturbation's.
> Ranked by cosine distance, **ignoring magnitude entirely**.

It does not require accuracy, only **discrimination**. Our baseline predicts exactly the same
thing for all 300 perturbations → the ranking is pure chance → -0.065.

As long as each perturbation shifts in a **different and roughly correct direction**, `pds` rises.
**That is exactly what a delta lookup table can do**, and the same model improves `reach`,
`nmae` and `fid` along the way -- they all come from the same thing: knowing which genes each
knockdown moves and in which direction.

---

# External reference: Ilyes Baali's public analysis

Source: <https://ilyesbaali.me/blog/virtual-cell-challenge/>
A personal blog, not peer-reviewed, but the numbers are concrete and checkable, and consistent
with what we measured ourselves.

## Effects are barely conserved across cell types

> For the same cell in different states, effect consistency is **0.25-0.33**.
> Between different cell types it is **0.016-0.037**, for every pair, with no exceptions.
> **A tenfold collapse.**

This explains why even first place's Overall is only 0.28. It is consistent with the 0.75-0.84
pseudobulk correlation we measured between contexts.

## His results ladder (our roadmap, with a scale on it)

| Approach | Result |
|---|---|
| Predict the same mean response for every perturbation | **-0.81** |
| A lookup table from **one** cell line's effects | **rank 167** |
| A lookup table from a weighted average of **six** public screens | **rank 45** |

→ **The number of public datasets is the main lever.** Replogle alone lands somewhere around
rank 167.

In his own words: *"It is not a model of the cell. It is a means of not requiring one."*

## Two directly usable mechanisms

**① DE tests need cell-to-cell variation**

> All three differential-expression components depend on statistical tests, and those tests need
> variation between cells.

Cells too alike → the statistical tests fail → all three DE metrics collapse together. This
explains why "predict the same mean response for every perturbation" scores -0.81, worse than our
`control_sample` (-0.31), which preserves real heterogeneity.

**② `pds` ignores magnitude, but a sign error is penalised double**

The practical trade-off:

```
direction must be right    -> both pds and fid benefit
magnitude may be conservative -> pds unaffected; nmae/mse affected but less so
never get the sign wrong   -> double penalty
```

**For uncertain genes, predict "no change" rather than guessing the wrong direction.**


---

# Local mock challenge: train on K562 → test on RPE1 (2026-09-16)

Compare models without spending leaderboard quota. An exact replica of the official zero-shot
setup -- RPE1 hands over only its control cells as basal, and the perturbed cells are kept as
the answer.

Scale: 50 perturbations x 60 cells + 3,000 controls, with gene alignment 8,261/18,533.
Scored with the official `cell-eval2`, about 40 seconds per model.

To re-run:

```bash
uv run python scripts/04_mock_challenge.py \
  --k562 /data/public/K562_gwps_raw_bulk.h5ad \
  --rpe1 /data/public/rpe1_raw_singlecell.h5ad \
  --n-targets 50 --cells-per-target 60 --shrinkage 1.0 0.7 0.5 0.3
```

## Results (raw values, without reference scaling)

| lambda | pds ↑ | mse ↓ | nmae ↓ | fid ↑ | reach ↑ | jac ↑ |
|---|---|---|---|---|---|---|
| `control_sample` | 0.478 | 1.049 | 1.054 | 0.000 | 0.091 | **0.200** |
| **`delta_lookup` lambda=1.0** | **0.601** | 1.186 | **0.986** | **0.256** | **0.205** | 0.071 |
| lambda=0.7 | 0.552 | 1.071 | 1.006 | 0.225 | 0.187 | 0.105 |
| lambda=0.5 | 0.525 | **1.044** | 1.025 | 0.164 | 0.161 | 0.134 |
| lambda=0.3 | 0.498 | **1.043** | 1.040 | 0.052 | 0.125 | 0.161 |

`mse` and `nmae` are errors, so **lower is better**; higher is better for the rest.

## Two conclusions

### ① The delta lookup table really works

`pds` rises from **0.478** (0.5 = random) to **0.601**. `fid` rises from **0** to **0.256**, and
`reach` from 0.091 to 0.205. All three are what we are targeting.

### ② Do not use uniform shrinkage

The smaller lambda, the monotonically worse pds / nmae / fid / reach, with only mse and jac
improving. And `pds` is **49%** of the leading group's total while `jac` is only **1.1%** --
there is no trade to make.

**But uniform shrinkage is a blunt instrument.** Transfer quality varies by gene (`SMG5` r=0.665
against a median of only 0.103, see `transfer.md`). What should be done is **scaling by
confidence**: genes that transfer well keep full magnitude to protect pds/fid, and those that
transfer poorly get shrunk to rescue mse. `03_measure_transfer.py` can already compute that
confidence score.

## A measurement caveat

The scorer warns that **only 45/50 labels map to measured genes**, with the other 5
(`MRPL36` `MRPL44` `MRPS21` `MRPS35` `TXN`) "scored WITHOUT exclusion ... CAN inflate its score".

Those 5 genuinely are not among RPE1's 8,749 measured genes (we only aligned 8,261), so this is
not a bug, and it applies equally to all models, so comparisons between models remain valid --
but **the absolute values are slightly inflated**.

On the first run the unresolved name was `C16ORF86`, which was the casing bug (the official space
writes `C16orf86`), now fixed. That is the second place the same bug showed up.


---

# 2026-09-16 · delta_lookup: Overall turns positive

Entry `aNs0vYZT7XI5CtBhdAlS`. A K562 genome-wide pseudo-bulk lookup table, lambda=1.0.

```
Overall   -0.3143  ->  +0.0272          Rank  884 -> 530
pds       -0.0645  ->  +0.3858   +0.450  <- 49% of the leading group's total
fid       -1.7206  ->  -0.2643   +1.456
reach     -0.0117  ->  +0.0748   +0.086
jac       -0.0826  ->  -0.0209   +0.062
mse        0       ->   0        unchanged (lower bound)
nmae      -0.0066  ->  -0.0124   -0.006
```

**Overall turning positive means we are already better than "predict the context mean profile for
every perturbation"** -- we crossed the origin of the coordinate system.

## The most important result: the mock challenge is validated

| Metric | Mock prediction | Actual | |
|---|---|---|---|
| `pds` | improve | improved (+0.450) | ✓ |
| `fid` | improve | improved (+1.456) | ✓ |
| `reach` | improve | improved (+0.086) | ✓ |
| `jac` | worsen | improved (+0.062) | ✗ |
| `nmae` | improve | unchanged | — |
| `mse` | worsen | unchanged | — |

**The direction of all three main metrics was predicted correctly.** `jac` was backwards, but it
is only 1.1%.

→ **Every subsequent iteration can be done locally** (40 seconds a run), with leaderboard quota
reserved for validated versions. This is the project's most valuable infrastructure, worth more
than the ranking.

## Remaining headroom (against first place's 0.2795)

```
pds     +0.386  ->  +0.827     +0.441 to go   <- still the largest
fid     -0.264  ->  +0.030     +0.294 to go
reach   +0.075  ->  +0.335     +0.260 to go
nmae    -0.012  ->  +0.246     +0.258 to go
mse      0.000  ->  +0.220     +0.220 to go   <- entirely undeveloped
jac     -0.021  ->  +0.019     +0.040 to go

0.1985 off tenth place (0.2257)
```

`mse` is exactly 0 (its lower bound) -- on expression accuracy we are **exactly equal to the
context mean profile**, which is a whole block of undeveloped space.

## Against the external reference

The outside analysis says "a single-cell-line lookup table → rank 167, a weighted average of six
screens → rank 45". With a single source (K562 genome-wide) we got **rank 530** -- worse than
that number. Possible reasons:

- His six screens may include cell types closer to A/B/C (ours are A=Jurkat, B=HeLa,
  C=head and neck SCC, while K562 is erythroid and far from all three)
- We cover only 41% of genes (the Replogle pseudo-bulk measured just 8,246)
- He may have processed the magnitudes (we apply them directly)

**Adding a second and third dataset is the next biggest lever.**


---

# Scaling by confidence (2026-09-16, mock challenge)

Per-gene cross-cell-line transfer weights. Confidence = the correlation answering "when these
perturbations push some gene in a direction in K562, does RPE1 go the same way" (2,003 shared
perturbations, 6,714 genes estimable).

`power` is the sharpness, and the weights are normalised to mean 1 (redistributing magnitude, not
shrinking overall).

| Model | pds ↑ | mse ↓ | nmae ↓ | fid ↑ | reach ↑ | jac ↑ |
|---|---|---|---|---|---|---|
| `control_sample` | 0.478 | 1.049 | 1.054 | 0.000 | 0.091 | **0.200** |
| `delta_lookup` lambda=1 | 0.601 | **1.186** | 0.986 | 0.256 | 0.205 | 0.071 |
| **`delta+conf` p=0.5** | **0.638** | 1.242 | **0.962** | 0.350 | 0.225 | 0.061 |
| `delta+conf` p=1 | **0.650** | 1.439 | 1.056 | 0.456 | 0.213 | 0.042 |
| `delta+conf` p=2 | 0.644 | 2.344 | 1.276 | **0.477** | **0.252** | 0.048 |

## The mechanism is the opposite of what was predicted

We expected "scaling by confidence improves pds and mse together". In fact **`mse` clearly got
worse**.

The reason: normalisation makes the weights average 1, so **reliable genes get amplified** (up to
5.5x) rather than unreliable ones being shrunk. The direction metrics (pds/fid/reach) improve as
a result, but magnitudes get exaggerated -- and squared error is what suffers most from that.

It is not "being conservative", it is "concentrating effort on the reliable genes".

## p=0.5 is the sweet spot

Against lambda=1 (four of the six improve, and they are the three most heavily weighted):

```
pds     0.601 -> 0.638   ✅  49% of the leading group's total
reach   0.205 -> 0.225   ✅  20%
nmae    0.986 -> 0.962   ✅  15% (best in the field)
fid     0.256 -> 0.350   ✅
mse     1.186 -> 1.242   ❌  13%
jac     0.071 -> 0.061   ❌  1%
```

p=1 has a higher pds, but `nmae` falls below baseline and `mse` is worse still -- those two
together are 28%, so it is not worth it.

## ⚠️ This result is leaky; it is an upper bound, not an estimate

```
confidence learned from   K562 x RPE1
mock tested on                  RPE1
```

The improvement is real and not small, but it is **impossible to distinguish "genuinely conserved
responses" from "K562 and RPE1 happening to be alike"**.

### A clean validation needs a third cell line

```
confidence learned from   K562 x RPE1
mock tested on            K562 -> H1 hESC     <- fully independent
```

The 2025 VCC's H1 hESC (15.5 GB, `gs://arc-institute-virtual-cell-atlas/`) overlaps our 300
targets by only 8%, so it is **worthless as a lookup table source**, but **as an independent third
cell line for validating that confidence generalises, it is very valuable**.

This refutes the earlier judgement that "2025 VCC is poor value" -- the value is not in coverage,
it is in independence.


---

# ⚠️ Clean validation refuted scaling by confidence (2026-09-16)

The previous section's confidence-weight result is **leaky** -- the confidence was learned from
K562 x RPE1 while the mock tested RPE1 itself. We downloaded the 2025 VCC's **H1 hESC** (15.5 GB)
for an independent validation, and the conclusion reverses.

## H1 hESC holdout (train on K562, confidence from RPE1, test on H1, all three disjoint)

221,273 cells x 18,080 genes, with 38,176 controls.
50 perturbations x 150 cells + 4,000 controls, **gene alignment 18,077/18,533 (97.5%)**.

| Model | pds ↑ | mse ↓ | nmae ↓ | fid ↑ | reach ↑ |
|---|---|---|---|---|---|
| `control_sample` | 0.489 | **1.013** | **0.997** | 0.000 | 0.059 |
| **`delta_lookup` lambda=1** | **0.776** | 2.963 | 0.997 | 0.490 | **0.132** |
| `delta+conf` p=0.5 | 0.742 | 2.977 | 1.023 | 0.492 | 0.115 |
| `delta+conf` p=1 | 0.733 | 3.123 | 1.047 | 0.488 | 0.128 |

**The confidence weights make `pds` monotonically worse** (0.776 → 0.742 → 0.733), and `reach`,
`nmae` and `mse` all get worse too.

## The two mocks side by side

```
                  RPE1 mock (leaky)      H1 mock (clean)
delta lambda=1        pds 0.601             pds 0.776
delta+conf p=0.5      pds 0.638  ↑better    pds 0.742  ↓worse
```

**That improvement was entirely caused by leakage.** What was learned from RPE1 about "which
genes transfer" is RPE1-specific, not a general "conserved response".

## Conclusions

1. **Do not submit `delta+conf`.** The best is still `delta_lookup` lambda=1.0
2. **The per-gene transfer confidence route cannot be learned from two cell lines** -- what gets
   learned is "what K562 and RPE1 have in common", not "what is conserved across cell types"
3. To try again, we need **three or more** cell lines to intersect, not two to correlate

## The methodological lesson

Had we followed the suggestion to "just submit and let the leaderboard judge":

- a quota slot wasted
- a **worse model** submitted
- and if the score only dropped slightly, it would most likely have been attributed to noise,
  sending us days further in this direction

**15.5 GB and 15 minutes bought out a wrong conclusion that would have derailed the whole
direction.**

→ **Any "weight learned from data" must be validated on a completely independent holdout.**
The mock challenge's own design determines the conclusion, and a badly designed one is more
dangerous than none.

## Incidental observation

`delta_lookup`'s `pds` on H1 is **0.776**, far above the RPE1 mock's 0.601. The biggest difference
between the two mocks is gene coverage (H1 18,077 vs RPE1 8,261) -- worth verifying later whether
that is the main cause. *(It was, and it is: see the coverage ablation on 2026-09-17 below.)*

But `mse` on H1 is **2.963**, far worse than RPE1's 1.186. K562's magnitudes transfer to H1 even
less accurately.


---

# Single-number local evaluation (2026-09-16)

The earlier mock only output the six raw metric values, which point in different directions
(`mse`/`nmae` are better when lower) on different scales, so **eyeballing them leads to wrong
conclusions**. The H1 lambda sweep got stuck exactly there: `pds`/`reach`/`fid` wanted lambda=1
while `mse` wanted lambda=0.3, with no way to tell which won.

The harness now computes the official 0 point with `cell_eval2.build_generic_baseline` and
converts to baseline-relative scores with `score_metrics`, giving a single **`overall`** -- with
the same definition as the leaderboard's Overall.

```python
base = baseline_reference(truth)          # about 40 seconds, computed once per truth
res = evaluate(pred, truth, baseline=base)
res.overall                                # <- the only number that should be used to compare models
```

## Full comparison on two independent holdouts

40 perturbations x 120 cells + 3,000 controls.

### H1 hESC (clean)

| Model | overall | pds | nmae | fid | reach | jac |
|---|---|---|---|---|---|---|
| **`delta_lookup` lambda=1.0** | **+0.1418** | +0.537 | -0.093 | +0.393 | -0.042 | +0.056 |
| `delta` + zero upregulation | +0.1409 | +0.517 | -0.092 | +0.402 | -0.039 | +0.057 |
| `delta` + confidence p=0.5 | +0.1386 | +0.526 | -0.108 | +0.395 | -0.041 | +0.059 |
| `delta_lookup` lambda=0.7 | +0.1156 | +0.452 | -0.079 | +0.315 | -0.033 | +0.038 |
| `control_sample` | -0.0597 | -0.040 | -0.097 | -0.129 | -0.088 | -0.004 |

### RPE1 (where the confidence weights leak)

| Model | overall |
|---|---|
| `delta` + confidence p=0.5 | +0.0988 <- "best", but this is leakage |
| `delta` + zero upregulation | +0.0686 |
| `delta_lookup` lambda=1.0 | +0.0622 |
| `delta_lookup` lambda=0.7 | +0.0207 |
| `control_sample` | -0.0674 |

## Conclusions

**① lambda=1.0 settled** -- both holdouts beat lambda=0.7. No shrinkage.

**② The confidence weights are confirmed as leakage** -- first on RPE1, backwards on H1.
**Opposite rankings on two holdouts are the fingerprint of leakage.**

**③ Zero upregulation is not worth it** -- H1 -0.0009, RPE1 +0.0064: one positive, one negative,
both at noise level. Added complexity for nothing; leave it off by default.

→ **The model is unchanged. The best is still the simplest `delta_lookup` lambda=1.0.**

## One limitation

We lack the ceiling (the definition point for "1"). `compute_ceiling` can only compute
`pds_cosine`; the other metrics need an anchor bundle precomputed by the organisers.

So our local `overall` and the leaderboard's Overall **differ in absolute value** (different cell
lines, a different panel, no ceiling), but **the ordering and the magnitude line up**, which is
enough for model selection.


---

# Response heterogeneity: failed, and the mechanistic assumption refuted (2026-09-16)

Hypothesis: real CRISPRi response is heterogeneous, and applying the same delta to every cell
assumes every one was perfectly knocked down. Giving some cells the **full** delta and leaving the
rest untouched would lower the mean magnitude (rescuing `mse`) without hurting `pds` (cosine
ignores magnitude), while avoiding uniform shrinkage's rounding loss.

| `responder_fraction` | H1 | RPE1 |
|---|---|---|
| **1.0** | **+0.1418** | **+0.0622** |
| 0.8 | +0.1284 | +0.0384 |
| 0.6 | +0.1026 | +0.0235 |
| 0.4 | +0.0726 | -0.0108 |
| 0.2 | +0.0122 | -0.0392 |

**Both holdouts get monotonically worse.**

## `mse` did not budge once

The hypothesis' whole core was "lowering the mean magnitude pulls `mse` away from its lower bound".
In fact **`mse` is 0.0 at every setting**, including for `control_sample`.

### Why this is structural

`mse` measures "how close the predicted expression profile is to the truth", with the context mean
profile as 0. To beat that, the prediction has to be **genuinely closer to the truth than the mean
profile** -- the direction being right is not enough, **the magnitude has to be right too**.

Our cross-cell-line transfer is r~0.10. Applying an effect that is mostly wrong **pushes the
prediction away from the truth on average rather than towards it**. So no matter how we scale or
allocate, `mse` stays <= baseline, which after scaling is always 0.

The leading group gets 0.22, so it can be won -- but it needs **more accurate effect estimates**,
not post-hoc adjustment.

---

# Three failures pointing at the same conclusion

| Idea | Result | Date |
|---|---|---|
| Scaling by confidence | leakage; worse on a clean holdout | 2026-09-16 |
| Zero upregulation | noise level (-0.0009 / +0.0064) | 2026-09-16 |
| Response heterogeneity | monotonically worse on both holdouts | 2026-09-16 |

**What they share: all three are post-hoc adjustments to the same K562 lookup table.**

→ **The limit is in the table's own quality, not in how it is applied.**

The next step has to change the table, not the way it is applied. Three numbers can move:

```
gene coverage       7,681 / 18,533 (41%)   <- the Replogle pseudo-bulk measured only 8,246
target coverage       266 / 300   (89%)
data sources          one K562 line         <- cross-cell-type transfer r~0.10
```


---

# Four-line consensus confidence weights & guide averaging (2026-09-17)

After learning confidence from two lines failed (what it learned was the private K562-RPE1
relationship), we switched to **a consensus over four lines and six pairwise relationships**: each
gene's confidence = the mean of the cross-perturbation correlations over the six pairs. The
per-gene r has a median of **+0.120** and p90 of +0.286. Validated on H1 (a fifth, fully
independent line) and RPE1 (one of the four, so partly leaky):

| Model | **H1 (clean)** | RPE1 (partly leaky) |
|---|---|---|
| `delta` + conf4 p=0.5 | **+0.1433** | +0.0964 |
| `delta` lambda=1 | +0.1418 | +0.0622 |
| `delta` + conf4 p=1 | +0.1386 | **+0.1036** |
| `control_sample` | -0.0597 | -0.0674 |

**On H1, p=0.5 gains only +0.0015 -- noise level** (the +/-0.005 of zero upregulation was already
judged noise). p=1 is actually -0.0032. RPE1 improves substantially, but it is one of the four
training lines, so it does not count.

Four lines did pull the two-line -0.0032 back to +0.0015 (consistent with "more lines, less
overfitting"), but the magnitude is too small to adopt. The reason is also clear: **the conserved
signal itself is only r~0.12**, so there is not much to reweight.

→ **Not adopted.** This was confidence scaling's second and last attempt.

## Guide averaging

Replogle has several guides per gene (P1 / P2 / P1P2), and `build_delta_table` takes the first.
But only **788 / 9,866 (8%)** of genes have more than one, with a maximum of 5.

| Model | H1 | RPE1 |
|---|---|---|
| `delta`, first guide | **+0.1418** | **+0.0622** |
| `delta`, averaging all | +0.1406 | +0.0501 |

Averaging is actually **worse** (RPE1 -0.012). Possibly averaging strong guides with weak ones
dilutes the signal. → **Not adopted.**

---

# Today's tally: five ideas, five rejections

| # | Idea | H1 (clean) | Verdict |
|---|---|---|---|
| 1 | Scaling by confidence (two lines) | -0.0032 | leakage |
| 2 | Zero upregulation | -0.0009 | noise |
| 3 | Response heterogeneity | -0.013 ~ -0.130 | monotonically worse |
| 4 | Scaling by confidence (four lines) | +0.0015 | noise |
| 5 | Guide averaging | -0.0012 | noise, worse on RPE1 |

**All of them are post-hoc adjustments to the same K562 lookup table, and all of them failed.**
The four-line transfer matrix explains why: all that transfers across cell lines is the small
r~0.06-0.09 block, and **every pair is about the same** -- there is no hidden structure for
weighting to dig out.

The simplest `delta_lookup` lambda=1.0 is still the best. **No leaderboard quota was spent.**


---

# ★ Gene coverage ablation: the lever found (2026-09-17)

Randomly mask out part of the Replogle table's 7,681 genes that have a delta and see how fast
overall falls. No new data needed, and both holdouts are clean.

| Coverage | Genes | **H1** | **RPE1** |
|---|---|---|---|
| **100%** | 7,681 | **+0.1418** | **+0.0622** |
| 75% | 5,760 | +0.1202 | +0.0271 |
| 50% | 3,840 | +0.0983 | +0.0191 |
| 25% | 1,920 | +0.0682 | -0.0175 |
| 10% | 768 | +0.0184 | -0.0402 |
| `control_sample` | 0 | -0.0597 | -0.0674 |

**Steep, monotonic, consistent across both holdouts, and showing no sign of saturation at 100%.**
`pds`' dependence on coverage is especially strong (H1: 0.537 → 0.472 → 0.362 → 0.329 → 0.112).

## What it means

All five post-hoc adjustments failed because they were all circling inside **41% coverage** --
the score was locked by the **59% of genes carrying no information at all**.

A rough extrapolation (the H1 slope is ~ +1.1-1.3x10⁻⁵ per gene): filling from 7,681 to 18,533
would in theory be worth **+0.12 to +0.14**. That needs a heavy discount -- the genes Replogle did
not measure are low-expression in K562 to begin with, so their effects are probably weaker -- but
**even at half, it is an order of magnitude larger than everything tried today combined**.

## Next step: how to obtain that 59% of the deltas

Replogle measured only the 8,246 genes expressed in K562, and **the single-cell version is the
same** (RPE1 single-cell 8,749 = bulk). No existing dataset fills it directly. Two routes:

1. **Use the 2025 VCC H1 (18,080 genes) as a source** -- but only 25 targets overlap, and H1 is
   our holdout
2. **Imputation**: predict the genes without a delta from the ones that have one.
   The H1 data has 150 perturbations x 18,080 genes, so we can **learn** the mapping "covered
   genes' log2FC → uncovered genes' log2FC" and apply it to Replogle's 9,377 perturbations.

   The clean validation design: split H1's 150 perturbations in half -- half A learns the mapping
   and half B is the truth; half B's deltas come from Replogle + imputation. Half B's truth has all
   18,080 genes, so the imputed genes **do get scored**.

This would be the first genuinely "trained" component.


---

# Gene imputation: coverage 41% → 98%, and the score did not move at all (2026-09-17)

The validation design (clean): split H1's 150 perturbations in half, with 110 learning the ridge
mapping "covered genes → uncovered genes" and 40 as the test. The test perturbations took no part
in the learning.

| Model | Covered genes | overall |
|---|---|---|
| `delta`, Replogle only | 7,681 (41%) | **+0.167627** |
| `delta` + H1 imputation | 18,175 (98%) | +0.167605 |
| `control_sample` | 0 | -0.0220 |

**10,494 extra genes filled in, and overall moved by -0.00002.**

## Diagnosis: why

For the 40 perturbations never seen in learning, correlate the prediction against H1's truth:

```
Replogle's covered genes -> H1 truth              r = 0.123   <- the ceiling of cross-cell-line transfer
the imputed genes        -> H1 truth              r = 0.014   <- essentially zero
imputation's upper bound (feeding H1's own truth)  r = 0.334   <- the mechanism itself is fine
```

**The imputation mechanism is good, but the signal fed into it is only r=0.123, and the output is
left at 0.014.** A linear combination averages a weak signal away while accumulating noise -- the
errors are multiplicative.

### This explains the ablation's asymmetry

| | Signal per coordinate band | Result |
|---|---|---|
| Mask out covered genes | removes r=0.123 | the score halves |
| Add imputed genes | adds r=0.014 | no change at all |

What the ablation is really saying is "**more genes with signal** would help", not "more genes".
**You cannot impute information the source does not have.**

---

# Two days' tally: six ideas, six rejections

| # | Idea | Change on a clean holdout | Root cause |
|---|---|---|---|
| 1 | Scaling by confidence (two lines) | -0.0032 | it learned the private K562-RPE1 relationship |
| 2 | Zero upregulation | -0.0009 | noise |
| 3 | Response heterogeneity | -0.013 ~ -0.130 | mse is structurally unwinnable |
| 4 | Scaling by confidence (four lines) | +0.0015 | the conserved signal is only r~0.12, nothing to weight |
| 5 | Guide averaging | -0.0012 | only 8% of genes have several guides |
| 6 | **Gene imputation** | **-0.00002** | **you cannot impute information the source does not have** |

**Everything bottlenecks on the same number: cross-cell-line transfer is only r~0.09-0.12.**

Not coverage, not the weighting scheme, not the rounding, not guide quality.
Every route that is "post-processing on the K562 lookup table" is sealed off.

## The one direction not yet tried

We now have a grid of **four cell lines x ~2,000 shared perturbations** (K562 / RPE1 / Jurkat /
HepG2). That is a genuine training set, and it can learn:

> Given "perturbation p's effect in cell line X" and "cell line Y's baseline state",
> predict "perturbation p's effect in cell line Y"

That is, **learn a context adaptation function** rather than assuming the effect is conserved.
This is what the challenge is really asking (in the organisers' words: two contexts might respond
differently to the same knockout, which is the point of the Challenge).

The four lines share the essential panel (0% overlap with our 300 targets), so this means learning
the adaptation function on essential genes and applying it to our targets -- a legitimate
transfer, and one that can be validated cleanly on H1 (a fifth line).

This is several days of engineering, not one experiment.


---

# Context adaptation function: failed, but two clear mechanisms diagnosed (2026-09-17)

Instead of assuming the effect is conserved, use four lines (K562/RPE1/Jurkat/HepG2) x 1,732
shared perturbations expanded into 12 ordered pairs, fitting per gene:

    effect_Y[p,g] ~ alpha_g*effect_X[p,g] + beta_g*Delta base[g] + gamma_g*effect_X*Delta base + delta_g

`Delta base` is the difference in baseline expression between the two lines -- the only context
information available zero-shot. Validated on **H1 (a fifth line)**.

| Model | overall | pds |
|---|---|---|
| **`delta`, copied straight over** | **+0.1418** | **0.537** |
| adaptation, perturbation terms only + preserve magnitude | +0.1284 | 0.493 |
| adaptation, full model | +0.0610 | 0.142 |
| adaptation, perturbation terms only | +0.0590 | 0.255 |
| `control_sample` | -0.0597 | -0.040 |

## The two mechanisms diagnosed

### ① Least squares optimised the wrong objective

The fit gives **a median alpha of +0.130, with 99.2% of genes at alpha<0.5**.

The model learned that "the effect in Y is only 13% of X's" -- which is the **correct** least
squares answer at r~0.10. But `pds` ignores magnitude entirely, and counts are integers, so
uniform shrinkage lets `round()` eat small changes.

**The model optimises MSE of log2FC, while the challenge asks about direction.**

### ② Perturbation-independent terms destroy discrimination

`beta_g*Delta base[g]` and the intercept `delta_g` are the same constant for every perturbation in
a given context, so they add one large shared component to all 300 effect vectors.
And `pds` compares perturbations **against each other** with cosine distance -- a shared component
makes them resemble one another.

Removing those two terms takes `pds` from 0.142 back to 0.255, and adding preserve-magnitude takes
it to 0.493.

**The two fixes together recover 0.060 → 0.128, but it is still below the 0.142 of copying
straight over.**

## Converging on the same conclusion as experiments 1 and 4

With magnitude preserved, `e[g]*(alpha_g + gamma_g*Delta_g)` is essentially per-gene reweighting.
We have already derived that weight three completely independent ways:

| Weight source | Change on H1 |
|---|---|
| Two lines' transfer correlation | -0.0032 |
| Four lines' consensus correlation | +0.0015 |
| The fitted adaptation coefficients | -0.013 |

**Three independent derivations, all ~0 or worse.** The transferable r~0.10 signal is distributed
fairly evenly across genes, with no group of genes transferring well enough to improve
discrimination.

---

# Seven ideas, seven rejections

| # | Idea | Change on H1 | Diagnosed cause |
|---|---|---|---|
| 1 | Scaling by confidence (two lines) | -0.0032 | it learned the private K562-RPE1 relationship |
| 2 | Zero upregulation | -0.0009 | noise |
| 3 | Response heterogeneity | -0.013 ~ -0.130 | `mse` is structurally unwinnable |
| 4 | Scaling by confidence (four lines) | +0.0015 | the conserved signal is only r~0.12 |
| 5 | Guide averaging | -0.0012 | only 8% of genes have several guides |
| 6 | Gene imputation | -0.00002 | you cannot impute information the source does not have |
| 7 | **Context adaptation function** | **-0.013** | wrong MSE objective + constant terms destroy discrimination |

**`delta_lookup` lambda=1.0 -- the simplest version -- is still the best after seven rounds.**
All rejected locally on two holdouts, **without spending a single leaderboard slot.**

## What this tells us

Within the "K562 pseudo-bulk lookup table + post-processing" model family, we are at a local
optimum. Remaining improvement has to come from **a different model family** -- for example
learning directly from the single-cell distribution (Arc's State is of that kind) rather than
starting from pseudo-bulk deltas.


---

## 2026-09-17 · delta_lookup + stochastic rounding

**+0.0272 → +0.0499 (+0.0227). Not one of the six metrics regressed.** Rank is still 530 -- that
stretch of the leaderboard is crowded.

The only change was replacing `np.rint` in `_apply_factors` with expectation-preserving stochastic
rounding. No new data and no parameters estimated -- it fixes a numerical bias in our own pipeline.

### Why `np.rint` is wrong

Counts are integers but `count x fold_change` is not. A cell with a gene at count=3 and
factor=1.15 gives 3.45, and `rint` takes it back to 3 -- **the effect vanishes entirely**. Most
genes in scRNA-seq are exactly this low-count, so what gets erased is the most common case.
Stochastic rounding makes 3.45 become 4 with probability 45%, conserving the expectation;
aggregated over 400 cells the pseudo-bulk log2FC comes back, and the four DE metrics measure
exactly that aggregated difference.

### The local loop validated a third time

| | Prediction | Actual |
|---|---|---|
| Direction | positive | positive ✓ |
| Magnitude | +0.0045 (H1) to +0.0304 (RPE1) | **+0.0227** (mid-interval) ✓ |

The first two times it only bracketed the direction; this time it bracketed the magnitude too.

### Which metrics moved most

`fid` +0.052, `nmae` +0.046, `pds` +0.023. `nmae` turning positive (-0.012 → +0.034) is new --
it measures whether log2FC magnitudes are right, which is exactly what stochastic rounding fixes.
`mse` is still 0, consistent with the existing conclusion that it is structurally unwinnable.
Mechanism and result agree; this was not luck.

### Consistency check

stored entries 2,057,773,781 (the old version was 2,086,123,310) -- slightly lower, matching the
density change measured locally (5,876 vs 5,952 /cell).


---

## 2026-11-05 · Final phase submission (D/E/F)

**Entry `nPdmgESijOP4lQBzM8XS`, status published, 23:40 UTC (19 minutes before the deadline).**
Model: `delta_lookup` lambda=1.0 + stochastic rounding -- the same configuration as the validation
phase's last submission.

```
Partition:  test
Panel:      vcc2026-test-1
Anchor set: vcc2026-testD-r1 + vcc2026-testE-r1 + vcc2026-testF-r1
```

**The final score is only revealed when the organisers announce the winners**; `vcc submit`
returns no number.

### Three problems that nearly ruined the submission

| # | Problem | Consequence | How it was caught |
|---|---|---|---|
| 1 | **The final 300 targets overlap the validation phase's by only 129** | `load_target_genes()` defaults to `data/reference/pert_counts.csv` (the validation list) and would generate predictions for the wrong genes | the first thing after downloading was comparing the two lists; added a `--perts` argument |
| 2 | **`vcc` CLI 0.2.0 does not recognise D/E/F** | `vcc prep` refuses outright: "Valid labels are A, B, C" | `uv tool upgrade vcc-cli` → 0.3.0 |
| 3 | An old `.vcc` blocked the output | prep reported "Output already exists" | switched to `-o final_DEF.vcc` |

The first is the most dangerous -- if `vcc prep` did not validate the target list, we would have
submitted a prediction generated from the wrong 300 genes, **with every step looking normal**.

### What worked as planned

- **The context labels cannot be swapped**: `context_label()` reads them from the control file, and
  the dry-run confirmed D=120,000 / E=120,000 / F=120,000
- **The gene list is completely identical** (18,533), so `GeneSpace` needed no change
- **K562 gwps covers 277 of the final 300** (272 in the validation phase), with 273 actually used
  when generating the file
- Packaging peaked at **29.6 GB of RAM** (17.7 GB in the validation phase) -- an 8 GB Mac could
  never run it

### Timeline

| Step | Time |
|---|---|
| `vcc datasets download controls-final` (614 MB) | 3 seconds |
| Generate the h5ad (360,000 x 18,533) | 4:41 |
| `vcc prep` | 2:40 |
| Upload 3.0 GiB | 3:51 |
| Scoring | ~15 min |
