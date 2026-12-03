# seqCNA gene calls against clinical calls: evaluation of the new baseline and call rules

- **Report date:** 2026-12-02
- **Analysis period:** 2026-11-30 to 2026-12-02
- **Code before:** seqCNA v6.0.0 line (`devs`, up to `0ed41ae`)
- **Code after:** branch `feat/center-genecalls`, commits `e77f27d`
  (baseline, choice of the normal) and `2c2f1ab` (gene calls),
  released in v7.0.0
- **Scope:** targeted panel data only (see section 8)

This report contains totals only. It has no sample, patient or
project identifiers, and none are needed to read it.

## 1. Summary

The gene-level calls of seqCNA (AMP, DEL) were compared with the
clinical copy number calls of the same tumors. Two sets were used: a
development set of 500 tumors (SetA) and a validation set of 1,000
tumors (SetB). Each tumor was run against the same pool of 25 normals.

Three things changed in the pipeline as a result:

1. **Baseline.** The zero of the log2 ratios is the median of the
   autosomal bins, in place of the cluster with the smallest
   `abs(level)/sqrt(bins)`.
2. **Gene calls.** DEL and AMP have separate rules. A gene partly in a
   deletion is a DEL. A gene is an AMP only if the whole gene is
   amplified. The test is a p-value against the noise of the pair,
   without FDR.
3. **Choice of the normal.** The normal with the lowest SD of all bins
   (`sd.logr`) is kept, in place of the lowest `rms.logr`.

Result, measured from the tables the pipeline wrote, AMP and DEL
together (clinical -1.5 genes left out of the DEL counts, see 3.4):

| Set | Code | TP | FP | FN | Precision | Recall | F1 |
|---|---|---|---|---|---|---|---|
| SetA (496 tumors) | before | 587 | 289 | 462 | 0.670 | 0.560 | 0.610 |
| SetA | after, default | 642 | 122 | 407 | 0.840 | 0.612 | 0.708 |
| SetB (981 tumors) | before | 1,482 | 779 | 1,185 | 0.655 | 0.556 | 0.601 |
| SetB | after, default | 1,583 | 397 | 1,084 | 0.799 | 0.594 | 0.681 |

Change in F1, paired bootstrap over tumors, 2,000 resamples, median
and 95% interval:

| Set | F1 after minus before |
|---|---|
| SetA | +0.098 [0.068, 0.133] |
| SetB | +0.080 [0.055, 0.105] |

Main points:

- False positives fell by about half in both sets (SetA 289 to 122,
  SetB 779 to 397). True positives rose by 9% (SetA) and 7% (SetB).
- The gain on SetB, which was not used to choose the rules, is a
  little smaller than on SetA and its interval excludes zero.
- About 40% of the clinical calls are still missed. Most of them have
  a log2 ratio between 0.58 and 1 in absolute value in our data
  (section 7), so they are below the cutoff, not lost by the rule.
- The default leaves out deletions seen only in a segment of fewer
  than 20 bins. On SetA that removed 27 false positives and no
  clinical deletion. On SetB it removed 59 false positives and 6
  clinical deletions (section 5.3).

## 2. Background

The work started from one project in which the `seg.mean` values of
two tumors were shifted: the main level of the genome was not at 0.
The cause was the baseline rule. `clustersegs()` chose as baseline the
cluster with the smallest `abs(level)/sqrt(bins)`, measured from the
raw zero (the genome-average coverage after library-size scaling). In
a genome with many gains or losses, a small cluster near the raw zero
can win over the main level. In one of the two tumors the chosen
baseline cluster held 1.9% of the autosomal bins.

The question became: which baseline rule is right, and how can that be
tested? The clinical gene calls of a large set of tumors were chosen
as the reference. Once those were in use, the gene-call rule itself
turned out to matter more than the baseline, so both were evaluated.

## 3. Data and method of scoring

### 3.1 Tumors, normals and runs

| | SetA | SetB |
|---|---|---|
| Role | development | validation |
| Tumors run | 500 | 1,000 |
| Normals in the pool | 25 | 25 (the same) |
| Pairs segmented | 12,500 | 25,000 |
| Tumors scored | 496 | 981 |
| Scored tumors with at least one clinical call | 227 | 470 |

- The tumors are clinical targeted panel (MSK-IMPACT) samples. The
  normals are samples of the same platform.
- No tumor is in both sets. 94 scored SetB tumors come from patients
  who also have a tumor in SetA; section 5.1 gives the SetB result
  without them.
- A tumor is scored if the clinical data has a segment file for it. 4
  SetA tumors and 19 SetB tumors have none and are left out.
- Runs: `PIPE.sh TARGETTED`, bin size 100, assay `Exome` (gene
  annotation Ensembl 75, canonical transcripts), genome b37.
- Per best pair: median 48,053 bins (range 46,663 to 54,147), median
  32 (SetA) and 33 (SetB) segments.

### 3.2 Clinical reference

The reference is the gene-level copy number table of the clinical data
release, with three values: `2` (amplification), `-2` (deletion) and
`-1.5`. No other value occurs for these tumors. The clinical segment
file was used only to decide which tumors are scored and for the
checks in sections 6.2 and 7.

The clinical calls come from a validated and curated clinical method.
They are treated as the truth: a disagreement is counted as an error
of seqCNA. They are calls of another method on the same kind of data,
not an independent measurement of the tumor.

The meaning of `-1.5` was not confirmed. In our segments these genes
look like partial deletions (section 6.7).

### 3.3 Genes scored

The clinical panel lists 690 gene rows. They were matched to the
seqCNA annotation by symbol:

| Status | Genes | Scored |
|---|---|---|
| Same symbol, canonical autosomal exons | 607 | yes |
| Older symbol in the annotation (for example histone genes) | 34 | yes |
| On chromosome X (no seqCNA call by design) | 29 | no |
| Not in the annotation | 18 | no |
| Isoform rows of one gene, never called on their own | 2 | no |

641 genes are scored in every scored tumor: 317,936 tumor-gene pairs
in SetA and 628,821 in SetB. Gene naming from a standard annotation
file is left for later.

Clinical calls on the scored genes:

| | SetA | SetB |
|---|---|---|
| AMP (`2`) | 811 | 1,849 |
| DEL (`-2`) | 238 | 818 |
| `-1.5` | 32 | 80 |

In SetA the scored tumors have 825 AMP and 278 DEL clinical calls in
all; 14 AMP and 40 DEL are on genes that are not scored.

### 3.4 Counting

For each scored tumor and gene:

- **AMP:** TP if seqCNA and the clinic both call AMP; FP if only
  seqCNA does; FN if only the clinic does.
- **DEL:** the same with clinical `-2`.
- **Clinical `-1.5`**, two ways:
  - *left out* (used unless stated): a seqCNA DEL on a `-1.5` gene is
    neither TP nor FP, and no call there is not a FN;
  - *positive*: `-1.5` counts as a deletion.
- A gene is one call per tumor. If any of its transcripts is DEL the
  gene is DEL.
- Totals are sums over all scored tumors. There is no per-sample pass
  or fail.

Precision is TP/(TP+FP), recall TP/(TP+FN), F1 their harmonic mean.
Precision-recall is used in place of ROC because the positives are a
few hundred among several hundred thousand tumor-gene pairs.

### 3.5 Uncertainty

- **Paired bootstrap:** tumors are resampled with replacement 2,000
  times; both rules are scored on each resample; the median and the
  2.5% and 97.5% points of the difference are reported.
- **Repeated halves** (development only): SetA was split in half 500
  times; settings were chosen on one half and scored on the other.
- The two halves of the first split differed by 0.06 in the F1 of the
  unchanged pipeline (0.638 and 0.576). Differences under about 0.03
  in F1 on SetA are not reliable.

## 4. Rules compared

| | Before (v6.0.0) | After (`feat/center-genecalls`) |
|---|---|---|
| Baseline (zero) | cluster with smallest `abs(level)/sqrt(bins)` | median of the autosomal bins |
| Segment p-value | normal test against the mean and SD of the bins of the baseline cluster | normal test against 0, scale = SD of the autosomal bins about their segment level (`sd.logr.flat.AUTO`) |
| Significance for calls | FDR < 0.05 over the segments of the tumor | p < 0.01, no FDR |
| DEL | lowest segment over the gene's exons below -1 | any segment over the exons below -1, p < 0.01, at least 20 bins (`MINDELBINS`; 1 turns micro deletions on) |
| AMP | lowest segment over the gene's exons above 1 | mean of the bins in the gene span above 1, p < 0.01, at least 12 bins (`MINAMPBINS`), all bins of the span in segments above 1 (`MINFRACAMP` = 1); not if DEL |
| Best normal | lowest `rms.logr` | lowest `sd.logr` (SD of all bins, X included) |
| Segmentation | CBS, seed 42 | unchanged |

The gene span runs from the first to the last exon of the transcript.
Calls are on the autosomes only, before and after.

The two rules are deliberately different. A deletion of part of a gene
can remove its function, so it is a DEL. A gain of part of a gene is
not an amplification of the gene, so it is not an AMP.

## 5. Results of the final code

The numbers in this section come from the gene tables the pipeline
wrote, not from an offline copy of the rule.

- *Before:* `GeneTable.xlsx` of the original runs (SetA at
  `v6.0.0-26-g742174e`; SetB rerun on 2026-12-02 at
  `v6.0.0-38-g0ed41ae`).
- *After:* every pair was segmented again from the saved counts with
  the branch code, then `selectBestMatch` and `getGeneCalls` were run,
  once with the defaults and once with `MINDELBINS=1`. The calling
  code was the same as in commits `e77f27d` and `2c2f1ab`; the outputs
  carry the tag `v6.0.0-39-g58a6f4a-UNCOMMITED` because the commits
  were made after the runs.

### 5.1 Before and after

SetA, 496 tumors:

| Calls | Code | TP | FP | FN | Precision | Recall | F1 |
|---|---|---|---|---|---|---|---|
| AMP | before | 449 | 140 | 362 | 0.762 | 0.554 | 0.641 |
| AMP | after | 511 | 47 | 300 | 0.916 | 0.630 | 0.747 |
| DEL, -1.5 left out | before | 138 | 149 | 100 | 0.481 | 0.580 | 0.526 |
| DEL, -1.5 left out | after | 131 | 75 | 107 | 0.636 | 0.550 | 0.590 |
| DEL, -1.5 positive | before | 155 | 149 | 115 | 0.510 | 0.574 | 0.540 |
| DEL, -1.5 positive | after | 140 | 75 | 130 | 0.651 | 0.519 | 0.577 |
| AMP + DEL, -1.5 left out | before | 587 | 289 | 462 | 0.670 | 0.560 | 0.610 |
| AMP + DEL, -1.5 left out | after | 642 | 122 | 407 | 0.840 | 0.612 | 0.708 |
| AMP + DEL, -1.5 positive | before | 604 | 289 | 477 | 0.676 | 0.559 | 0.612 |
| AMP + DEL, -1.5 positive | after | 651 | 122 | 430 | 0.842 | 0.602 | 0.702 |

SetB, 981 tumors:

| Calls | Code | TP | FP | FN | Precision | Recall | F1 |
|---|---|---|---|---|---|---|---|
| AMP | before | 1,048 | 328 | 801 | 0.762 | 0.567 | 0.650 |
| AMP | after | 1,173 | 182 | 676 | 0.866 | 0.634 | 0.732 |
| DEL, -1.5 left out | before | 434 | 451 | 384 | 0.490 | 0.531 | 0.510 |
| DEL, -1.5 left out | after | 410 | 215 | 408 | 0.656 | 0.501 | 0.568 |
| DEL, -1.5 positive | before | 472 | 451 | 426 | 0.511 | 0.526 | 0.518 |
| DEL, -1.5 positive | after | 428 | 215 | 470 | 0.666 | 0.477 | 0.555 |
| AMP + DEL, -1.5 left out | before | 1,482 | 779 | 1,185 | 0.655 | 0.556 | 0.601 |
| AMP + DEL, -1.5 left out | after | 1,583 | 397 | 1,084 | 0.799 | 0.594 | 0.681 |
| AMP + DEL, -1.5 positive | before | 1,520 | 779 | 1,227 | 0.661 | 0.553 | 0.602 |
| AMP + DEL, -1.5 positive | after | 1,601 | 397 | 1,146 | 0.801 | 0.583 | 0.675 |

What changed, by call type:

- **AMP:** more true positives and fewer false positives in both sets.
- **DEL:** false positives fell by half (149 to 75, 451 to 215). True
  positives fell a little (138 to 131, 434 to 410). DEL recall is the
  one measure that went down.

Paired bootstrap, after minus before, AMP + DEL:

| Set | -1.5 | F1 before | F1 after | Change in F1 | Change in TP | Change in FP |
|---|---|---|---|---|---|---|
| SetA | left out | 0.610 [0.553, 0.663] | 0.709 [0.657, 0.755] | +0.098 [0.068, 0.133] | +56 [20, 90] | -164 [-277, -85] |
| SetA | positive | 0.612 [0.555, 0.663] | 0.703 [0.652, 0.748] | +0.090 [0.060, 0.125] | +47 [11, 83] | -164 [-277, -85] |
| SetB | left out | 0.601 [0.564, 0.636] | 0.681 [0.644, 0.717] | +0.080 [0.055, 0.105] | +102 [39, 168] | -378 [-577, -199] |
| SetB | positive | 0.602 [0.566, 0.636] | 0.675 [0.637, 0.710] | +0.072 [0.048, 0.098] | +82 [18, 148] | -378 [-577, -199] |

In every one of the 2,000 resamples of each row the F1 after was above
the F1 before.

Tumors by change in their number of errors (FP + FN):

| Set | Fewer errors | Same | More errors | Tumors with an error, before | after |
|---|---|---|---|---|---|
| SetA | 90 | 391 | 15 | 197 | 175 |
| SetB | 189 | 746 | 46 | 403 | 363 |

SetB without the 94 tumors of patients who are also in SetA (887
tumors), AMP + DEL, -1.5 left out:

| Code | TP | FP | FN | Precision | Recall | F1 |
|---|---|---|---|---|---|---|
| before | 1,340 | 722 | 1,086 | 0.650 | 0.552 | 0.597 |
| after | 1,443 | 356 | 983 | 0.802 | 0.595 | 0.683 |

The result does not depend on those tumors.

### 5.2 How far the baseline moved

`baseline.shift` in each `.out` file is the new zero minus the old
zero. A negative shift means the old zero was above the median of the
autosomal bins, so the old `seg.mean` values were too low.

| | SetA (500 best pairs) | SetB (1,000 best pairs) |
|---|---|---|
| Median shift | -0.034 | -0.032 |
| 5% to 95% of tumors | -0.179 to 0.023 | -0.176 to 0.025 |
| Extremes | -0.507, 0.182 | -0.539, 0.133 |
| Tumors with abs(shift) > 0.05 | 40.4% | 39.1% |
| Tumors with abs(shift) > 0.10 | 18.2% | 16.8% |
| Tumors with abs(shift) > 0.20 | 3.2% | 3.7% |
| Shift below -0.10 (old values too low) | 88 tumors | 164 tumors |
| Shift above 0.10 (old values too high) | 3 tumors | 4 tumors |

The old rule was biased in one direction in these sets: in about one
tumor in six the old zero sat more than 0.10 above the main level.
That made deletions easier to call and amplifications harder, which
agrees with the direction of the changes in 5.1.

### 5.3 Micro deletions: the 20-bin minimum

DEL only, default (`MINDELBINS=20`) against micro deletions on
(`MINDELBINS=1`). AMP calls are identical in the two.

| Set | Setting | -1.5 | TP | FP | FN | Precision | Recall | F1 |
|---|---|---|---|---|---|---|---|---|
| SetA | default | left out | 131 | 75 | 107 | 0.636 | 0.550 | 0.590 |
| SetA | micro on | left out | 131 | 102 | 107 | 0.562 | 0.550 | 0.556 |
| SetA | default | positive | 140 | 75 | 130 | 0.651 | 0.519 | 0.577 |
| SetA | micro on | positive | 147 | 102 | 123 | 0.590 | 0.544 | 0.566 |
| SetB | default | left out | 410 | 215 | 408 | 0.656 | 0.501 | 0.568 |
| SetB | micro on | left out | 416 | 274 | 402 | 0.603 | 0.509 | 0.552 |
| SetB | default | positive | 428 | 215 | 470 | 0.666 | 0.477 | 0.555 |
| SetB | micro on | positive | 452 | 274 | 446 | 0.623 | 0.503 | 0.557 |

Overall F1 (AMP + DEL), default minus micro on, paired bootstrap:

| Set | -1.5 left out | -1.5 positive |
|---|---|---|
| SetA | +0.010 [0.006, 0.016] | +0.005 [-0.001, 0.012] |
| SetB | +0.007 [0.004, 0.010] | +0.002 [-0.002, 0.006] |

- The default removes 27 (SetA) and 59 (SetB) false positives.
- It loses no clinical `-2` deletion on SetA and 6 on SetB.
- It loses 7 of 16 (SetA) and 18 of 36 (SetB) of the clinical `-1.5`
  genes that are called with micro deletions on.
- If `-1.5` is a real deletion, the default and micro on cannot be
  told apart by F1. The default is a choice for precision.

### 5.4 Choice of the normal in the final runs

| | SetA | SetB |
|---|---|---|
| Tumors whose best normal changed | 49 of 500 | 86 of 1,000 |
| Normals chosen at least once, before | 22 | 20 |
| Normals chosen at least once, after | 23 | 20 |

## 6. How the rules were chosen

This section follows the order of the work. Stages 6.1 to 6.4 and 6.6
to 6.8 used SetA. SetB was scored three times: for the setting frozen
in 6.4 (stage 6.5), for the whole-gene AMP rule (6.6), and for the
final code (section 5). No setting was chosen on SetB.

Stages 6.1 to 6.8 were scored offline from the saved segmentation of
the original runs, on the pair chosen by `rms.logr`. Their "pipeline"
rows are a copy of the old rule computed from those files, so they
differ slightly from the measured values of section 5.

### 6.1 Baseline rules against a proxy (no clinical data yet)

Before the clinical calls were available, 14 candidate baseline rules
were scored on all 12,500 SetA pairs. The reference was a proxy: the
mean log2 ratio of the bins that are within 0.10 of the main level in
more than half of the pairs of the tumor. The proxy favors rules that
look for the mode, so it is not a neutral reference.

Error of each rule's zero against the proxy, 500 best pairs:

| Rule | Median error | Share with abs(error) > 0.10 |
|---|---|---|
| Current (threshold 0.04) | 0.027 | 22.0% |
| Current with threshold 0.08 | 0.011 | 20.2% |
| No shift (raw zero) | 0.036 | 25.4% |
| Median of the autosomal bins | 0.006 | 12.6% |
| Median of the segment levels | -0.004 | 6.4% |
| Largest cluster (threshold 0.04) | -0.003 | 8.0% |
| Kernel mode, bandwidth 0.05 | -0.004 | 4.0% |
| Kernel mode, bandwidth 0.08 | -0.004 | 2.2% |
| Kernel mode, bandwidth 0.12 | -0.004 | 2.0% |

- Of the 110 best pairs where the current rule is off by more than
  0.10, 98 are off in the same direction.
- The spread of the zero across the 25 normals of one tumor is
  smallest for the bin median: median SD 0.010, against 0.031 for the
  current rule and 0.025 to 0.034 for the kernel modes. The bin median
  is the least sensitive to the choice of normal.

### 6.2 Baseline rules against the clinical data

The same rules were then scored against the clinical calls, with the
old gene-call rule unchanged. (This first pass used an earlier gene
match: 1,007 clinical calls, 789 AMP and 218 DEL.)

| Baseline rule | TP | FP | FN | F1 |
|---|---|---|---|---|
| Current | 576 | 265 | 431 | 0.623 |
| Median of the autosomal bins | 590 | 262 | 417 | 0.635 |
| Median of the segment levels | 606 | 281 | 401 | 0.640 |
| Largest cluster | 622 | 447 | 385 | 0.599 |
| Kernel mode, bandwidth 0.05 | 616 | 436 | 391 | 0.598 |
| Kernel mode, bandwidth 0.08 | 598 | 429 | 409 | 0.588 |
| Kernel mode, bandwidth 0.12 | 609 | 409 | 398 | 0.601 |
| Kernel mode, bandwidth 0.20 | 604 | 329 | 403 | 0.623 |
| Zero of the clinical segment file | 591 | 250 | 416 | 0.640 |

Distance of each rule's zero from the zero of the clinical segment
file (median over the autosomal bins of our segment level minus the
clinical `seg.mean`), 496 tumors:

| Baseline rule | Median distance | Share off by > 0.05 | Share off by > 0.10 |
|---|---|---|---|
| Current | 0.045 | 47.8% | 16.1% |
| Median of the autosomal bins | 0.007 | 11.7% | 1.4% |
| Median of the segment levels | 0.001 | 27.6% | 8.3% |
| Largest cluster | 0.002 | 42.7% | 20.8% |
| Kernel mode, bandwidth 0.05 | 0.000 | 37.1% | 20.2% |
| Kernel mode, bandwidth 0.12 | 0.000 | 31.2% | 15.1% |

Findings:

- The clinical data reversed the ranking of 6.1. The mode-type rules,
  best against the proxy, are the worst against the clinical calls.
- The bin median is the closest to the clinical zero: 1.4% of tumors
  off by more than 0.10, against 16.1% for the current rule.
- Using the clinical zero itself gives F1 0.640. So the baseline alone
  cannot gain more than about 0.02 in F1. About 400 of the 1,007
  clinical calls are missed under every baseline rule.
- This pass recomputed the p-values against the cluster nearest each
  new zero, so the effect of the zero and of the reference SD are not
  separated here.

Decision: the bin median is the baseline. The larger gain had to come
from the gene-call rule.

### 6.3 Gene-call rules: first sweep

From here on the 641 scored genes of section 3.3 are used. An offline
scorer computed, for the best pair of every tumor, the values needed
to call genes under many settings: the unit (lowest segment, mean or
median of the bins in the gene span, mean of the bins in the exons),
the baseline, the test (FDR, plain p, none), a minimum number of bins,
and separate cutoffs for AMP and DEL.

Unchanged pipeline, 496 tumors: TP 586, FP 290, FN 463, F1 0.609
[0.556, 0.661].

One change at a time, against the unchanged pipeline:

| Change | TP | FP | F1 | Change in F1 |
|---|---|---|---|---|
| Bin median baseline only | 602 | 256 | 0.631 | +0.022 [0.006, 0.040] |
| Segment median baseline only | 612 | 307 | 0.622 | +0.013 [-0.011, 0.034] |
| Highest segment for AMP only | 606 | 340 | 0.608 | -0.001 [-0.009, 0.007] |
| p < 0.05 without FDR only | 658 | 496 | 0.597 | -0.012 [-0.051, 0.023] |
| Cutoffs AMP 1.05, DEL 1.25 only | 519 | 143 | 0.607 | -0.002 [-0.038, 0.036] |
| Gene span mean, p < 0.05, min 5 bins, cutoffs 1/1 | 718 | 584 | 0.611 | +0.002 [-0.045, 0.046] |
| Same, cutoffs 1.05/1.25 | 658 | 300 | 0.656 | +0.047 [0.003, 0.090] |
| Same, min 3 bins | 658 | 478 | 0.602 | -0.007 [-0.056, 0.041] |
| Same, min 10 bins | 656 | 222 | 0.681 | +0.072 [0.028, 0.116] |
| Same, min 20 bins | 570 | 141 | 0.648 | +0.039 [-0.003, 0.082] |
| Same, min 5 bins, FDR test | 456 | 51 | 0.586 | -0.023 [-0.069, 0.018] |
| Same, min 5 bins, no test | 666 | 485 | 0.605 | -0.004 [-0.067, 0.058] |

Findings:

- No single change to the old rule helps much. The gain comes from a
  gene-level value together with a minimum number of bins.
- The minimum number of bins is the setting with the largest effect.
  Genes with few bins give most of the false positives of a gene mean.
- FDR at the gene level removes too many true calls (TP 456).
- Over 500 random halves, the settings chosen on one half beat the
  unchanged pipeline on the other half in 98.8% of the splits (median
  change in F1 +0.060 [0.008, 0.101]). The unit chosen was the gene
  span median (52%) or mean (46%); the minimum was 10 bins in 97%. The
  baseline was not decided at this stage (bin median 53%, current
  40%).

### 6.4 Refinement and the frozen setting

A finer sweep added: minimum bins 5 to 20; with or without a fallback
to the segment rule for genes under the minimum; p threshold 0.05,
0.01, 0.001; and the SD of the bins about their segment level
(`sdFlat`) as the scale of the test.

How often each value was chosen on the tuning half, over 500 halves:

| Setting | Value chosen | Share of splits |
|---|---|---|
| Baseline | bin median | 95.0% |
| Minimum bins | 12 | 96.8% |
| Fallback to segments under the minimum | none | 100% |
| p threshold | 0.01 | 98.4% |
| AMP cutoff | 1.0 / 1.05 / 1.1 | 44.4% / 35.0% / 16.4% |
| DEL cutoff | 1.0 / 1.1 / 1.15 | 46.6% / 24.2% / 22.8% |

On the unseen half the chosen settings beat the unchanged pipeline in
every split: median change in F1 +0.097 [0.055, 0.136].

The cutoffs are not decided by the data: the top six settings on all
tumors have the same F1 (0.717) with AMP cutoffs 1.0 or 1.05 and DEL
cutoffs 1.0 to 1.15. The conventional value of 1 was kept for both.

Setting frozen on 2026-12-01, before SetB was opened: bin median
baseline; mean of the bins in the gene span; at least 12 bins, no
call below; normal test against `sdFlat`, p < 0.01, no FDR; cutoffs
+1 and -1.

SetA, frozen setting: TP 698, FP 199, FN 351, F1 0.717.

### 6.5 The frozen setting on SetB

SetB was scored once with the frozen setting, without retuning.

| Set | Rule | TPa | FPa | FNa | TPd | FPd | FNd | TP | FP | FN | F1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SetA | pipeline | 448 | 140 | 363 | 138 | 150 | 100 | 586 | 290 | 463 | 0.609 |
| SetA | frozen | 565 | 137 | 246 | 133 | 62 | 105 | 698 | 199 | 351 | 0.717 |
| SetB | pipeline | 1,045 | 321 | 804 | 454 | 497 | 364 | 1,499 | 818 | 1,168 | 0.602 |
| SetB | frozen | 1,323 | 432 | 526 | 435 | 195 | 383 | 1,758 | 627 | 909 | 0.696 |

(TPa, FPa, FNa: AMP. TPd, FPd, FNd: DEL.)

Change in F1: SetA +0.109 [0.074, 0.149]; SetB +0.094 [0.069, 0.120].
The setting held on the validation set. On SetB the AMP false
positives rose (321 to 432) while the DEL false positives fell (497
to 195).

### 6.6 AMP: the whole gene must be amplified

The frozen setting used one symmetric rule, the gene mean, for AMP and
DEL. That dropped a rule of the old pipeline that is biological, not
statistical: a partial gain is not an amplification, and a partial
deletion is a deletion. The gene mean calls a gene AMP when a strong
gain covers only part of it.

`fracAmp` is the share of the bins in the gene span that are in
segments above 1. AMP calls of the frozen setting by `fracAmp`:

| fracAmp | SetA calls | clinical AMP | not clinical | SetB calls | clinical AMP | not clinical |
|---|---|---|---|---|---|---|
| below 0.5 | 127 | 45 | 82 | 339 | 113 | 226 |
| 0.5 to 0.8 | 12 | 7 | 5 | 25 | 14 | 11 |
| 0.8 to 0.9 | 2 | 2 | 0 | 8 | 6 | 2 |
| 0.9 to below 1 | 10 | 8 | 2 | 35 | 26 | 9 |
| 1 | 551 | 503 | 48 | 1,348 | 1,164 | 184 |

Requiring `fracAmp` = 1:

| Set | AMP rule | TP | FP | FN | Precision |
|---|---|---|---|---|---|
| SetA | gene mean | 565 | 137 | 246 | 0.805 |
| SetA | gene mean, whole gene | 503 | 48 | 308 | 0.913 |
| SetB | gene mean | 1,323 | 432 | 526 | 0.754 |
| SetB | gene mean, whole gene | 1,164 | 184 | 685 | 0.864 |

- Most AMP false positives of the gene mean are partial gains: 89 of
  137 on SetA and 248 of 432 on SetB have `fracAmp` below 1.
- The rule also removes 62 (SetA) and 159 (SetB) calls that the clinic
  reports as AMP. Overall F1 goes from 0.717 to 0.709 on SetA and from
  0.696 to 0.688 on SetB.
- The rule was adopted for the biological reason, with the small loss
  in F1 accepted. `MINFRACAMP` (default 1) can relax it.

### 6.7 DEL: any deleted segment

A partial deletion is a deletion, so the gene mean was dropped for DEL
and replaced by a segment rule: a gene is DEL when a segment over its
exons is below the cutoff with p < 0.01. No minimum number of bins in
the gene applies, so short genes can be called.

The cutoff was swept from -0.3 to -2.5 for four minimum sizes of the
deleted segment.

![DEL precision-recall on SetA](2026-12-02_del_precision_recall.png)

At the cutoff of -1 (SetA):

| Minimum segment (bins) | -1.5 | TP | FP | FN | Precision | Recall | F1 |
|---|---|---|---|---|---|---|---|
| 1 | left out | 130 | 116 | 108 | 0.528 | 0.546 | 0.537 |
| 5 | left out | 130 | 113 | 108 | 0.535 | 0.546 | 0.541 |
| 12 | left out | 130 | 102 | 108 | 0.560 | 0.546 | 0.553 |
| 20 | left out | 130 | 84 | 108 | 0.607 | 0.546 | 0.575 |
| 1 | positive | 147 | 116 | 123 | 0.559 | 0.544 | 0.552 |
| 5 | positive | 147 | 113 | 123 | 0.565 | 0.544 | 0.555 |
| 12 | positive | 145 | 102 | 125 | 0.587 | 0.537 | 0.561 |
| 20 | positive | 139 | 84 | 131 | 0.623 | 0.515 | 0.564 |

Reference rules on the same data, -1.5 left out: old pipeline 138 /
150 / 100, F1 0.525; gene mean 133 / 62 / 105, F1 0.614. The gene mean
has the best F1 for DEL but does not call partial deletions, so it was
not used.

Reading the curve:

- The best F1 on every curve is at a cutoff of -1.05; the gain over -1
  is 0.010 to 0.014. The cutoff stays at -1.
- Recall has a ceiling of 0.62 to 0.63. With `-1.5` left out, 87 of
  the 238 clinical deletions have no significant segment at any
  cutoff down to -0.3.
- Precision is flat from -0.3 to -0.65: there the p-value, not the
  cutoff, decides the call.

Genes called DEL at -1, by the minimum size of the deleted segment and
by how much of the gene is deleted (SetA):

| Clinical call | Extent | min 1 | min 5 | min 12 | min 20 |
|---|---|---|---|---|---|
| -2 | whole gene | 120 | 120 | 120 | 120 |
| -2 | part of the gene | 10 | 10 | 10 | 10 |
| -1.5 | whole gene | 1 | 1 | 1 | 1 |
| -1.5 | part of the gene | 16 | 16 | 14 | 8 |
| none | whole gene | 32 | 32 | 32 | 31 |
| none | part of the gene | 50 | 47 | 40 | 24 |
| none | no bin in the gene span | 34 | 34 | 30 | 29 |

Size of the largest deleted segment of the partial calls:

| Clinical call | 2 to 4 bins | 5 to 11 | 12 to 19 | 20 or more |
|---|---|---|---|---|
| -2 | 0 | 0 | 0 | 10 |
| -1.5 | 0 | 2 | 6 | 8 |
| none | 3 | 7 | 16 | 24 |

- All 10 partial deletions that the clinic calls `-2` are in segments
  of 20 bins or more. No partial call rests on a single bin.
- A 20-bin minimum removes 26 of the 50 partial calls without a
  clinical call, and half of the `-1.5` hits.

The clinical `-1.5` genes by the share of the gene that is below -1 in
our segments (SetA):

| Clinical call | None of the gene | Part | Whole gene |
|---|---|---|---|
| -1.5 | 14 | 17 | 1 |
| -2 | 96 | 11 | 131 |

`-1.5` genes are mostly partial deletions in our data; `-2` genes are
mostly whole-gene deletions.

Decision: the DEL rule is the segment rule at -1. The minimum segment
size is an option with a default of 20 bins; `MINDELBINS=1` calls
micro deletions.

### 6.8 Choice of the normal

`rms.logr` is computed about the zero, so a new baseline changes which
normal wins. Four measures were compared on all 12,500 SetA pairs; for
each, the pair with the lowest value was taken per tumor and genes
were called with the new rules (micro deletions on).

| Measure | TP | FP | FN | F1 | Tumors with another normal | Change in F1 |
|---|---|---|---|---|---|---|
| `rms.logr` (old zero) | 633 | 164 | 416 | 0.686 | - | - |
| SD of all bins (`sd.logr`) | 642 | 149 | 407 | 0.698 | 49 | +0.011 [0.004, 0.022] |
| RMS about the bin median | 642 | 149 | 407 | 0.698 | 50 | +0.011 [0.004, 0.022] |
| RMS about the segment levels | 647 | 173 | 402 | 0.692 | 215 | +0.006 [-0.003, 0.016] |
| RMS of differences of adjacent bins | 642 | 163 | 407 | 0.693 | 240 | +0.007 [-0.001, 0.015] |

- The SD of all bins does not depend on the zero. Its rank correlation
  with `rms.logr` over all pairs is 0.998, so it behaves like
  `rms.logr` and changes the normal in about 10% of tumors.
- The two noise-only measures change the normal in almost half of the
  tumors without a clear gain.

Decision: `sd.logr`, the SD of all bins with X included.

### 6.9 The pipeline code against the offline scorer

The offline scorer and the pipeline code were written separately. On
SetA with micro deletions on, the pipeline tables give AMP 511 / 47 /
300 and DEL 131 / 102 / 107, the same as the offline result of 6.8. A
second offline copy of the default rule gives AMP 511 / 47 / 300 and
DEL 131 / 75 / 107, the same as section 5.1.

The old rule copied offline differs slightly from the tables of the
old pipeline: SetA 586 / 290 / 463 offline against 587 / 289 / 462
measured; SetB 1,499 / 818 / 1,168 against 1,482 / 779 / 1,185. The
SetB difference was not investigated. Section 5 uses the measured
values.

## 7. Where the remaining errors come from (SetA, default rule)

Computed offline on the pair chosen by `sd.logr`.

### 7.1 Clinical AMP not called: 300 of 811

First reason that applies:

| Reason | Genes |
|---|---|
| Gene mean between 0.58 and 1 | 164 |
| Gene mean above 1, p < 0.01, part of the gene not above 1 | 57 |
| Gene mean above 1, p >= 0.01 (noise) | 47 |
| Gene mean at or below 0.58 | 18 |
| Fewer than 12 bins in the gene span | 12 |
| No bin in the gene span | 2 |

Clinical AMP by number of bins in the gene span:

| Bins in the gene span | Clinical AMP | Called |
|---|---|---|
| 0 | 2 | 0 |
| 1 to 11 | 12 | 0 |
| 12 to 19 | 86 | 60 |
| 20 to 49 | 308 | 210 |
| 50 or more | 403 | 241 |

More than half of the missed AMP are below the cutoff in our data. The
12-bin minimum costs 14 calls.

### 7.2 AMP called without a clinical AMP: 47

By the highest `seg.mean` of the clinical segment file over the gene:

| Clinical segment | Genes |
|---|---|
| Above 1 | 18 |
| 0.58 to 1 | 26 |
| At or below 0.58 | 3 |

44 of the 47 are gains in the clinical segment file too. None has
another clinical call.

### 7.3 Clinical DEL not called: 107 of 238

| Reason | Genes |
|---|---|
| Lowest segment between -0.5 and -1 | 82 |
| Lowest segment above -0.5 | 13 |
| Segment below -1, p >= 0.01 (noise) | 12 |

No clinical `-2` deletion is lost to the 20-bin minimum on SetA.

### 7.4 DEL called without a clinical DEL or -1.5: 75

By extent in our data and by the lowest `seg.mean` of the clinical
segment file over the gene:

| Extent | Clinical below -1 | -0.5 to -1 | Above -0.5 | No clinical segment |
|---|---|---|---|---|
| Whole gene | 10 | 15 | 1 | 0 |
| Part of the gene | 10 | 8 | 7 | 0 |
| No bin in the gene span | 14 | 7 | 0 | 3 |

34 of the 75 have a clinical segment below -1 over the gene.

### 7.5 Clinical -1.5 genes: 32

| Our data | Genes | Called, micro on | Called, default |
|---|---|---|---|
| Whole gene below -1 | 1 | 1 | 1 |
| Part of the gene below -1 | 16 | 15 | 8 |
| No bin below -1 | 15 | 0 | 0 |

### 7.6 Noise

The test needs an absolute log2 ratio above 2.576 times the noise of
the pair. When the noise is above 0.388 that bound is higher than the
cutoff of 1, so the p-value, not the cutoff, limits the calls.

| | SetA | SetB |
|---|---|---|
| Median noise (`sd.logr.flat.AUTO`) | 0.360 | 0.355 |
| 5% to 95% of tumors | 0.266 to 0.680 | 0.270 to 0.647 |
| Tumors with noise above 0.388 | 38.2% | 33.6% |

SetA by noise:

| Noise | Tumors | Clinical AMP | Called | AMP FP | Clinical DEL | Called | DEL FP |
|---|---|---|---|---|---|---|---|
| Up to 0.25 | 9 | 13 | 5 | 0 | 2 | 1 | 0 |
| 0.25 to 0.388 | 297 | 470 | 292 | 22 | 136 | 75 | 43 |
| 0.388 to 0.5 | 122 | 254 | 171 | 13 | 76 | 51 | 31 |
| Above 0.5 | 68 | 74 | 43 | 12 | 24 | 4 | 1 |

In the 68 noisiest tumors only 4 of 24 clinical deletions are called.

## 8. Limits of this evaluation

- **One kind of data.** Both sets are targeted panel tumors with about
  48,000 bins of 100 bp, run with the `Exome` annotation. The minimum
  of 12 bins for AMP and of 20 bins for a deleted segment were chosen
  on these data. They are counts of bins and have not been checked on
  whole exome, mouse panels or shallow whole genome data.
- **The reference is another method.** The clinical calls are curated
  and validated, but they are calls. Section 7 shows calls of ours
  that the clinical segment file supports and that the clinic did not
  report.
- **Clinical `-1.5`.** Its meaning was not confirmed. Results are
  given both ways.
- **SetA was used for every choice.** Its numbers are optimistic.
  SetB was not used to choose anything but was scored three times
  (6.5, 6.6 and the final code).
- **Recall.** About 40% of the clinical calls are missed, mostly
  because the log2 ratio in our data is under the cutoff. seqCNA does
  not correct for purity. Lowering the cutoff trades precision for
  recall (figure in 6.7).
- **Bootstrap unit.** Tumors were resampled, not patients. A few
  patients have more than one tumor in a set.
- **Baseline.** The bin median assumes that the largest part of the
  autosomes is at the reference level. It is the closest of the tested
  rules to the clinical zero, but it is still a convention: seqCNA
  does not estimate ploidy.
- **Not tested here.** A complete `PIPE.sh` run on the branch, and
  `postProcess.sh` with `KEY=VALUE` arguments. The validation ran
  `seqSegment`, `selectBestMatch` and `getGeneCalls` directly.

## 9. Open items

1. A warning in the pipeline for runs that are not targeted panel
   data, since the bin minima were chosen there. This was agreed on
   2026-12-01 and is not in the code yet.
2. Bin minima for whole exome, mouse panels and shallow whole genome.
3. The meaning of the clinical `-1.5` value.
4. The default of 20 bins for a deleted segment: it lost 6 clinical
   deletions on SetB. Values between 1 and 20 were not scored on SetB.
5. Gene symbols from a standard annotation file, so that the 18 panel
   genes absent from the annotation can be scored.
6. The difference between the old rule copied offline and the old
   pipeline tables on SetB (6.9).

## 10. Files

The scoring scripts are in `test/gene_call_eval/`, by stage. Their
outputs are in a scratch folder,
`/scratch/core001/bic/socci/seqCNA_centering/`, which is not kept
permanently and is not part of this repository. The outputs hold
sample identifiers and must not be copied here as they are.

| Step | Script | Output read for this report |
|---|---|---|
| Clinical calls for the run tumors | `getClinical.R` | `clin500/`, `clinB/` |
| Gene match | `buildGeneMap.R` | `clin500/geneMap.tsv` |
| 6.1 | `baselineEval2.R`, `tallyEval2.R` | `report/tallyEval2.txt` |
| 6.2 | `clinicalEval.R`, `tallyClinical.R` | `report/tallyClinical.txt` |
| Features for the offline scorer | `scorerFeatures.R` | `scorer*/`, `scorerAll/` |
| 6.3 | `scorerSweep2.R`, `scorerBoot.R` | `scorer/bootReport.txt` |
| 6.4 | `scorerSweep3.R`, `scorerBoot3.R` | `scorer/refineReport_sdFlat.txt` |
| 6.5, 6.6 | `scoreFrozen.R` | `scorer*/frozenReport.txt`, `scorer2/`, `scorerB2/ampWholeReport.txt` |
| 6.7 | `scoreDelCurve.R`, `delBySize.R`, `scoreDel.R` | `scorer4/delCurveReport.txt`, `report/delBySize.txt`, `scorer3/delReport.txt` |
| 6.8 | `scoreSelect.R` | `scorerAll/selectReport.txt` |
| Runs with the branch code | `runSeg.sh`, `runBestPost.sh` | `runA2/`, `runB2/` |
| 5.1, 5.3, 5.4 | `scoreFinal.R` | `report/finalA.txt`, `report/finalB.txt` |
| 5.2, 7.6 | `runStats.R` | `report/statsA.txt`, `report/statsB.txt` |
| 7 | `errorAnalysis.R` | `report/errorsA.txt` |

Sections 5, 7 and the tables of 6.1 and 6.2 were computed or rerun on
2026-12-02 for this report. The other sections quote the outputs
written at the time of each stage.
