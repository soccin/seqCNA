# Bin lists

A bin list names the 100 bp autosomal bins that a targeted assay is
segmented on. It exists because, with all bins, most false segments
sit on bins that are off target or that vary between normals.

## Where it is and how it is used

- File: `resources/binLists/<ASSAY>/<genome>/keepBins.tsv.gz`, a
  tab-separated table with a header and the columns `chrom` (number)
  and `pos` (center of the 100 bp bin, as `counts$bb$pos` in a
  `_Counts.rda`). One row per bin to keep. Autosomes only.
- `PIPE.sh` passes it to `seqSegment` as `BINLIST=` when the run is
  `TARGETTED` and the file exists for the run's `ASSAY` and genome
  (`BINLIST=` in `00.RUNSTATUS.txt` and `cmd.sh.log`). Only
  `IMPACT505/b37` has one, so it applies to `-g IMPACT505` runs on
  b37/hg19. Every other assay, and `sWGS`, runs without it.
- `seqSegment.R` removes every autosomal bin that is not listed,
  before `seqsegment()`. Chromosome X is not filtered: it is never
  called, and it stays in `sd.logr`, the `X.seg.mean.*` values and the
  plot. The `_seqSeg.out` file records `binList`, `binList.listed`
  (bins in the list) and `binList.found` (listed bins present in the
  counts).
- COUNT is not changed: `_Counts.rda` holds all bins, so a new list
  needs SEG again, not COUNT. The GC correction is still fitted on
  all bins.
- The normal of each tumor is chosen after segmentation
  (`selectBestMatch`, lowest `sd.logr`), so with a list the choice is
  made on the kept bins plus X.

## IMPACT505, b37

32,586 bins. A bin is kept if all three hold:

1. It overlaps an IMPACT505 target extended by 100 bp on each side
   (`resources/targets/IMPACT505/b37/IMPACT505_b37_targets.bed`).
2. It is usable (normal count above 35, the `MINBINCOUNT` of
   `seqSegment`) in at least 92% of 1,499 IMPACT505 normals.
3. It is not among the 5% of such bins with the highest standard
   deviation, over the normals, of log2(count / median count of the
   usable bins of the normal).

The normals were counted with `seqDNAcopy` as in `getPairedCounts`.
One of 1,500 was dropped for low coverage (fewer than half the median
number of usable bins).

Measured against the DMP segment calls of 1,477 tumors, each
segmented against 25 normals with the normal chosen as the pipeline
does (segments beyond +-1, no FDR test, `BINSIZE=100`), the list
raises F1 from 0.48 to 0.69 for all segments and from 0.26 to 0.56
for losses. The normal chosen changes for half of the tumors. With
`BINSIZE=500`, which `PIPE.sh` sets for IMPACT505 when the list is
in use, F1 is 0.75 for all segments and 0.65 for losses. The
analysis behind these numbers is in `segmentDeepDive_report.md`, kept
outside the repo.

## Building a list

The code is in `resources/binLists/src/`; the header of each script
gives its arguments. A list is built from the target BED of the assay
and the BAMs of a set of normals of that assay, sequenced and
processed as the tumors are. Use hundreds of normals: with 25, two
disjoint sets agree on only part of the variable bins; with several
hundred the list is stable. Human b37 only (see "A list for another
assay").

### When to build a list again

Build it again when one of these changes:

- the normals: more or newer normals of the assay;
- the target BED of the assay;
- `MINBINCOUNT` of `seqSegment` (35), which rule 2 uses;
- the counts: `seqDNAcopy` or `Rsamtools` (`Rlib.lock.tsv`), if a
  version scan changes the counts of the same BAM.

### Before you start

- `module load R/4.5.1_nds` and build `Rlib/` (`seqCNA/00.SETUP.sh`).
  The jobs inherit the environment.
- Submit both jobs with `sbatch` (`~/bin/sbatch`), as `PIPE.sh` is
  submitted. It exports `SBATCH_SCRIPT_DIR`, from which each job finds
  the checkout; a job submitted with `/usr/bin/sbatch` stops. The
  examples below are run from a directory that holds the checkout as
  `seqCNA/`.
- Keep the counts on shared storage (`/scratch` or `/data1`), not on
  `/localscratch`: each task writes them on its own node, and step 2
  reads them all. The counts of 1,500 normals take 0.5 GB.
- Each BAM needs its index (`.bai`): it is read one chromosome at a
  time. Its contigs must be named 1..22: b37 BAMs as they are, hg19
  BAMs (`chr1`) relabeled, as a seqCNA run writes them to
  `bamRelabel/<base>/<base>__relabel.bam`. `countNormal.R` exits 2
  on other names.
- The target BED has no header and the chromosome, start and end in
  its first three columns; rows on contigs other than 1..22 are
  ignored. Remove the `@` header lines of a Picard interval list. With
  `chr1` names every row is ignored: the log shows
  `autosomal targets: 0`, and the list has no bins (`seqSegment` stops
  on it).

### 1. Count each normal

`countNormal.R BAM OUT_RDS` counts one BAM in the 100 bp bins,
autosomes only, with the seqDNAcopy functions `getPairedCounts` uses,
and keeps the bins with 10 or more fragments.
`countNormals_job.sh OUTDIR BAM` runs it as one Slurm job and writes
`OUTDIR/<base>.rds`, where `<base>` is the BAM file name without
`.bam`. Submit one job per BAM of the list with `xargs`:

```bash
xargs -n 1 sbatch seqCNA/resources/binLists/src/countNormals_job.sh \
    normalCounts <normalBams.txt
```

The BAM list is a text file with one BAM path per line and nothing
else: no header, no blank lines, no comments. Example:

```text
/path/to/normals/s_N001.bam
/path/to/normals/s_N002.bam
/path/to/normals/s_N003.bam
```

Slurm accepts about 2 submissions a second, so 1,500 BAMs take about
12 minutes to submit. `xargs` exits 123 if any `sbatch` failed. Each
job writes its log to `SLM/countNormal.<jobid>.out`. The job asks for
12 GB and 1.5 hours. On the 1,500 IMPACT505 normals a job took 64 s
and 4.1 GB on average, at most 109 s and 7.1 GB.

Use a new, empty `OUTDIR` for each list. Step 2 reads every `.rds` in
it and does not read the BAM list: a file left from an earlier build
counts as a normal, and a failed job is a normal left out. A job stops
if its output exists. Two BAMs with the same file name write one file,
so the count below is then short. Before step 2, check that every job
completed and that there is one file per BAM:

```bash
grep -L '^done' SLM/countNormal.*.out   # failed jobs; prints nothing if all completed
ls normalCounts | wc -l                 # the number of BAMs
```

### 2. Build the list

`buildBinList.R COUNTS_DIR TARGETS_BED OUT_TSV_GZ` applies the three
rules. `buildBinList_job.sh` runs it as one Slurm job, with the same
arguments; do not run it on a login or interactive node. The job asks
for 48 GB and 1 hour. On the 1,500 IMPACT505 normals it took 3
minutes and at most 19 GB; memory grows with the number of normals.

```bash
sbatch seqCNA/resources/binLists/src/buildBinList_job.sh \
    normalCounts targets.bed keepBins.tsv.gz
```

The log is `SLM/buildBinList.<jobid>.out`.

The defaults are the IMPACT505 values and can be changed with
`MINBINCOUNT=35 SHARE=0.92 VARIABLE=0.05 PAD=100` after the three
paths (`... keepBins.tsv.gz SHARE=0.90`). `MINBINCOUNT` must be the value `seqSegment` uses. Normals
with fewer than half the median number of usable bins are dropped
first. It also writes `keepBins.bins.tsv.gz`, one row per bin with
the share of normals in which it is usable, its SD and the three
flags, for checking; that file is not used by the pipeline.

The log gives the number of normals and of bins at each rule. The
log of the IMPACT505 list:

```text
MINBINCOUNT 35  SHARE 0.92  VARIABLE 0.05  PAD 100
normals: 1500
normals dropped for low coverage: 1
bins above MINBINCOUNT in at least one normal: 84603
autosomal targets: 8943
usable: 38930  of them on target: 33719  variable: 1947  kept: 32586
```

`normals:` must be the number of BAMs, and `autosomal targets:` the
number of targets on 1..22 in the BED.

### 3. Compare with the list it replaces

```bash
OLD=seqCNA/resources/binLists/IMPACT505/b37/keepBins.tsv.gz
NEW=keepBins.tsv.gz
cmp <(zcat $OLD) <(zcat $NEW) && echo identical
comm -23 <(zcat $OLD | sort) <(zcat $NEW | sort) | wc -l   # removed
comm -13 <(zcat $OLD | sort) <(zcat $NEW | sort) | wc -l   # added
```

Compare the uncompressed tables, as here, not the `.gz` files. The
same normals, BED and parameters give an identical table.
`keepBins.bins.tsv.gz` shows which rule removed a bin.

### 4. Install the list

- Copy it to `resources/binLists/<ASSAY>/b37/keepBins.tsv.gz` and
  commit it before a run uses it: a run records the commit of the
  checkout (`VERSION=` in `00.RUNSTATUS.txt`, from
  `git describe --dirty`), not the content of the list. `PIPE.sh`
  uses the list for every `TARGETTED` run of that assay.
- A new list changes the segments, the choice of the normal and the
  gene calls of the assay. COUNT is not affected (the `_Counts.rda`
  holds all bins); SEG and the steps after it are. Rerun a reference
  project and compare it with its run on the old list.
- Record the change in `CHANGELOG.md`. Update the numbers in this
  file and in `docs/methods.md` (bins, normals), render with
  `docs/MAKE_DOCS.sh` and commit the `.pdf` and `.html`. The change
  goes out in a release (`VERSION.md`).

### A list for another assay

- Put the target BED in `resources/targets/<ASSAY>/b37/`, as for
  IMPACT505.
- A run selects the assay with `-g <ASSAY>`, which needs
  `resources/geneAnnotations/<ASSAY>/b37/gene_annotations.txt.gz`:
  CHECK stops without it. A list for `Exome` would also apply to
  every `TARGETTED` run on b37 without `-g`, which uses Exome.
- `PIPE.sh` sets `BINSIZE=500` and `MINBINS=10` for IMPACT505 only
  (`00.ISSUES.md` #22). Another assay with a list is segmented at
  `BINSIZE=100` with no size rule unless `PIPE.sh` is changed. These
  values, and the defaults of `buildBinList.R`, were chosen for
  IMPACT505 against the DMP calls; test them on the new assay.
- `docs/methods.md`, `README.md` and `CLAUDE.md` say that only
  IMPACT505 has a list, and `docs/output.md` describes the IMPACT505
  plot; update them.
- Human b37 only. `countNormal.R` counts with `gbuild="hg19"` and
  stops unless the contigs are 1..22, and `buildBinList.R` keeps the
  BED contigs 1..22 only. A mouse list needs changes to both.

### The IMPACT505 list

It was built from the BAMs of 1,500 IMPACT505 normals of the
MSK-IMPACT clinical pipeline (DMP) and
`resources/targets/IMPACT505/b37/IMPACT505_b37_targets.bed`, with the
defaults. Steps 1 and 2 reproduce it exactly.

That file has no header and five columns: chromosome, start, end,
strand and name, the column order of a Picard interval list, not of a
BED file; most targets have end - start = 151. Its source does not
say whether start is 0-based (BED) or 1-based (interval list).
`buildBinList.R` uses start and end as given, as closed positions on
the scale of `pos`, and the list was built that way. Read as 0-based
(start + 1), 4 of the 32,586 listed bins would no longer be on
target. Use the file as it is to rebuild the list.
