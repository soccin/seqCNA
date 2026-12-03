# Changelog

All notable changes to this project will be documented in this file.

The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this
project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [7.0.0] - 2026-12-02

The baseline, the choice of the normal and the gene-call rules are
new. They were chosen against the clinical copy number calls of
MSK-IMPACT targeted panel tumors on a development set of 496 tumors,
and checked on a validation set of 981 other tumors that was not used
to choose them. On the validation set the F1 of the AMP and DEL calls
together (clinical `-1.5` genes left out) rose from 0.601 to 0.681
(precision 0.655 to 0.799, recall 0.556 to 0.594); on the development
set from 0.610 to 0.708. Report:
`docs/eval/2026-12-02_gene_call_evaluation.md`. Breaking: the calls
differ from 6.x, and a 6.x run must be redone from SEG. Also: BAMs as
arguments or in a file, COUNT and SEG as Slurm job arrays, and fixes
for very large runs and for sample IDs with `-`.

### Breaking
- **Calling values change; results differ from 6.x.** A run must be
  redone from SEG: `selectBestMatch` and `getGeneCalls` stop on
  `_seqSeg.out` files written by an earlier `seqSegment`.
  - Baseline (`seqSegment`): the zero of the log2 ratios is the median
    of the autosomal bins, not the cluster with the smallest
    `abs(level)/sqrt(bins)`. That cluster was sometimes not the main
    level of the genome, which shifted every `seg.mean` of the tumor.
    The `.seg`, `.rda`, plots and `rms.logr` are on the new zero. The
    `.out` gains `baseline`, `baseline.shift`, `sd.logr` and
    `sd.logr.flat.AUTO`.
  - Segment p-value (`seqSegment`): normal test of the segment level
    against 0 on the scale of `sd.logr.flat.AUTO`, the SD of the
    autosomal bins about their segment level, in place of the mean and
    SD of the bins of the baseline cluster. `FDR` is still written but
    not used for calls.
  - Choice of the normal (`selectBestMatch`): lowest `sd.logr`, the SD
    of all bins (X included), in place of `rms.logr`. It does not
    depend on the baseline. `pairing.tsv` has `sd.logr` in place of
    `rms.logr`. The plot shows `sd.logr` in place of `sum.logr.sq`.
  - Gene calls (`getGeneCalls`): DEL when a segment over the gene's
    exons is below -1 with `pValue < 0.01` and at least `MINDELBINS`
    bins (default 20; `MINDELBINS=1` calls micro deletions). AMP when
    the mean of the bins in the gene span is above 1 with p < 0.01,
    the span has at least `MINAMPBINS` bins (12) and at least
    `MINFRACAMP` (1) of them are in segments above 1: the whole gene
    is amplified. DEL has priority. Before: lowest segment over the
    gene, `FDR < 0.05`, `|seg.mean| > 1` for both. `getGeneCalls` now
    reads the `.rda` and `.out` of each pair as well as the `.seg`, and
    stops if a bin of the `.rda` does not lie in its segment of the
    `.seg`. The segment reported with a DEL is the lowest qualifying
    segment over the exons; with an AMP, the lowest segment above 1
    over the exons, else over the gene span (so an AMP is never lost
    for want of a segment, and with `MINFRACAMP` below 1 the reported
    segment is still a gain).
  - Tables: `GeneTable.xlsx` gains `call`, `gene.mean`, `pValue`,
    `nBins`, `fracAmp`, `fracDel` and loses `FDR`. `SegmentMatrix.csv`
    gains `call` and loses the exon columns (`start`, `stop`, `exon`).
    `GeneMatrix.csv` keeps its layout; the value of an AMP is the gene
    mean. For Exome the non-canonical transcripts are dropped before
    calling, so `SegmentMatrix.csv` lists canonical transcripts only.

### Added
- `PIPE.sh` takes the BAMs as arguments (`PIPE.sh <ASSAY> *.bam`) or
  from a file (`PIPE.sh -i|--inputs FILE <ASSAY>`), so
  `pipeline/<alignments|bam>/` is no longer required; without either
  it is still used. The file has no header and one BAM per line: path
  and type (`T`/`TUMOR`, `N`/`NORMAL`, any case), separated by a comma
  or a tab. `PIPE.sh` writes `tumors` and `normals` from it in CHECK,
  so there is no `samples` step; it stops if either exists with other
  content. CHECK rejects paths with whitespace, names not
  ending in `.bam` and repeated base names. `00.RUNSTATUS.txt` and
  `cmd.sh.log` record `INPUTS` (pipeline, args, file) and
  `INPUT_FILE`; the BAM list is in `out/pipeline_info/inputBams.txt`.
- `postProcess.sh` passes `KEY=VALUE` arguments to `getGeneCalls`
  (`postProcess.sh Exome Proj_X MINDELBINS=1`). `PIPE.sh` passes none,
  so a run uses the defaults. `getGeneCalls` stops on an option it does
  not know, so a misspelled one (`MINDELBIN=1`) is not ignored.
- `PIPE.sh sWGS` warns that the gene-call bin minima were chosen on
  targeted panel data with 100 bp bins and that an sWGS run will make
  few gene calls (`00.ISSUES.md` #14). The warning is printed at the
  start and end of the control log and is the `MESSAGE` of the
  completed run in `00.RUNSTATUS.txt`, which `checkRun.sh` shows.
- `docs/eval/2026-12-02_gene_call_evaluation.md` and its figure: how
  the baseline, the gene-call rules and the choice of the normal were
  chosen and measured against the clinical calls (data, scoring,
  each stage of the work, the final numbers with bootstrap intervals,
  the remaining errors, the limits). Totals only, no sample, patient
  or project identifiers. The scoring scripts are in
  `test/gene_call_eval/`, without data.

### Changed
- COUNT and SEG are submitted as Slurm job arrays (`seqSubArray`,
  at most 10,000 tasks per array) instead of one job per pair. At
  25,000 pairs each stage took about 3.5 hours just to submit, because
  slurmctld allows each user 2 requests a second; the jobs themselves
  ran 1 to 3 minutes. New `bin/runArrayTask.sh` runs one task's line
  of `SLURM.CTRL/<STAGE>.<n>.tasks`. `jobs.tsv` has one row per task
  (`<arrayid>_<task>`, log `<logdir>/<arrayid>_<task>.out`).
  `slurmTools.sh` gains `expandArrayRows` for sacct rows of tasks that
  have not started (ranges with a step, `1-9:2`, included); `bKill`
  cancels by array id; `checkRun.sh` queries sacct by array id. The
  array job id is the last line of the `sbatch --parsable` output, so
  a warning from an `sbatch` that still submitted does not stop the
  run. FIX and POST are unchanged.
- The pair list is built with one `getSampleTag.sh` call per BAM, not
  one per pair. At 1,000 tumors x 25 normals the per-pair calls took
  about an hour (25,000 x 0.13 s) before the first COUNT job was
  submitted; now about two minutes. `pairs.tsv` is unchanged.
- COUNT jobs are always SHORT. `runClass`, `RATE_COUNT` and
  `SEQCNA_SHORT_MAX_MIN` are removed. COUNT runs at about 0.33 min/GB
  of input, so a pair would need about 360 GB to reach the SHORT
  walltime (1:59:00), and the per-pair `stat` calls added work to
  every submission.
- The POST job asks for 8 GB plus 100 MB per best pair, rounded up to
  whole GB, instead of a fixed 8 GB. `getGeneCalls` then joined the
  annotation against the segments of all pairs at once; a 500-pair
  Exome run was OOM-killed at 8G and peaked at 17.2 GB when rerun.
  7.0.0 calls one pair at a time (`getGeneCalls` alone peaked at 0.7
  GB on 500 pairs); the request is kept until a whole POST job has
  been measured.
- The delivery email (`tmpldeliveryEmail_*.txt`) and `DELIVERY_ZIP.md`
  put each paragraph and list item on one line. They were wrapped at
  72 columns, and the line breaks stayed in the text when it was
  pasted into a mail client. The wording is unchanged.
- `VERSION` in `getPairedCounts.R`, `seqSegment.R` and
  `getGeneCalls.R`, `Version:` in `DESCRIPTION` and `VERSION.md` are
  7.0.0.
- `docs/methods.md`, `docs/output.md`, `docs/usage/getGeneCalls.doc`,
  `README.md` and the FACETS comparison (`docs/facets/`) describe the
  new baseline, choice of the normal and gene calls. `docs/methods.md`
  says that the rules and their bin minima were chosen against
  clinical calls of targeted panel tumors, and that 7.0.0 calls differ
  from 6.x calls. The PDF and HTML renders are 7.0.0.

### Fixed
- Relabeled BAMs can be reused again. Since the Slurm port,
  `PIPE.sh` refused a directory holding `bamRelabel/`, so a rerun
  rebuilt every relabeled BAM. Now only the run records, `out/` and
  `outAll/` stop a rerun. `fixChromosomeNames.sh` reuses an existing
  output only if it is complete: a symlink must point at the source
  BAM; a copy must be newer than the source, made from it
  (`<base>__relabel.bam.source` holds the realpath, size and mtime of
  the source), indexed, and pass `samtools quickcheck`. Anything else
  is removed and rebuilt, so a different BAM with the same base name
  is relabeled again; copies made before 7.0.0 have no `.source` and
  are made again once. New
  copies are written under a `.partial` name and moved into place,
  so a killed FIX job no longer leaves a truncated BAM that looks
  finished. `tumorBams` and `normalBams` come from this run's input
  BAMs (`out/pipeline_info/relabeledBams.txt`), not from every BAM
  in `bamRelabel/`.
- Very large runs failed in POST. BEST listed the pair directories
  with `ls -d out/*/*/*`; past `ARG_MAX` (2,097,152 bytes) `ls` fails,
  `|| true` hid it, and no pair directory was removed from `out/`. POST then ran on every pair and `getGeneCalls`
  crashed in `foverlaps` (more than 2^31 rows). `PIPE.sh` now lists
  them with `find`, stops if the listing fails, and stops if `out/`
  does not hold one pair directory per tumor after the prune. Found on
  a 1,000 tumor x 25 normal run (25,000 pairs); a 12,500-pair run was
  under the limit. The prune no longer prints every removed path, only
  the count.
- Sample IDs with `-` (or any other character `make.names` changes)
  failed in POST: `redactDeliverables.R` stopped with "not in
  pairing.tsv". `DNAcopy::CNA` builds a data frame with
  `check.names=TRUE`, so `seqsegment()` returned `s_A.1__s_N` for the
  pair ID `s_A-1__s_N`, and that ID went into the `.seg`, the plot
  title, `GeneMatrix.csv`, `SegmentMatrix.csv` and the GeneTable.
  `seqSegment.R` now sets `out$output$ID` and `colnames(out$data)[3]`
  back to the pair ID. The `.out` file, `pairs.tsv` and `pairing.tsv`
  always had the pair ID. Segments and calls are unchanged. Found on
  Proj_19034, the first project whose `SM:` tags were not flattened
  upstream.
- Every stage wait failed after `~/bin/bSync.sh` was renamed to
  `~/bin/bSync`: `bin/slurmTools.sh` called a command that no longer
  existed. `bin/bSync` is now a copy of `~/Code/SLURM/bSync` (commit
  1d0a706), called by its own path, so a change to the personal copy
  cannot break a run. Its exit status is ignored: under `set -e` it
  would end `PIPE.sh` before `bCheck` records the failed jobs.
  `bCheck` decides, as before.
- CHECK did not recognize b37 DMP BAMs that carry extra viral contigs:
  their `@SQ` header md5 (41f6cc5fbccb9081d64751271f4afa10) differs
  from the `b37_dmp` entry. `GenomeData/getGenomeBuildBAM.sh` now maps
  it to `b37_dmp`.

### Not tested
- `postProcess.sh` has not been run with `KEY=VALUE` arguments;
  `getGeneCalls` has, directly. The 7.0.0 calling code has run
  through `PIPE.sh` on 1,000 tumors with the defaults (`00.ISSUES.md`
  #15, closed).
- The gene-call bin minima (`MINAMPBINS=12`, `MINDELBINS=20`) were
  chosen on targeted panel data with 100 bp bins and have not been
  checked on whole exome, mouse or sWGS data. With the larger bins of
  sWGS (`BINSIZE=auto`) only long genes can be called AMP and only
  long deletions DEL. `PIPE.sh sWGS` warns about this; no minima for
  sWGS have been chosen (`00.ISSUES.md` #14).
- The mouse path and sWGS have still not been run on IRIS
  (`00.ISSUES.md` #2).

## [6.0.0] - 2026-10-21

The port from JUNO/LSF (CentOS 6/7, R 3.6 and R 4.2) to IRIS/Slurm
(RHEL 8.10, R 4.5.1). Breaking: Slurm only, one R. The specification
and its decisions (D1 to D16) are in
`attic/docs/00.SPEC_IRIS_PORT.md`; how the port was done and validated
is in `docs/dev/SLURM_PORT.md`, with the Proj_12257 run (b37 exome,
6 tumors x 5 normals) it was validated on. The last LSF version is on
branch `juno` and tag `v5-juno` (3e6c18d).

### Breaking
- IRIS/Slurm only. Submit with `sbatch seqCNA/PIPE.sh TARGETTED|sWGS`
  from the project directory; LSF support removed (`bsub`, `bSync`,
  `parseLSF.py`, `-w post_done()`). Logs in `SLURM.*/`. One run per
  project directory; only a run that failed in CHECK can be submitted
  again in the same directory.
- `seqCNA.sh` retired to `attic/`. Its two submissions per pair are the
  COUNT and SEG stages of `PIPE.sh`, which fans each stage out with
  `~/bin/bsub` and waits with `bSync`/`bCheck` between stages.
- One R, 4.5.1 from PATH, for every script. `PIPE.sh` no longer strips
  R from PATH and loads R 3.6.1; `postProcess.sh` no longer loads
  R 4.2.2. The committed R 3.5.1 build of `Rlib/seqDNAcopy` is
  removed.
- Pinned versions of what sets the output. `Rlib.lock.tsv` lists R
  4.5.1, DNAcopy 1.84.0, pctGCdata 0.3.0, Rsamtools 2.26.0,
  data.table 1.18.6.1 and seqDNAcopy 0.0.4, with what each computes.
  Every R script runs through `bin/rscript.sh`, which checks them and
  stops on a mismatch; `PIPE.sh` checks once in CHECK. The other
  packages are not checked, only recorded in `Rlib/VERSIONS.txt`. All
  but seqDNAcopy come from the shared or personal library. The locked
  versions are the ones test20 and the Proj_12257 run used.
- `seqDNAcopy` 0.0.4 (submodule): `NAMESPACE` imports `IRangesList`
  instead of `RangesList`, removed from IRanges 2.x; takes the
  upstream `hg38` addition to `HUMAN.BUILDS`.
- `execWrapper.sh` no longer reads `/etc/system-release`; it runs the
  script through `bin/rscript.sh`.
- Standalone R scripts (`fixXChrom.R`, `redactDeliverables.R`,
  `plotSeg.R`) run through `bin/rscript.sh`, not plain `Rscript`.
- The deliverables name each sample by its tumor ID, not by the pair
  ID `<tumor>__<normal>`, so they do not show which normal was used:
  `<ProjNo>___IGV.seg`, `GeneMatrix.csv`, `SegmentMatrix.csv`,
  `<ProjNo>___GeneTable.xlsx` and `<ProjNo>___seqSeg.pdf`. The file
  names are unchanged. The PNGs in `<ProjNo>/` keep the pair ID and are
  not for delivery. This replaces the manual `redactNormals.R` step,
  which stripped `__.*` by regex and missed the PDF.

### Added
- Run records, from the ChIP-seq port: `00.RUNSTATUS.txt`,
  `SLURM.CTRL/jobs.tsv`, `#SEQCNA_EXIT=<rc>` trailers
  (`bin/runStage.sh`), `bin/checkRun.sh` (exit 0 ok, 1 failed,
  2 running, 3 sacct failed). `COMPLETED` is written only after every
  job is `COMPLETED` in `sacct` and every deliverable is present. A
  failed or cancelled control job marks the run `FAILED` and cancels its
  queued jobs. `00.RUNSTATUS.txt` records `R_VERSION`,
  `RLIB_LOCK_MD5`, `SAMTOOLS_VERSION` and `MAGICK_VERSION`.
- Up-front checks before anything is submitted: BAM directory, every
  BAM readable with an index, `tumors` and `normals` matching the
  relabeled BAM paths, one genome across all BAMs and a supported one,
  project id.
- `out/pipeline_info/pairs.tsv` (PAIR, TUMOR_BAM, NORMAL_BAM, ODIR,
  TUMOR, NORMAL) and `cmd.sh.log` (versions, tools, command line).
- `pairing.tsv` in the run directory (`selectBestMatch`): the best
  normal of each tumor, with TUMOR, NORMAL, PAIR and the `rms.logr` it
  was chosen by. It names the normals and is not delivered.
- `redactDeliverables.R`, run by `postProcess.sh` after `getGeneCalls`:
  replaces each pair ID by its tumor ID in the IGV `.seg`, the two CSVs
  and the xlsx, by the exact map in `pairing.tsv`, not by a regex (a
  sample can be both a tumor and a normal). It stops if a tumor has two
  pairs or an ID is not in the map.
- `seqSegment TUMORID=`: also writes `<pair>_seqSeg.redacted.png`, the
  same plot titled with the tumor ID. `PIPE.sh` sets it, and
  `postProcess.sh` builds the PDF from these plots.
- `seqSegment SEED=` (default 42): `set.seed()` before segmentation,
  written to the `.out` file. DNAcopy computes p-values by
  permutation, and 5.x set no seed: in `../test20` two reruns on the
  same counts changed 3 of 43 best-pair segmentations and 19 gene
  calls. With the seed a rerun is byte-identical (checked on one of
  those pairs; seed 7 instead of 42 gives 52 segments instead of 50).
- Walltime classes SHORT (under two hours, short partitions) and LONG;
  COUNT jobs are sized per pair from the BAM sizes (`runClass`).
- `bin/loadTools.sh`: samtools 1.20 module, ImageMagick 7 from the
  core001 shared tree, R 4.5 check, `TMPDIR` under `/localscratch`.
- `resources/vcf2maf/v1.6.12/`: the two isoform override files
  `getGeneCalls.R` reads for the Exome assay, copied unchanged from
  https://github.com/mskcc/vcf2maf/tree/v1.6.12/data on 2026-10-20
  (they lived under `/opt/common` on JUNO):
  `isoform_overrides_uniprot` (md5 537a33fd15869d1528531e6289f8493e),
  `isoform_overrides_at_mskcc` (md5 cff4b7fc3d1257ad8dd054e0e00101e3).
- **`delivery.sh` delivers on IRIS** (`00.ISSUES.md` #4), as
  ATAC-seq's `deliverResults.sh` does: to
  `/data1/core002/res/bic/results/<pi>/<invest>/Proj_<no>/r_NNN/seqcna`
  (`-d` takes the folder from the path of the analysis directory, the
  run folder is the next `r_NNN`), writing as `svc_core001_bot01`, and
  with `-n` for a dry run. It stops unless `bin/checkRun.sh` exits 0
  and every deliverable is present, and if a delivered table still
  contains `__<normal>` for a normal in `pairing.tsv`. It delivers the
  same files as 5.x (the IGV `.seg`, the PDF, `GeneMatrix.csv`,
  `SegmentMatrix.csv`, the GeneTable xlsx, or `README.txt` when nothing
  is significant) plus `docs/methods.md` and `docs/output.md` as PDF
  and HTML; not the `.md`, the PNGs or `pairing.tsv`.
  The new `bin/readme2yaml.R` writes `project.yaml` (pipeline `seqcna`,
  the assembly from `GENOME_TAG`) from the first `README.txt` going up
  to `Proj_<no>`, and the run is registered with the bicdelivery
  permissions database. The email (`tmpldeliveryEmail_*.txt`, written
  to `deliveryEmail_<no>_r_NNN_<yymmdd>.txt`) gives the release and run
  folder, links to `docs/output.md` and `docs/methods.md` on GitHub at
  the release tag, and no longer says the BAMs are in the alignment
  folder. The 5.x script copied to `/ifs/res` by hand-given path, with
  no checks. Tested with a delivery of the Proj_12257 run; the normal
  check also on unredacted copies of `GeneMatrix.csv` and the xlsx, and
  the missing-`README.txt` stop on a test directory. That delivery
  copied the `.md` docs; the PDF and HTML were tested with a dry run
  (`-n`) only.
- `docs/MAKE_DOCS.sh` renders `docs/methods.md` and `docs/output.md`
  to PDF (xelatex) and HTML with pandoc, as ATAC-seq does; the renders
  are committed with the `.md`. The level 1 heading is the title, the
  PDF page header gives the release of `VERSION.md`, and the HTML loads
  nothing from the web.
- **`VERSION.md`** holds the client-facing release (`v6.0.0`), set by
  hand when a release is made. `PIPE.sh` records it as `RELEASE=` in
  `00.RUNSTATUS.txt` and `cmd.sh.log` and stops if it is missing
  (`bin/getRelease.sh`); `VERSION=` stays the `git describe` of the
  exact code.
- `docs/dev/SLURM_PORT.md`, `docs/dev/IRIS_CLUSTER_INFO.md`,
  `00.ISSUES.md`, this file.

### Changed
- Segmentation differs from 5.x. DNAcopy 1.75.5 (2023-10-08) fixed
  `segment()` passing the whole weight vector to each chromosome, so
  that every chromosome after chr1 was segmented with chr1's weights.
  `seqsegment()` always passes weights, so every 5.x run, made with an
  older DNAcopy, carries the bug; 6.0.0 uses DNAcopy 1.84.0. On the 38
  tumors x 20 normals of `../test20` the JUNO run made 1,817 gene calls
  and IRIS 1,229 on the same pairs (1,128 shared, none in the opposite
  direction); the IRIS code with DNAcopy 1.60.0 reproduces all 1,817.
  Counts, GC correction and `getGeneCalls` match JUNO. Rerun a 5.x
  project before comparing or merging its calls with 6.x calls. Report:
  `../test20/seqCNA_JUNO_vs_IRIS_concordance.html`.
- `VERSION` in `getPairedCounts.R`, `seqSegment.R` and
  `getGeneCalls.R`, and `Version:` in `DESCRIPTION`, are 6.0.0 (were
  5.dev). `VERSION` is written to the counts `.rda` and the `.out`
  file.
- `PIPE.sh` keeps the LSF first step: run directly with no `tumors`
  or `normals`, it writes `samples` (one line per BAM) and exits 0.
  It now stops before any run record is written, so the run can be
  submitted in the same directory. The early port checked `tumors` and
  `normals` first and so never wrote `samples` in that case.
- `tumors` and `normals` are checked against the relabeled BAM paths,
  as they are applied after FIX. The early port checked the original
  paths, which rejected lines copied from `samples` (`s_<id>__`).
- A sample may be listed in both `tumors` and `normals`; its self-pair
  is skipped. The LSF version ran it and `selectBestMatch` dropped it;
  the early port stopped the run.
- A run that failed in CHECK submitted nothing and no longer blocks the
  directory; a new run replaces its records. The early port refused
  any rerun, so a typo in `tumors` needed a new directory.
- `fixChromosomeNames.sh`: samtools from `bin/loadTools.sh` instead of
  `module load samtools/1.19.2`; calls
  `$SDIR/GenomeData/getGenomeBuildBAM.sh` instead of relying on PATH.
- `GenomeData/getGenomeBuildBAM.sh`: samtools from PATH; exits 1 when
  the header cannot be read instead of printing `unknown` for the md5
  of empty input.
- `postProcess.sh`: `set -eu`; the PNG to PDF merge (`magick`) moved
  here from `PIPE.sh`; `mkdir -p`.
- Resource requests from measurement (2026-10-20, 9 GB exome BAM pairs):
  COUNT and SEG `-n 2 -M 8G` (peak 2.0 and 2.7 GB), FIX `-n 1 -M 4G`,
  POST `-n 1 -M 8G`. Under LSF the pair jobs asked `rusage[mem=16]`
  per slot, advisory; `-M` is a hard cap here.
- `selectBestMatch.R` takes each pair's tumor and normal from
  `pairs.tsv` instead of parsing the pair ID (`__s_`), and keeps exactly
  one normal per tumor (`slice_min`, a tie goes to the first pair ID;
  `top_n` kept every tied pair). `PIPE.sh` requires one best pair per
  tumor, not at least as many as there are tumors.
- `selectBestMatch.R` no longer loads `readxl`; `getGeneCalls.R` no
  longer loads `biomaRt` (neither was used). `fixXChrom.R` and
  `redactDeliverables.R` load the packages they use instead of
  `tidyverse`, which keeps the pinned set small.
- `README.md`, `CLAUDE.md` describe the Slurm pipeline.
- `docs/methods.md` rewritten against the code. It said 10 normals
  were first chosen by insert size; every normal is run. It now
  states the read filters, the GC correction, the sWGS bin size, the
  clustering, the gene annotations and the versions of R, DNAcopy,
  seqDNAcopy, pctGCdata, Rsamtools and data.table.
- New `docs/output.md`: each deliverable, its columns, how to read the
  plot, what the log2 ratios are relative to (no purity or ploidy is
  estimated, so they are not copy numbers) and the calling rule. It is
  delivered with `docs/methods.md`, and the email refers to both.
- `docs/` holds only user-facing docs: `METHODS.md` moved to
  `docs/methods.md` (linked under that name), the tool
  usage files to `docs/usage/`, the FACETS comparison to
  `docs/facets/`, and the developer docs (`SLURM_PORT.md`,
  `IRIS_CLUSTER_INFO.md`) to `docs/dev/`.
- The FACETS comparison corrected against the code: seqCNA reports log2
  ratios relative to a baseline level of the tumor, with a p-value and
  FDR per segment and no gain or deletion categories; the methods text
  there is replaced by a pointer to `docs/methods.md`; FACETS is cited
  as Shen and Seshan 2016.
- `DELIVERY_ZIP.md` follows the email templates (file names, output.md
  and methods.md, autosomes only).
- Usage text: `seqSegment` `MINBINCOUNT=` says that bins with that many
  normal counts or fewer are removed; `getGeneCalls` `ASSAY=` lists the
  assays. `README.md` copies all three usage texts.

### Fixed
- No gene calls on chrX in any assay. `getGeneCalls.R` keeps the
  autosomes only, by number, in the segments and the annotation. Before,
  X was left out only for the annotations that name it `X` (Exome,
  M-IMPACT_v1) or omit it; IMPACT410 and IMPACT505 name it `23`, as the
  segments do, and so called X genes (AR, ATRX, ... on a JUNO segment
  file of `../test20`). X stays in segmentation, `rms.logr`, the IGV
  `.seg` and the plots. Patch contigs and MT are dropped too.
- `selectBestMatch.R` failed on a project with a single pair: it drops
  the columns that do not vary between pairs, and with one pair that
  included `sampleId`. Under LSF the error was ignored and `out/` was
  not pruned; the port stopped the run at BEST.
- Pruning `out/` after BEST matches `bestMatches____out` on whole lines
  (`grep -vxFf`). The substring match (`fgrep -vf`, also in the LSF
  version) kept the pair `..._s_N10` when the best was `..._s_N1`.
- `PIPE.sh` run directly inside an interactive Slurm job recorded the
  session's `SLURM_JOB_ID` as its control job, so `checkRun.sh`
  reported the run as RUNNING until the session ended. `PIPE.sh` now
  records `RUN_MODE=sbatch` only when it is the batch script itself
  (`$0` is Slurm's `job<id>/slurm_script`); a direct run records
  `CTRL_JOBID=none` and its host and pid, and ignores an inherited
  `SBATCH_SCRIPT_DIR`. `checkRun.sh` checks that the pid is still
  `PIPE.sh`, not only alive. SIGHUP (closed terminal) now marks the run
  FAILED and cancels its jobs, as SIGTERM does.

### Removed
- `testR`, `testR.R`, `docs/testR.doc` (empty), `misc/INSTALL.RLIB`,
  `Rlib/INSTALL.md`, `GenomeData/genomeInfo_*.sh` (all `/ifs` paths,
  never sourced), to `attic/`.
- `redactNormals.R`, to `attic/`: the pipeline writes redacted
  deliverables.
- `DELIVERY.md`: the email is now built by `delivery.sh` from
  `tmpldeliveryEmail_*.txt`. `DELIVERY_ZIP.md` stays, for a delivery by
  email.

### Not tested
- The mouse path (`mm10` relabel, `Mouse-Twist` assay) and sWGS
  (`BINSIZE=auto`) were not run on IRIS; no such project was at hand
  (`00.ISSUES.md` #2).
- The `delivery.sh` email for a run with no calls (`README.txt`
  instead of the tables) has not been seen on a run.
- `RELEASE=` in `00.RUNSTATUS.txt`: no run has been made with it; the
  Proj_12257 run predates it.
