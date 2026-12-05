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

The code is in `resources/binLists/src/`. It needs the target BED of
the assay and the BAMs of a set of normals of that assay, sequenced
and processed as the tumors are. Use hundreds of normals: with 25,
two disjoint sets agree on only part of the variable bins; with
several hundred the list is stable. Human b37 only (contigs named
1..22); the BAMs of a seqCNA run under `bamRelabel/` qualify.

1. **Count each normal.** `countNormal.R BAM OUT_RDS` counts one BAM
   in the 100 bp bins, autosomes only, with the seqDNAcopy functions
   `getPairedCounts` uses, and keeps the bins with 10 or more
   fragments. `countNormals_job.sh BAM_LIST OUTDIR` is the Slurm array
   for a list of BAMs, one path per line (12 GB, about 10 minutes
   each):

   ```bash
   N=$(wc -l <normalBams.txt)
   /usr/bin/sbatch --array=1-$N -o SLM/%A_%a.out \
       seqCNA/resources/binLists/src/countNormals_job.sh \
       normalBams.txt normalCounts
   ```

2. **Build the list.** `buildBinList.R COUNTS_DIR TARGETS_BED
   OUT_TSV_GZ` applies the three rules (48 GB for 1,500 normals;
   submit it, do not run it on a login node):

   ```bash
   seqCNA/bin/rscript.sh seqCNA/resources/binLists/src/buildBinList.R \
       normalCounts targets.bed keepBins.tsv.gz
   ```

   The defaults are the IMPACT505 values and can be changed with
   `MINBINCOUNT=35 SHARE=0.92 VARIABLE=0.05 PAD=100` after the three
   paths. `MINBINCOUNT` must be the value `seqSegment` uses. Normals
   with fewer than half the median number of usable bins are dropped
   first. It also writes `keepBins.bins.tsv.gz`, one row per bin with
   the share of normals in which it is usable, its SD and the three
   flags, for checking; that file is not used by the pipeline.

3. **Install and check.** Copy the list to
   `resources/binLists/<ASSAY>/<genome>/keepBins.tsv.gz`. `PIPE.sh`
   then uses it for every `TARGETTED` run of that assay
   (`-g <ASSAY>`), so rerun a reference project and compare with the
   run before the list, and record the change in `CHANGELOG.md` and
   `docs/methods.md`, which describes the IMPACT505 list only.

The IMPACT505 list is reproduced exactly by these two steps from the
1,500 normals and
`resources/targets/IMPACT505/b37/IMPACT505_b37_targets.bed`.

That file has no header and five columns: chromosome, start, end,
strand and name, the column order of a Picard interval list, not of a
BED file; most targets have end - start = 151. Its source does not
say whether start is 0-based (BED) or 1-based (interval list).
`buildBinList.R` uses start and end as given, as closed positions on
the scale of `pos`, and the list was built that way. Read as 0-based
(start + 1), 4 of the 32,586 listed bins would no longer be on
target. Use the file as it is to rebuild the list.
