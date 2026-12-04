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
for losses. The normal chosen changes for half of the tumors. The
analysis, with the scripts that built
the list (`normalCounts.R`, `blacklist.R`), is in
`segmentDeepDive_report.md`, kept outside the repo.

## A list for another assay

Needs the target BED and a set of normals of that assay (hundreds;
a list from 25 normals is not stable). Build the table with the three
rules above, write it to
`resources/binLists/<ASSAY>/<genome>/keepBins.tsv.gz`, and rerun a
reference project to compare before using it.
