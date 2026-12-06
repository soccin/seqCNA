# Bin lists

A bin list names the 100 bp autosomal bins that a targeted assay is
segmented on: `<ASSAY>/<genome>/keepBins.tsv.gz`. `PIPE.sh` passes it
to `seqSegment` (`BINLIST=`) for every `TARGETTED` run of that assay
and genome. What a list is, how it is used and how to build one:
[docs/dev/BIN_LISTS.md](../../docs/dev/BIN_LISTS.md). The code is in
`src/` ([src/README.md](src/README.md)).

## Files

- `IMPACT505/b37/keepBins.tsv.gz`: the list `PIPE.sh` uses. Since
  2026-12-05 it is the list built from ARGOS normals, 29,281 bins.
- `IMPACT505/b37/keepBins.ARGOS.bins.tsv.gz`: the table of every bin
  of that build (`buildBinList.R` writes it next to the list), with
  `share`, `usable`, `sdL`, `variable`, `onTarget` and `keep`. Not
  used by the pipeline.
- `IMPACT505/b37/normalBams.ARGOS.txt`: the 135 normal BAMs of that
  build, one path per line.
- `IMPACT505/b37/dmp/keepBins.tsv.gz`: the list built from DMP
  normals, 32,586 bins, identical to the list added in 4483f2e and
  described in `docs/dev/BIN_LISTS.md`. `PIPE.sh` does not read it.

## Open problem: the list depends on where the BAMs come from

`00.ISSUES.md` #23. Parked on 2026-12-05, not fixed.

A bin list was meant to depend on the assay and the genome only: the
path is `<ASSAY>/<genome>/`, and the rules use the target BED and the
normals of the assay. But for IMPACT505 the list built from ARGOS
normals (sequenced by IGO, processed by the ARGOS pipeline) differs
from the list built from DMP normals (MSK-IMPACT clinical pipeline),
with the same code, target BED and parameters. Either the ARGOS and
DMP BAMs differ (depth, fragment length, processing), or IGO and DMP
use different IMPACT505 bait sets. For now the ARGOS list is
installed and the DMP list is kept in `dmp/`. We need a better way to
handle this than swapping the file.

### The two builds

|                                         | DMP    | ARGOS   |
|-----------------------------------------|--------|---------|
| normals counted                         | 1,500  | 135     |
| normals used (one dropped, low coverage)| 1,499  | 134     |
| bins above 35 in at least one normal    | 84,603 | 144,986 |
| usable (above 35 in at least 92%)       | 38,930 | 33,804  |
| usable and on target                    | 33,719 | 29,800  |
| variable (top 5% by SD)                 | 1,947  | 1,691   |
| kept                                    | 32,586 | 29,281  |

28,197 bins are in both lists, 4,389 in the DMP list only and 1,084
in the ARGOS list only. Every DMP bin is on target in the ARGOS build,
so the two builds used the same targets.

The 4,389 DMP bins that the ARGOS build drops:

- 4,041 are not usable in the ARGOS normals: above 35 fragments in
  66% to 92% of them (median 87%), below the 92% cut. None is absent
  from the ARGOS normals.
- 348 are usable but among the 5% most variable.
- 3,020 of them (69%) lie only in the 100 bp pad beside a target, not
  on the target itself. Of the bins in both lists, 12% do.
- They are spread over 3,623 targets. 66 targets lose all their DMP
  bins (141 bins).

So most of the loss is at the edges of the targets, where coverage
falls off. That fits lower depth or shorter fragments in the ARGOS
normals better than a different bait set, which would remove whole
targets. A bait set difference is not ruled out; the 66 targets are
where to look first.

The number of normals also differs: 134 against 1,499. With fewer
normals the 92% and 5% cuts are less stable (`docs/dev/BIN_LISTS.md`:
with 25 normals, two disjoint sets agree on only part of the variable
bins), so part of the difference may come from that.

### What is not known

1. The cause: the source of the BAMs or the number of normals. Test:
   build a list from 134 DMP normals drawn at random and compare it
   with the full DMP list; if it differs about as much as the ARGOS
   list does, the number of normals explains much of it. Then compare
   the depth and insert size of the two sets of normals, and the IGO
   and DMP IMPACT505 bait files.
2. Which list a run should use. `PIPE.sh` chooses the list by assay
   and genome only, so one IMPACT505 list applies to every run,
   whatever the source of its BAMs. A list per source needs a way to
   choose it: an assay name per source (with its own
   `resources/geneAnnotations/` folder) or a `PIPE.sh` option that
   names the list. `BINSIZE=500` and `MINBINS=10` are set per assay
   in `PIPE.sh` (`00.ISSUES.md` #22) and may need to follow the list.
3. How well the ARGOS list works. `BINSIZE=500`, `MINBINS=10` and the
   F1 numbers in `docs/dev/BIN_LISTS.md` and `CHANGELOG.md` were
   measured with the DMP list, on DMP tumors, against the DMP calls.
   Nothing has been measured with the ARGOS list or on ARGOS tumors.
4. The docs. `docs/methods.md` (delivered as `.pdf` and `.html`),
   `docs/dev/BIN_LISTS.md` and `docs/facets/seqCNA-vs-FACETS.md`
   describe the DMP list (32,586 bins, 1,499 normals) as the one in
   use. Update them, and render `docs/methods.md` again, before a run
   with the ARGOS list is delivered.

### How the ARGOS list was built

- Normals: 135 normal BAMs (`*.rg.md.abra.printreads.bam`) of 34
  ARGOS projects under `/data1/core002/res/ci/argos/`, ARGOS 1.5.0
  (28), 1.6.1 (9) and 1.7.0 (98), listed in
  `IMPACT505/b37/normalBams.ARGOS.txt` (the input of
  `countNormals_job.sh`). The list was recovered from the submit lines
  of the count jobs, 17121414 to 17121577 on 2026-12-05. The counts are
  not kept.

- Target BED and parameters: the build log is not kept. The table is
  consistent with `resources/targets/IMPACT505/b37/IMPACT505_b37_targets.bed`
  and the defaults: every DMP bin is on target (`PAD=100`), the
  smallest share of a usable bin is 124 of 134 (`SHARE=0.92`), and
  1,691 of the 33,804 usable bins are variable (`VARIABLE=0.05`).
  `MINBINCOUNT` cannot be checked from the table.
