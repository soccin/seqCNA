# CopyNumber analysis from sequence data using seqDNAcopy

Copy number analysis for sequence-based assays (shallow Whole Genome
sequencing, or targeted assays) using the `seqDNAcopy` package from
`seshanv@mskcc.org`.

_N.B._ these scripts use a forked version of `seqDNAcopy` which has
been updated to work with both human and mouse.

Runs on IRIS (RHEL 8, Slurm) since 6.0.0. The last JUNO/LSF version
is on branch `juno` and tag `v5-juno` (3e6c18d). See `CHANGELOG.md`,
`docs/dev/SLURM_PORT.md`, `00.ISSUES.md`.

`docs/methods.md` is the method text for reports and
`docs/output.md` describes the deliverables; both are delivered with
the results as PDF and HTML. After editing either, run
`docs/MAKE_DOCS.sh` (pandoc and xelatex) and commit the `.pdf` and
`.html` it writes with the `.md`. `docs/facets/` compares seqCNA with
FACETS and says when to use which.

## Setup, once per checkout

```bash
module load R/4.5.1_nds
git clone --recurse-submodules git@github.com:soccin/seqCNA.git
seqCNA/00.SETUP.sh
```

`00.SETUP.sh` builds `seqDNAcopy` into `seqCNA/Rlib/`. The other
packages come from the shared or your personal R library. R and the
packages that set the output (DNAcopy, pctGCdata, Rsamtools,
data.table) must be at the versions in `Rlib.lock.tsv`; every R script
checks them and stops on a mismatch.

## Running

From a project directory holding `pipeline/<alignments|bam>/*.bam`
(with `.bai`), first run it directly, without `tumors` or `normals`:

```bash
seqCNA/PIPE.sh TARGETTED           # writes samples and stops
```

The BAMs can also be given as arguments after the assay type; then
`pipeline/` is not needed. Give the same BAMs again when you submit:

```bash
seqCNA/PIPE.sh TARGETTED /path/to/*.bam
```

Or list them in a file with their type, one BAM per line, no header:
the path and `T` (tumor) or `N` (normal), separated by a comma or a
tab. `TUMOR` and `NORMAL` work too, in any case; blank lines and text
after `#` are ignored. A BAM can be on two lines, once as `T` and once
as `N`. `PIPE.sh` writes `tumors` and `normals` from the file, so
there is no first step; submit at once:

```bash
cat bams.txt
../Map/s_N1.bam,N
../Map/s_T1.bam,T
sbatch seqCNA/PIPE.sh -i bams.txt TARGETTED
```

It stops if `tumors` or `normals` already exists with other content.
Each BAM needs a `.bai` and a base name of its own. Relative paths are
taken from the directory you run in.

`samples` has one line per BAM (`s_<id>__`). Put the tumor lines in
`tumors` and the normal lines in `normals` (one pattern per line,
matched against the relabeled BAM paths
`bamRelabel/<base>/<base>__relabel.bam`), then submit:

```bash
sbatch seqCNA/PIPE.sh TARGETTED    # IMPACT, exome: BINSIZE=100
sbatch seqCNA/PIPE.sh sWGS         # shallow WGS:   BINSIZE=auto
seqCNA/bin/checkRun.sh             # 0 ok, 1 failed, 2 running,
                                   # 3 sacct failed
```

By default genes are called in the whole exome annotation (`Exome`, or
`Mouse-Twist` for mouse). With `TARGETTED`, `-g` (`--gene-panel`) calls
only the genes of one panel, a directory in
`resources/geneAnnotations/` other than `src`:

```bash
sbatch seqCNA/PIPE.sh -g IMPACT505 TARGETTED
```

The run stops in CHECK if the panel has no annotation for the genome of
the BAMs. The segments, the plots and the IGV file do not depend on the
panel, except for a panel with a bin list
(`resources/binLists/<panel>/<genome>/keepBins.tsv.gz`; only IMPACT505
on b37 has one): its autosomes are segmented on the bins of that list
only, and IMPACT505 with `BINSIZE=500` instead of 100
(`docs/dev/BIN_LISTS.md`). IMPACT505 genes are then called with a
size rule added to the FDR and level rule (`getGeneCalls MINBINS=10`).

Or run it directly, without `sbatch`, in a shell that stays up for the
whole run (an interactive job, tmux, nohup):
`seqCNA/PIPE.sh TARGETTED`. Run `checkRun.sh` on the same host.

Deliverables land in `<Proj_No>/`: `<Proj_No>___IGV.seg`,
`GeneMatrix.csv`, `SegmentMatrix.csv`, `<Proj_No>___GeneTable.xlsx`
(or `README.txt` when no gene is significant),
`<Proj_No>___seqSeg.pdf` and `VERSION.txt` (release, git version,
run date, assay and genome of the run); `docs/output.md` describes
each one, and
`docs/methods.md` the method. They name each sample by its tumor ID
only, so they do not show which normal was used. `<Proj_No>/` also
holds the per-pair PNGs, titled with the pair ID `<tumor>__<normal>`;
they are for checking, not for delivery. The normal chosen for each
tumor is in `pairing.tsv` in the run directory. The best tumor-normal
pairs are in `out/`, all pairs in `outAll/`.

### Delivery

From the analysis directory, after `bin/checkRun.sh` exits 0:

```bash
seqCNA/delivery.sh -n -d     # dry run: print, write nothing
seqCNA/delivery.sh -d
```

`-d` delivers to
`/data1/core002/res/bic/results/<pi>/<invest>/Proj_<no>`, taken from
the path `.../Users/<Pi>/<Invest>/Proj_<no>/...`; any other
delivery folder can be given instead. The run folder is the next
`r_NNN` there, unless the path ends in one. The script stops unless
the run `COMPLETED`, the deliverables are present, no table names a
normal of `pairing.tsv`, and you can read the delivery folder. Then it:

- writes `project.yaml` (`bin/readme2yaml.R`) from the run's genome
  and the PI and investigator emails of the first `README.txt` or
  `REQUEST.txt` found going up from the analysis directory to
  `Proj_<no>` (`README.txt` first in each folder);
- copies, as `svc_core001_bot01`, the deliverables of `<Proj_No>/`
  (not the PNGs), and the PDF and HTML of `docs/methods.md` and
  `docs/output.md` (not the `.md`), to `r_NNN/seqcna`;
- writes the email, from `tmpldeliveryEmail_*.txt`, to
  `deliveryEmail_<no>_r_NNN_<yymmdd>.txt`;
- registers the run with the bicdelivery permissions database
  (`~/Code/BIC/Delivery/Version2j`) as pipeline `seqcna`. If this
  fails, the files are already delivered; the script prints the
  command to rerun this step alone.

The email gives the release in `VERSION.md` of the checkout the script
is run from and links to `docs/output.md` and `docs/methods.md` on
GitHub at that tag. A delivery folder other than
`<pi>/<invest>/Proj_<no>` for the PI and investigator of `README.txt` (or `REQUEST.txt`)
gives a `WARNING`. The email states the calling rule of the run
(`{FDR_CUT}`, `{LOGR_CUT}` and `{SIZE_RULE}` in the templates):
FDR < 0.05 and abs(log2R) >= 1, and, for an IMPACT505 run
(`MINBINS=10` in `00.RUNSTATUS.txt`), also the minimum segment size
rule. For a delivery by email instead, zip `seqcna/` and use
`DELIVERY_ZIP.md`, filling in `{PROJNO}`, `{VERSION}`, `{FDR_CUT}`,
`{LOGR_CUT}` and `{SIZE_RULE}` by hand; the rule text is in the email
that `delivery.sh -n` prints.

### Normals

- `IDT_Exome_v2_Normal`: was `~/Work/Pipelines/SeqCNV` on JUNO; not yet
  copied to IRIS (`00.ISSUES.md` #3).

### getPairedCounts

```
getPairedCounts [options] TUMOR=tumor.bam NORMAL=normal.bam

Compute the binned counts from a sample pair. By default normalize
for library size and GC variation.

Options:

TUMOR=File          TUMOR sample BAM file.  Required.

NORMAL=File         NORMAL sample BAM file.  Required.

GENOME=String       Genome.  Default value: hg19. Possible values: {hg19, mm10}

ODIR=Directory      Directory to write output files.  Default: "."

GCNORM=Boolean      Flag controlling whether GC-normalization is done.
                    Default value: TRUE. Possible Values: {FALSE, TRUE}

SAMPLEID=String     Sample Id. If not specified then will form an id from
                    "cleaned" version of tumor and normal bam filenames
```


### seqSegment

```
USAGE: seqSegment [options] COUNTS=counts.rda

Run the CBS algorithm on binned counts from getPairedCounts.

Options:

COUNTS=File                   Counts file created by getPairedCounts (Rdata file).  Required.

ODIR=Directory                Directory to write output files.  Default value: "."

BINSIZE=(Integer|enum)        Size of bins in base pairs. Default value: "auto". Possible
                              values: {auto,INTEGER}. If set to "auto" then determine bin
                              size dynamically

BINLIST=File                  Table with the columns chrom and pos (tab-separated, header,
                              may be gzipped): the 100 bp autosomal bins to keep. Every
                              other autosomal bin is removed before segmentation; X is
                              not filtered. PIPE.sh sets it for an assay that has
                              resources/binLists/<ASSAY>/<genome>/keepBins.tsv.gz.
                              Default value: "" (all bins are used).

MINBINCOUNT=(Integer)         Bins with this many normal counts or fewer are removed
                              before segmentation. Default value: 35.

YLIM=(Number)                 The plots show log2 ratios from -YLIM to YLIM.
                              Default value: 5.

TUMORID=String                If set, also write <sampleId>_seqSeg.redacted.png: the same
                              plot titled with this id instead of the pair id, so it does
                              not show the normal. PIPE.sh sets it to the tumor id; the
                              deliverable PDF is built from these plots. Default value: "".

SEED=(Integer)                Seed for set.seed() before segmentation. DNAcopy computes
                              p-values by permutation, so the same counts and seed give
                              the same segments. Default value: 42.
```

### getGeneCalls

```
USAGE: getGeneCalls [options] ASSAY=<assayType> INPUTS=FileOfSeqCNAOutputDirs

Compute the gene level calls from a set of seg files. Autosomes only:
segments and genes on X, Y and other contigs are dropped before
calling.

Options:

ASSAY=String        ASSAY used for sequencing: a directory under
                    resources/geneAnnotations/ (Exome, IMPACT410,
                    IMPACT505, M-IMPACT_v1, M-IMPACT_v2, Mouse-Twist).
                    Required.

INPUTS=File         File containing the paths to the output directories of
                    seqSegment. Required.

ODIR=Directory      Directory to write output files.  Default: "."

MINBINS=(Integer)   Calling rule. 0: a gene is called if its segment has
                    FDR < 0.05 and |seg.mean| >= 1. n > 0: the same, and
                    at least n usable 100 bp bins in the segment.
                    The bin counts are read from the
                    _seqSeg.rda next to each .seg (written by
                    seqSegment); the tables have the same columns under
                    both rules. PIPE.sh sets 10 for IMPACT505 with its
                    bin list. Default: 0.
```
