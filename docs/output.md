# seqCNA Output

The results of a seqCNA run are delivered in the folder `seqcna/`.
`Proj_<no>` below is the project number. Each sample is named by its
tumor sample ID (`s_...`). The normal that each tumor was compared
with is chosen by the pipeline (Methods, "Choice of the normal")
and is not named in the files.

| File | Content |
|--------|------------|
| `Proj_<no>___seqSeg.pdf` | Copy number plot of each tumor, one per page |
| `Proj_<no>___IGV.seg` | Every segment of every tumor, for IGV |
| `Proj_<no>___GeneTable.xlsx` | Called genes, one row per tumor and gene |
| `GeneMatrix.csv` | Called genes, a matrix of genes by tumors |
| `SegmentMatrix.csv` | Called genes with the segment they are in |
| `README.txt` | Only if no gene is called in any tumor, in place of the three tables above |
| `VERSION.txt` | The version of seqCNA that made the results, the run date, the assay and the genome |
| `output.pdf`, `output.html` | This document |
| `methods.pdf`, `methods.html` | The methods |

## Log2 ratios

Every copy number value in the files is a log2 ratio of tumor to normal
coverage, after GC correction and scaling for the number of reads,
shifted so that the baseline, the median of the bins on the autosomes,
is 0 (Methods, "Segment clustering and the baseline"). A positive
value is a gain relative to the baseline, a negative value a loss.

seqCNA does not estimate the purity (the fraction of tumor cells in
the sample) or the ploidy of the tumor. So the log2 ratios are not
converted to numbers of copies, and the baseline is not known to be
two copies.

A gene is called when its segment has FDR < 0.05 and an absolute log2
ratio of 1 or more, that is a coverage ratio at least twice or at
most half that of the baseline (Methods, "Gene-level calls"). The
bound is inclusive: a segment at exactly 1 or -1 is called. The
threshold is on the log2 ratio only. Smaller changes are not called,
even with FDR < 0.05; they can be seen in the plots and the IGV file.

In a 100% pure, clonal tumor with a diploid baseline, the log2 ratio
cutoff of 1 is a loss of 1 copy (2 to 1) or a gain of 2 copies
(2 to 4). Lower purity, subclonal changes or a non-diploid genome all
make the log2 ratio smaller, so the gene calls favor high-purity,
clonal tumors and can miss real changes in lower-purity or subclonal
samples. If this is important for your project, contact us about
adjusting the thresholds.

For IMPACT505 projects the segment must also have at least 10 usable
100 bp bins. The number of usable bins is not in the tables (Methods,
"Gene-level calls").

## `Proj_<no>___seqSeg.pdf`

One page per tumor, titled with the tumor ID.

- The x axis is the position along the genome in Mb, with the
  chromosomes end to end. Dashed vertical lines separate the
  chromosomes, and their numbers are at the bottom. Chromosome X is
  numbered 23 (human) or 20 (mouse).
- Each point is the log2 ratio of one bin, light blue and gray on
  alternating chromosomes. The y axis runs from -5 to 5; points beyond
  that are not shown. In targeted sequencing there are bins only in the
  capture targets, so the points are not spread evenly along the
  genome. For IMPACT505 the autosomes show only the bins of the bin
  list (Methods, "Bin list"), summed in 500 bp windows (Methods, "Bin
  size"), so a point, and a bin in `NumBins` and `num.mark`, is one
  window. Chromosome X is not filtered: it shows every window with
  more than 35 normal fragments, about as many points as chromosome 1,
  the autosome with the most.
- The red lines are the segments, at the level of their cluster.
- The dashed horizontal lines are at log2 ratios -1, log2(1.5) = 0.58
  and 1. Only segments at or below -1 or at or above 1 can be called.
- The dotted horizontal lines are at plus and minus the MAD.

The two lines of text at the top are measures of the data of the
pair:

| Value | Meaning |
|---|---------|
| `NumBins` | Number of bins segmented |
| `MAD` | Median absolute deviation (R `mad`, scaled to estimate a standard deviation) of the bin log2 ratios from their segment level: the noise in the data |
| `nSegs` | Number of segments, chromosome X included |
| `RMSD.Segs.noX` | Root mean square of the segment levels, chromosome X excluded; each segment counts once, whatever its length |
| `sd.logr` | Standard deviation of the bin log2 ratios, chromosome X included. The normal with the lowest value is the one chosen |
| `rms.logr` | Root mean square of the bin log2 ratios |
| `rms.logr.flat` | Root mean square of the bin log2 ratios around their segment level, another measure of the noise |

Chromosome X is plotted but never called. If the tumor and the normal
come from individuals of different sex, the whole of X is shifted down
(male tumor, female normal) or up (female tumor, male normal).

## `Proj_<no>___IGV.seg`

Every segment of every tumor, significant or not, tab-separated, one
row per segment. To view it in IGV, choose the genome of the project
(hg19 for GRCh37/b37, mm10 for mouse), then File > Load from File.
IGV colors each segment by its log2 ratio, red for a gain and blue for
a loss.

| Column | Meaning |
|---|-------|
| `ID` | Tumor ID |
| `chrom` | Chromosome: 1 to 22 and X (mouse: 1 to 19 and X), without `chr` |
| `loc.start`, `loc.end` | Centers of the first and last bins of the segment, in bp |
| `num.mark` | Number of bins in the segment |
| `seg.mean` | Log2 ratio of the segment (the level of its cluster) |

The p-value and FDR of each segment are not in this file; for the
segments with a called gene they are in `SegmentMatrix.csv` and the
gene table.

## Gene call tables

The three tables list the genes called in at least one tumor
(Methods, "Gene-level calls"), on the autosomes only. In each
tumor, a gene is given one segment: of the segments that its exons
overlap, the one with the lowest log2 ratio, significant or not. The
gene is called if that segment has FDR < 0.05 and an absolute log2
ratio of 1 or more (for IMPACT505: and at least 10 usable 100 bp
bins). So a gene partly in a deletion is called as a deletion, and a
gene partly in a gain is not called if the rest of it is in a segment
with a lower log2 ratio. If no gene is called in any tumor, the tables
are not written, and `README.txt` says so instead.

Genes are named by their gene symbol and the Ensembl ID of the
canonical transcript used. If a gene panel was chosen for the project,
the tables list only the genes of the panel. The human IMPACT panels
have RefSeq IDs (`NM_...`) instead, except for IKZF1 and RECQL4 in
IMPACT505, which have Ensembl IDs. For M-IMPACT_v2 the gene table and
`GeneMatrix.csv` have one more column, `HGNC.gene`, the symbol of the
human gene.

### `Proj_<no>___GeneTable.xlsx`

One sheet, one row per tumor and called gene, sorted by tumor and
position.

| Column | Meaning |
|---|---|
| `ID` | Tumor ID |
| `gene`, `transcript` | Gene symbol and transcript ID |
| `chrom`, `loc.start`, `loc.end` | The segment, as in the IGV file |
| `seg.mean` | Log2 ratio of the segment, to 3 decimals |
| `FDR` | FDR of the segment |

### `GeneMatrix.csv`

One row per called gene and transcript. The columns are `gene`,
`transcript`, then one column per tumor with at least one call. A
value is the log2 ratio of the call, to 3 decimals, or 0 if the gene
is not called in that tumor. A 0 means "not called", not a log2 ratio
of 0: the gene can still be in a segment with a log2 ratio away from 0
that does not pass the threshold. Tumors without any call have no
column.

### `SegmentMatrix.csv`

The same calls with their segments, one row per called gene and
segment, sorted by position. A row is the call of one tumor (or of
several tumors with the same segment); its column holds the log2
ratio, to 3 decimals, and the columns of the other tumors are empty.

| Column | Meaning |
|--------|------------|
| `chrom`, `loc.start`, `loc.end`, `num.mark` | The segment, as in the IGV file |
| `cluster` | Number of the segment's cluster within the tumor; for checking only |
| `pValue`, `FDR` | p-value and FDR of the segment |
| `start`, `stop` | Start and end of an exon of the gene that overlaps the segment |
| `gene`, `transcript` | Gene symbol and transcript ID |
| `exon` | That exon, as named in the gene annotation (for example `exon12`) |
| one column per tumor | Log2 ratio of the segment, in the rows of that tumor's calls |

## `VERSION.txt`

The run that made the results, one `KEY=value` per line:

| Key | Meaning |
|--------|------------|
| `RELEASE` | The seqCNA release (for example `v7.2.0`) |
| `VERSION` | The exact code: `git describe` of the pipeline; ends in `-dirty` if the code had uncommitted changes |
| `DATE` | The date the run started |
| `ASSAY_TYPE` | `TARGETTED` (targeted panel or exome) or `sWGS` (shallow whole genome) |
| `ASSAY` | The gene annotation used for the calls (for example `IMPACT505`, `Exome`) |
| `GENOME` | The reference genome of the BAMs (for example `b37`) |
