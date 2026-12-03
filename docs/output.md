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

A gene is called deleted (DEL) or amplified (AMP) when its log2 ratio
is below -1 or above 1, that is a coverage ratio less than half or
more than twice that of the baseline, with p < 0.01 (Methods,
"Gene-level calls"). The bound is strict: a value at exactly 1 or -1
is not called. Smaller changes are not called, whatever their
p-value; they can be seen in the plots and the IGV file. A gene partly
in a deletion is called DEL. A gene is called AMP only if the whole
gene is amplified.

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
  genome.
- The red lines are the segments, at the level of their cluster.
- The dashed horizontal lines are at log2 ratios -1, log2(1.5) = 0.58
  and 1. Only segments below -1 or above 1 can be called.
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
| `rms.logr` | Root mean square of the bin log2 ratios about the baseline |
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
segments with a called gene they are in `SegmentMatrix.csv`.

## Gene call tables

The three tables list the genes called in at least one tumor
(Methods, "Gene-level calls"), on the autosomes only. If no gene is
called in any tumor, the tables are not written.

- DEL: one of the segments that the gene's exons overlap has a log2
  ratio below -1 with p < 0.01 and at least 20 bins. A gene partly in
  a deletion is called. Deletions seen only in a segment of fewer than
  20 bins (micro deletions) are not called unless the run was made
  with that option.
- AMP: the gene is not called DEL, the mean log2 ratio of the bins in
  the gene (from its first to its last exon) is above 1 with p < 0.01,
  the gene holds at least 12 bins, and every one of those bins is in a
  segment above 1. A gene partly in a gain is not called.

Genes are named by their gene symbol and the Ensembl ID of the
canonical transcript used.

### `Proj_<no>___GeneTable.xlsx`

One sheet, one row per tumor and called gene, sorted by tumor and
position.

| Column | Meaning |
|---|---|
| `ID` | Tumor ID |
| `gene`, `transcript` | Gene symbol and Ensembl transcript |
| `call` | `DEL` or `AMP` |
| `chrom`, `loc.start`, `loc.end` | The segment of the call, as in the IGV file. DEL: the lowest segment that calls the deletion. AMP: the lowest segment above 1 over the gene's exons, or over the whole gene if no exon lies in a segment above 1 |
| `seg.mean` | Log2 ratio of that segment, to 3 decimals |
| `gene.mean` | Mean log2 ratio of the bins in the gene, to 3 decimals; empty if the gene holds no bin |
| `pValue` | p-value of the call. DEL: of the segment. AMP: of the gene mean |
| `nBins` | Number of bins in the gene, from its first to its last exon |
| `fracAmp` | Share of those bins that are in segments above 1 |
| `fracDel` | Share of those bins that are in segments below -1 |

`fracDel` shows how much of the gene a deletion covers: 1 for the
whole gene, less for a partial deletion. It counts every segment below
-1, whatever its size or p-value. With the default rule an AMP call
has `fracAmp` 1. A DEL call can have `nBins` 0: the gene lies in a
deleted segment but holds no bin of its own. Then `gene.mean`,
`fracAmp` and `fracDel` are empty.

### `GeneMatrix.csv`

One row per called gene. The columns are `gene`, `transcript`, then
one column per tumor with at least one call. A value is the log2 ratio
of the call (DEL: `seg.mean` of the gene table; AMP: `gene.mean`), or
0 if the gene is not called in that tumor. A 0 means "not called", not
a log2 ratio of 0: the gene can still have a log2 ratio away from 0
that does not pass the rules. Tumors without any call have no column.

### `SegmentMatrix.csv`

The same calls with their segments, one row per called gene and
segment, sorted by position. A row is the call of one tumor (or of
several tumors with the same segment); its column holds the log2
ratio of the segment, and the columns of the other tumors are empty.

| Column | Meaning |
|--------|------------|
| `chrom`, `loc.start`, `loc.end`, `num.mark` | The segment of the call (see the gene table), as in the IGV file |
| `cluster` | Number of the segment's cluster within the tumor; for checking only |
| `pValue`, `FDR` | p-value and FDR of the segment; the FDR is not used for the calls |
| `gene`, `transcript` | Gene symbol and Ensembl transcript |
| `call` | `DEL` or `AMP` |
| one column per tumor | Log2 ratio of the segment, in the rows of that tumor's calls |
