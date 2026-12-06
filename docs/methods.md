# seqCNA Methods

## seqCNA: copy number changes from sequencing data

seqCNA estimates copy number changes in a tumor from the ratio of its
read coverage to that of a normal sample. It uses seqDNAcopy, V.
Seshan's package of the read counting, GC correction and segmentation
steps, built on DNAcopy, with mouse support added. The values below
are the ones the pipeline uses.

### Read counts

Fragments are counted in the BAM files of the tumor and the normal. A
fragment is counted once, from the first read of the pair, if the read
passes quality control, is not marked as a duplicate, is not a
secondary alignment, has a mapped mate and a mapping quality of at
least 20, and the fragment length (insert size) is 75 to 750 bp. The
mapping quality filter is not applied on chromosome X. Each fragment
is counted at its midpoint in 100 bp bins along the genome. Fragments
whose midpoint falls in a blacklist of problematic regions are
removed (436 regions, 11.7 Mb, in the human genome; there is no
blacklist for mouse). The autosomes and chromosome X are counted;
chromosome Y and the mitochondrial genome are not.

### GC correction

The tumor counts are corrected for GC bias relative to the normal.
Each 100 bp bin is given the GC content of the 1 kb window centered on
it (pctGCdata). The tumor and normal counts are summed over the bins
of each GC value, and the log2 ratio of tumor to normal is computed
for each GC value, after scaling the tumor by the ratio of the total
normal to the total tumor counts. A loess curve (span 0.25) is fitted
to these log2 ratios against GC content, weighted by log2 of the sum
of the tumor and normal counts at each GC value. The tumor count of
each bin is then multiplied by 2^-f, where f is the fitted value at
the GC content of the bin.

### Bin size

For targeted sequencing (exome, IMPACT) the 100 bp bins are segmented
as they are, except for IMPACT505 on GRCh37/b37: there the counts of
the 100 bp bins of the bin list (below) are summed in windows of 500
bp along the genome, and the windows are segmented. On the autosomes
a window holds one to five listed bins. For shallow whole-genome
sequencing the 100 bp bins are merged into larger bins, with the size
chosen for each pair so that a bin at the lower quartile of the normal
counts holds about 100 normal fragments: the normal counts are summed
in 50 kb bins (in 500 kb bins if the lower quartile of these sums is
below 1), and the bin size is 100 times that size divided by the lower
quartile of the sums, rounded down to a multiple of 100 bp.

### Bin list (IMPACT505)

For the IMPACT505 panel on GRCh37/b37, the autosomes are segmented on
a fixed list of 32,586 bins of 100 bp; the other autosomal bins are
removed after the GC correction and before segmentation. A bin is on
the list if it overlaps a capture target extended by 100 bp on each
side, has more than 35 fragments in at least 92% of 1,499 IMPACT505
normal samples, and is not among the 5% of these bins whose coverage
varies most between the normals. The variation of a bin is the
standard deviation, over the normals in which it has more than 35
fragments, of the log2 of its count divided by the median count of
the bins of that normal with more than 35 fragments. Chromosome X is
not filtered. The list removes bins outside the targets and bins
whose coverage differs between normals for reasons other than copy
number, which give false segments. No other assay has a bin list.

### Segmentation

A bin below is the unit that is segmented: the 100 bp bin, the 500 bp
window (IMPACT505) or the merged bin (shallow whole-genome
sequencing).

Bins with 35 or fewer normal fragments are removed; in targeted data
this keeps the bins in well-covered capture targets. The log2 ratio of
each remaining bin is log2(s x tumor + 1) - log2(normal + 1), where s
is the ratio of the total normal to the total tumor counts of these
bins. The log2 ratios are segmented by circular binary segmentation
(CBS, DNAcopy::segment [Olshen 2004, Venkatraman 2007]) with each bin
weighted by log2(normal + 1 - 35), the default significance level
(alpha = 0.01), and undo.splits = "sdundo" with undo.SD = 2: a change
point is removed if the means on its two sides differ by less than
two standard deviations. CBS computes its p-values by permutation; the
random seed is fixed (42), so the same counts always give the same
segments.

### Segment clustering and the baseline

Segments at nearly the same level are merged into clusters, which
removes small differences in level between segments (adapted from
FACETS [Shen 2016]). The segment means are sorted, and the two
adjacent levels that are closest are merged as long as they differ by
less than 0.04; the level of a merged cluster is the mean of the log2
ratios of its bins, weighted as in the segmentation. Each segment then
takes the level of its cluster, and the log2 ratios of the bins move
with their segment.

The baseline, the log2 ratio that is set to 0, is the median of the
log2 ratios of the autosomal bins after clustering. All bins and
segment levels, chromosome X included, are shifted by that amount. The
median depends on the segmentation only through the clustering, which
moves each bin by the difference between the level of its cluster and
that of its segment.

seqCNA does not estimate purity or ploidy. The log2 ratios are
relative to the baseline and are not converted to numbers of copies;
the baseline is not known to be two copies.

### Choice of the normal

Each tumor is compared with every normal in the normal set, which are
normal samples processed and sequenced in the same way as the tumors;
a sample that is in both sets is not compared with itself. For each
pair the standard deviation of the bin log2 ratios after clustering is
computed over all bins, chromosome X included, and the pair with the
smallest value is kept: the normal whose coverage pattern is closest
to that of the tumor. Only that pair is reported. The standard
deviation does not depend on the baseline.

### Significant segments

As in [Cheng 2015], the mean and standard deviation of the bin log2
ratios in one cluster are computed: the cluster that had the smallest
abs(level)/sqrt(number of bins) before the baseline was set, a level
near 0 with many bins (the "diploid" cluster in the code). For each
segment a two-sided normal test compares its level with that mean,
using the standard deviation of the bins (not divided by the number of
bins of the segment) as the scale, so the p-value does not depend on
the length of the segment. The p-values of all the segments of a
tumor, chromosome X included, are adjusted for multiple testing by the
Benjamini-Hochberg false discovery rate (FDR) [Benjamini 1995].

### Gene-level calls

Genes are represented by the exons of one canonical transcript per
gene. For the human exome (GRCh37/b37) these are Ensembl release 75
transcripts, with the canonical transcript of each gene from the
isoform lists of vcf2maf v1.6.12 (the MSKCC and UniProt overrides);
nine genes have two transcripts in these lists, and both are used.
For the Twist mouse exome (GRCm38/mm10) they are Ensembl release 83
transcripts, with the transcript that overlaps the most capture
targets as the canonical one. If a gene panel (such as IMPACT505) was
chosen for the project, only the genes of the panel are called, with
the transcripts of the panel's annotation.

A gene is in a segment if one of its exons overlaps the segment. In
each tumor a gene is given one segment: of the segments it overlaps,
the one with the lowest log2 ratio, whether significant or not. The
gene is called if that segment has FDR < 0.05 and an absolute log2
ratio of 1 or more, a coverage ratio at least twice or at most half
that of the baseline. This threshold is on the log2 ratio only;
smaller changes are not called. Because the lowest segment is chosen
first, a gene partly in a deletion is called as a deletion, and a gene
partly in a gain is not called if the rest of it is in a segment with
a lower log2 ratio.

In a 100% pure, clonal tumor with a diploid baseline, the log2 ratio
cutoff of 1 is a loss of 1 copy (2 to 1) or a gain of 2 copies
(2 to 4). Lower purity, subclonal changes or a non-diploid genome all
make the log2 ratio smaller, so the gene calls favor high-purity,
clonal tumors and can miss real changes in lower-purity or subclonal
samples.

For IMPACT505 on GRCh37/b37 the segment must also hold at least 10
usable 100 bp bins: bins of the bin list with more than 35 normal
fragments, in the windows of the segment. The size rule removes the
segments of one to a few bins, which are mostly false. The rule was
checked on 1,477 IMPACT505 tumors against their clinical MSK-IMPACT
copy number results: the size rule gave the best agreement of the
segments, and the FDR test, which the clinical pipeline also applies,
is needed for the agreement of the gene calls (without it, precision
0.65; with it, 0.75, for a recall of 0.68 instead of 0.71).

Calls are made on the autosomes only. A call on chromosome X would
need a sex-matched normal and the known sex of the sample, which are
rarely available. Chromosome X is still counted, segmented and
plotted.

### Software

seqCNA 7.2.1 with R 4.5.1, DNAcopy 1.84.0, seqDNAcopy 0.0.4,
pctGCdata 0.3.0, Rsamtools 2.26.0 and data.table 1.18.6.1. The
results differ from those of seqCNA 6.x: the baseline is the median
of the autosomal bins (it was the level of one segment cluster), the
normal is chosen by the standard deviation of the bin log2 ratios (it
was the root mean square, which depends on the baseline), and
IMPACT505 on GRCh37/b37 is segmented on its bin list in 500 bp
windows, with the size rule for gene calls. DNAcopy 1.75.5 fixed the
weights used in weighted segmentation (earlier releases segmented
every chromosome after the first with the weights of the first
chromosome), so the results also differ from those of seqCNA 5.x,
which ran with an earlier DNAcopy.


## References

- Benjamini, Y, Hochberg, Y; J R Stat Soc B 1995; 57(1): 289-300.

- Cheng, DT, et al; J Mol Diagn 2015 May; 17(3): 251-264.

- Olshen, AB, et al; Biostatistics 2004 Oct; 5(4): 557-572.

- Shen, R, Seshan, VE; Nucleic Acids Res 2016; 44(16): e131.

- Venkatraman, ES, Olshen, AB; Bioinformatics 2007; 23(6): 657-663.


## Source code

- https://github.com/soccin/seqCNA
- https://github.com/soccin/seqDNAcopy
