The results for the DNA copy number pipeline (seqCNA {VERSION}) are now ready. They are attached to this email as a ZIP archive:

    Proj_{PROJNO}_seqcna.zip

which unpacks into the folder

    seqcna

The output folder contains the following files (output.pdf, in the same folder, describes each one in detail):

- Proj_{PROJNO}___seqSeg.pdf is a multipage PDF with the copy number profile of each tumor.

- Proj_{PROJNO}___IGV.seg has the segments of every tumor. This file can be loaded into IGV to view a genome-wide figure.

- The gene calls are in three tables, which hold the same calls in different layouts:

  * Proj_{PROJNO}___GeneTable.xlsx: one row per tumor and called gene, with the segment the gene is in and its log2 ratio and FDR.

  * GeneMatrix.csv: a matrix of genes by tumors. Each value is the log2 ratio of the call, or 0 if the gene is not called in that tumor.

  * SegmentMatrix.csv: each call with its segment: position, number of bins, p-value and FDR.

  A gene is called in a tumor if its segment has FDR < {FDR_CUT} and abs(log2R) >= {LOGR_CUT}{SIZE_RULE}. Calls are made on the autosomes only; chromosome X is not called.

  A gene needs at least a 2-fold change, relative to the sample's baseline, to be called. In a 100% pure, clonal tumor with a diploid baseline, this is a loss of 1 copy (2 to 1) or a gain of 2 copies (2 to 4). Lower purity, subclonal changes or a non-diploid genome all reduce the fold change of a given copy number change, requiring larger changes to be called, which can result in missed calls (false negatives). If this is important for your project, contact us about adjusting the thresholds.

- output.pdf (or output.html, the same in a web browser) describes each file: the columns of the tables, how to read the plots, and what the log2 ratios mean.

- methods.pdf (or methods.html) describes the methods.

Both are also online:

    https://github.com/soccin/seqCNA/blob/{VERSION}/docs/output.md
    https://github.com/soccin/seqCNA/blob/{VERSION}/docs/methods.md

Finally, the output BAM files are too large to send by email. If you would like them for further analysis let me know and I will arrange a separate transfer.

If you have any questions, let me know.

Nicholas Socci
Bioinformatics Core
MSKCC
soccin@mskcc.org
