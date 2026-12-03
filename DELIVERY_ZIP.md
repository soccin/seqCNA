The results for the DNA copy number pipeline (seqCNA {VERSION}) are now ready. They are attached to this email as a ZIP archive:

    Proj_{PROJNO}_seqcna.zip

which unpacks into the folder

    seqcna

You will find the following files (output.pdf, in the same folder, describes each one in detail):

- Proj_{PROJNO}___seqSeg.pdf is a multipage PDF with the copy number profile of each sample

- Proj_{PROJNO}___IGV.seg has the output of the DNAcopy CBS segmentation algorithm. This file can be loaded into IGV to view a genome-wide figure.

- GeneMatrix.csv, SegmentMatrix.csv, Proj_{PROJNO}___GeneTable.xlsx
  These files have the gene-level calls, deletions (DEL) and amplifications (AMP), where a change is called if abs(log2R) > 1 with p < 0.01. A gene partly in a deletion is called DEL; a gene is called AMP only if the whole gene is amplified. Calls are made on the autosomes only. Changes below this threshold are not called; they can be seen in the plots and the IGV file (see output.pdf).

  * Proj_{PROJNO}___GeneTable.xlsx has the gene calls with their segments, log2 ratios, p-values and the fraction of the gene that is deleted or amplified

  * SegmentMatrix.csv, GeneMatrix.csv have the gene-level significant calls in matrix form with log2 ratio values. SegmentMatrix.csv includes the data for the spanning segment. GeneMatrix.csv just has the gene info

- output.pdf (or output.html, the same in a web browser) describes each file: the columns of the tables, how to read the plots, and what the log2 ratios mean.

- methods.pdf (or methods.html) describes the methods.

Both are also online:

    https://github.com/soccin/seqCNA/blob/{VERSION}/docs/output.md
    https://github.com/soccin/seqCNA/blob/{VERSION}/docs/methods.md

Finally, the output BAM files are too large to send by email. If you would like them for further analysis let me know and I will arrange a separate transfer.

If you have any questions let me know.

Nicholas Socci
Bioinformatics Core
MSKCC
soccin@mskcc.org
