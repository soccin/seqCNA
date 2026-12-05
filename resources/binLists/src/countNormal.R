#
# countNormal.R BAM OUT_RDS
#
# Step 1 of building a bin list (docs/dev/BIN_LISTS.md). Counts one
# normal BAM in the 100 bp bins of seqCNA, autosomes only, with the
# counting functions of seqDNAcopy as getPairedCounts uses them:
# first mates of mapped pairs, mapping quality 20, insert size 75 to
# 750, fragment midpoints, the library's blacklist. The count of a bin
# is the "normal" column of a _Counts.rda made with this BAM as the
# normal.
#
# The BAM must name its contigs 1..22 (b37, or a relabeled BAM of a
# seqCNA run: bamRelabel/<base>/<base>__relabel.bam). Human only.
#
# Writes OUT_RDS: a tibble chrom, pos, n for the bins with n >= 10,
# with the attributes bam, total (all fragments counted) and nBins.
#
# Run through bin/rscript.sh. About 12 GB and 10 minutes for an IMPACT
# BAM.
#

suppressPackageStartupMessages({
    library(dplyr)
    library(tibble)
    library(fs)
    library(Rsamtools)
    library(seqDNAcopy)
})

args <- commandArgs(trailingOnly=TRUE)
if(length(args) != 2) {
    cat("usage: countNormal.R BAM OUT_RDS\n")
    quit(status=1)
}
bam <- args[1]
outFile <- args[2]
if(!file_exists(bam)) {
    cat("FATAL: no BAM [", bam, "]\n", sep="")
    quit(status=1)
}

sq <- names(scanBamHeader(bam)[[1]]$targets)
if(!all(as.character(1:22) %in% sq)) {
    cat("FATAL: contigs are not named 1..22 (first:", head(sq, 3), ")\n")
    quit(status=2)
}

fr <- seqDNAcopy:::bam2fragments(bam, X=FALSE, mapq=20, gbuild="hg19")
bb <- seqDNAcopy:::fragments2dataframe(fr, fr, gbuild="hg19")
res <- as_tibble(bb) |>
    transmute(chrom=as.integer(chrom), pos=as.integer(round(pos)),
              n=as.integer(normal))
total <- sum(res$n)
nAll <- nrow(res)
res <- res |> filter(n >= 10)
attr(res, "bam") <- bam
attr(res, "total") <- total
attr(res, "nBins") <- nAll
dir_create(path_dir(outFile))
saveRDS(res, outFile)
cat("fragments", total, " bins", nAll, " bins >= 10:", nrow(res),
    " bins > 35:", sum(res$n > 35), "\n")
cat("done\n")
