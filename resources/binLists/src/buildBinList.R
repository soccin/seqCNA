#
# buildBinList.R COUNTS_DIR TARGETS_BED OUT_TSV_GZ
#                [MINBINCOUNT=35] [SHARE=0.92] [VARIABLE=0.05] [PAD=100]
#
# Step 2 of building a bin list (docs/dev/BIN_LISTS.md). From the
# counts of many normals (COUNTS_DIR/*.rds, written by countNormal.R)
# and the target BED of the assay, writes the 100 bp autosomal bins to
# keep: chrom, pos, tab-separated with a header, gzipped. Copy it to
# resources/binLists/<ASSAY>/<genome>/keepBins.tsv.gz.
#
# A bin is kept if all three hold:
#
#   on target   it overlaps a target of TARGETS_BED extended by PAD bp
#               on each side (a bin covers pos-50 .. pos+50)
#   usable      its count is above MINBINCOUNT in at least SHARE of the
#               normals; MINBINCOUNT must be the value seqSegment uses
#   stable      it is not among the VARIABLE share of the usable bins
#               with the highest SD, over the normals in which it is
#               above MINBINCOUNT, of
#               log2(count / median count of the normal's bins above
#               MINBINCOUNT)
#
# Normals with fewer than half the median number of bins above
# MINBINCOUNT are dropped first (low coverage). TARGETS_BED: no header,
# chromosome, start, end in the first three columns; contigs named
# 1..22; other contigs are ignored.
#
# Also writes OUT_TSV_GZ with .bins.tsv.gz in place of .tsv.gz: every
# bin above MINBINCOUNT in at least one normal, with share (of
# normals), usable, sdL, variable, onTarget and keep.
#
# Run through bin/rscript.sh. About 48 GB for 1,500 normals.
#

suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(readr)
    library(purrr)
    library(stringr)
    library(fs)
    library(data.table)
})

args <- commandArgs(trailingOnly=TRUE)
opts <- args[str_detect(args, "=")]
pos <- args[!str_detect(args, "=")]
if(length(pos) != 3) {
    cat("usage: buildBinList.R COUNTS_DIR TARGETS_BED OUT_TSV_GZ",
        "[MINBINCOUNT=35] [SHARE=0.92] [VARIABLE=0.05] [PAD=100]\n")
    quit(status=1)
}
opt <- function(name, default) {
    v <- str_remove(str_subset(opts, str_glue("^{name}=")), "^[^=]+=")
    if(length(v) == 0) default else as.numeric(v[1])
}
MINBIN <- opt("MINBINCOUNT", 35)
SHARE <- opt("SHARE", 0.92)
VARIABLE <- opt("VARIABLE", 0.05)
PAD <- opt("PAD", 100)
countsDir <- pos[1]
bedFile <- pos[2]
outFile <- pos[3]
if(!str_detect(outFile, "\\.tsv\\.gz$")) {
    cat("FATAL: OUT_TSV_GZ must end in .tsv.gz\n")
    quit(status=1)
}
cat("MINBINCOUNT", MINBIN, " SHARE", SHARE, " VARIABLE", VARIABLE,
    " PAD", PAD, "\n")

key <- function(chrom, pos) as.numeric(chrom)*1e9 + pos

files <- dir_ls(countsDir, glob="*.rds")
cat("normals:", length(files), "\n")
dat <- map(files, function(f) {
    d <- readRDS(f)
    d <- d[d$n > MINBIN,]
    list(k=key(d$chrom, d$pos), l=log2(d$n/median(d$n)), nUsable=nrow(d))
})

nUsable <- map_int(dat, "nUsable")
ok <- nUsable >= 0.5*median(nUsable)
cat("normals dropped for low coverage:", sum(!ok), "\n")
dat <- dat[ok]
N <- length(dat)

keys <- sort(unique(unlist(map(dat, "k"))))
m <- matrix(NA_real_, length(keys), N)
for(j in seq_len(N)) m[match(dat[[j]]$k, keys), j] <- dat[[j]]$l
rm(dat)
cat("bins above MINBINCOUNT in at least one normal:", length(keys), "\n")

nUse <- rowSums(!is.na(m))
usable <- nUse >= SHARE*N
sdL <- apply(m[usable,], 1, sd, na.rm=TRUE)

bins <- tibble(chrom=floor(keys/1e9), pos=keys %% 1e9, share=nUse/N,
               usable=usable) |>
    left_join(tibble(chrom=floor(keys[usable]/1e9), pos=keys[usable] %% 1e9,
                     sdL),
              by=c("chrom", "pos")) |>
    mutate(variable=usable & sdL > quantile(sdL, 1-VARIABLE, na.rm=TRUE))

bed <- read_tsv(bedFile, col_names=FALSE, show_col_types=FALSE,
                col_types=cols(.default="c")) |>
    transmute(chrom=suppressWarnings(as.numeric(X1)),
              start=as.integer(X2)-PAD, end=as.integer(X3)+PAD) |>
    filter(!is.na(chrom), chrom <= 22)
cat("autosomal targets:", nrow(bed), "\n")
b <- as.data.table(bins |> transmute(chrom, start=pos-50, end=pos+50, pos))
t <- as.data.table(bed)
setkey(t, chrom, start, end)
on <- unique(foverlaps(b, t, type="any", nomatch=NULL)[, .(chrom, pos)]) |>
    as_tibble() |>
    mutate(onTarget=TRUE)

bins <- bins |>
    left_join(on, by=c("chrom", "pos")) |>
    mutate(onTarget=replace_na(onTarget, FALSE),
           keep=usable & onTarget & !variable)

cat("usable:", sum(bins$usable), " of them on target:",
    sum(bins$usable & bins$onTarget), " variable:", sum(bins$variable),
    " kept:", sum(bins$keep), "\n")

dir_create(path_dir(outFile))
write_tsv(bins |> filter(keep) |> select(chrom, pos), outFile)
write_tsv(bins, str_replace(outFile, "\\.tsv\\.gz$", ".bins.tsv.gz"))
cat("done\n")
