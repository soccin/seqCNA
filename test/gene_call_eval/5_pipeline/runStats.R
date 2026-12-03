#
# Run-level statistics of the best pairs of a run made with the
# feat/center-genecalls code, from the _seqSeg.out files: how far the
# bin-median baseline moved the zero, and the noise. Aggregate output
# only.
#
# usage: Rscript runStats.R RUN
#

suppressPackageStartupMessages(library(tidyverse))
options(width=200)

run <- commandArgs(trailingOnly=TRUE)[1]
dirs <- read_lines(fs::path(run, "bestMatches____out"))

readOut <- function(d) {
    f <- fs::dir_ls(fs::path(run, d), glob="*_seqSeg.out")
    kv <- str_match(read_lines(f), "^(\\S+) = (.*?) ?$")
    kv <- kv[!is.na(kv[, 1]), , drop=FALSE]
    v <- set_names(kv[, 3], kv[, 2])
    tibble(shift=as.numeric(v[["baseline.shift"]]),
           sdLogr=as.numeric(v[["sd.logr"]]),
           sdFlat=as.numeric(v[["sd.logr.flat.AUTO"]]),
           numBins=as.numeric(v[["numBins"]]),
           numSegments=as.numeric(v[["numSegments"]]))
}
x <- map(dirs, readOut) |> list_rbind()

q <- \(v) round(quantile(v, c(0, .05, .25, .5, .75, .95, 1)), 3)
cat("best pairs:", nrow(x), "\n")
cat("\nbaseline.shift (new zero minus old zero): quantiles\n")
print(q(x$shift))
cat("share of tumors by size of the shift\n")
print(round(c(`|shift| > 0.02`=mean(abs(x$shift) > 0.02),
              `|shift| > 0.05`=mean(abs(x$shift) > 0.05),
              `|shift| > 0.10`=mean(abs(x$shift) > 0.10),
              `|shift| > 0.20`=mean(abs(x$shift) > 0.20),
              `shift > 0.10 (old seg.mean too high)`=mean(x$shift > 0.10),
              `shift < -0.10 (old seg.mean too low)`=mean(x$shift < -0.10)),
            3))
cat("counts: shift > 0.10:", sum(x$shift > 0.10), " shift < -0.10:",
    sum(x$shift < -0.10), "\n")
cat("\nsd.logr.flat.AUTO (noise): quantiles\n")
print(q(x$sdFlat))
cat("share with 2.576 x noise above 1 (noise > 0.388):",
    round(mean(x$sdFlat > 0.388), 3), "\n")
cat("\nsd.logr: quantiles\n")
print(q(x$sdLogr))
cat("\nbins per pair: quantiles\n")
print(q(x$numBins))
cat("\nsegments per pair: quantiles\n")
print(q(x$numSegments))
