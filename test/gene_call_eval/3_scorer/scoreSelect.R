#
# Best-normal selection metrics (SetA): for each metric, take per tumor
# the normal with the lowest value, call genes on that pair, and score
# against the clinical calls.
#
# usage: Rscript scoreSelect.R ALLDIR CLINDIR
#
# ALLDIR holds chunk_*/ folders written by scorerFeatures.R in all-pairs
# mode. Metrics (columns of tumors.tsv):
#   rmsLogr       the pipeline's rms.logr: depends on the saved zero
#   sdAll         SD of all bins, X included: no centering involved
#   rmsBinMedian  rms about the autosomal bin median
#   rmsFlat       bins about their segment levels: noise only
#   rmsDeriv      differences of adjacent bins: noise only
#
# Gene calls, the same for every metric: bin-median centering; AMP =
# gene mean > 1, at least 12 bins, p < 0.01 against sdFlat, whole gene
# amplified (fracAmp 1); DEL = lowest segment over the gene's exons
# below -1, p < 0.01 against sdFlat. Clinical -1.5 genes are not counted
# as DEL true or false positives.
#

suppressPackageStartupMessages(library(tidyverse))
options(width=200)

args <- commandArgs(trailingOnly=TRUE)
allDir <- args[1]
clinDir <- args[2]

readAll <- function(name) {
    fs::dir_ls(allDir, glob="*chunk_*") |>
        map(\(d) read_tsv(fs::path(d, name), show_col_types=FALSE)) |>
        list_rbind()
}
metrics <- c("rmsLogr", "sdAll", "rmsBinMedian", "rmsFlat", "rmsDeriv")

pairsAll <- readAll("tumors.tsv")
tumors <- pairsAll |>
    group_by(tumor) |>
    filter(any(!is.na(offClinical))) |>
    ungroup() |>
    distinct(tumor) |>
    arrange(tumor) |>
    pull(tumor)
nT <- length(tumors)
cat("pairs:", nrow(pairsAll), " tumors:", n_distinct(pairsAll$tumor),
    " scored:", nT, "\n")

chosen <- map(metrics, \(m) {
    pairsAll |>
        filter(tumor %in% tumors) |>
        arrange(pair) |>
        group_by(tumor) |>
        slice_min(.data[[m]], n=1, with_ties=FALSE) |>
        ungroup() |>
        transmute(metric=m, tumor, pair)
}) |>
    list_rbind()
write_tsv(chosen, fs::path(allDir, "chosenPairs.tsv"))
usePairs <- unique(chosen$pair)

clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
segs <- readAll("segs.tsv") |>
    filter(pair %in% usePairs) |>
    select(pair, idxMin=idx, segMin=seg.mean)
genes <- readAll("genes.tsv") |>
    filter(pair %in% usePairs) |>
    inner_join(pairsAll |> select(pair, APID, offBinMedian, sdFlat),
               by="pair") |>
    left_join(segs, by=c("pair", "idxMin")) |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    mutate(tA=!is.na(ALTERATION) & ALTERATION == 2,
           tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5,
           nb=replace_na(nGeneBins, 0L),
           gv=replace_na(geneMean - offBinMedian, 0),
           sC=replace_na(segMin - offBinMedian, 0),
           del=sC < -1 & 2*pnorm(-abs(sC)/sdFlat) < 0.01,
           amp=nb >= 12 & gv > 1 & 2*pnorm(-abs(gv)/sdFlat) < 0.01 &
               !is.na(fracAmp) & fracAmp >= 1 & !del)

counts <- map(set_names(metrics), \(m) {
    g <- genes |>
        inner_join(chosen |> filter(metric == m) |> select(pair),
                   by="pair") |>
        mutate(tIdx=match(tumor, tumors))
    per <- \(x) tabulate(g$tIdx[x], nbins=nT)
    cbind(TPa=per(g$amp & g$tA), FPa=per(g$amp & !g$tA),
          FNa=per(g$tA & !g$amp),
          TPd=per(g$del & g$tD), FPd=per(g$del & !g$tD & !g$t15),
          FNd=per(g$tD & !g$del))
})
f1 <- function(v) {
    TP <- v[["TPa"]] + v[["TPd"]]
    FP <- v[["FPa"]] + v[["FPd"]]
    FN <- v[["FNa"]] + v[["FNd"]]
    c(TP=TP, FP=FP, FN=FN, precision=TP/(TP + FP), recall=TP/(TP + FN),
      F1=2*TP/(2*TP + FP + FN))
}

cat("\ncalls on the pair chosen by each metric\n")
imap(counts, \(m, nm) {
    v <- colSums(m)
    bind_cols(tibble(metric=nm), as_tibble_row(v), as_tibble_row(f1(v)))
}) |>
    list_rbind() |>
    mutate(across(c(precision, recall, F1), \(x) round(x, 3))) |>
    print()

cat("\ntumors whose chosen normal differs from the rmsLogr choice\n")
chosen |>
    pivot_wider(names_from=metric, values_from=pair) |>
    summarize(across(all_of(metrics[-1]), \(p) sum(p != rmsLogr))) |>
    print()

set.seed(20261202)
B <- 2000
idx <- map(seq_len(B), \(b) sample(nT, nT, replace=TRUE))
cat("\npaired bootstrap over tumors,", B,
    "resamples, each metric minus rmsLogr: median, 2.5%, 97.5%\n")
map(metrics[-1], \(nm) {
    map(idx, \(i) {
        a <- f1(colSums(counts$rmsLogr[i, , drop=FALSE]))
        z <- f1(colSums(counts[[nm]][i, , drop=FALSE]))
        tibble(dF1=z[["F1"]] - a[["F1"]], dTP=z[["TP"]] - a[["TP"]],
               dFP=z[["FP"]] - a[["FP"]])
    }) |>
        list_rbind() |>
        summarize(across(everything(),
                         list(med=median, lo=\(v) quantile(v, .025),
                              hi=\(v) quantile(v, .975))),
                  better=mean(dF1 > 0)) |>
        mutate(metric=nm, .before=1)
}) |>
    list_rbind() |>
    mutate(across(where(is.double), \(v) round(v, 3))) |>
    print()

cat("\nrank correlation of the metrics across all pairs (Spearman)\n")
pairsAll |>
    select(all_of(metrics)) |>
    cor(method="spearman") |>
    round(3) |>
    print()
