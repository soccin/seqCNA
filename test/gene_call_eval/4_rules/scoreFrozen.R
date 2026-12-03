#
# Score fixed settings against the clinical calls. No tuning; reads
# scorerFeatures.R output only.
#
# usage: Rscript scoreFrozen.R FEATDIR CLINDIR [MINFRACAMP]
#
# today     the pipeline: lowest segment over the gene's exons,
#           FDR < 0.05, |seg.mean| > 1, current centering.
# frozen    as scored on 2026-12-02, for reference only: bin-median
#           centering; gene value = mean of the bins in the gene span; at
#           least 12 bins, no call below; normal test against the SD of
#           bins about their segment levels (sdFlat), p < 0.01, no FDR;
#           cutoffs +/-1. It allows partial amplifications.
# ampWhole  frozen, plus the biological constraint on AMP: the whole
#           gene must be amplified. fracAmp is the share of the bins in
#           the gene span that sit in segments above +1 (after
#           centering); AMP needs fracAmp >= MINFRACAMP. The default is
#           1, the strict rule; a lower value softens it for noise. DEL
#           is not constrained: a partial deletion is a loss of function.
#
# Counting as in scorerSweep3.R: clinical -1.5 is not a DEL false
# positive; tumors without a clinical segment file are left out.
#

suppressPackageStartupMessages(library(tidyverse))
options(width=200)

args <- commandArgs(trailingOnly=TRUE)
featDir <- args[1]
clinDir <- args[2]
minFracAmp <- if(length(args) > 2) as.numeric(args[3]) else 1

tum <- read_tsv(fs::path(featDir, "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical)) |>
    arrange(tumor)
segs <- read_tsv(fs::path(featDir, "segs.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, sdFixed), by="tumor")
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
genes <- read_tsv(fs::path(featDir, "genes.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, APID, offBinMedian, sdFlat), by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    mutate(tA=!is.na(ALTERATION) & ALTERATION == 2,
           tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5,
           tIdx=match(tumor, tum$tumor),
           nb=replace_na(nGeneBins, 0L))
nT <- nrow(tum)
ok <- function(x) !is.na(x) & x
perTumor <- function(x) tabulate(genes$tIdx[x], nbins=nT)

# pipeline today
s <- segs |>
    mutate(p=2*pnorm(-abs(seg.mean)/sdFixed)) |>
    group_by(tumor) |>
    mutate(f=p.adjust(p, "fdr")) |>
    ungroup() |>
    select(tumor, idxMin=idx, mMin=seg.mean, fMin=f)
g <- genes |> left_join(s, by=c("tumor", "idxMin"))
stopifnot(identical(g$tumor, genes$tumor))
segV <- replace_na(g$mMin, 0)
segSig <- ok(g$fMin < 0.05)
calls <- list(
    today=list(del=segSig & segV < -1, amp=segSig & segV > 1)
)

# gene-level call
gv <- replace_na(genes$geneMean - genes$offBinMedian, 0)
gp <- 2*pnorm(-abs(gv)/genes$sdFlat)
gSig <- genes$nb >= 12 & ok(gp < 0.01)
gDel <- gSig & gv < -1
gAmp <- gSig & gv > 1
whole <- ok(genes$fracAmp >= minFracAmp)
calls$frozen <- list(del=gDel, amp=gAmp)
calls$ampWhole <- list(del=gDel, amp=gAmp & whole)

counts <- map(calls, \(cl) {
    amp <- cl$amp & !cl$del
    cbind(TPa=perTumor(amp & genes$tA), FPa=perTumor(amp & !genes$tA),
          FNa=perTumor(genes$tA & !amp),
          TPd=perTumor(cl$del & genes$tD),
          FPd=perTumor(cl$del & !genes$tD & !genes$t15),
          FNd=perTumor(genes$tD & !cl$del))
})
f1 <- function(v) {
    TP <- v[["TPa"]] + v[["TPd"]]
    FP <- v[["FPa"]] + v[["FPd"]]
    FN <- v[["FNa"]] + v[["FNd"]]
    c(TP=TP, FP=FP, FN=FN, precision=TP/(TP + FP), recall=TP/(TP + FN),
      F1=2*TP/(2*TP + FP + FN))
}

cat("tumors scored:", nT, " with clinical calls:",
    n_distinct(genes$tumor[genes$tA | genes$tD]),
    " clinical AMP:", sum(genes$tA), " DEL:", sum(genes$tD),
    " at -1.5:", sum(genes$t15), "\n")
cat("minimum fraction amplified for ampWhole:", minFracAmp, "\n\n")
tab <- imap(counts, \(m, nm) {
    v <- colSums(m)
    bind_cols(tibble(setting=nm), as_tibble_row(v), as_tibble_row(f1(v)))
}) |>
    list_rbind() |>
    mutate(across(c(precision, recall, F1), \(x) round(x, 3)))
print(tab)

cat("\ngene-level AMP calls (frozen) by fraction of the gene amplified\n")
isAmp <- gAmp & !gDel
tibble(fracAmp=genes$fracAmp[isAmp], tA=genes$tA[isAmp]) |>
    mutate(band=cut(fracAmp, c(-Inf, 0.5, 0.8, 0.9, 1 - 1e-9, Inf),
                    labels=c("< 0.5", "0.5 - 0.8", "0.8 - 0.9", "0.9 - < 1",
                             "1"), right=FALSE)) |>
    group_by(band) |>
    summarize(calls=n(), clinicalAMP=sum(tA), notClinical=sum(!tA),
              .groups="drop") |>
    print()

set.seed(20261202)
B <- 2000
idx <- map(seq_len(B), \(b) sample(nT, nT, replace=TRUE))
cat("\npaired bootstrap over tumors,", B,
    "resamples, each setting minus today: median, 2.5%, 97.5%\n")
map(c("frozen", "ampWhole"), \(nm) {
    map(idx, \(i) {
        a <- f1(colSums(counts$today[i, , drop=FALSE]))
        z <- f1(colSums(counts[[nm]][i, , drop=FALSE]))
        tibble(F1=z[["F1"]], dF1=z[["F1"]] - a[["F1"]],
               dTP=z[["TP"]] - a[["TP"]], dFP=z[["FP"]] - a[["FP"]])
    }) |>
        list_rbind() |>
        summarize(across(everything(),
                         list(med=median, lo=\(v) quantile(v, .025),
                              hi=\(v) quantile(v, .975))),
                  better=mean(dF1 > 0)) |>
        mutate(setting=nm, .before=1)
}) |>
    list_rbind() |>
    mutate(across(where(is.double), \(v) round(v, 3))) |>
    print()

cat("\ntumors by change in errors (FP + FN), ampWhole minus today\n")
err <- \(m) rowSums(m[, c("FPa", "FNa", "FPd", "FNd")])
d <- err(counts$ampWhole) - err(counts$today)
print(c(fewer=sum(d < 0), same=sum(d == 0), more=sum(d > 0)))

saveRDS(list(tumors=tum$tumor, counts=counts),
        fs::path(featDir, "frozenCounts.rds"))
