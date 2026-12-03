#
# Offline gene-call scorer: totals of TP, FP, FN against the clinical
# calls for every combination of settings, on a tuning half and a
# held-out half of the tumors. Reads scorerFeatures.R output only.
#
# usage: Rscript scorerSweep.R FEATDIR CLINDIR
#
# Settings
#   centering  current | binMedian | segMedian | clinical (reference)
#   unit       segLow   lowest segment over the gene (pipeline today)
#              segSide  lowest segment for DEL, highest for AMP
#              gene     mean of the bins in the gene span
#              either   segSide or gene
#   test       fdrBin   normal test, SD of single bins, BH FDR < 0.05
#                       (pipeline today)
#              pBin     same test, p < 0.05, no FDR
#              none     cutoff only
#   minBins    fewest bins in the gene span for a gene-level call
#   cA, cD     log2 cutoffs for AMP and DEL
# A deletion takes priority over an amplification, as in getGeneCalls.
#
# Truth: clinical 2 is AMP, -2 is DEL. Clinical -1.5 is neither: a DEL
# call there is not a false positive and no call is not a miss.
#

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly=TRUE)
featDir <- args[1]
clinDir <- args[2]

tum <- read_tsv(fs::path(featDir, "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical))
set.seed(20261201)
tum <- tum |> mutate(set=if_else(row_number() %in% sample(n(), n() %/% 2),
                                 "tune", "test"))
write_tsv(tum |> select(tumor, APID, set), fs::path(featDir, "split.tsv"))

segs <- read_tsv(fs::path(featDir, "segs.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, starts_with("off"), sdFixed), by="tumor")
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
genes <- read_tsv(fs::path(featDir, "genes.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, APID, set, starts_with("off"), sdFixed),
               by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    mutate(tA=!is.na(ALTERATION) & ALTERATION == 2,
           tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5)
cat("tumors:", nrow(tum), " gene rows:", nrow(genes),
    " clinical AMP:", sum(genes$tA), " DEL:", sum(genes$tD), "\n")

sig <- function(test, p, f) {
    r <- switch(test, none=rep(TRUE, length(p)), pBin=p < 0.05, fdrBin=f < 0.05)
    !is.na(r) & r
}

cuts <- seq(0.5, 1.3, by=0.05)
cfg <- bind_rows(
    expand_grid(unit=c("segLow", "segSide"), test=c("fdrBin", "pBin", "none"),
                minBins=0L),
    expand_grid(unit=c("gene", "either"), test=c("fdrBin", "pBin", "none"),
                minBins=c(5L, 20L))
)

oneCentering <- function(cen) {
    offCol <- str_c("off", str_to_upper(str_sub(cen, 1, 1)), str_sub(cen, 2))
    s <- segs |>
        mutate(m=seg.mean - .data[[offCol]],
               p=2*pnorm(-abs(m)/sdFixed)) |>
        group_by(tumor) |>
        mutate(f=p.adjust(p, "fdr")) |>
        ungroup() |>
        select(tumor, idx, m, p, f)
    g <- genes |>
        left_join(s |> rename(idxMin=idx, mMin=m, pMin=p, fMin=f),
                  by=c("tumor", "idxMin")) |>
        left_join(s |> rename(idxMax=idx, mMax=m, pMax=p, fMax=f),
                  by=c("tumor", "idxMax")) |>
        mutate(gm=geneMean - .data[[offCol]],
               pG=2*pnorm(-abs(gm)/sdFixed)) |>
        group_by(tumor) |>
        mutate(fG=p.adjust(pG, "fdr")) |>
        ungroup() |>
        mutate(across(c(mMin, mMax, gm), \(x) replace_na(x, 0)),
               nGeneBins=replace_na(nGeneBins, 0L))
    isTune <- g$set == "tune"
    pmap(cfg, \(unit, test, minBins) {
        sMin <- sig(test, g$pMin, g$fMin)
        sMax <- sig(test, g$pMax, g$fMax)
        sG <- sig(test, g$pG, g$fG) & g$nGeneBins >= minBins
        map(cuts, \(cD) {
            segDel <- g$mMin < -cD & sMin
            geneDel <- g$gm < -cD & sG
            del <- switch(unit, segLow=segDel, segSide=segDel, gene=geneDel,
                          either=segDel | geneDel)
            map(cuts, \(cA) {
                amp <- !del & switch(
                    unit,
                    segLow=g$mMin > cA & sMin,
                    segSide=g$mMax > cA & sMax,
                    gene=g$gm > cA & sG,
                    either=(g$mMax > cA & sMax) | (g$gm > cA & sG))
                map(c("tune", "test"), \(st) {
                    k <- if(st == "tune") isTune else !isTune
                    tibble(centering=cen, unit=unit, test=test,
                           minBins=minBins, cA=cA, cD=cD, set=st,
                           TPa=sum(amp & g$tA & k),
                           FPa=sum(amp & !g$tA & k),
                           FNa=sum(g$tA & !amp & k),
                           TPd=sum(del & g$tD & k),
                           FPd=sum(del & !g$tD & !g$t15 & k),
                           FNd=sum(g$tD & !del & k))
                }) |> list_rbind()
            }) |> list_rbind()
        }) |> list_rbind()
    }) |> list_rbind()
}

res <- map(c("current", "binMedian", "segMedian", "clinical"), \(cen) {
    r <- oneCentering(cen)
    cat(cen, nrow(r), "\n")
    r
}) |> list_rbind()
write_tsv(res, fs::path(featDir, "sweep.tsv"))
cat("done\n")
