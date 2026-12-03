#
# Where the remaining errors of the final rule come from (SetA, the
# development set). Uses the all-pairs features (scorerFeatures.R) of the
# pair chosen by the SD of all bins. Aggregate output only.
#
# usage: Rscript errorAnalysis.R ALLDIR CLINDIR
#
# Final rule: bin-median centering; DEL = a segment over the exons below
# -1, p < 0.01 against sdFlat, at least 20 bins (micro on: 1 bin); AMP =
# gene mean > 1, at least 12 bins, p < 0.01, fracAmp 1, not DEL.
#

suppressPackageStartupMessages(library(tidyverse))
options(width=200)

args <- commandArgs(trailingOnly=TRUE)
allDir <- args[1]
clinDir <- args[2]

readAll <- function(name, keepPairs=NULL) {
    fs::dir_ls(allDir, glob="*chunk_*") |>
        map(\(d) {
            x <- read_tsv(fs::path(d, name), show_col_types=FALSE)
            if(!is.null(keepPairs)) x <- x |> filter(pair %in% keepPairs)
            x
        }) |>
        list_rbind()
}

chosen <- read_tsv(fs::path(allDir, "chosenPairs.tsv"), show_col_types=FALSE) |>
    filter(metric == "sdAll")
pairs <- readAll("tumors.tsv", chosen$pair)
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)

segs <- readAll("segs.tsv", chosen$pair) |>
    inner_join(pairs |> select(pair, offBinMedian, sdFlat), by="pair") |>
    mutate(mC=seg.mean - offBinMedian, pC=2*pnorm(-abs(mC)/sdFlat))
perGene <- readAll("geneSegs.tsv", chosen$pair) |>
    inner_join(segs |> select(pair, idx, mC, pC, num.mark),
               by=c("pair", "idx")) |>
    group_by(pair, gene) |>
    summarize(lowAny=min(mC),
              lowSig=min(c(mC[pC < 0.01], Inf)),
              lowSig20=min(c(mC[pC < 0.01 & num.mark >= 20], Inf)),
              .groups="drop")

g <- readAll("genes.tsv", chosen$pair) |>
    inner_join(pairs |> select(pair, APID, offBinMedian, sdFlat), by="pair") |>
    left_join(perGene, by=c("pair", "annotGene"="gene")) |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    mutate(tA=!is.na(ALTERATION) & ALTERATION == 2,
           tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5,
           nb=replace_na(nGeneBins, 0L),
           gv=geneMean - offBinMedian,
           gp=2*pnorm(-abs(gv)/sdFlat),
           lowAny=replace_na(lowAny, Inf),
           del1=replace_na(lowSig, Inf) < -1,
           del20=replace_na(lowSig20, Inf) < -1,
           amp=nb >= 12 & !is.na(gv) & gv > 1 & gp < 0.01 &
               !is.na(fracAmp) & fracAmp >= 1 & !del20,
           clinLo=clinMin, clinHi=clinMax)

cat("scored tumors:", n_distinct(g$tumor), " genes per tumor:",
    nrow(g)/n_distinct(g$tumor), "\n")
cat("check against the pipeline (default): AMP TP/FP/FN",
    sum(g$amp & g$tA), sum(g$amp & !g$tA), sum(g$tA & !g$amp),
    " DEL TP/FP/FN", sum(g$del20 & g$tD), sum(g$del20 & !g$tD & !g$t15),
    sum(g$tD & !g$del20), "\n")

cat("\nA. clinical AMP not called (default rule): first reason that applies\n")
g |>
    filter(tA, !amp) |>
    mutate(reason=case_when(
        nb == 0 ~ "1 no bin in the gene span",
        nb < 12 ~ "2 fewer than 12 bins in the gene span",
        del20 ~ "3 called DEL",
        gv <= 0.58 ~ "4 gene mean at or below 0.58",
        gv <= 1 ~ "5 gene mean 0.58 to 1",
        gp >= 0.01 ~ "6 gene mean above 1, p >= 0.01 (noise)",
        TRUE ~ "7 gene mean above 1, p < 0.01, part of the gene not above 1")) |>
    count(reason) |>
    print()

cat("\nclinical AMP by bins in the gene span: called / all\n")
g |>
    filter(tA) |>
    mutate(bins=cut(nb, c(-1, 0, 11, 19, 49, Inf),
                    labels=c("0", "1-11", "12-19", "20-49", "50+"))) |>
    group_by(bins) |>
    summarize(clinicalAMP=n(), called=sum(amp), .groups="drop") |>
    print()

cat("\nB. AMP calls with no clinical AMP (default rule):",
    "highest clinical segment over the gene\n")
g |>
    filter(amp, !tA) |>
    mutate(clinicalSegment=case_when(
        is.na(clinHi) ~ "no clinical segment over the gene",
        clinHi > 1 ~ "above 1",
        clinHi > 0.58 ~ "0.58 to 1",
        TRUE ~ "at or below 0.58"),
        otherClinicalCall=case_when(is.na(ALTERATION) ~ "none",
                                    TRUE ~ as.character(ALTERATION))) |>
    count(clinicalSegment, otherClinicalCall) |>
    print()

cat("\nC. clinical DEL (-2) not called (default rule): first reason\n")
g |>
    filter(tD, !del20) |>
    mutate(reason=case_when(
        is.infinite(lowAny) ~ "1 no segment over the exons",
        del1 ~ "2 significant segment below -1, under 20 bins",
        lowAny < -1 ~ "3 segment below -1, p >= 0.01 (noise)",
        lowAny < -0.5 ~ "4 lowest segment -0.5 to -1",
        TRUE ~ "5 lowest segment above -0.5")) |>
    count(reason) |>
    print()

cat("\nD. DEL calls with no clinical DEL or -1.5 (default rule)\n")
g |>
    filter(del20, !tD, !t15) |>
    mutate(extent=case_when(is.na(fracDel) ~ "no bin in the gene span",
                            fracDel >= 1 ~ "whole gene",
                            TRUE ~ "part of the gene"),
           clinicalSegment=case_when(
               is.na(clinLo) ~ "no clinical segment over the gene",
               clinLo < -1 ~ "below -1",
               clinLo < -0.5 ~ "-0.5 to -1",
               TRUE ~ "above -0.5")) |>
    count(extent, clinicalSegment) |>
    pivot_wider(names_from=clinicalSegment, values_from=n, values_fill=0) |>
    print()

cat("\nE. clinical -1.5 genes\n")
g |>
    filter(t15) |>
    mutate(extent=case_when(is.na(fracDel) ~ "no bin in the gene span",
                            fracDel >= 1 ~ "whole gene below -1",
                            fracDel > 0 ~ "part of the gene below -1",
                            TRUE ~ "no bin below -1")) |>
    group_by(extent) |>
    summarize(genes=n(), calledMicroOn=sum(del1), calledDefault=sum(del20),
              .groups="drop") |>
    print()

cat("\nF. noise: the test needs |log2 ratio| > 2.576 x sdFlat; above",
    "sdFlat 0.388 that bound is higher than the cutoff of 1\n")
perT <- g |>
    mutate(noise=cut(sdFlat, c(0, 0.25, 0.388, 0.5, Inf),
                     labels=c("up to 0.25", "0.25 to 0.388", "0.388 to 0.5",
                              "above 0.5"))) |>
    group_by(noise) |>
    summarize(tumors=n_distinct(tumor),
              clinAMP=sum(tA), TPa=sum(amp & tA), FPa=sum(amp & !tA),
              clinDEL=sum(tD), TPd=sum(del20 & tD),
              FPd=sum(del20 & !tD & !t15), .groups="drop") |>
    mutate(recallAMP=round(TPa/clinAMP, 3), recallDEL=round(TPd/clinDEL, 3))
print(perT)
cat("sdFlat over the scored tumors: quantiles\n")
print(round(quantile(pairs$sdFlat[pairs$tumor %in% g$tumor],
                     c(0, .1, .25, .5, .75, .9, 1)), 3))
