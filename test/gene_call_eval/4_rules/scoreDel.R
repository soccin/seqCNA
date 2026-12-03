#
# DEL rule development (SetA only): the gene-level DEL with and without
# a partial-deletion path. AMP is fixed at the whole-gene rule of
# scoreFrozen.R. Reads scorerFeatures.R output only.
#
# usage: Rscript scoreDel.R FEATDIR CLINDIR
#
# geneMean  DEL as in scoreFrozen.R: mean of the gene's bins < -1, at
#           least 12 bins, p < 0.01 against sdFlat. A partial deletion
#           is diluted by the rest of the gene.
# partial   the pipeline's logic, with the new statistics: the lowest
#           segment over the gene's exons, after bin-median centering,
#           is below -1; plain p < 0.01 against sdFlat (no FDR); that
#           segment has at least minSegBins bins.
# DEL = geneMean OR partial. scope: the partial path for genes with at
# least 12 bins only, or for every gene.
#
# Counting as in scoreFrozen.R.
#

suppressPackageStartupMessages(library(tidyverse))
options(width=220)

args <- commandArgs(trailingOnly=TRUE)
featDir <- args[1]
clinDir <- args[2]

tum <- read_tsv(fs::path(featDir, "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical)) |>
    arrange(tumor)
segs <- read_tsv(fs::path(featDir, "segs.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, sdFixed, sdFlat, offBinMedian),
               by="tumor")
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
genes <- read_tsv(fs::path(featDir, "genes.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, APID, offBinMedian, sdFlat),
               by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    mutate(tA=!is.na(ALTERATION) & ALTERATION == 2,
           tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5,
           nb=replace_na(nGeneBins, 0L))
ok <- function(x) !is.na(x) & x

s <- segs |>
    mutate(p=2*pnorm(-abs(seg.mean)/sdFixed)) |>
    group_by(tumor) |>
    mutate(f=p.adjust(p, "fdr")) |>
    ungroup() |>
    mutate(mC=seg.mean - offBinMedian, pC=2*pnorm(-abs(mC)/sdFlat)) |>
    select(tumor, idxMin=idx, mMin=seg.mean, fMin=f, mC, pC, nMark=num.mark)
g <- genes |> left_join(s, by=c("tumor", "idxMin"))
stopifnot(identical(g$tumor, genes$tumor))

# pipeline today
segV <- replace_na(g$mMin, 0)
segSig <- ok(g$fMin < 0.05)
del0 <- segSig & segV < -1
amp0 <- segSig & segV > 1

# gene-level call, AMP whole gene
gv <- replace_na(genes$geneMean - genes$offBinMedian, 0)
gp <- 2*pnorm(-abs(gv)/genes$sdFlat)
gSig <- genes$nb >= 12 & ok(gp < 0.01)
gDel <- gSig & gv < -1
gAmp <- gSig & gv > 1 & ok(genes$fracAmp >= 1)

partial <- function(minSegBins, scope) {
    ok(g$mC < -1) & ok(g$pC < 0.01) & ok(g$nMark >= minSegBins) &
        (scope == "all genes" | genes$nb >= 12)
}

score <- function(del, amp) {
    amp <- amp & !del
    TPa <- sum(amp & genes$tA)
    FPa <- sum(amp & !genes$tA)
    FNa <- sum(genes$tA & !amp)
    TPd <- sum(del & genes$tD)
    FPd <- sum(del & !genes$tD & !genes$t15)
    FNd <- sum(genes$tD & !del)
    tibble(TPd, FPd, FNd, precD=TPd/(TPd + FPd), recD=TPd/(TPd + FNd),
           TP=TPa + TPd, FP=FPa + FPd, FN=FNa + FNd,
           F1=2*TP/(2*TP + FP + FN), hit15=sum(del & genes$t15))
}
added <- function(p) {
    a <- p & !gDel
    notClin <- a & !genes$tD & !genes$t15
    tibble(added=sum(a), addTP=sum(a & genes$tD), add15=sum(a & genes$t15),
           addFP=sum(notClin),
           addFPclinSegLow=sum(notClin & ok(genes$clinMin < -1)),
           addPartial=sum(a & ok(genes$fracDel < 1)))
}

variants <- expand_grid(scope=c("genes >= 12 bins", "all genes"),
                        minSegBins=c(1, 5, 12, 20))
rows <- bind_rows(
    bind_cols(tibble(rule="pipeline today"), score(del0, amp0)),
    bind_cols(tibble(rule="geneMean (current new code)"), score(gDel, gAmp)),
    pmap(variants, \(scope, minSegBins) {
        p <- partial(minSegBins, scope)
        bind_cols(
            tibble(rule=str_glue("geneMean OR partial; {scope}; seg >= {minSegBins}")),
            score(gDel | p, gAmp), added(p))
    }) |> list_rbind()
) |>
    mutate(across(c(precD, recD, F1), \(v) round(v, 3)))

cat("tumors:", nrow(tum), " clinical DEL:", sum(genes$tD), " at -1.5:",
    sum(genes$t15), "\n\n")
cat("DEL counts, then overall counts with AMP at the whole-gene rule\n")
cat("hit15: clinical -1.5 genes called DEL (not counted as TP or FP)\n")
cat("added*: calls made by the partial path only\n")
cat("addFPclinSegLow: added calls with no clinical call where the clinical\n")
cat("  segment file has a segment below -1 over the gene\n")
cat("addPartial: added calls where under all of the gene's bins are deleted\n\n")
print(rows, n=Inf)

band <- function(x) {
    case_when(is.na(x) ~ "no bins", x == 0 ~ "0", x < 1 ~ "0 - < 1",
              TRUE ~ "1")
}
cat("\nclinical calls by fraction of the gene deleted (segments below -1)\n")
genes |>
    mutate(clinical=case_when(tD ~ "DEL (-2)", t15 ~ "-1.5", TRUE ~ NA),
           fracDel=band(fracDel)) |>
    filter(!is.na(clinical)) |>
    count(clinical, fracDel) |>
    pivot_wider(names_from=fracDel, values_from=n, values_fill=0) |>
    print()

cat("\nclinical DEL missed by geneMean: why\n")
genes |>
    mutate(mC=g$mC, nMark=g$nMark, gv=gv) |>
    filter(tD, !gDel) |>
    mutate(reason=case_when(
        nb < 12 & ok(mC < -1) ~ "gene under 12 bins, lowest segment below -1",
        nb < 12 ~ "gene under 12 bins, lowest segment not below -1",
        ok(mC < -1) & ok(fracDel < 1) ~ "partial: lowest segment below -1, part of the gene",
        ok(mC < -1) ~ "lowest segment below -1, whole gene, test or mean fails",
        gv < -0.5 ~ "no segment below -1, gene mean -0.5 to -1",
        TRUE ~ "no segment below -1, gene mean above -0.5")) |>
    count(reason) |>
    print()
