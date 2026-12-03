#
# Offline gene-call scorer, second version: per-tumor counts of TP,
# FP, FN for every combination of settings, so that any resampling of
# the tumors can be scored afterwards without recomputing calls.
# Reads scorerFeatures.R output only.
#
# usage: Rscript scorerSweep2.R FEATDIR CLINDIR
#
# Settings
#   centering  current | binMedian | segMedian
#   unit       segLow    lowest segment over the gene (pipeline today)
#              segSide   lowest segment for DEL, highest for AMP
#              spanMean  mean of the bins in the gene span
#              spanMed   median of the bins in the gene span
#              exonMean  mean of the bins inside the exons
#   test       fdrBin    normal test, SD of single bins, BH FDR < 0.05
#              pBin      same test, p < 0.05, no FDR
#              none      cutoff only
#   minBins    fewest bins for a gene-level call (3, 5, 10, 20)
#   cA, cD     log2 cutoffs for AMP and DEL, 0.9 to 1.3
# A deletion takes priority over an amplification, as in getGeneCalls.
#
# Output: counts.rds, a list with
#   combos  tibble, one row per combination
#   tumors  tumor IDs
#   counts  integer array [combination, tumor, TPa FPa FNa TPd FPd FNd]
#

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly=TRUE)
featDir <- args[1]
clinDir <- args[2]

tum <- read_tsv(fs::path(featDir, "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical)) |>
    arrange(tumor)
segs <- read_tsv(fs::path(featDir, "segs.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, starts_with("off"), sdFixed), by="tumor")
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
genes <- read_tsv(fs::path(featDir, "genes.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, APID, starts_with("off"), sdFixed),
               by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    mutate(tA=!is.na(ALTERATION) & ALTERATION == 2,
           tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5,
           tIdx=match(tumor, tum$tumor))

sig <- function(test, p, f) {
    r <- switch(test, none=rep(TRUE, length(p)), pBin=p < 0.05, fdrBin=f < 0.05)
    !is.na(r) & r
}

cuts <- seq(0.9, 1.3, by=0.05)
cfg <- bind_rows(
    expand_grid(unit=c("segLow", "segSide"), test=c("fdrBin", "pBin", "none"),
                minBins=0L),
    expand_grid(unit=c("spanMean", "spanMed", "exonMean"),
                test=c("fdrBin", "pBin", "none"),
                minBins=c(3L, 5L, 10L, 20L))
)
centerings <- c("current", "binMedian", "segMedian")
combos <- expand_grid(centering=centerings, cfg, cD=cuts, cA=cuts) |>
    mutate(id=row_number())
nT <- nrow(tum)
counts <- array(0L, dim=c(nrow(combos), nT, 6),
                dimnames=list(NULL, NULL,
                              c("TPa", "FPa", "FNa", "TPd", "FPd", "FNd")))
perTumor <- function(x) tabulate(genes$tIdx[x], nbins=nT)

for(cen in centerings) {
    offCol <- str_c("off", str_to_upper(str_sub(cen, 1, 1)), str_sub(cen, 2))
    s <- segs |>
        mutate(m=seg.mean - .data[[offCol]], p=2*pnorm(-abs(m)/sdFixed)) |>
        group_by(tumor) |>
        mutate(f=p.adjust(p, "fdr")) |>
        ungroup() |>
        select(tumor, idx, m, p, f)
    gp <- function(v) {
        tibble(tumor=genes$tumor, v=v - genes[[offCol]]) |>
            mutate(p=2*pnorm(-abs(v)/genes$sdFixed)) |>
            group_by(tumor) |>
            mutate(f=p.adjust(p, "fdr")) |>
            ungroup() |>
            mutate(v=replace_na(v, 0))
    }
    g <- genes |>
        left_join(s |> rename(idxMin=idx, mMin=m, pMin=p, fMin=f),
                  by=c("tumor", "idxMin")) |>
        left_join(s |> rename(idxMax=idx, mMax=m, pMax=p, fMax=f),
                  by=c("tumor", "idxMax")) |>
        mutate(across(c(mMin, mMax), \(x) replace_na(x, 0)))
    stopifnot(identical(g$tumor, genes$tumor))
    gv <- list(spanMean=gp(genes$geneMean), spanMed=gp(genes$geneMedian),
               exonMean=gp(genes$exonMean))
    nb <- list(spanMean=replace_na(genes$nGeneBins, 0L),
               spanMed=replace_na(genes$nGeneBins, 0L),
               exonMean=replace_na(genes$nExonBins, 0L))
    for(i in seq_len(nrow(cfg))) {
        unit <- cfg$unit[i]
        test <- cfg$test[i]
        minBins <- cfg$minBins[i]
        if(unit %in% c("segLow", "segSide")) {
            vD <- g$mMin
            sD <- sig(test, g$pMin, g$fMin)
            vA <- if(unit == "segLow") g$mMin else g$mMax
            sA <- if(unit == "segLow") sD else sig(test, g$pMax, g$fMax)
        } else {
            vD <- gv[[unit]]$v
            sD <- sig(test, gv[[unit]]$p, gv[[unit]]$f) & nb[[unit]] >= minBins
            vA <- vD
            sA <- sD
        }
        for(cD in cuts) {
            del <- vD < -cD & sD
            dTP <- perTumor(del & genes$tD)
            dFP <- perTumor(del & !genes$tD & !genes$t15)
            dFN <- perTumor(genes$tD & !del)
            for(cA in cuts) {
                amp <- !del & vA > cA & sA
                id <- combos$id[combos$centering == cen & combos$unit == unit &
                                    combos$test == test &
                                    combos$minBins == minBins &
                                    abs(combos$cD - cD) < 1e-9 &
                                    abs(combos$cA - cA) < 1e-9]
                counts[id, , 1] <- perTumor(amp & genes$tA)
                counts[id, , 2] <- perTumor(amp & !genes$tA)
                counts[id, , 3] <- perTumor(genes$tA & !amp)
                counts[id, , 4] <- dTP
                counts[id, , 5] <- dFP
                counts[id, , 6] <- dFN
            }
        }
    }
    cat(cen, "done\n")
}

saveRDS(list(combos=combos, tumors=tum$tumor, counts=counts),
        fs::path(featDir, "counts.rds"))
cat("combinations:", nrow(combos), " tumors:", nT, "\n")
