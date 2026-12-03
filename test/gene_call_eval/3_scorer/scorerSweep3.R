#
# Refinement of the gene-level call: per-tumor counts of TP, FP, FN
# on a finer grid. Reads scorerFeatures.R output only.
#
# usage: Rscript scorerSweep3.R FEATDIR CLINDIR
#
# Gene value: mean of the bins in the gene span, minus the centering
# offset. Call: |value| past the cutoff and p below pThresh, where p is
# the normal test against the SD of single bins (no FDR).
#
# Settings
#   centering  current | binMedian | segMedian
#   minBins    fewest bins in the gene span for the gene-level call
#   fallback   for genes under minBins: none (no call) | seg (the
#              pipeline's call today: lowest segment, FDR < 0.05, same
#              cutoffs)
#   pThresh    0.05 | 0.01 | 0.001
#   cA, cD     log2 cutoffs for AMP and DEL
# The row with minBins = Inf, fallback = seg is the pipeline today at
# those cutoffs.
#
# Output: counts3.rds (combos, tumors, counts[combination, tumor, 6])
#

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly=TRUE)
featDir <- args[1]
clinDir <- args[2]
# SD of the gene-level test: sdFixed (bins of the pipeline baseline
# cluster) or sdFlat (bins about their segment levels)
sdCol <- if(length(args) > 2) args[3] else "sdFixed"

tum <- read_tsv(fs::path(featDir, "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical)) |>
    arrange(tumor)
segs <- read_tsv(fs::path(featDir, "segs.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, starts_with("off"), sdFixed), by="tumor")
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
genes <- read_tsv(fs::path(featDir, "genes.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, APID, starts_with("off"), sdFixed, sdFlat),
               by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    mutate(tA=!is.na(ALTERATION) & ALTERATION == 2,
           tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5,
           tIdx=match(tumor, tum$tumor),
           nb=replace_na(nGeneBins, 0L))

centerings <- c("current", "binMedian", "segMedian")
cutsA <- seq(0.95, 1.25, by=0.05)
cutsD <- seq(1.00, 1.35, by=0.05)
cfg <- bind_rows(
    expand_grid(minBins=c(5, 6, 8, 10, 12, 15, 20),
                fallback=c("none", "seg"), pThresh=c(0.05, 0.01, 0.001)),
    tibble(minBins=Inf, fallback="seg", pThresh=0.05)
)
combos <- expand_grid(centering=centerings, cfg, cD=cutsD, cA=cutsA) |>
    mutate(id=row_number())
nT <- nrow(tum)
counts <- array(0L, dim=c(nrow(combos), nT, 6),
                dimnames=list(NULL, NULL,
                              c("TPa", "FPa", "FNa", "TPd", "FPd", "FNd")))
perTumor <- function(x) tabulate(genes$tIdx[x], nbins=nT)
ok <- function(x) !is.na(x) & x

for(cen in centerings) {
    offCol <- str_c("off", str_to_upper(str_sub(cen, 1, 1)), str_sub(cen, 2))
    s <- segs |>
        mutate(m=seg.mean - .data[[offCol]], p=2*pnorm(-abs(m)/sdFixed)) |>
        group_by(tumor) |>
        mutate(f=p.adjust(p, "fdr")) |>
        ungroup() |>
        select(tumor, idxMin=idx, mMin=m, fMin=f)
    g <- genes |> left_join(s, by=c("tumor", "idxMin"))
    stopifnot(identical(g$tumor, genes$tumor))
    segV <- replace_na(g$mMin, 0)
    segSig <- ok(g$fMin < 0.05)
    gv <- replace_na(genes$geneMean - genes[[offCol]], 0)
    gp <- 2*pnorm(-abs(gv)/genes[[sdCol]])
    for(i in seq_len(nrow(cfg))) {
        big <- genes$nb >= cfg$minBins[i]
        gSig <- big & ok(gp < cfg$pThresh[i])
        useSeg <- !big & cfg$fallback[i] == "seg"
        ids <- combos |>
            filter(centering == cen, minBins == cfg$minBins[i],
                   fallback == cfg$fallback[i], pThresh == cfg$pThresh[i])
        for(cD in cutsD) {
            del <- (gSig & gv < -cD) | (useSeg & segSig & segV < -cD)
            dTP <- perTumor(del & genes$tD)
            dFP <- perTumor(del & !genes$tD & !genes$t15)
            dFN <- perTumor(genes$tD & !del)
            for(cA in cutsA) {
                amp <- !del & ((gSig & gv > cA) | (useSeg & segSig & segV > cA))
                id <- ids$id[abs(ids$cD - cD) < 1e-9 & abs(ids$cA - cA) < 1e-9]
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

# how many scored genes fall under each minimum, and how many clinical
# calls are on them
cat("\ngenes (per tumor rows) and clinical calls under each minimum:\n")
map(c(5, 6, 8, 10, 12, 15, 20), \(mb) {
    tibble(minBins=mb, geneShare=round(mean(genes$nb < mb), 3),
           clinCalls=sum((genes$tA | genes$tD) & genes$nb < mb),
           clinShare=round(clinCalls/sum(genes$tA | genes$tD), 3))
}) |> list_rbind() |> print()

saveRDS(list(combos=combos, tumors=tum$tumor, counts=counts),
        fs::path(featDir, str_c("counts3", if(sdCol == "sdFixed") "" else str_c("_", sdCol), ".rds")))
cat("combinations:", nrow(combos), " tumors:", nT, "\n")
