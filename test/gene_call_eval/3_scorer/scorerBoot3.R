#
# Refinement report from the per-tumor counts of scorerSweep3.R.
# Read only; scratch analysis.
#
# usage: Rscript scorerBoot3.R FEATDIR
#
# For each setting in turn (centering, minimum bins, fallback, p
# threshold): over 500 random halves, the best combination within each
# level is chosen on one half and scored on the other. The levels are
# then compared on the unseen halves, paired by split.
#

suppressPackageStartupMessages(library(tidyverse))
options(width=250)

bargs <- commandArgs(trailingOnly=TRUE)
featDir <- bargs[1]
countsFile <- if(length(bargs) > 1) bargs[2] else "counts3.rds"
x <- readRDS(fs::path(featDir, countsFile))
combos <- x$combos
nT <- length(x$tumors)
M <- map(1:6, \(k) x$counts[, , k] * 1.0)
near <- function(a, b) abs(a - b) < 1e-9

totals <- function(W) {
    r <- map(M, \(m) m %*% W)
    TP <- r[[1]] + r[[4]]
    FP <- r[[2]] + r[[5]]
    FN <- r[[3]] + r[[6]]
    list(TP=TP, FP=FP, FN=FN, F1=2*TP/(2*TP + FP + FN),
         TPa=r[[1]], FPa=r[[2]], FNa=r[[3]], TPd=r[[4]], FPd=r[[5]], FNd=r[[6]])
}
baseId <- combos |>
    filter(centering == "current", is.infinite(minBins), near(cA, 1),
           near(cD, 1)) |>
    pull(id)
gene <- combos |> filter(is.finite(minBins))

all <- totals(matrix(1, nT, 1))
tab <- combos |>
    mutate(TP=all$TP[, 1], FP=all$FP[, 1], FN=all$FN[, 1],
           F1=round(all$F1[, 1], 3),
           TPa=all$TPa[, 1], FPa=all$FPa[, 1], TPd=all$TPd[, 1],
           FPd=all$FPd[, 1])
cat("## All", nT, "tumors: pipeline today\n")
tab |> filter(id == baseId) |> print()

cat("\n## All tumors: top 15 by F1\n")
tab |> filter(is.finite(minBins)) |> slice_max(F1, n=15, with_ties=FALSE) |>
    print()

cat("\n## All tumors: F1 by minimum bins and fallback\n")
cat("(current centering, p 0.05, cA 1.05, cD 1.15)\n")
tab |> filter(centering == "current", near(pThresh, 0.05), near(cA, 1.05),
              near(cD, 1.15), is.finite(minBins)) |>
    select(minBins, fallback, TP, FP, FN, F1) |>
    pivot_wider(names_from=fallback, values_from=c(TP, FP, FN, F1)) |>
    print()

cat("\n## All tumors: by cutoffs (current centering, min 10, fallback seg, p 0.05): F1\n")
tab |> filter(centering == "current", near(pThresh, 0.05), minBins == 10,
              fallback == "seg") |>
    select(cD, cA, F1) |>
    pivot_wider(names_from=cA, values_from=F1, names_prefix="cA_") |> print()
cat("TP / FP for the same grid\n")
tab |> filter(centering == "current", near(pThresh, 0.05), minBins == 10,
              fallback == "seg") |>
    mutate(v=str_c(TP, "/", FP)) |>
    select(cD, cA, v) |>
    pivot_wider(names_from=cA, values_from=v, names_prefix="cA_") |> print()

#
# repeated halves
#
set.seed(20261204)
R <- 500
Wtune <- replicate(R, {
    w <- numeric(nT)
    w[sample(nT, nT %/% 2)] <- 1
    w
})
tu <- totals(Wtune)
te <- totals(1 - Wtune)

# best combination on the tuning half within a set of ids; its F1, TP
# and FP on the other half
bestWithin <- function(ids) {
    pick <- ids[apply(tu$F1[ids, , drop=FALSE], 2, which.max)]
    idx <- cbind(pick, seq_len(R))
    tibble(split=seq_len(R), id=pick, F1=te$F1[idx], TP=te$TP[idx],
           FP=te$FP[idx])
}
compare <- function(col, ref) {
    lv <- sort(unique(gene[[col]]))
    r <- map(lv, \(l) bestWithin(gene$id[gene[[col]] == l]) |>
                 mutate(level=as.character(l))) |> list_rbind()
    refD <- r |> filter(level == as.character(ref)) |>
        select(split, refF1=F1, refTP=TP, refFP=FP)
    cat("\n## ", col, ": best within each level, unseen half; differences from ",
        ref, "\n", sep="")
    r |> left_join(refD, by="split") |>
        group_by(level) |>
        summarize(medF1=median(F1), medTP=median(TP), medFP=median(FP),
                  dF1=median(F1 - refF1),
                  dF1lo=quantile(F1 - refF1, .025),
                  dF1hi=quantile(F1 - refF1, .975),
                  better=mean(F1 > refF1), .groups="drop") |>
        mutate(across(where(is.double), \(v) round(v, 3))) |>
        print()
}
compare("centering", "current")
compare("minBins", 10)
compare("fallback", "none")
compare("pThresh", 0.05)

cat("\n## Overall choice on the tuning half (best F1), unseen half against pipeline today\n")
b <- bestWithin(gene$id)
tibble(dF1=b$F1 - te$F1[baseId, ], dTP=b$TP - te$TP[baseId, ],
       dFP=b$FP - te$FP[baseId, ]) |>
    summarize(across(everything(),
                     list(med=median, lo=\(v) quantile(v, .025),
                          hi=\(v) quantile(v, .975))),
              F1better=mean(dF1 > 0), FPnotHigher=mean(dFP <= 0)) |>
    mutate(across(where(is.double), \(v) round(v, 3))) |>
    print()
cat("\n## How often each value was chosen\n")
ch <- b |> left_join(combos, by="id")
for(col in c("centering", "minBins", "fallback", "pThresh", "cA", "cD")) {
    ch |> count(.data[[col]]) |> mutate(share=round(n/R, 3)) |> print()
}

saveRDS(tab, fs::path(featDir, str_c("allTumors_", countsFile)))
