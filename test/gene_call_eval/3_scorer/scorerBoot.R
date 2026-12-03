#
# Error bars for the settings sweep, from the per-tumor counts of
# scorerSweep2.R. Read only; scratch analysis.
#
# usage: Rscript scorerBoot.R FEATDIR
#
# 1. All tumors: baseline and the best settings.
# 2. Repeated random halves (500): settings are chosen on one half and
#    scored on the other, for two targets. Shows how much is gained on
#    tumors not used for the choice, and which settings get chosen.
# 3. Bootstrap of the tumors (2000) for fixed settings against the
#    pipeline today: paired differences with 95% intervals.
#

suppressPackageStartupMessages(library(tidyverse))
options(width=250)

featDir <- commandArgs(trailingOnly=TRUE)[1]
x <- readRDS(fs::path(featDir, "counts.rds"))
combos <- x$combos
nT <- length(x$tumors)
M <- map(1:6, \(k) x$counts[, , k] * 1.0)
near <- function(a, b) abs(a - b) < 1e-9

totals <- function(W) {
    r <- map(M, \(m) m %*% W)
    TP <- r[[1]] + r[[4]]
    FP <- r[[2]] + r[[5]]
    FN <- r[[3]] + r[[6]]
    list(TP=TP, FP=FP, FN=FN, F1=2*TP/(2*TP + FP + FN))
}

baseId <- combos |>
    filter(centering == "current", unit == "segLow", test == "fdrBin",
           near(cA, 1), near(cD, 1)) |>
    pull(id)

#
# 1. all tumors
#
all <- totals(matrix(1, nT, 1))
tab <- combos |>
    mutate(TP=all$TP[, 1], FP=all$FP[, 1], FN=all$FN[, 1],
           F1=round(all$F1[, 1], 3))
cat("## All", nT, "tumors: pipeline today\n")
tab |> filter(id == baseId) |> print()
cat("\n## All tumors: best F1 per unit\n")
tab |> group_by(unit) |> slice_max(F1, n=1, with_ties=FALSE) |>
    ungroup() |> arrange(desc(F1)) |> print()
cat("\n## All tumors: gene-level units, pBin, cA 1.05, cD 1.25, current centering\n")
tab |> filter(centering == "current", test == "pBin", near(cA, 1.05),
              near(cD, 1.25), minBins > 0) |>
    select(unit, minBins, TP, FP, FN, F1) |> print(n=Inf)
cat("\n## All tumors: spanMean, minBins 5, cA 1.05, cD 1.25, by centering and test\n")
tab |> filter(unit == "spanMean", minBins == 5, near(cA, 1.05), near(cD, 1.25)) |>
    select(centering, test, TP, FP, FN, F1) |> print(n=Inf)

#
# 2. repeated halves
#
set.seed(20261202)
R <- 500
Wtune <- replicate(R, {
    w <- numeric(nT)
    w[sample(nT, nT %/% 2)] <- 1
    w
})
tu <- totals(Wtune)
te <- totals(1 - Wtune)

pick1 <- apply(tu$F1, 2, which.max)
pick2 <- map_int(seq_len(R), \(r) {
    ok <- tu$FP[, r] <= tu$FP[baseId, r]
    cand <- which(ok)
    cand[order(-tu$TP[cand, r], tu$FP[cand, r])[1]]
})
splitTab <- function(pick) {
    idx <- cbind(pick, seq_len(R))
    tibble(
        dF1=te$F1[idx] - te$F1[baseId, ],
        dTP=te$TP[idx] - te$TP[baseId, ],
        dFP=te$FP[idx] - te$FP[baseId, ],
        id=pick)
}
sumSplit <- function(d, name) {
    q <- function(v) str_glue("{round(median(v), 3)} [{round(quantile(v, .025), 3)}, {round(quantile(v, .975), 3)}]")
    tibble(target=name, dF1=q(d$dF1), dTP=q(d$dTP), dFP=q(d$dFP),
           F1better=mean(d$dF1 > 0), FPnotHigher=mean(d$dFP <= 0))
}
s1 <- splitTab(pick1)
s2 <- splitTab(pick2)
cat("\n## Repeated halves (", R, "): held-out half, chosen settings minus pipeline today\n", sep="")
cat("median [2.5%, 97.5%] over the splits\n")
bind_rows(sumSplit(s1, "1 best F1"),
          sumSplit(s2, "2 most TP, FP capped")) |> print()

chosen <- function(d, name) {
    cat("\n## What was chosen,", name, "\n")
    dd <- d |> left_join(combos, by="id")
    dd |> count(unit, test, sort=TRUE) |> mutate(share=round(n/R, 3)) |>
        head(8) |> print()
    dd |> count(centering) |> mutate(share=round(n/R, 3)) |> print()
    dd |> filter(minBins > 0) |> count(minBins) |> print()
    dd |> summarize(medCA=median(cA), medCD=median(cD),
                    cA_q25=quantile(cA, .25), cA_q75=quantile(cA, .75),
                    cD_q25=quantile(cD, .25), cD_q75=quantile(cD, .75)) |>
        print()
}
chosen(s1, "target 1")
chosen(s2, "target 2")

#
# 3. bootstrap of fixed settings
#
fixed <- tribble(
    ~label, ~centering, ~unit, ~test, ~minBins, ~cA, ~cD,
    "bin median centering only", "binMedian", "segLow", "fdrBin", 0, 1, 1,
    "seg median centering only", "segMedian", "segLow", "fdrBin", 0, 1, 1,
    "highest segment for AMP only", "current", "segSide", "fdrBin", 0, 1, 1,
    "p < 0.05 without FDR only", "current", "segLow", "pBin", 0, 1, 1,
    "cutoffs 1.05/1.25 only", "current", "segLow", "fdrBin", 0, 1.05, 1.25,
    "gene span mean, pBin, min 5, 1/1", "current", "spanMean", "pBin", 5, 1, 1,
    "gene span mean, pBin, min 5, 1.05/1.25", "current", "spanMean", "pBin", 5, 1.05, 1.25,
    "same, min 3", "current", "spanMean", "pBin", 3, 1.05, 1.25,
    "same, min 10", "current", "spanMean", "pBin", 10, 1.05, 1.25,
    "same, min 20", "current", "spanMean", "pBin", 20, 1.05, 1.25,
    "same, min 5, no test", "current", "spanMean", "none", 5, 1.05, 1.25,
    "same, min 5, FDR test", "current", "spanMean", "fdrBin", 5, 1.05, 1.25,
    "same, min 5, bin median centering", "binMedian", "spanMean", "pBin", 5, 1.05, 1.25,
    "gene span median, pBin, min 5, 1.05/1.25", "current", "spanMed", "pBin", 5, 1.05, 1.25,
    "exon mean, pBin, min 5, 1.05/1.25", "current", "exonMean", "pBin", 5, 1.05, 1.25
) |>
    mutate(id=pmap_int(list(centering, unit, test, minBins, cA, cD),
                       \(ce, u, t, mb, a, d) {
        combos$id[combos$centering == ce & combos$unit == u &
                      combos$test == t & combos$minBins == mb &
                      near(combos$cA, a) & near(combos$cD, d)]
    }))

set.seed(20261203)
B <- 2000
ids <- c(baseId, fixed$id)
Wb <- rmultinom(B, nT, rep(1/nT, nT))
Msub <- map(M, \(m) m[ids, , drop=FALSE])
rb <- map(Msub, \(m) m %*% Wb)
TPb <- rb[[1]] + rb[[4]]
FPb <- rb[[2]] + rb[[5]]
FNb <- rb[[3]] + rb[[6]]
F1b <- 2*TPb/(2*TPb + FPb + FNb)
ci <- function(v) str_glue("[{round(quantile(v, .025), 3)}, {round(quantile(v, .975), 3)}]")
cat("\n## Bootstrap (", B, "): pipeline today, F1 ", round(all$F1[baseId, 1], 3),
    " ", ci(F1b[1, ]), "\n", sep="")
cat("\n## Fixed settings minus pipeline today, all tumors, 95% interval\n")
fixed |>
    mutate(
        TP=all$TP[id, 1], FP=all$FP[id, 1], F1=round(all$F1[id, 1], 3),
        dTP=TP - all$TP[baseId, 1], dFP=FP - all$FP[baseId, 1],
        dF1=round(F1 - all$F1[baseId, 1], 3),
        dF1ci=map_chr(seq_along(id), \(i) ci(F1b[i + 1, ] - F1b[1, ])),
        dTPci=map_chr(seq_along(id), \(i) ci(TPb[i + 1, ] - TPb[1, ])),
        dFPci=map_chr(seq_along(id), \(i) ci(FPb[i + 1, ] - FPb[1, ]))) |>
    select(label, TP, FP, F1, dTP, dTPci, dFP, dFPci, dF1, dF1ci) |>
    print(n=Inf)
