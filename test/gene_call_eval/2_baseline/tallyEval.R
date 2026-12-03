#
# Summaries of baselineEval.R output. Read only; scratch analysis.
#
# usage: Rscript tallyEval.R DIR [GOOD_FACTOR]
#   a normal is "good" for a tumor when its sdFlat is within
#   GOOD_FACTOR (default 1.25) of the lowest sdFlat for that tumor
#

suppressPackageStartupMessages(library(tidyverse))
options(width=250)

args <- commandArgs(trailingOnly=TRUE)
dir <- args[1]
goodFactor <- if(length(args) > 1) as.numeric(args[2]) else 1.25

info <- read_tsv(fs::path(dir, "pairInfo.tsv"), show_col_types=FALSE)
meth <- read_tsv(fs::path(dir, "pairMethods.tsv"), show_col_types=FALSE)

shortId <- function(x) str_remove(x, "^s_C_") |> str_remove("_[TNP]\\d+_d.*$")

info <- info |>
    group_by(tumor) |>
    mutate(good=sdFlat <= goodFactor*min(sdFlat), isRef=pair == refPair) |>
    ungroup()

methodOrder <- c("current", "ruleAuto", "rule08", "none", "binMedian",
                 "segMedian", "bigCluster04", "bigCluster08", "kdeMode03",
                 "kdeMode05", "kdeMode08", "windowMode")
meth <- meth |>
    mutate(method=fct_relevel(method, methodOrder)) |>
    left_join(info |> select(pair, good, isRef, sdFlat), by="pair")

cat("\n## Noise (sdFlat) per tumor: best, median, worst; number of good normals\n")
info |>
    group_by(tumor=shortId(tumor)) |>
    summarize(n=n(), best=min(sdFlat), median=median(sdFlat),
              worst=max(sdFlat), nGood=sum(good), .groups="drop") |>
    mutate(across(where(is.double), \(x) round(x, 3))) |>
    print()

cat("\n## Best pairs: offset of each rule from the current baseline\n")
meth |>
    filter(isRef) |>
    transmute(tumor=shortId(tumor), method, offset=round(offset, 3)) |>
    pivot_wider(names_from=tumor, values_from=offset) |>
    print(n=Inf)

cat("\n## Best pairs: support (share of autosomes within 0.10 of the baseline)\n")
meth |>
    filter(isRef) |>
    transmute(tumor=shortId(tumor), method, support=round(support, 3)) |>
    pivot_wider(names_from=tumor, values_from=support) |>
    print(n=Inf)
info |>
    filter(isRef) |>
    transmute(tumor=shortId(tumor), supportMax=round(supportMax, 3),
              sdFlat=round(sdFlat, 3)) |>
    print()

cat("\n## All pairs: relative support (support / best achievable) per rule\n")
relTab <- function(d) {
    d |>
        group_by(method) |>
        summarize(n=n(), median=median(relSupport),
                  q10=quantile(relSupport, 0.10),
                  lt0.9=sum(relSupport < 0.9), lt0.5=sum(relSupport < 0.5),
                  lt0.25=sum(relSupport < 0.25), .groups="drop") |>
        mutate(across(where(is.double), \(x) round(x, 3)))
}
cat("all normals\n")
relTab(meth) |> print(n=Inf)
cat("good normals\n")
relTab(meth |> filter(good)) |> print(n=Inf)

#
# Agreement across normals. beta is the baseline of a rule for one
# pair, on the scale of the best pair of the same tumor. One tumor has
# one true baseline, so beta should not depend on the normal.
#
stab <- function(d) {
    d |>
        group_by(tumor=shortId(tumor), method) |>
        summarize(n=n(), loc=median(beta), madSd=mad(beta),
                  lo=min(beta), hi=max(beta),
                  off05=sum(abs(beta - median(beta)) > 0.05),
                  off10=sum(abs(beta - median(beta)) > 0.10),
                  .groups="drop")
}
stabAll <- stab(meth)
stabGood <- stab(meth |> filter(good))

cat("\n## Location (median beta) per tumor and rule, good normals\n")
stabGood |>
    transmute(tumor, method, loc=round(loc, 3)) |>
    pivot_wider(names_from=tumor, values_from=loc) |>
    print(n=Inf)

cat("\n## Spread (max - min of beta) per tumor and rule, good normals\n")
stabGood |>
    transmute(tumor, method, range=round(hi - lo, 3)) |>
    pivot_wider(names_from=tumor, values_from=range) |>
    print(n=Inf)

cat("\n## Spread (MAD sd of beta) per tumor and rule, all normals\n")
stabAll |>
    transmute(tumor, method, madSd=round(madSd, 3)) |>
    pivot_wider(names_from=tumor, values_from=madSd) |>
    print(n=Inf)

pooled <- function(s) {
    s |>
        group_by(method) |>
        summarize(pairs=sum(n), meanMadSd=mean(madSd),
                  meanRange=mean(hi - lo), maxRange=max(hi - lo),
                  off05=sum(off05), off10=sum(off10), .groups="drop") |>
        mutate(across(where(is.double), \(x) round(x, 3)))
}
cat("\n## Pooled over tumors, good normals\n")
pooled(stabGood) |> print(n=Inf)
cat("\n## Pooled over tumors, all normals\n")
pooled(stabAll) |> print(n=Inf)

cat("\n## Check of D: bin-level vs segment-level estimate\n")
info |>
    summarize(n=n(), medAbsDiff=median(abs(D - DSeg)),
              maxAbsDiff=max(abs(D - DSeg)),
              medAbsDiffGood=median(abs(D - DSeg)[good]),
              maxAbsDiffGood=max(abs(D - DSeg)[good])) |>
    print()
