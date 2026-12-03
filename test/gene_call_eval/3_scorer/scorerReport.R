#
# Report of the settings sweep: baseline, each change alone, and the
# best settings for two targets, chosen on the tuning half and
# reported on the held-out half. Read only; scratch analysis.
#
# usage: Rscript scorerReport.R FEATDIR
#

suppressPackageStartupMessages(library(tidyverse))
options(width=250)

featDir <- commandArgs(trailingOnly=TRUE)[1]
res <- read_tsv(fs::path(featDir, "sweep.tsv"), show_col_types=FALSE) |>
    mutate(TP=TPa + TPd, FP=FPa + FPd, FN=FNa + FNd,
           F1=2*TP/(2*TP + FP + FN))
key <- c("centering", "unit", "test", "minBins", "cA", "cD")
near <- function(a, b) abs(a - b) < 1e-9

show <- function(d) {
    d |>
        mutate(F1=round(F1, 3),
               recall=round(TP/(TP + FN), 3),
               precision=round(TP/(TP + FP), 3)) |>
        select(all_of(key), set, TPa, FPa, FNa, TPd, FPd, FNd, TP, FP, FN,
               recall, precision, F1)
}
both <- function(k) {
    res |> semi_join(k, by=key) |> arrange(desc(set)) |> show()
}

base <- res |>
    filter(centering == "current", unit == "segLow", test == "fdrBin",
           near(cA, 1), near(cD, 1))
cat("## Baseline: pipeline today\n")
base |> arrange(desc(set)) |> show() |> print()

cat("\n## Each change alone, cutoffs at 1 (both halves)\n")
alone <- bind_rows(
    res |> filter(unit == "segLow", test == "fdrBin") |>
        mutate(change=str_c("centering ", centering)),
    res |> filter(centering == "current", test == "fdrBin",
                  minBins %in% c(0, 5)) |>
        mutate(change=str_c("unit ", unit)),
    res |> filter(centering == "current", unit == "segLow") |>
        mutate(change=str_c("test ", test))
) |>
    filter(near(cA, 1), near(cD, 1)) |>
    distinct(change, set, .keep_all=TRUE)
alone |>
    mutate(F1=round(F1, 3)) |>
    select(change, set, TP, FP, FN, F1) |>
    pivot_wider(names_from=set, values_from=c(TP, FP, FN, F1)) |>
    print(n=Inf)

cat("\n## Cutoff alone (symmetric), pipeline otherwise as today\n")
res |>
    filter(centering == "current", unit == "segLow", test == "fdrBin",
           near(cA, cD)) |>
    mutate(F1=round(F1, 3)) |>
    select(cut=cA, set, TP, FP, FN, F1) |>
    pivot_wider(names_from=set, values_from=c(TP, FP, FN, F1)) |>
    print(n=Inf)

usable <- res |> filter(centering != "clinical")
tune <- usable |> filter(set == "tune")
baseTuneFP <- base |> filter(set == "tune") |> pull(FP)
baseTestFP <- base |> filter(set == "test") |> pull(FP)

cat("\n## Target 1: best F1 on the tuning half; shown on both halves\n")
t1 <- tune |> slice_max(F1, n=1, with_ties=FALSE)
both(t1) |> print()

cat("\n## Target 1 per unit (best F1 on tuning), held-out half\n")
t1u <- tune |> group_by(unit) |> slice_max(F1, n=1, with_ties=FALSE) |> ungroup()
res |> filter(set == "test") |> semi_join(t1u, by=key) |> show() |> print()

cat("\n## Target 1 with one cutoff for both types (cA = cD)\n")
t1s <- tune |> filter(near(cA, cD)) |> slice_max(F1, n=1, with_ties=FALSE)
both(t1s) |> print()

cat("\n## Target 2: most TP on tuning with FP no higher than baseline (",
    baseTuneFP, "); both halves; baseline FP on held-out is ", baseTestFP,
    "\n", sep="")
t2 <- tune |> filter(FP <= baseTuneFP) |>
    arrange(desc(TP), FP) |> slice(1)
both(t2) |> print()

cat("\n## Target 2 per unit, held-out half\n")
t2u <- tune |> filter(FP <= baseTuneFP) |>
    group_by(unit) |> arrange(desc(TP), FP) |> slice(1) |> ungroup()
res |> filter(set == "test") |> semi_join(t2u, by=key) |> show() |> print()

cat("\n## Stability: top 10 by F1 on tuning, with held-out F1\n")
tune |>
    slice_max(F1, n=10, with_ties=FALSE) |>
    select(all_of(key), tuneF1=F1, tuneTP=TP, tuneFP=FP) |>
    left_join(res |> filter(set == "test") |>
                  select(all_of(key), testF1=F1, testTP=TP, testFP=FP),
              by=key) |>
    mutate(across(c(tuneF1, testF1), \(x) round(x, 3))) |>
    print()

cat("\n## Ceiling check: same sweep with the clinical zero, best F1 on tuning\n")
tc <- res |> filter(centering == "clinical", set == "tune") |>
    slice_max(F1, n=1, with_ties=FALSE)
both(tc) |> print()

cat("\n## Best F1 on tuning for each centering, held-out half\n")
tcen <- res |> filter(set == "tune") |>
    group_by(centering) |> slice_max(F1, n=1, with_ties=FALSE) |> ungroup()
res |> filter(set == "test") |> semi_join(tcen, by=key) |> show() |> print()
