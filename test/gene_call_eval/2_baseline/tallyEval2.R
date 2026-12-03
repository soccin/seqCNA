#
# Summaries of baselineEval2.R output. Read only; scratch analysis.
#
# usage: Rscript tallyEval2.R DIR [EXCLUDE_NORMAL_REGEX]
#

suppressPackageStartupMessages(library(tidyverse))
options(width=250)

args <- commandArgs(trailingOnly=TRUE)
dir <- args[1]
exclude <- if(length(args) > 1) args[2] else "^$"

readAll <- function(prefix) {
    fs::dir_ls(dir, regexp=str_glue("/{prefix}(\\.\\d+)?\\.tsv$")) |>
        map(\(f) read_tsv(f, show_col_types=FALSE)) |>
        list_rbind()
}
info <- readAll("pairInfo") |> filter(!str_detect(normal, exclude))
meth <- readAll("pairMethods") |> filter(!str_detect(normal, exclude))

methodOrder <- c("current", "ruleAuto", "rule08", "none", "binMedian",
                 "segMedian", "bigCluster04", "bigCluster08", "kdeMode03",
                 "kdeMode05", "kdeMode08", "kdeMode12", "kdeRefined05",
                 "windowMode")
meth <- meth |> mutate(method=fct_relevel(method, methodOrder))

cat("pairs:", nrow(info), " tumors:", n_distinct(info$tumor),
    " normals:", n_distinct(info$normal), "\n")

errTab <- function(d, col) {
    d |>
        group_by(method) |>
        summarize(
            n=n(),
            median=median({{col}}, na.rm=TRUE),
            mad=mad({{col}}, na.rm=TRUE),
            rmse=sqrt(mean({{col}}^2, na.rm=TRUE)),
            gt0.05=mean(abs({{col}}) > 0.05, na.rm=TRUE),
            gt0.10=mean(abs({{col}}) > 0.10, na.rm=TRUE),
            gt0.20=mean(abs({{col}}) > 0.20, na.rm=TRUE),
            .groups="drop") |>
        mutate(across(where(is.double), \(x) round(x, 3)))
}

cat("\n## Error against the consensus bulk region, all pairs\n")
errTab(meth, errCons) |> print(n=Inf)
cat("\n## Error against the consensus bulk region, best pairs only\n")
errTab(meth |> filter(isRef), errCons) |> print(n=Inf)
cat("\n## Error against the bulk region of the best pair, other pairs\n")
errTab(meth |> filter(!isRef), errRef) |> print(n=Inf)

cat("\n## Best pairs: support of the current baseline\n")
cur <- meth |> filter(isRef, method == "current") |>
    left_join(info |> select(pair, supportMax, ksupportMax, baseFracAuto,
                             runnerUpRatio, sdFlat, kPeak), by="pair")
cur |>
    summarize(n=n(),
              relK_lt0.5=sum(relKSupport < 0.5),
              relK_lt0.25=sum(relKSupport < 0.25),
              rel_lt0.5=sum(relSupport < 0.5),
              absErr_gt0.05=sum(abs(errCons) > 0.05),
              absErr_gt0.10=sum(abs(errCons) > 0.10),
              absErr_gt0.20=sum(abs(errCons) > 0.20),
              errPos_gt0.10=sum(-errCons > 0.10),
              errNeg_gt0.10=sum(errCons > 0.10)) |>
    print()

cat("\n## Best pairs, current rule: error by relative kernel support\n")
cur |>
    mutate(relK=cut(relKSupport, c(-Inf, 0.1, 0.25, 0.5, 0.75, 0.9, Inf))) |>
    group_by(relK) |>
    summarize(n=n(), medAbsErr=median(abs(errCons)),
              q90AbsErr=quantile(abs(errCons), 0.9),
              gt0.10=sum(abs(errCons) > 0.10), .groups="drop") |>
    mutate(across(where(is.double), \(x) round(x, 3))) |>
    print()

cat("\n## Best pairs, current rule: QC measures as detectors of |error| > 0.10\n")
detect <- function(flag, name) {
    isBad <- abs(cur$errCons) > 0.10
    tibble(measure=name, flagged=sum(flag), nBad=sum(isBad),
           badFlagged=sum(flag & isBad), goodFlagged=sum(flag & !isBad))
}
bind_rows(
    detect(cur$relKSupport < 0.5, "relKSupport < 0.5"),
    detect(cur$relKSupport < 0.75, "relKSupport < 0.75"),
    detect(cur$relSupport < 0.5, "relSupport < 0.5"),
    detect(cur$ksupport < 0.25, "ksupport < 0.25"),
    detect(cur$baseFracAuto < 0.10, "baseFracAuto < 0.10"),
    detect(cur$runnerUpRatio < 1.5, "runnerUpRatio < 1.5"),
    detect(abs(cur$kPeak) > 0.10, "|kPeak| > 0.10")
) |> print()

cat("\n## Best pairs: how dominant is the bulk (supportMax, window 0.10)\n")
info |> filter(isRef) |>
    summarize(n=n(), q05=quantile(supportMax, .05), q25=quantile(supportMax, .25),
              median=median(supportMax), q75=quantile(supportMax, .75),
              lt0.5=sum(supportMax < 0.5), lt0.33=sum(supportMax < 0.33),
              medSdFlat=median(sdFlat)) |>
    mutate(across(where(is.double), \(x) round(x, 3))) |>
    print()

cat("\n## Spread of each rule across the normals of a tumor\n")
cat("(error against the consensus region; sd within tumor, then summarized)\n")
meth |>
    group_by(tumor, method) |>
    summarize(sdT=sd(errCons), rangeT=max(errCons) - min(errCons),
              .groups="drop") |>
    group_by(method) |>
    summarize(medianSd=median(sdT, na.rm=TRUE),
              q90Sd=quantile(sdT, 0.9, na.rm=TRUE),
              medianRange=median(rangeT, na.rm=TRUE),
              q90Range=quantile(rangeT, 0.9, na.rm=TRUE), .groups="drop") |>
    mutate(across(where(is.double), \(x) round(x, 3))) |>
    print(n=Inf)
