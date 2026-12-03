#
# Totals of TP, FP, FN per baseline rule against the clinical calls,
# and the distance of each rule's zero from the clinical zero.
# Read only; scratch analysis.
#
# usage: Rscript tallyClinical.R DIR
#
# Truth: clinical ALTERATION 2 is AMP, -2 is DEL. Clinical -1.5 is
# neither: a seqCNA DEL call there is counted apart ("del15") and is
# not a false positive; no call there is not a false negative.
# Only tumors with a clinical segment profile are scored.
#

suppressPackageStartupMessages(library(tidyverse))
options(width=250)

targs <- commandArgs(trailingOnly=TRUE)
dir <- targs[1]
cdir <- if(length(targs) > 1) targs[2] else dir
offs <- read_tsv(fs::path(dir, "clinOffsets.tsv"), show_col_types=FALSE)
calls <- read_tsv(fs::path(dir, "clinGeneCalls.tsv"), show_col_types=FALSE)
tumors <- read_tsv(fs::path(cdir, "runTumors.tsv"), show_col_types=FALSE)

scored <- tumors |> filter(hasSeg) |> pull(tumor)
cat("tumors scored:", length(scored), "\n")

methodOrder <- c("current", "binMedian", "segMedian", "bigCluster04",
                 "kdeMode05", "kdeMode08", "kdeMode12", "kdeMode20",
                 "windowMode", "clinical")

scoredGenes <- read_tsv(fs::path(cdir, "geneMap.tsv"), show_col_types=FALSE) |>
    filter(status %in% c("ok", "renamed")) |>
    pull(clinGene)
cat("genes scored:", length(scoredGenes), "\n")
d <- calls |>
    filter(gene %in% scoredGenes) |>
    filter(tumor %in% scored) |>
    mutate(
        method=fct_relevel(method, methodOrder),
        pred=case_when(call & seg.mean > 0 ~ "AMP",
                       call & seg.mean < 0 ~ "DEL",
                       TRUE ~ "none"),
        truth=case_when(ALTERATION == 2 ~ "AMP",
                        ALTERATION == -2 ~ "DEL",
                        ALTERATION == -1.5 ~ "del15",
                        TRUE ~ "none"))

score <- function(d, type) {
    d |>
        group_by(method) |>
        summarize(
            TP=sum(pred == type & truth == type),
            FN=sum(truth == type & pred != type),
            FP=sum(pred == type & truth != type &
                       !(type == "DEL" & truth == "del15")),
            .groups="drop") |>
        mutate(type=type, recall=round(TP/(TP + FN), 3),
               precision=round(TP/(TP + FP), 3),
               F1=round(2*TP/(2*TP + FP + FN), 3)) |>
        relocate(type)
}
cat("\n## Gene calls against the clinical calls\n")
bind_rows(score(d, "AMP"), score(d, "DEL")) |> print(n=Inf)

cat("\n## Both types together\n")
bind_rows(score(d, "AMP"), score(d, "DEL")) |>
    group_by(method) |>
    summarize(TP=sum(TP), FN=sum(FN), FP=sum(FP), .groups="drop") |>
    mutate(recall=round(TP/(TP + FN), 3), precision=round(TP/(TP + FP), 3),
           F1=round(2*TP/(2*TP + FP + FN), 3)) |>
    print(n=Inf)

cat("\n## Clinical genes with no row here (gene not overlapped by any segment)\n")
clin <- read_csv(fs::path(cdir, "runGeneCalls.csv"), show_col_types=FALSE) |>
    inner_join(tumors |> filter(hasSeg) |> select(APID), by="APID")
cat("clinical calls in scored tumors:", nrow(clin), " by value:\n")
print(count(clin, ALTERATION))
cur <- d |> filter(method == "current")
cat("matched to a gene row (current):", sum(!is.na(cur$ALTERATION)), "\n")

cat("\n## Distance of each rule's zero from the clinical zero\n")
offs |>
    filter(!is.na(clinZero), method != "clinical") |>
    mutate(method=fct_relevel(method, methodOrder[methodOrder != "clinical"]),
           err=offset - clinZero) |>
    group_by(method) |>
    summarize(n=n(), median=median(err), mad=mad(err),
              rmse=sqrt(mean(err^2)),
              gt0.05=mean(abs(err) > 0.05), gt0.10=mean(abs(err) > 0.10),
              gt0.20=mean(abs(err) > 0.20), .groups="drop") |>
    mutate(across(where(is.double), \(x) round(x, 3))) |>
    print(n=Inf)
