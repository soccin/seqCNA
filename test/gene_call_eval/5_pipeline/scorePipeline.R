#
# Score the gene calls written by the pipeline (getGeneCalls,
# <proj>___GeneTable.xlsx, before redaction: ID is the pair id) against
# the clinical calls. Same counting as scoreFrozen.R: the scored tumors
# are those of FEATDIR/tumors.tsv with a clinical segment file, the
# scored genes those of GENEMAP; clinical -1.5 is not a DEL false
# positive (truth b) or is a DEL positive (truth a).
#
# usage: Rscript scorePipeline.R GENETABLE PAIRING FEATDIR CLINDIR GENEMAP
#

suppressPackageStartupMessages(library(tidyverse))
options(width=200)

args <- commandArgs(trailingOnly=TRUE)
geneTable <- readxl::read_xlsx(args[1])
pairing <- read_tsv(args[2], show_col_types=FALSE)
tum <- read_tsv(fs::path(args[3], "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical)) |>
    select(tumor, APID) |>
    arrange(tumor)
clin <- read_csv(fs::path(args[4], "runGeneCalls.csv"), show_col_types=FALSE)
geneMap <- read_tsv(args[5], show_col_types=FALSE) |>
    filter(status %in% c("ok", "renamed")) |>
    select(clinGene, annotGene)

# one call per tumor and gene; DEL has priority (genes with two
# canonical transcripts)
calls <- geneTable |>
    inner_join(pairing |> select(PAIR, TUMOR), by=c("ID"="PAIR")) |>
    group_by(tumor=TUMOR, annotGene=gene) |>
    summarize(call=if_else(any(call == "DEL"), "DEL", "AMP"),
              .groups="drop")

g <- expand_grid(tumor=tum$tumor, geneMap) |>
    inner_join(tum, by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    left_join(calls, by=c("tumor", "annotGene")) |>
    mutate(tA=!is.na(ALTERATION) & ALTERATION == 2,
           tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5,
           amp=!is.na(call) & call == "AMP",
           del=!is.na(call) & call == "DEL")

f1 <- function(TP, FP, FN) {
    tibble(TP, FP, FN, precision=round(TP/(TP + FP), 3),
           recall=round(TP/(TP + FN), 3), F1=round(2*TP/(2*TP + FP + FN), 3))
}

cat("gene table:", args[1], "\n")
cat("tumors scored:", nrow(tum), " clinical AMP:", sum(g$tA), " DEL:",
    sum(g$tD), " at -1.5:", sum(g$t15), "\n")
cat("calls in the scored tumors and genes: AMP", sum(g$amp), " DEL",
    sum(g$del), "\n\n")

amp <- f1(sum(g$amp & g$tA), sum(g$amp & !g$tA), sum(g$tA & !g$amp))
delB <- f1(sum(g$del & g$tD), sum(g$del & !g$tD & !g$t15),
           sum(g$tD & !g$del))
delA <- f1(sum(g$del & (g$tD | g$t15)), sum(g$del & !g$tD & !g$t15),
           sum((g$tD | g$t15) & !g$del))
bind_rows(
    bind_cols(tibble(set="AMP"), amp),
    bind_cols(tibble(set="DEL, -1.5 left out (b)"), delB),
    bind_cols(tibble(set="DEL, -1.5 positive (a)"), delA),
    bind_cols(tibble(set="AMP + DEL (b)"),
              f1(amp$TP + delB$TP, amp$FP + delB$FP, amp$FN + delB$FN)),
    bind_cols(tibble(set="AMP + DEL (a)"),
              f1(amp$TP + delA$TP, amp$FP + delA$FP, amp$FN + delA$FN))
) |>
    print()
