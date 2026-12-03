#
# Precision-recall curves for the DEL rule (SetA only).
#
# usage: Rscript scoreDelCurve.R FEATDIR CLINDIR
#
# Rule: a gene is DEL when any segment over its exons is deleted (a
# partial deletion is a deletion). A segment counts when, after
# bin-median centering, its level is below CUT, it has at least MINBINS
# bins, and p < 0.01 against sdFlat (no FDR). All genes, no minimum
# number of bins in the gene.
#
# One curve per MINBINS, CUT swept along it. Two truth labelings:
#   a  clinical -2 and -1.5 are deletions
#   b  clinical -2 is a deletion; -1.5 genes are left out
#
# Reference points: the pipeline today (lowest segment, FDR < 0.05,
# current centering, cut -1) and the gene-mean rule of scoreFrozen.R.
#
# Outputs in FEATDIR: delCurve.tsv, delCurve.png; the report on stdout.
#

suppressPackageStartupMessages(library(tidyverse))
options(width=200)

args <- commandArgs(trailingOnly=TRUE)
featDir <- args[1]
clinDir <- args[2]

tum <- read_tsv(fs::path(featDir, "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical)) |>
    arrange(tumor)
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
genes <- read_tsv(fs::path(featDir, "genes.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, APID, offBinMedian, sdFlat, sdFixed),
               by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    mutate(tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5,
           nb=replace_na(nGeneBins, 0L))
segs <- read_tsv(fs::path(featDir, "segs.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, offBinMedian, sdFlat, sdFixed),
               by="tumor") |>
    mutate(mC=seg.mean - offBinMedian, pC=2*pnorm(-abs(mC)/sdFlat),
           p0=2*pnorm(-abs(seg.mean)/sdFixed)) |>
    group_by(tumor) |>
    mutate(f0=p.adjust(p0, "fdr")) |>
    ungroup()
geneSegs <- read_tsv(fs::path(featDir, "geneSegs.tsv"),
                     show_col_types=FALSE) |>
    inner_join(segs |> select(tumor, idx, seg.mean, f0, mC, pC, num.mark),
               by=c("tumor", "idx"))

minBinsSet <- c(1, 5, 12, 20)
cuts <- seq(-0.3, -2.5, by=-0.05)

# lowest qualifying centered level per gene, for each MINBINS
low <- map(minBinsSet, \(k) {
    geneSegs |>
        filter(pC < 0.01, num.mark >= k) |>
        group_by(tumor, gene) |>
        summarize(low=min(mC), .groups="drop") |>
        rename_with(\(n) str_glue("low{k}"), low)
}) |>
    reduce(full_join, by=c("tumor", "gene"))
today <- geneSegs |>
    group_by(tumor, gene) |>
    slice_min(seg.mean, n=1, with_ties=FALSE) |>
    ungroup() |>
    transmute(tumor, gene, delToday=f0 < 0.05 & seg.mean < -1)
g <- genes |>
    left_join(low, by=c("tumor", "annotGene"="gene")) |>
    left_join(today, by=c("tumor", "annotGene"="gene")) |>
    mutate(delToday=replace_na(delToday, FALSE),
           gv=replace_na(geneMean - offBinMedian, 0),
           delGeneMean=nb >= 12 & gv < -1 & 2*pnorm(-abs(gv)/sdFlat) < 0.01)

score <- function(del, truth) {
    if(truth == "a") {
        pos <- g$tD | g$t15
        use <- rep(TRUE, nrow(g))
    } else {
        pos <- g$tD
        use <- !g$t15
    }
    TP <- sum(del & pos & use)
    FP <- sum(del & !pos & use)
    FN <- sum(!del & pos & use)
    tibble(TP, FP, FN, precision=TP/(TP + FP), recall=TP/(TP + FN),
           F1=2*TP/(2*TP + FP + FN))
}

curve <- expand_grid(truth=c("a", "b"), minBins=minBinsSet, cut=cuts) |>
    pmap(\(truth, minBins, cut) {
        lowK <- g[[str_glue("low{minBins}")]]
        del <- !is.na(lowK) & lowK < cut
        bind_cols(tibble(truth, minBins, cut), score(del, truth))
    }) |>
    list_rbind()
refs <- expand_grid(truth=c("a", "b"),
                    rule=c("pipeline today", "gene mean")) |>
    pmap(\(truth, rule) {
        del <- if(rule == "pipeline today") g$delToday else g$delGeneMean
        bind_cols(tibble(truth, rule), score(del, truth))
    }) |>
    list_rbind()
write_tsv(curve, fs::path(featDir, "delCurve.tsv"))

r3 <- \(d) d |> mutate(across(c(precision, recall, F1), \(v) round(v, 3)))
cat("tumors:", nrow(tum), " clinical -2:", sum(g$tD), " -1.5:", sum(g$t15),
    "\n")
cat("truth a: -2 and -1.5 are deletions; truth b: -1.5 genes left out\n\n")
cat("reference rules\n")
print(r3(refs))
cat("\nbest F1 per truth and minimum segment size\n")
curve |>
    group_by(truth, minBins) |>
    slice_max(F1, n=1, with_ties=FALSE) |>
    ungroup() |>
    r3() |>
    print()
cat("\nat cut -1\n")
print(r3(curve |> filter(abs(cut + 1) < 1e-9)))
cat("\nfull curves, minimum 1 and 12 bins\n")
print(r3(curve |> filter(minBins %in% c(1, 12))), n=Inf)

lab <- c(a="a: -2 and -1.5 are deletions", b="b: -1.5 left out")
p <- ggplot(curve, aes(recall, precision, color=factor(minBins))) +
    geom_path() +
    geom_point(data=curve |> filter(abs(cut + 1) < 1e-9), size=2.5) +
    geom_point(data=refs, aes(shape=rule), color="black", size=3) +
    facet_wrap(~truth, labeller=labeller(truth=lab)) +
    scale_shape_manual(values=c("pipeline today"=4, "gene mean"=2)) +
    labs(title="DEL rule, SetA: level cutoff swept from -0.3 to -2.5",
         subtitle="Filled points: cutoff -1",
         color="minimum segment bins", shape="reference rule") +
    coord_cartesian(xlim=c(0, 1), ylim=c(0, 1)) +
    theme_bw()
ggsave(fs::path(featDir, "delCurve.png"), p, width=11, height=5.5, dpi=150)
