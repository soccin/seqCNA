#
# DEL calls at cutoff -1 by minimum deleted-segment size: exact counts,
# split by clinical class and by whether the deletion covers the whole
# gene span (fracDel 1) or part of it. SetA features with geneSegs.tsv.
#
# usage: Rscript delBySize.R FEATDIR CLINDIR
#

suppressPackageStartupMessages(library(tidyverse))
options(width=200)

args <- commandArgs(trailingOnly=TRUE)
featDir <- args[1]
clinDir <- args[2]

tum <- read_tsv(fs::path(featDir, "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical))
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
segs <- read_tsv(fs::path(featDir, "segs.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, offBinMedian, sdFlat), by="tumor") |>
    mutate(mC=seg.mean - offBinMedian, pC=2*pnorm(-abs(mC)/sdFlat))
# largest qualifying deleted segment over the gene's exons
big <- read_tsv(fs::path(featDir, "geneSegs.tsv"), show_col_types=FALSE) |>
    inner_join(segs |> select(tumor, idx, mC, pC, num.mark),
               by=c("tumor", "idx")) |>
    filter(mC < -1, pC < 0.01) |>
    group_by(tumor, gene) |>
    summarize(maxBins=max(num.mark), .groups="drop")
g <- read_tsv(fs::path(featDir, "genes.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, APID), by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    inner_join(big, by=c("tumor", "annotGene"="gene")) |>
    mutate(clinical=case_when(is.na(ALTERATION) ~ "none",
                              ALTERATION == -2 ~ "-2",
                              ALTERATION == -1.5 ~ "-1.5",
                              TRUE ~ "AMP"),
           extent=case_when(is.na(fracDel) ~ "no bins in span",
                            fracDel >= 1 ~ "whole", TRUE ~ "partial"))

cat("genes called DEL at cutoff -1, by minimum size of the deleted segment\n")
map(c(1, 5, 12, 20), \(k) {
    g |>
        filter(maxBins >= k) |>
        count(clinical, extent) |>
        mutate(minBins=k, .before=1)
}) |>
    list_rbind() |>
    pivot_wider(names_from=minBins, values_from=n, values_fill=0,
                names_prefix="min") |>
    arrange(extent, clinical) |>
    print(n=Inf)

cat("\nsize of the largest deleted segment for the partial calls\n")
g |>
    filter(extent == "partial") |>
    mutate(size=cut(maxBins, c(0, 1, 4, 11, 19, Inf),
                    labels=c("1", "2-4", "5-11", "12-19", "20+"))) |>
    count(clinical, size) |>
    pivot_wider(names_from=size, values_from=n, values_fill=0) |>
    print()
