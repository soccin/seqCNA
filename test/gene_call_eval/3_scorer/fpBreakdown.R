#
# What the false positive gene calls of the pipeline's current rule
# look like. Reads scorerFeatures.R output. Read only; scratch.
#
# usage: Rscript fpBreakdown.R FEATDIR CLINDIR [CENTERING]
#   CENTERING: Current (default) | BinMedian | SegMedian | Clinical
#

suppressPackageStartupMessages(library(tidyverse))
options(width=250)

args <- commandArgs(trailingOnly=TRUE)
featDir <- args[1]
clinDir <- args[2]
cen <- if(length(args) > 2) args[3] else "Current"
offCol <- str_c("off", cen)

tum <- read_tsv(fs::path(featDir, "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical))
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
segs <- read_tsv(fs::path(featDir, "segs.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, off=all_of(offCol), sdFixed), by="tumor") |>
    mutate(m=seg.mean - off, p=2*pnorm(-abs(m)/sdFixed)) |>
    group_by(tumor) |>
    mutate(f=p.adjust(p, "fdr")) |>
    ungroup() |>
    select(tumor, idxMin=idx, m, f, num.mark)
g <- read_tsv(fs::path(featDir, "genes.tsv"), show_col_types=FALSE) |>
    inner_join(tum |> select(tumor, APID, off=all_of(offCol), offClinical,
                             sdFlat), by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    left_join(segs, by=c("tumor", "idxMin")) |>
    mutate(
        truth=case_when(ALTERATION == 2 ~ "AMP", ALTERATION == -2 ~ "DEL",
                        ALTERATION == -1.5 ~ "del15", TRUE ~ "none"),
        pred=case_when(!is.na(m) & f < 0.05 & m > 1 ~ "AMP",
                       !is.na(m) & f < 0.05 & m < -1 ~ "DEL",
                       TRUE ~ "none"),
        sgn=if_else(pred == "AMP", 1, -1),
        # clinical segment level at the gene, on the clinical scale
        clinSide=if_else(pred == "AMP", clinMax, clinMin),
        gm=geneMean - off)

cat("centering:", cen, "\n")
cat("\n## Calls by prediction and clinical value\n")
g |> filter(pred != "none") |> count(pred, truth) |>
    pivot_wider(names_from=truth, values_from=n, values_fill=0) |> print()

fp <- g |> filter(pred != "none", pred != truth,
                  !(pred == "DEL" & truth == "del15"))
cat("\nfalse positives:", nrow(fp), " in", n_distinct(fp$tumor), "tumors\n")

# does the same segment hold a gene the clinic did call, same type?
segTruth <- g |> filter(pred != "none") |>
    group_by(tumor, idxMin) |>
    summarize(segHasClin=any(truth == pred), nGenesInSeg=n(), .groups="drop")
fp <- fp |> left_join(segTruth, by=c("tumor", "idxMin"))

cat("\n## False positives: is a clinical call of the same type in the same segment\n")
fp |> count(pred, segHasClin) |>
    pivot_wider(names_from=segHasClin, values_from=n, values_fill=0,
                names_prefix="sameSegClin_") |> print()

cat("\n## False positives: seqCNA segment level\n")
fp |> mutate(level=cut(sgn*m, c(1, 1.25, 1.5, 2, 3, Inf))) |>
    count(pred, level) |>
    pivot_wider(names_from=pred, values_from=n, values_fill=0) |> print()

cat("\n## True positives: seqCNA segment level, for comparison\n")
g |> filter(pred != "none", pred == truth) |>
    mutate(level=cut(sgn*m, c(1, 1.25, 1.5, 2, 3, Inf))) |>
    count(pred, level) |>
    pivot_wider(names_from=pred, values_from=n, values_fill=0) |> print()

cat("\n## False positives: clinical segment level at the gene\n")
fp |> mutate(clinLevel=cut(sgn*clinSide, c(-Inf, 0.25, 0.5, 1, 2, Inf))) |>
    count(pred, clinLevel) |>
    pivot_wider(names_from=pred, values_from=n, values_fill=0) |> print()

cat("\n## False positives: bins in the seqCNA segment, bins in the gene\n")
fp |> group_by(pred) |>
    summarize(n=n(), medSegBins=median(num.mark),
              q25SegBins=quantile(num.mark, .25),
              le20SegBins=sum(num.mark <= 20),
              medGeneBins=median(nGeneBins, na.rm=TRUE),
              medGeneMean=median(sgn*gm, na.rm=TRUE),
              geneMeanUnder1=sum(sgn*gm < 1, na.rm=TRUE), .groups="drop") |>
    mutate(across(where(is.double), \(x) round(x, 2))) |> print()
cat("true positives, same columns\n")
g |> filter(pred != "none", pred == truth) |> group_by(pred) |>
    summarize(n=n(), medSegBins=median(num.mark),
              q25SegBins=quantile(num.mark, .25),
              le20SegBins=sum(num.mark <= 20),
              medGeneBins=median(nGeneBins, na.rm=TRUE),
              medGeneMean=median(sgn*gm, na.rm=TRUE),
              geneMeanUnder1=sum(sgn*gm < 1, na.rm=TRUE), .groups="drop") |>
    mutate(across(where(is.double), \(x) round(x, 2))) |> print()

cat("\n## False positives per tumor: how concentrated\n")
perT <- fp |> count(tumor, APID, name="fp") |>
    left_join(g |> filter(truth %in% c("AMP", "DEL")) |>
                  count(tumor, name="clinCalls"), by="tumor") |>
    left_join(tum |> select(tumor, sdFlat), by="tumor") |>
    mutate(clinCalls=replace_na(clinCalls, 0L))
perT |> summarize(tumors=n(), fpInTumorsWithNoClinCall=sum(fp[clinCalls == 0]),
                  tumorsWithNoClinCall=sum(clinCalls == 0),
                  top10share=round(sum(sort(fp, decreasing=TRUE)[1:10])/sum(fp), 3)) |>
    print()
perT |> arrange(desc(fp)) |> select(APID, fp, clinCalls, sdFlat) |>
    mutate(sdFlat=round(sdFlat, 3)) |> head(12) |> print()
cat("median sdFlat, all scored tumors:", round(median(tum$sdFlat), 3), "\n")

cat("\n## False positives: most frequent genes\n")
fp |> count(clinGene, pred, sort=TRUE) |> head(25) |> print(n=25)
