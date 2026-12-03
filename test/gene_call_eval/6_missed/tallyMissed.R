#
# Why clinical calls are missed, with centering removed (profile on
# the clinical zero). Read only; scratch analysis.
#
# usage: Rscript tallyMissed.R DIR
#

suppressPackageStartupMessages(library(tidyverse))
options(width=250)

dir <- commandArgs(trailingOnly=TRUE)[1]
d <- read_tsv(fs::path(dir, "clinicalCallDetail.tsv"), show_col_types=FALSE) |>
    filter(ALTERATION %in% c(2, -2))
cat("clinical AMP/DEL calls by gene status:\n")
print(count(d, status))
d <- d |>
    filter(status %in% c("ok", "renamed")) |>
    mutate(
        type=if_else(ALTERATION == 2, "AMP", "DEL"),
        # the segment getGeneCalls would use: always the lowest
        called=!is.na(segMin) & fdrMin < 0.05 &
            if_else(type == "AMP", segMin > 1, segMin < -1),
        # the segment on the side of the clinical call
        segSide=if_else(type == "AMP", segMax, segMin),
        fdrSide=if_else(type == "AMP", fdrMax, fdrMin),
        nmSide=if_else(type == "AMP", nmMax, nmMin),
        clinSide=if_else(type == "AMP", clinMax, clinMin),
        sgn=if_else(type == "AMP", 1, -1),
        reason=case_when(
            called ~ "0 called",
            !inAnnot & !inAnnotAny ~ "1 gene not in annotation",
            !inAnnot ~ "2 gene on X or no canonical exons",
            is.na(segMin) ~ "3 no segment over the gene",
            sgn*segSide > 1 & fdrSide < 0.05 ~
                "4 passing segment exists, lower segment used",
            sgn*segSide > 1 ~ "5 level passes, FDR fails",
            sgn*geneMean > 1 ~ "6 gene bins pass, segment level too small",
            sgn*segSide > 0.5 ~ "7 segment 0.5 to 1",
            TRUE ~ "8 segment under 0.5"))

cat("clinical AMP/DEL calls:", nrow(d), " tumors:", n_distinct(d$APID), "\n")

cat("\n## Reason, by type\n")
d |> count(reason, type) |>
    pivot_wider(names_from=type, values_from=n, values_fill=0) |>
    mutate(total=AMP + DEL) |>
    print(n=Inf)

missed <- d |> filter(!called)

cat("\n## Missed calls: clinical segment level at the gene\n")
missed |>
    mutate(clinLevel=cut(sgn*clinSide, c(-Inf, 0.25, 0.5, 1, 2, Inf))) |>
    count(type, clinLevel) |>
    pivot_wider(names_from=type, values_from=n, values_fill=0) |>
    print()

cat("\n## Missed calls: bins in the gene and in the seqCNA segment used\n")
missed |>
    filter(!is.na(segMin)) |>
    group_by(reason) |>
    summarize(n=n(), medGeneBins=median(nGeneBins, na.rm=TRUE),
              medSegBins=median(nmSide), medSeg=median(sgn*segSide),
              medGeneMean=median(sgn*geneMean, na.rm=TRUE),
              medClinSeg=median(sgn*clinSide, na.rm=TRUE),
              medClinNm=median(clinNm, na.rm=TRUE), .groups="drop") |>
    mutate(across(where(is.double), \(x) round(x, 2))) |>
    print(n=Inf)

cat("\n## Called calls, same columns\n")
d |> filter(called) |>
    group_by(type) |>
    summarize(n=n(), medGeneBins=median(nGeneBins, na.rm=TRUE),
              medSegBins=median(nmSide), medSeg=median(sgn*segSide),
              medGeneMean=median(sgn*geneMean, na.rm=TRUE),
              medClinSeg=median(sgn*clinSide, na.rm=TRUE),
              medClinNm=median(clinNm, na.rm=TRUE), .groups="drop") |>
    mutate(across(where(is.double), \(x) round(x, 2))) |>
    print()

cat("\n## Missed calls: most frequent genes\n")
missed |> count(GENE, type, reason, sort=TRUE) |> head(30) |> print(n=30)

cat("\n## Genes not usable from the annotation\n")
d |> filter(!inAnnot) |> count(GENE, inAnnotAny, annotChrom, sort=TRUE) |>
    print(n=40)

cat("\n## Missed calls per tumor: how concentrated\n")
perT <- d |> group_by(APID) |>
    summarize(calls=n(), missed=sum(!called), .groups="drop")
perT |> summarize(tumors=n(), allMissed=sum(missed == calls & calls > 0),
                  noneMissed=sum(missed == 0),
                  top10share=sum(sort(missed, decreasing=TRUE)[1:10])/sum(missed)) |>
    print()
perT |> arrange(desc(missed)) |> head(12) |> print()
