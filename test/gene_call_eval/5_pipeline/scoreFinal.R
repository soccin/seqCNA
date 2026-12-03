#
# Before and after, from the tables the pipeline wrote: the gene table of
# the release before the change (FDR < 0.05, |seg.mean| > 1, lowest
# segment) against the gene tables of the feat/center-genecalls code
# (default and MINDELBINS=1) on the same tumors. Totals, paired bootstrap
# over tumors, tumors by change in errors, tumors whose normal changed.
# Aggregate output only; no sample identifiers are printed.
#
# usage: Rscript scoreFinal.R OLDTABLE OLDPAIRING NEWRUN FEATDIR CLINDIR
#                             GENEMAP [SHARED.rds]
#
# Counting as in scoreFrozen.R: scored tumors are those of
# FEATDIR/tumors.tsv with a clinical segment file; scored genes those of
# GENEMAP. Truth b: clinical -1.5 genes are left out of the DEL counts
# (a DEL call there is neither TP nor FP, no call is not a FN). Truth a:
# -1.5 is a deletion.
#

suppressPackageStartupMessages(library(tidyverse))
options(width=220)

args <- commandArgs(trailingOnly=TRUE)
oldTable <- readxl::read_xlsx(args[1])
oldPairing <- read_tsv(args[2], show_col_types=FALSE)
newRun <- args[3]
tum <- read_tsv(fs::path(args[4], "tumors.tsv"), show_col_types=FALSE) |>
    filter(!is.na(offClinical)) |>
    select(tumor, APID) |>
    arrange(tumor)
clin <- read_csv(fs::path(args[5], "runGeneCalls.csv"), show_col_types=FALSE)
geneMap <- read_tsv(args[6], show_col_types=FALSE) |>
    filter(status %in% c("ok", "renamed")) |>
    select(clinGene, annotGene)
newPairing <- read_tsv(fs::path(newRun, "pairing.tsv"), show_col_types=FALSE)

# the old table names the sample by tumor id (redacted) or by pair id
pairToTumor <- function(id, pairing) {
    if_else(id %in% pairing$PAIR, pairing$TUMOR[match(id, pairing$PAIR)], id)
}
oldCalls <- oldTable |>
    mutate(tumor=pairToTumor(ID, oldPairing),
           call=if_else(seg.mean < 0, "DEL", "AMP")) |>
    group_by(tumor, annotGene=gene) |>
    summarize(call=if_else(any(call == "DEL"), "DEL", "AMP"), .groups="drop")
readNew <- function(d) {
    readxl::read_xlsx(fs::path(newRun, d, str_c(d, "___GeneTable.xlsx"))) |>
        mutate(tumor=pairToTumor(ID, newPairing)) |>
        group_by(tumor, annotGene=gene) |>
        summarize(call=if_else(any(call == "DEL"), "DEL", "AMP"),
                  .groups="drop")
}
callSets <- list(before=oldCalls, default=readNew("calls"),
                 microOn=readNew("callsMicro"))

grid <- expand_grid(tumor=tum$tumor, geneMap) |>
    inner_join(tum, by="tumor") |>
    left_join(clin, by=c("APID", "clinGene"="GENE")) |>
    mutate(tA=!is.na(ALTERATION) & ALTERATION == 2,
           tD=!is.na(ALTERATION) & ALTERATION == -2,
           t15=!is.na(ALTERATION) & ALTERATION == -1.5,
           tIdx=match(tumor, tum$tumor))
nT <- nrow(tum)
perTumor <- function(x) tabulate(grid$tIdx[x], nbins=nT)

counts <- map(callSets, \(cs) {
    g <- grid |> left_join(cs, by=c("tumor", "annotGene"))
    stopifnot(nrow(g) == nrow(grid))
    amp <- !is.na(g$call) & g$call == "AMP"
    del <- !is.na(g$call) & g$call == "DEL"
    cbind(TPa=perTumor(amp & g$tA), FPa=perTumor(amp & !g$tA),
          FNa=perTumor(g$tA & !amp),
          TPd=perTumor(del & g$tD),
          FPd=perTumor(del & !g$tD & !g$t15),
          FNd=perTumor(g$tD & !del),
          hit15=perTumor(del & g$t15),
          miss15=perTumor(g$t15 & !del))
})
f1 <- function(v, truth="b") {
    TP <- v[["TPa"]] + v[["TPd"]]
    FP <- v[["FPa"]] + v[["FPd"]]
    FN <- v[["FNa"]] + v[["FNd"]]
    if(truth == "a") {
        TP <- TP + v[["hit15"]]
        FN <- FN + v[["miss15"]]
    }
    c(TP=TP, FP=FP, FN=FN, precision=TP/(TP + FP), recall=TP/(TP + FN),
      F1=2*TP/(2*TP + FP + FN))
}
prf <- function(TP, FP, FN) {
    tibble(TP, FP, FN, precision=round(TP/(TP + FP), 3),
           recall=round(TP/(TP + FN), 3),
           F1=round(2*TP/(2*TP + FP + FN), 3))
}

report <- function(keep, label) {
    cat("\n==== ", label, ": tumors ", sum(keep), " ====\n", sep="")
    g <- grid[keep[grid$tIdx], ]
    cat("clinical AMP:", sum(g$tA), " DEL (-2):", sum(g$tD), " at -1.5:",
        sum(g$t15), " tumors with a clinical call:",
        n_distinct(g$tumor[g$tA | g$tD | g$t15]), "\n\n")
    imap(counts, \(m, nm) {
        v <- colSums(m[keep, , drop=FALSE])
        bind_rows(
            bind_cols(tibble(setting=nm, set="AMP"),
                      prf(v[["TPa"]], v[["FPa"]], v[["FNa"]])),
            bind_cols(tibble(setting=nm, set="DEL (b)"),
                      prf(v[["TPd"]], v[["FPd"]], v[["FNd"]])),
            bind_cols(tibble(setting=nm, set="DEL (a)"),
                      prf(v[["TPd"]] + v[["hit15"]], v[["FPd"]],
                          v[["FNd"]] + v[["miss15"]])),
            bind_cols(tibble(setting=nm, set="AMP + DEL (b)"),
                      as_tibble_row(f1(v)) |>
                          mutate(across(c(precision, recall, F1),
                                        \(x) round(x, 3)))),
            bind_cols(tibble(setting=nm, set="AMP + DEL (a)"),
                      as_tibble_row(f1(v, "a")) |>
                          mutate(across(c(precision, recall, F1),
                                        \(x) round(x, 3))))
        )
    }) |>
        list_rbind() |>
        print(n=Inf)
}

keepAll <- rep(TRUE, nT)
report(keepAll, "all scored tumors")

set.seed(20261202)
B <- 2000
idx <- map(seq_len(B), \(b) sample(nT, nT, replace=TRUE))
boot <- function(a, z, truth) {
    map(idx, \(i) {
        fa <- f1(colSums(counts[[a]][i, , drop=FALSE]), truth)
        fz <- f1(colSums(counts[[z]][i, , drop=FALSE]), truth)
        tibble(F1a=fa[["F1"]], F1z=fz[["F1"]], dF1=fz[["F1"]] - fa[["F1"]],
               dTP=fz[["TP"]] - fa[["TP"]], dFP=fz[["FP"]] - fa[["FP"]])
    }) |>
        list_rbind() |>
        summarize(across(everything(),
                         list(med=median, lo=\(v) quantile(v, .025),
                              hi=\(v) quantile(v, .975))),
                  better=mean(dF1 > 0)) |>
        mutate(truth=truth, from=a, to=z, .before=1)
}
cat("\npaired bootstrap over tumors,", B,
    "resamples: 'to' minus 'from'; median, 2.5%, 97.5%\n")
expand_grid(truth=c("b", "a"),
            pair=list(c("before", "default"), c("before", "microOn"),
                      c("microOn", "default"))) |>
    pmap(\(truth, pair) boot(pair[1], pair[2], truth)) |>
    list_rbind() |>
    mutate(across(where(is.double), \(v) round(v, 3))) |>
    print(width=Inf)

cat("\ntumors by change in errors (FP + FN, truth b), default minus before\n")
err <- \(m) rowSums(m[, c("FPa", "FNa", "FPd", "FNd")])
d <- err(counts$default) - err(counts$before)
print(c(fewer=sum(d < 0), same=sum(d == 0), more=sum(d > 0)))
cat("tumors with at least one error: before", sum(err(counts$before) > 0),
    " default", sum(err(counts$default) > 0), "\n")

cat("\nbest normal: tumors whose chosen normal differs, new against old\n")
cmp <- oldPairing |>
    select(TUMOR, oldNormal=NORMAL) |>
    inner_join(newPairing |> select(TUMOR, newNormal=NORMAL), by="TUMOR")
cat("all tumors of the run:", nrow(cmp), " changed:",
    sum(cmp$oldNormal != cmp$newNormal), "\n")
cmpS <- cmp |> filter(TUMOR %in% tum$tumor)
cat("scored tumors:", nrow(cmpS), " changed:",
    sum(cmpS$oldNormal != cmpS$newNormal), "\n")
cat("normals in the pool:", n_distinct(c(oldPairing$NORMAL, newPairing$NORMAL)),
    " used as best normal: before", n_distinct(oldPairing$NORMAL), " after",
    n_distinct(newPairing$NORMAL), "\n")

if(length(args) > 6) {
    shared <- readRDS(args[7])
    if(!is.character(shared)) shared <- as.character(unlist(shared))
    keep <- !(tum$tumor %in% shared)
    report(keep, "without tumors of patients that are also in the other set")
}
