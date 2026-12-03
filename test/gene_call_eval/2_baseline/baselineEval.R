#
# Goodness of the baseline and cross-normal agreement of candidate
# centering rules, from the saved _seqSeg.rda files of one run.
# Read only; scratch analysis. Nothing in the run folder is written.
#
# usage: Rscript baselineEval.R ODIR RUNDIR [PAIR_REGEX]
#
# Outputs in ODIR:
#   pairInfo.tsv     one row per pair
#   pairMethods.tsv  one row per pair and rule
#   clusters.tsv     one row per pair and saved cluster
#
# Coordinates: every level is on the scale of the saved (shifted)
# seg.mean of that pair, so offset 0 is the current baseline.
#

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly=TRUE)
odir <- args[1]
runDir <- args[2]
pairRegex <- if(length(args) > 2) args[3] else "."

XChr <- 23L
W <- 0.10
GRID <- seq(-2.5, 2.5, by=0.005)

pairs <- read_tsv(fs::path(runDir, "out/pipeline_info/pairs.tsv"),
                  show_col_types=FALSE) |>
    filter(str_detect(PAIR, pairRegex)) |>
    mutate(rda=as.character(fs::path(
        runDir, str_replace(ODIR, "^out/", "outAll/"),
        str_c(PAIR, "_seqSeg.rda"))))
best <- read_tsv(fs::path(runDir, "pairing.tsv"), show_col_types=FALSE)

loadPair <- function(rdaFile) {
    load(rdaFile)
    lrAll <- out$data[[3]]
    finite <- is.finite(lrAll)
    segs <- as_tibble(out$output)
    stopifnot(sum(segs$num.mark) == sum(finite))
    orig <- out$cluster$originalLevels
    dip <- out$cluster$diploidClusterNum
    bins <- tibble(
        chrom=as.numeric(out$data$chrom)[finite],
        pos=round(out$data$maploc[finite]*1e6),
        lr=lrAll[finite],
        w=out$weights[finite],
        segLevel=rep(segs$seg.mean, segs$num.mark),
        cluster=rep(segs$cluster, segs$num.mark)
    )
    ctab <- bins |>
        group_by(cluster) |>
        summarize(nBins=n(), nAuto=sum(chrom != XChr), wsum=sum(w),
                  .groups="drop") |>
        mutate(origLevel=orig[cluster], level=origLevel - orig[dip])
    list(bins=bins, ctab=ctab, rawZero=-orig[dip])
}

wMedian <- function(x, w) {
    o <- order(x)
    cw <- cumsum(w[o])/sum(w)
    x[o][which(cw >= 0.5)[1]]
}

# Share of the autosomal bins whose segment level is within w of center
supportAt <- function(ctab, center, w=W) {
    n <- sum(ctab$nAuto)
    map_dbl(center, \(cc) sum(ctab$nAuto[abs(ctab$level - cc) <= w])/n)
}

# Continue the greedy merge of clustersegs() from the saved clusters
mergeTo <- function(ctab, thresh) {
    cl <- ctab |>
        arrange(origLevel) |>
        transmute(level=origLevel, wsum, nBins, nAuto)
    while(nrow(cl) > 1 && min(diff(cl$level)) < thresh) {
        j <- which.min(diff(cl$level))
        merged <- tibble(
            level=(cl$level[j]*cl$wsum[j] + cl$level[j+1]*cl$wsum[j+1]) /
                (cl$wsum[j] + cl$wsum[j+1]),
            wsum=cl$wsum[j] + cl$wsum[j+1],
            nBins=cl$nBins[j] + cl$nBins[j+1],
            nAuto=cl$nAuto[j] + cl$nAuto[j+1]
        )
        cl <- bind_rows(cl[seq_len(j-1), ], merged, cl[-seq_len(j+1), ])
    }
    cl |> mutate(stat=abs(level)/sqrt(nBins))
}

methodOffsets <- function(pp) {
    ctab <- pp$ctab
    auto <- pp$bins |> filter(chrom != XChr)
    rawZero <- pp$rawZero
    kdeMode <- function(bw) {
        d <- density(auto$segLevel, bw=bw, from=-2.5, to=2.5, n=5001)
        d$x[which.max(d$y)]
    }
    sup <- supportAt(ctab, GRID)
    winCenter <- median(GRID[sup >= max(sup) - 1e-9])
    inWin <- ctab |> filter(abs(level - winCenter) <= W, nAuto > 0)
    m08 <- mergeTo(ctab, 0.08)
    ruleAuto <- ctab |>
        filter(nAuto > 0) |>
        slice_min(abs(origLevel)/sqrt(nAuto), n=1, with_ties=FALSE)
    rule08 <- m08 |> slice_min(stat, n=1, with_ties=FALSE)
    big04 <- ctab |> slice_max(nAuto, n=1, with_ties=FALSE)
    big08 <- m08 |> slice_max(nAuto, n=1, with_ties=FALSE)
    off <- tribble(
        ~method, ~offset,
        "current", 0,
        "none", rawZero,
        "ruleAuto", ruleAuto$level,
        "rule08", rule08$level + rawZero,
        "bigCluster04", big04$level,
        "bigCluster08", big08$level + rawZero,
        "binMedian", median(auto$lr),
        "segMedian", median(auto$segLevel),
        "kdeMode03", kdeMode(0.03),
        "kdeMode05", kdeMode(0.05),
        "kdeMode08", kdeMode(0.08),
        "windowMode", wMedian(inWin$level, inWin$nAuto)
    ) |>
        mutate(support=supportAt(ctab, offset),
               support05=supportAt(ctab, offset, 0.05),
               support15=supportAt(ctab, offset, 0.15))
    list(off=off, supportMax=max(sup),
         supportMax05=max(supportAt(ctab, GRID, 0.05)),
         supportMax15=max(supportAt(ctab, GRID, 0.15)))
}

cat("pairs:", nrow(pairs), "\n")
loaded <- map(pairs$rda, loadPair) |> set_names(pairs$PAIR)
cat("loaded\n")

dupKeys <- map_int(loaded, \(pp) sum(duplicated(pp$bins |> select(chrom, pos))))
cat("pairs with duplicated bin keys:", sum(dupKeys > 0), "\n")

perPair <- map(loaded, methodOffsets)

# Offset between each pair and the best pair of the same tumor: the
# median over shared autosomal bins of the difference of the saved
# log ratios. The tumor signal cancels, so this is the difference of
# the two baselines.
centerDiff <- function(pairId, refId) {
    a <- loaded[[pairId]]$bins |>
        filter(chrom != XChr) |>
        distinct(chrom, pos, .keep_all=TRUE) |>
        select(chrom, pos, lr, segLevel)
    b <- loaded[[refId]]$bins |>
        filter(chrom != XChr) |>
        distinct(chrom, pos, .keep_all=TRUE) |>
        select(chrom, pos, lrRef=lr, segRef=segLevel)
    d <- inner_join(a, b, by=c("chrom", "pos"))
    tibble(nCommon=nrow(d), D=median(d$lr - d$lrRef),
           DSeg=median(d$segLevel - d$segRef))
}

info <- pairs |>
    select(pair=PAIR, tumor=TUMOR, normal=NORMAL) |>
    left_join(best |> select(tumor=TUMOR, refPair=PAIR), by="tumor") |>
    mutate(
        nClusters=map_int(pair, \(p) nrow(loaded[[p]]$ctab)),
        nAuto=map_int(pair, \(p) sum(loaded[[p]]$bins$chrom != XChr)),
        sdFlat=map_dbl(pair, \(p) {
            b <- loaded[[p]]$bins |> filter(chrom != XChr)
            sqrt(mean((b$lr - b$segLevel)^2))
        }),
        sdAll=map_dbl(pair, \(p) {
            b <- loaded[[p]]$bins |> filter(chrom != XChr)
            sd(b$lr)
        }),
        supportMax=map_dbl(pair, \(p) perPair[[p]]$supportMax),
        supportMax05=map_dbl(pair, \(p) perPair[[p]]$supportMax05),
        supportMax15=map_dbl(pair, \(p) perPair[[p]]$supportMax15)
    )
info <- info |>
    filter(refPair %in% names(loaded)) |>
    mutate(cd=map2(pair, refPair, centerDiff)) |>
    unnest(cd)

methods <- map2(names(perPair), perPair, \(p, x) x$off |> mutate(pair=p)) |>
    list_rbind() |>
    inner_join(info |> select(pair, tumor, normal, D, supportMax), by="pair") |>
    mutate(relSupport=support/supportMax, beta=offset - D) |>
    select(pair, tumor, normal, method, offset, beta, support, relSupport,
           support05, support15)

clusters <- map2(names(loaded), loaded, \(p, x) x$ctab |> mutate(pair=p)) |>
    list_rbind() |>
    select(pair, cluster, level, origLevel, nBins, nAuto)

write_tsv(info, fs::path(odir, "pairInfo.tsv"))
write_tsv(methods, fs::path(odir, "pairMethods.tsv"))
write_tsv(clusters, fs::path(odir, "clusters.tsv"))
cat("done\n")
