#
# Goodness of the baseline and agreement across normals of candidate
# centering rules, from the saved _seqSeg.rda files of one seqCNA run.
# Read only; scratch analysis. Nothing in the run folder is written.
# One tumor at a time, so memory does not grow with the run size.
#
# usage: Rscript baselineEval2.R ODIR RUNDIR [NTASK TASKID]
#   with NTASK and TASKID, only tumors with (index %% NTASK) == TASKID
#
# Outputs in ODIR (suffix .TASKID when given):
#   pairInfo.tsv     one row per pair
#   pairMethods.tsv  one row per pair and rule
#
# Coordinates: every level is on the scale of the saved (shifted)
# seg.mean of that pair, so offset 0 is the current baseline.
#
# Truth proxy. One tumor has one copy number profile, so the genomic
# region at its most common level is the same for every normal.
#   aRef:  mean log ratio, in this pair, of the bins that are in the
#          bulk window of the best pair of the tumor
#   aCons: same for the bins that are in the bulk window of more than
#          half of the pairs of the tumor
# A rule is right for a pair when its offset equals that level.
#

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly=TRUE)
odir <- args[1]
runDir <- args[2]
nTask <- if(length(args) > 3) as.integer(args[3]) else 1L
taskId <- if(length(args) > 3) as.integer(args[4]) else 0L
suffix <- if(length(args) > 3) str_c(".", taskId) else ""

XChr <- 23L
W <- 0.10
H <- 0.05
GRID <- seq(-2.5, 2.5, by=0.005)

pairs <- read_tsv(fs::path(runDir, "out/pipeline_info/pairs.tsv"),
                  show_col_types=FALSE) |>
    mutate(rda=as.character(fs::path(
        runDir, str_replace(ODIR, "^out/", "outAll/"),
        str_c(PAIR, "_seqSeg.rda"))))
best <- read_tsv(fs::path(runDir, "pairing.tsv"), show_col_types=FALSE)

tumors <- sort(unique(pairs$TUMOR))
tumors <- tumors[(seq_along(tumors) - 1L) %% nTask == taskId]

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
        mutate(origLevel=orig[cluster], level=origLevel - orig[dip],
               stat=abs(origLevel)/sqrt(nBins))
    list(bins=bins, ctab=ctab, rawZero=-orig[dip], dip=dip,
         rms=sqrt(mean(bins$lr^2)))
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

# Same with a Gaussian weight (sd h) in place of the window
kSupportAt <- function(ctab, center, h=H) {
    n <- sum(ctab$nAuto)
    map_dbl(center, \(cc) sum(ctab$nAuto*exp(-(ctab$level - cc)^2/(2*h^2)))/n)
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
    ksup <- kSupportAt(ctab, GRID)
    winCenter <- median(GRID[sup >= max(sup) - 1e-9])
    inWin <- ctab |> filter(abs(level - winCenter) <= W, nAuto > 0)
    k05 <- kdeMode(0.05)
    nearK <- ctab |> filter(abs(level - k05) <= W, nAuto > 0)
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
        "kdeMode05", k05,
        "kdeMode08", kdeMode(0.08),
        "kdeMode12", kdeMode(0.12),
        "kdeRefined05", if(nrow(nearK) > 0)
            weighted.mean(nearK$level, nearK$nAuto) else k05,
        "windowMode", wMedian(inWin$level, inWin$nAuto)
    ) |>
        mutate(support=supportAt(ctab, offset),
               ksupport=kSupportAt(ctab, offset))
    byStat <- ctab |> arrange(stat)
    list(off=off, winCenter=winCenter,
         info=tibble(
             supportMax=max(sup), ksupportMax=max(ksup),
             kPeak=GRID[which.max(ksup)],
             baseFracAuto=byStat$nAuto[1]/sum(ctab$nAuto),
             runnerUpRatio=if(nrow(byStat) > 1)
                 byStat$stat[2]/byStat$stat[1] else NA_real_,
             nClusters=nrow(ctab)))
}

oneTumor <- function(tumorId) {
    pp <- pairs |> filter(TUMOR == tumorId)
    refId <- best |> filter(TUMOR == tumorId) |> pull(PAIR)
    loaded <- map(pp$rda, loadPair) |> set_names(pp$PAIR)
    res <- map(loaded, methodOffsets)

    # bulk window membership of every autosomal bin in every pair
    memb <- map2(loaded, res, \(x, r) {
        x$bins |>
            filter(chrom != XChr) |>
            distinct(chrom, pos, .keep_all=TRUE) |>
            transmute(chrom, pos, inBulk=abs(segLevel - r$winCenter) <= W)
    })
    cons <- list_rbind(memb) |>
        group_by(chrom, pos) |>
        summarize(vote=mean(inBulk), nPairs=n(), .groups="drop") |>
        filter(vote > 0.5, nPairs >= length(loaded)/2) |>
        select(chrom, pos)
    refRegion <- if(length(refId) == 1 && refId %in% names(loaded)) {
        memb[[refId]] |> filter(inBulk) |> select(chrom, pos)
    } else {
        NULL
    }
    regionLevel <- function(x, region) {
        if(is.null(region)) return(tibble(a=NA_real_, n=NA_integer_))
        d <- x$bins |> semi_join(region, by=c("chrom", "pos"))
        tibble(a=weighted.mean(d$lr, d$w), n=nrow(d))
    }

    info <- map2(names(loaded), loaded, \(p, x) {
        auto <- x$bins |> filter(chrom != XChr)
        aR <- regionLevel(x, refRegion)
        aC <- regionLevel(x, cons)
        bind_cols(
            tibble(pair=p, nAuto=nrow(auto), rms.logr=x$rms,
                   sdFlat=sqrt(mean((auto$lr - auto$segLevel)^2)),
                   aRef=aR$a, nRef=aR$n, aCons=aC$a, nCons=aC$n),
            res[[p]]$info)
    }) |>
        list_rbind() |>
        left_join(pp |> select(pair=PAIR, tumor=TUMOR, normal=NORMAL),
                  by="pair") |>
        mutate(isRef=pair %in% refId)
    meth <- map2(names(res), res, \(p, r) r$off |> mutate(pair=p)) |>
        list_rbind()
    list(info=info, meth=meth)
}

cat("tumors in this task:", length(tumors), "\n")
out <- map(tumors, \(tt) {
    r <- oneTumor(tt)
    cat(tt, nrow(r$info), "\n")
    r
})

info <- map(out, "info") |> list_rbind()
meth <- map(out, "meth") |>
    list_rbind() |>
    inner_join(info |> select(pair, tumor, normal, isRef, aRef, aCons,
                              supportMax, ksupportMax), by="pair") |>
    mutate(errRef=offset - aRef, errCons=offset - aCons,
           relSupport=support/supportMax,
           relKSupport=ksupport/ksupportMax) |>
    select(pair, tumor, normal, isRef, method, offset, errRef, errCons,
           support, relSupport, ksupport, relKSupport)

write_tsv(info, fs::path(odir, str_c("pairInfo", suffix, ".tsv")))
write_tsv(meth, fs::path(odir, str_c("pairMethods", suffix, ".tsv")))
cat("done\n")
