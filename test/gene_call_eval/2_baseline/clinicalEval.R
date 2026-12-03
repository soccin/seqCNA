#
# Score candidate baseline rules against the clinical gene calls and
# the clinical segment profile, on the best pair of every tumor.
# Read only on every input; scratch output.
#
# usage: Rscript clinicalEval.R ODIR RUNDIR CLINDIR GENELIST
#
# For each rule the saved profile is shifted by the rule's offset, the
# p-values are recomputed against the cluster nearest the new zero (as
# seqSegment.R does against the baseline cluster), and the genes are
# called as in getGeneCalls.R (autosomes, lowest segment per gene,
# FDR < 0.05, |seg.mean| > 1, canonical isoforms).
#
# clinZero: the zero of the clinical profile on the scale of the pair,
# the median over autosomal bins of (segment level - clinical seg.mean).
#

suppressPackageStartupMessages({
    library(tidyverse)
    library(data.table)
})

args <- commandArgs(trailingOnly=TRUE)
odir <- args[1]
runDir <- args[2]
clinDir <- args[3]
geneMap <- read_tsv(args[4], show_col_types=FALSE) |>
    filter(status %in% c("ok", "renamed")) |>
    select(clinGene, annotGene)
cnaGenes <- unique(geneMap$annotGene)
# nearest: SD of the cluster nearest the new zero; fixed: SD of the
# pipeline baseline cluster for every rule; flat: SD of the bins about
# their segment levels for every rule
refMode <- if(length(args) > 4) args[5] else "nearest"
clinInDir <- if(length(args) > 5) args[6] else clinDir

XChr <- 23L
W <- 0.10
GRID <- seq(-2.5, 2.5, by=0.005)
sdir <- fs::path(runDir, "seqCNA")

best <- read_tsv(fs::path(runDir, "pairing.tsv"), show_col_types=FALSE)
pairs <- read_tsv(fs::path(runDir, "out/pipeline_info/pairs.tsv"),
                  show_col_types=FALSE) |>
    filter(PAIR %in% best$PAIR) |>
    mutate(rda=as.character(fs::path(
        runDir, str_replace(ODIR, "^out/", "outAll/"),
        str_c(PAIR, "_seqSeg.rda"))))
tumorMap <- read_tsv(fs::path(clinDir, "runTumors.tsv"), show_col_types=FALSE)
clinSeg <- read_tsv(fs::path(clinDir, "runClinical.seg"),
                    show_col_types=FALSE, col_types=cols(chrom="c")) |>
    filter(chrom %in% as.character(1:22)) |>
    mutate(chrom=as.numeric(chrom))

geneDb <- fread(cmd=str_glue(
    "zcat {sdir}/resources/geneAnnotations/Exome/b37/gene_annotations.txt.gz"))
geneDb[, chrom := as.character(chrom)]
isoDir <- fs::path(sdir, "resources/vcf2maf/v1.6.12")
canon <- union(
    read_tsv(fs::path(isoDir, "isoform_overrides_uniprot"),
             show_col_types=FALSE)[[1]],
    read_tsv(fs::path(isoDir, "isoform_overrides_at_mskcc"),
             show_col_types=FALSE)[[1]]
)
geneDb <- geneDb[chrom %in% as.character(1:22) & gene %in% cnaGenes &
                     transcript %in% canon]
setkey(geneDb, chrom, start, stop)
cat("CNA genes:", length(cnaGenes), " with canonical autosomal exons:",
    uniqueN(geneDb$gene), "\n")

wMedian <- function(x, w) {
    o <- order(x)
    cw <- cumsum(w[o])/sum(w)
    x[o][which(cw >= 0.5)[1]]
}

oneTumor <- function(pairId, tumorId, rdaFile) {
    load(rdaFile)
    lrAll <- out$data[[3]]
    finite <- is.finite(lrAll)
    segs <- as_tibble(out$output)
    bins <- tibble(
        chrom=as.numeric(out$data$chrom)[finite],
        pos=round(out$data$maploc[finite]*1e6),
        lr=lrAll[finite],
        segLevel=rep(segs$seg.mean, segs$num.mark),
        cluster=rep(segs$cluster, segs$num.mark)
    )
    auto <- bins |> filter(chrom != XChr)
    ctab <- bins |>
        group_by(cluster) |>
        summarize(level=first(segLevel), nAuto=sum(chrom != XChr),
                  m=mean(lr), s=sd(lr), .groups="drop")
    kdeMode <- function(bw) {
        d <- density(auto$segLevel, bw=bw, from=-2.5, to=2.5, n=5001)
        d$x[which.max(d$y)]
    }
    sup <- map_dbl(GRID, \(cc) sum(ctab$nAuto[abs(ctab$level - cc) <= W]))
    winCenter <- median(GRID[sup >= max(sup) - 1e-9])
    inWin <- ctab |> filter(abs(level - winCenter) <= W, nAuto > 0)

    # zero of the clinical profile on the scale of this pair
    apid <- tumorMap |> filter(tumor == tumorId) |> pull(APID)
    cs <- clinSeg |> filter(ID == apid)
    clinZero <- NA_real_
    nClinBins <- 0L
    if(nrow(cs) > 0) {
        a <- as.data.table(auto |> transmute(chrom, start=pos, end=pos, segLevel))
        b <- as.data.table(cs |> transmute(chrom, start=loc.start, end=loc.end,
                                           clin=seg.mean))
        setkey(b, chrom, start, end)
        ov <- foverlaps(a, b, nomatch=NULL)
        nClinBins <- nrow(ov)
        if(nClinBins > 0) clinZero <- median(ov$segLevel - ov$clin)
    }

    off <- tribble(
        ~method, ~offset,
        "current", 0,
        "binMedian", median(auto$lr),
        "segMedian", median(auto$segLevel),
        "bigCluster04", ctab$level[which.max(ctab$nAuto)],
        "kdeMode05", kdeMode(0.05),
        "kdeMode08", kdeMode(0.08),
        "kdeMode12", kdeMode(0.12),
        "kdeMode20", kdeMode(0.20),
        "windowMode", wMedian(inWin$level, inWin$nAuto),
        "clinical", clinZero
    ) |>
        filter(!is.na(offset))

    sdFixed <- sd(bins$lr[bins$cluster == out$cluster$diploidClusterNum])
    sdFlat <- sd(auto$lr - auto$segLevel)
    callsFor <- function(o) {
        ref <- ctab |>
            filter(!is.na(s)) |>
            slice_min(abs(level - o), n=1, with_ties=FALSE)
        s <- segs |>
            mutate(seg.mean=seg.mean - o,
                   pValue=2*pnorm(
                       abs(seg.mean - if(refMode == "nearest") ref$m - o else 0),
                       sd=switch(refMode, nearest=ref$s, fixed=sdFixed,
                                 flat=sdFlat),
                                  lower.tail=FALSE),
                   FDR=p.adjust(pValue, "fdr"),
                   loc.start=loc.start*1e6, loc.end=loc.end*1e6,
                   chrom=as.character(chrom)) |>
            filter(chrom %in% as.character(1:22)) |>
            as.data.table()
        setkey(s, chrom, loc.start, loc.end)
        ff <- foverlaps(geneDb, s)[!is.na(ID)]
        ff <- ff[order(seg.mean)]
        ff <- ff[!duplicated(ff, by="gene")]
        as_tibble(ff) |>
            transmute(gene, seg.mean, FDR, num.mark,
                      call=FDR < 0.05 & abs(seg.mean) > 1)
    }
    genes <- map2(off$method, off$offset,
                  \(m, o) callsFor(o) |> mutate(method=m)) |>
        list_rbind() |>
        mutate(tumor=tumorId, APID=apid)
    list(off=off |> mutate(tumor=tumorId, APID=apid, pair=pairId,
                           clinZero=clinZero, nClinBins=nClinBins),
         genes=genes)
}

res <- pmap(list(pairs$PAIR, pairs$TUMOR, pairs$rda), oneTumor)
offs <- map(res, "off") |> list_rbind()
# one row per clinical gene symbol, scored on its annotation gene
genes <- map(res, "genes") |>
    list_rbind() |>
    inner_join(geneMap, by=c("gene"="annotGene"),
               relationship="many-to-many") |>
    mutate(gene=clinGene) |>
    select(-clinGene)

write_tsv(offs, fs::path(odir, "clinOffsets.tsv"))
# keep every called gene and every gene the clinic called
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE)
keep <- genes |>
    left_join(clin, by=c("APID", "gene"="GENE")) |>
    filter(call | !is.na(ALTERATION))
write_tsv(keep, fs::path(odir, "clinGeneCalls.tsv"))
genes |>
    group_by(method) |>
    summarize(nGeneRows=n(), nTumors=n_distinct(tumor), .groups="drop") |>
    write_tsv(fs::path(odir, "clinGeneRows.tsv"))
cat("done\n")
