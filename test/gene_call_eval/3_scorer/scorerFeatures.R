#
# Features for the offline gene-call scorer: for the best pair of every
# tumor, everything needed to call genes under different settings
# without loading the .rda files again. Read only on inputs; scratch
# output.
#
# usage: Rscript scorerFeatures.R ODIR RUNDIR CLINDIR GENEMAP
#
# Outputs in ODIR:
#   tumors.tsv  tumor, APID, centering offsets, noise SDs
#   segs.tsv    every segment (X included): tumor, idx, chrom, seg.mean,
#               num.mark; levels on the saved scale (current baseline 0)
#   genes.tsv   tumor x scored clinical gene: index of the lowest and of
#               the highest segment over the gene's exons, mean bin log
#               ratio in the gene span, bins in the span, clinical
#               seg.mean range over the span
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

XChr <- 23L
sdir <- fs::path(runDir, "seqCNA")

# Optional CHUNK NCHUNKS (args 5, 6): every pair of the run, not only the
# best one per tumor, for the tumors of that chunk.
allPairs <- length(args) >= 6
best <- read_tsv(fs::path(runDir, "pairing.tsv"), show_col_types=FALSE)
pairs <- read_tsv(fs::path(runDir, "out/pipeline_info/pairs.tsv"),
                  show_col_types=FALSE)
if(allPairs) {
    chunk <- as.integer(args[5])
    nChunks <- as.integer(args[6])
    tumorIds <- sort(unique(pairs$TUMOR))
    pairs <- pairs |>
        filter((match(TUMOR, tumorIds) - 1) %% nChunks + 1 == chunk)
} else {
    pairs <- pairs |> filter(PAIR %in% best$PAIR)
}
pairs <- pairs |>
    mutate(rda=as.character(fs::path(
        runDir, str_replace(ODIR, "^out/", "outAll/"),
        str_c(PAIR, "_seqSeg.rda"))))
tumorMap <- read_tsv(fs::path(clinDir, "runTumors.tsv"), show_col_types=FALSE)
clinSeg <- read_tsv(fs::path(clinDir, "runClinical.seg"),
                    show_col_types=FALSE, col_types=cols(chrom="c"))

geneAll <- fread(cmd=str_glue(
    "zcat {sdir}/resources/geneAnnotations/Exome/b37/gene_annotations.txt.gz"))
geneAll[, chrom := as.character(chrom)]
isoDir <- fs::path(sdir, "resources/vcf2maf/v1.6.12")
canon <- union(
    read_tsv(fs::path(isoDir, "isoform_overrides_uniprot"),
             show_col_types=FALSE)[[1]],
    read_tsv(fs::path(isoDir, "isoform_overrides_at_mskcc"),
             show_col_types=FALSE)[[1]]
)
exons <- as_tibble(geneAll) |>
    filter(chrom %in% as.character(1:22), gene %in% geneMap$annotGene,
           transcript %in% canon)
ex <- as.data.table(exons |> transmute(chrom, start, end=stop, gene))
sp <- as.data.table(
    exons |>
        group_by(gene, chrom) |>
        summarize(start=min(start), end=max(stop), .groups="drop") |>
        select(chrom, start, end, gene))
setkey(sp, chrom, start, end)
exKeyed <- copy(ex)
setkey(exKeyed, chrom, start, end)

oneTumor <- function(pairId, tumorId, rdaFile) {
    apid <- tumorMap |> filter(tumor == tumorId) |> pull(APID)
    load(rdaFile)
    lrAll <- out$data[[3]]
    finite <- is.finite(lrAll)
    segs <- as_tibble(out$output) |> mutate(idx=row_number())
    bins <- tibble(
        chrom=as.character(as.numeric(out$data$chrom)[finite]),
        pos=round(out$data$maploc[finite]*1e6),
        lr=lrAll[finite],
        segLevel=rep(segs$seg.mean, segs$num.mark),
        cluster=rep(segs$cluster, segs$num.mark)
    )
    auto <- bins |> filter(chrom != as.character(XChr))

    cs <- clinSeg |> filter(ID == apid)
    clinZero <- NA_real_
    clinHit <- tibble(gene=character(), clinMin=double(), clinMax=double())
    if(nrow(cs) > 0) {
        a <- as.data.table(auto |> transmute(chrom, start=pos, end=pos, segLevel))
        b <- as.data.table(cs |> transmute(chrom, start=loc.start, end=loc.end,
                                           clin=seg.mean))
        setkey(b, chrom, start, end)
        ov <- foverlaps(a, b, nomatch=NULL)
        if(nrow(ov) > 0) clinZero <- median(ov$segLevel - ov$clin)
        clinHit <- as_tibble(foverlaps(sp, b, nomatch=NULL)) |>
            group_by(gene) |>
            summarize(clinMin=min(clin), clinMax=max(clin), .groups="drop")
    }

    s <- as.data.table(segs |> transmute(
        chrom=as.character(chrom), start=loc.start*1e6, end=loc.end*1e6,
        idx, seg.mean))
    setkey(s, chrom, start, end)
    geneSeg <- as_tibble(foverlaps(ex, s, nomatch=NULL)) |>
        distinct(gene, idx, seg.mean)
    segHit <- geneSeg |>
        group_by(gene) |>
        summarize(nSeg=n(), idxMin=idx[which.min(seg.mean)],
                  idxMax=idx[which.max(seg.mean)], .groups="drop")
    # fracAmp: share of the bins in the gene span that sit in segments
    # above the AMP cutoff (+1 after bin-median centering). 1 means the
    # whole gene is amplified. spanSegMin: lowest segment level over the
    # span, on the saved scale.
    offBM <- median(auto$lr)
    bb <- as.data.table(auto |> transmute(chrom, start=pos, end=pos, lr,
                                          segLevel))
    binHit <- as_tibble(foverlaps(bb, sp, nomatch=NULL)) |>
        group_by(gene) |>
        summarize(nGeneBins=n(), geneMean=mean(lr), geneMedian=median(lr),
                  fracAmp=mean(segLevel - offBM > 1),
                  fracDel=mean(segLevel - offBM < -1),
                  nDelBins=sum(segLevel - offBM < -1),
                  spanSegMin=min(segLevel),
                  .groups="drop")

    # same, bins inside the exons only
    exHit <- as_tibble(foverlaps(bb, exKeyed, nomatch=NULL)) |>
        distinct(gene, chrom, i.start, .keep_all=TRUE) |>
        group_by(gene) |>
        summarize(nExonBins=n(), exonMean=mean(lr), .groups="drop")

    genes <- geneMap |>
        left_join(segHit, by=c("annotGene"="gene")) |>
        left_join(binHit, by=c("annotGene"="gene")) |>
        left_join(exHit, by=c("annotGene"="gene")) |>
        left_join(clinHit, by=c("annotGene"="gene")) |>
        mutate(tumor=tumorId, pair=pairId)
    # Selection metrics, all finite bins, X included. rmsLogr is the
    # pipeline's rms.logr (about the saved zero). sdAll does not depend
    # on any centering. rmsBinMedian is rms.logr with the zero at the
    # autosomal bin median. rmsFlat and rmsDeriv are noise only: bins
    # about their segment levels, and differences of adjacent bins.
    list(
        geneSegs=geneSeg |>
            filter(gene %in% geneMap$annotGene) |>
            transmute(tumor=tumorId, pair=pairId, gene, idx),
        tumor=tibble(
            tumor=tumorId, APID=apid, pair=pairId,
            rmsLogr=sqrt(mean(bins$lr^2)),
            sdAll=sd(bins$lr),
            rmsBinMedian=sqrt(mean((bins$lr - offBM)^2)),
            rmsFlat=sqrt(mean((bins$lr - bins$segLevel)^2)),
            rmsDeriv=sqrt(mean(diff(bins$lr)^2)),
            offCurrent=0, offBinMedian=median(auto$lr),
            offSegMedian=median(auto$segLevel), offClinical=clinZero,
            sdFixed=sd(bins$lr[bins$cluster == out$cluster$diploidClusterNum]),
            sdFlat=sd(auto$lr - auto$segLevel),
            nSegs=nrow(segs)),
        segs=segs |> transmute(tumor=tumorId, pair=pairId, idx, chrom,
                               seg.mean, num.mark),
        genes=genes)
}

res <- pmap(list(pairs$PAIR, pairs$TUMOR, pairs$rda), oneTumor)
write_tsv(map(res, "tumor") |> list_rbind(), fs::path(odir, "tumors.tsv"))
write_tsv(map(res, "segs") |> list_rbind(), fs::path(odir, "segs.tsv"))
write_tsv(map(res, "genes") |> list_rbind(), fs::path(odir, "genes.tsv"))
write_tsv(map(res, "geneSegs") |> list_rbind(), fs::path(odir, "geneSegs.tsv"))
cat("done\n")
