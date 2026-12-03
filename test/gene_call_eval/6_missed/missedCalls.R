#
# Detail for every clinical gene call: what seqCNA sees at that gene
# in the best pair, with the profile centered on the clinical zero so
# that centering is not a factor. Read only; scratch output.
#
# usage: Rscript missedCalls.R ODIR RUNDIR CLINDIR GENELIST
#
# Per clinical call:
#   inAnnot      gene has canonical autosomal exons in the annotation
#   segMin/Max   lowest and highest seqCNA segment over the gene's exons
#   fdrMin/Max   FDR of those segments (SD of the baseline cluster)
#   nmMin/Max    bins in those segments
#   geneMean     mean bin log ratio inside the gene span; nGeneBins
#   clinMin/Max  lowest and highest clinical seg.mean over the gene span
#   clinNm       num.mark of the clinical segment with the largest |seg.mean|
#

suppressPackageStartupMessages({
    library(tidyverse)
    library(data.table)
})

args <- commandArgs(trailingOnly=TRUE)
odir <- args[1]
runDir <- args[2]
clinDir <- args[3]
geneMapAll <- read_tsv(args[4], show_col_types=FALSE) |>
    select(clinGene, annotGene, status)
cnaGenes <- unique(na.omit(geneMapAll$annotGene))

XChr <- 23L
sdir <- fs::path(runDir, "seqCNA")

best <- read_tsv(fs::path(runDir, "pairing.tsv"), show_col_types=FALSE)
pairs <- read_tsv(fs::path(runDir, "out/pipeline_info/pairs.tsv"),
                  show_col_types=FALSE) |>
    filter(PAIR %in% best$PAIR) |>
    mutate(rda=as.character(fs::path(
        runDir, str_replace(ODIR, "^out/", "outAll/"),
        str_c(PAIR, "_seqSeg.rda"))))
tumorMap <- read_tsv(fs::path(clinDir, "runTumors.tsv"), show_col_types=FALSE)
clin <- read_csv(fs::path(clinDir, "runGeneCalls.csv"), show_col_types=FALSE) |>
    left_join(geneMapAll, by=c("GENE"="clinGene")) |>
    mutate(clinGene=GENE, GENE=coalesce(annotGene, GENE))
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
annotAny <- unique(geneAll$gene)
annotChrom <- as_tibble(geneAll) |>
    filter(gene %in% cnaGenes) |>
    distinct(gene, chrom) |>
    group_by(gene) |>
    summarize(annotChrom=str_c(chrom, collapse=","), .groups="drop")
exons <- as_tibble(geneAll) |>
    filter(chrom %in% as.character(1:22), gene %in% cnaGenes,
           transcript %in% canon)
spans <- exons |>
    group_by(gene, chrom) |>
    summarize(start=min(start), stop=max(stop), .groups="drop")

oneTumor <- function(pairId, tumorId, rdaFile) {
    apid <- tumorMap |> filter(tumor == tumorId) |> pull(APID)
    cc <- clin |> filter(APID == apid)
    if(nrow(cc) == 0) return(NULL)
    load(rdaFile)
    lrAll <- out$data[[3]]
    finite <- is.finite(lrAll)
    segs <- as_tibble(out$output)
    bins <- tibble(
        chrom=as.character(as.numeric(out$data$chrom)[finite]),
        pos=round(out$data$maploc[finite]*1e6),
        lr=lrAll[finite],
        segLevel=rep(segs$seg.mean, segs$num.mark),
        cluster=rep(segs$cluster, segs$num.mark)
    )
    auto <- bins |> filter(chrom != as.character(XChr))
    sdFixed <- sd(bins$lr[bins$cluster == out$cluster$diploidClusterNum])

    cs <- clinSeg |> filter(ID == apid)
    if(nrow(cs) == 0) return(NULL)
    a <- as.data.table(auto |> transmute(chrom, start=pos, end=pos, segLevel))
    b <- as.data.table(cs |> transmute(chrom, start=loc.start, end=loc.end,
                                       clin=seg.mean, clinNm=num.mark))
    setkey(b, chrom, start, end)
    ov <- foverlaps(a, b, nomatch=NULL)
    clinZero <- median(ov$segLevel - ov$clin)

    s <- segs |>
        mutate(seg.mean=seg.mean - clinZero,
               pValue=2*pnorm(abs(seg.mean), sd=sdFixed, lower.tail=FALSE),
               FDR=p.adjust(pValue, "fdr"),
               start=loc.start*1e6, end=loc.end*1e6,
               chrom=as.character(chrom)) |>
        select(chrom, start, end, seg.mean, FDR, num.mark) |>
        as.data.table()
    setkey(s, chrom, start, end)

    ex <- as.data.table(exons |> filter(gene %in% cc$GENE) |>
                            transmute(chrom, start, end=stop, gene))
    sp <- as.data.table(spans |> filter(gene %in% cc$GENE) |>
                            transmute(chrom, start, end=stop, gene))
    if(nrow(ex) == 0) {
        return(cc |> mutate(tumor=tumorId, clinZero=clinZero, sdFixed=sdFixed))
    }
    segHit <- as_tibble(foverlaps(ex, s, nomatch=NULL)) |>
        distinct(gene, seg.mean, FDR, num.mark) |>
        group_by(gene) |>
        summarize(nSeg=n(),
                  segMin=min(seg.mean), fdrMin=FDR[which.min(seg.mean)],
                  nmMin=num.mark[which.min(seg.mean)],
                  segMax=max(seg.mean), fdrMax=FDR[which.max(seg.mean)],
                  nmMax=num.mark[which.max(seg.mean)], .groups="drop")
    bb <- as.data.table(auto |> transmute(chrom, start=pos, end=pos, lr))
    setkey(sp, chrom, start, end)
    binHit <- as_tibble(foverlaps(bb, sp, nomatch=NULL)) |>
        group_by(gene) |>
        summarize(nGeneBins=n(), geneMean=mean(lr) - clinZero,
                  .groups="drop")
    clinHit <- as_tibble(foverlaps(sp, b, nomatch=NULL)) |>
        group_by(gene) |>
        summarize(clinMin=min(clin), clinMax=max(clin),
                  clinNm=clinNm[which.max(abs(clin))], .groups="drop")
    cc |>
        mutate(tumor=tumorId, clinZero=clinZero, sdFixed=sdFixed) |>
        left_join(segHit, by=c("GENE"="gene")) |>
        left_join(binHit, by=c("GENE"="gene")) |>
        left_join(clinHit, by=c("GENE"="gene"))
}

res <- pmap(list(pairs$PAIR, pairs$TUMOR, pairs$rda), oneTumor) |>
    list_rbind() |>
    mutate(inAnnot=GENE %in% spans$gene, inAnnotAny=GENE %in% annotAny) |>
    left_join(annotChrom, by=c("GENE"="gene"))
write_tsv(res, fs::path(odir, "clinicalCallDetail.tsv"))
cat("rows:", nrow(res), "\n")
