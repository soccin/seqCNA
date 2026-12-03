#
# getGeneCalls.R
#
# Gene-level AMP and DEL calls from the seqSegment output of each pair
# (<pair>_seqSeg.seg, .rda and .out). The log2 ratios are relative to
# the baseline set by seqSegment, the median of the autosomal bins.
#
# DEL: one of the segments over the gene's exons is below -LOGR_CUT,
#      has pValue < PCUT (seqSegment: normal test against the SD of the
#      bins about their segment level) and at least MINDELBINS bins. A
#      gene partly in a deletion is a deletion. MINDELBINS=1 also calls
#      deletions in short segments (micro deletions).
#
# AMP: the mean log2 ratio of the bins in the gene span (first to last
#      exon) is above LOGR_CUT, with at least MINAMPBINS bins in the
#      span and the same normal test of that mean, and the gene is
#      amplified as a whole: the share of the bins in the span that are
#      in segments above LOGR_CUT is at least MINFRACAMP (1: all of
#      them). A gene partly in a gain is not an amplification.
#
# DEL has priority over AMP. No FDR is used.
#

convertGeneSymbolsMouseToHuman <- function(mgg) {

    source(file.path(SDIR,"convert_mouse_to_human.R"))

    mgg=tibble(Gene=unique(mgg))
    genesV2=convert_mouse_to_human(mgg) %>%
        rename(HGNC.symbol=Gene) %>%
        bind_cols(mgg) %>%
        rename(MGI.symbol=Gene)

    genesV2

}

VERSION="7.0.0"

SNAME=Sys.getenv("SNAME")
SDIR=Sys.getenv("SDIR")
SDIR=ifelse(SDIR=="","seqCNA",SDIR)
source(file.path(SDIR,"include/parseArgs.R"))
source(file.path(SDIR,"include/tools.R"))
source(file.path(SDIR,"include/globals.R"))


args=list(
    ASSAY=NULL,
    INPUTS=NULL,
    ODIR=".",
    MINFRACAMP=1,
    MINAMPBINS=12L,
    MINDELBINS=20L
    )
knownArgs=names(args)

cat("###############################################################\n")
cat("#\n# Version:",VERSION,"\n")

args=parseArgs(args)

if(is.null(args)) {

    cat(readLines(file.path(SDIR,"docs","usage",paste0(SNAME,".doc"))),sep="\n")
    cat("\n\n")
    quit()

}

LOGR_CUT=1
PCUT=0.01

fatal <- function(...) {
    cat("\n\n    FATAL ERROR: getGeneCalls: ",...,"\n\n",sep="")
    quit(status=1)
}

#
# parseArgs keeps any KEY=VALUE, so a misspelled option (MINDELBIN=1)
# would be ignored and the default used. postProcess.sh passes its
# KEY=VALUE arguments through, so stop on an unknown key.
#
unknownArgs=setdiff(names(args),knownArgs)
if(len(unknownArgs)>0) {
    fatal("unknown option(s) ",str_c(unknownArgs,collapse=", "),
          "; known: ",str_c(knownArgs,collapse=", "))
}

if(is.na(args$MINFRACAMP) || args$MINFRACAMP<=0 || args$MINFRACAMP>1) {
    fatal("MINFRACAMP must be above 0 and at most 1")
}
if(is.na(args$MINAMPBINS) || args$MINAMPBINS<1) {
    fatal("MINAMPBINS must be an integer of 1 or more")
}
if(is.na(args$MINDELBINS) || args$MINDELBINS<1) {
    fatal("MINDELBINS must be an integer of 1 or more")
}

for(key in sort(names(args))) {
    cat("#",key,"=",args[[key]],"\n")
}
cat("# LOGR_CUT =",LOGR_CUT,"\n")
cat("# PCUT =",PCUT,"\n")

#############################################################################
library(data.table)
suppressPackageStartupMessages({
    require(dplyr)
    require(tidyr)
    require(tibble)
    require(readr)
})

if(args$ODIR!="." & !dir.exists(args$ODIR)) {
    dir.create(args$ODIR,recursive=T)
}


outDirs=scan(args$INPUTS,"")

# Get Genome from one outfile
out1file=dir(outDirs[1],pattern="_seqSeg.out",full.names=T)
out1=parseSeqCNAOutFile(out1file)

genome=normalizeGenomeTag(out1$genome)

#
# Gene calls are made on the autosomes only. A call on X or Y needs a
# sex-matched normal and the known sex of the sample, which we do not
# have. The segments name X by number (23 human, 20 mouse) and the
# annotations name it X, 23 or not at all, so keep the autosomes by
# number in both rather than rely on the names not matching.
#

autosomes=switch(genome,
    b37=as.character(1:22),
    mm10=as.character(1:19),
    fatal("unknown genome [",genome,"]"))

geneAnnoteFile=file.path(
    SDIR,
    glb$geneAnnotationsDir,
    args$ASSAY,
    genome,
    "gene_annotations.txt.gz")

geneDb=fread(cmd=paste0("zcat ", geneAnnoteFile))
geneDb$chrom=as.character(geneDb$chrom)
geneDb=geneDb[chrom %in% autosomes]

#
# Canonical isoforms for Exome: the vcf2maf v1.6.12 override lists,
# vendored in resources/vcf2maf/v1.6.12/ (they were read from
# /opt/common on the LSF clusters). The other assays list only the
# transcripts to call.
#
if(args$ASSAY %in% c("Exome")) {
    isoDir=file.path(SDIR,"resources/vcf2maf/v1.6.12")
    iso1=read_tsv(file.path(isoDir,"isoform_overrides_uniprot"),show_col_types=FALSE)
    iso2=read_tsv(file.path(isoDir,"isoform_overrides_at_mskcc"),show_col_types=FALSE)
    canonicalIsoforms=union(iso1[[1]],iso2[[1]])
    geneDb=geneDb[transcript %in% canonicalIsoforms]
}

#
# exons: one row per exon. spans: first to last exon of each gene and
# transcript.
#

exons=geneDb[,.(chrom,start,end=stop,gene,transcript)]
spans=geneDb[,.(start=min(start),end=max(stop)),by=.(chrom,gene,transcript)]
setkey(spans,chrom,start,end)

#
# The calls of one pair, one row per called gene and transcript.
#
callPair <- function(odir) {

    outFile=dir(odir,pattern="_seqSeg\\.out$",full.names=T)
    segFile=dir(odir,pattern="_seqSeg\\.seg$",full.names=T)
    rdaFile=dir(odir,pattern="_seqSeg\\.rda$",full.names=T)
    if(len(outFile)!=1 || len(segFile)!=1 || len(rdaFile)!=1) {
        fatal("need one _seqSeg .out, .seg and .rda in [",odir,"]")
    }

    info=parseSeqCNAOutFile(outFile)
    if(is.null(info$baseline) || info$baseline!="bin.median.AUTO") {
        fatal("[",outFile,"] is from a seqSegment without the bin-median ",
              "baseline: rerun seqSegment (stage SEG) with this version")
    }
    sdFlat=as.numeric(info$sd.logr.flat.AUTO)

    segs=fread(segFile)
    segs[,chrom:=as.character(chrom)]

    env=new.env()
    load(rdaFile,envir=env)
    out=env$out

    lr=out$data[[3]]
    finite=is.finite(lr)
    if(sum(segs$num.mark)!=sum(finite)) {
        fatal("bins and segments do not match in [",odir,"]")
    }
    bins=data.table(
        chrom=as.character(as.numeric(out$data$chrom))[finite],
        start=round(out$data$maploc[finite]*1e6),
        lr=lr[finite],
        segLevel=rep(segs$seg.mean,segs$num.mark)
        )

    #
    # Each bin must lie in its segment (to 1 bp; the .seg has the
    # positions in bp, the .rda in Mb). This also checks that
    # out$data$chrom is the chromosome number (not a factor) and maploc
    # is in Mb: otherwise no bin would fall in a gene, with no message.
    #
    inSeg=bins$chrom==rep(segs$chrom,segs$num.mark) &
        bins$start>=rep(segs$loc.start,segs$num.mark)-1 &
        bins$start<=rep(segs$loc.end,segs$num.mark)+1
    if(!isTRUE(all(inSeg))) {
        fatal("bin positions do not match the segments in [",odir,"]")
    }

    bins[,end:=start]
    bins=bins[chrom %in% autosomes]

    segs=segs[chrom %in% autosomes]
    setnames(segs,c("loc.start","loc.end"),c("start","end"))
    setkey(segs,chrom,start,end)

    #
    # The segment reported with each call. DEL: the lowest segment over
    # the exons that qualifies as a deletion. AMP: the lowest segment
    # above LOGR_CUT over the exons. With the default MINFRACAMP=1 every
    # segment over the exons of an AMP gene is above LOGR_CUT; with a
    # lower MINFRACAMP the lowest one need not be. If no exon lies in
    # such a segment (exons between two segments, or only bins between
    # exons in a gain), the lowest segment above LOGR_CUT over the gene
    # span. An AMP gene always has one: some of its bins are in a
    # segment above LOGR_CUT (fracAmp > 0), and each bin lies in its
    # segment (checked above).
    #

    geneSeg=foverlaps(exons,segs,nomatch=NULL)
    geneSeg=unique(geneSeg,by=c("gene","transcript","chrom","start","end"))
    geneSeg[,isDel:=seg.mean < -LOGR_CUT & pValue < PCUT & num.mark >= args$MINDELBINS]
    setorder(geneSeg,seg.mean)

    segCols=c("gene","transcript","chrom","start","end","num.mark",
              "cluster","pValue","FDR","seg.mean")
    delSeg=unique(geneSeg[isDel==TRUE],by=c("gene","transcript"))[,..segCols]

    spanSeg=foverlaps(spans,segs,nomatch=NULL)
    setorder(spanSeg,seg.mean)
    ampSegExon=unique(geneSeg[seg.mean > LOGR_CUT],by=c("gene","transcript"))[,..segCols]
    ampSegSpan=unique(spanSeg[seg.mean > LOGR_CUT],by=c("gene","transcript"))[,..segCols]
    ampSeg=rbind(ampSegExon,ampSegSpan[!ampSegExon,on=.(gene,transcript)])

    #
    # Bins in the span of each gene
    #

    binHit=foverlaps(bins,spans,nomatch=NULL)[,
        .(nBins=.N,
          gene.mean=mean(lr),
          fracAmp=mean(segLevel > LOGR_CUT),
          fracDel=mean(segLevel < -LOGR_CUT)),
        by=.(gene,transcript)]

    dels=as_tibble(delSeg) |>
        left_join(as_tibble(binHit),by=c("gene","transcript")) |>
        mutate(call="DEL",value=seg.mean,pCall=pValue)

    amps=as_tibble(binHit) |>
        filter(
            nBins >= args$MINAMPBINS,
            gene.mean > LOGR_CUT,
            2*pnorm(-abs(gene.mean)/sdFlat) < PCUT,
            fracAmp >= args$MINFRACAMP
        ) |>
        anti_join(dels,by=c("gene","transcript")) |>
        inner_join(as_tibble(ampSeg),by=c("gene","transcript")) |>
        mutate(call="AMP",value=gene.mean,
               pCall=2*pnorm(-abs(gene.mean)/sdFlat))

    bind_rows(dels,amps) |>
        mutate(ID=info$sampleId,nBins=coalesce(nBins,0L))

}

calls=lapply(outDirs,callPair) |> bind_rows()

if(nrow(calls)==0) {
    readmeFile=file.path(args$ODIR,"README.txt")
    cat("\n    No significant copy number changes\n\n",file=readmeFile)
    cat("\n    No significant copy number changes\n\n")
    quit()
}

calls=calls |>
    rename(loc.start=start,loc.end=end) |>
    mutate(
        seg.mean=round(seg.mean,3),
        gene.mean=round(gene.mean,3),
        value=round(value,3),
        fracAmp=round(fracAmp,3),
        fracDel=round(fracDel,3)
    ) |>
    arrange(ID,as.integer(chrom),loc.start,gene,transcript)

if(args$ASSAY=="M-IMPACT_v2") {
    mm.genes=convertGeneSymbolsMouseToHuman(calls$gene) |>
        tibble() |>
        distinct(MGI.symbol,.keep_all=T) |>
        select(MGI.symbol,HGNC.gene=HGNC.symbol)
}

#
# SegmentMatrix.csv: the segment of each call, one column per pair
#

segmentMatrix=calls |>
    select(chrom,loc.start,loc.end,num.mark,cluster,pValue,FDR,
           gene,transcript,call,ID,seg.mean) |>
    pivot_wider(names_from=ID,values_from=seg.mean) |>
    arrange(as.integer(chrom),loc.start,gene,transcript)

write_csv(segmentMatrix,file.path(args$ODIR,paste0("SegmentMatrix.csv")),na="")

#
# GeneMatrix.csv: genes by pairs; the log2 ratio of the call (DEL: the
# deleted segment, AMP: the gene mean), 0 where there is no call
#

geneCalls=calls |>
    select(gene,transcript,ID,value) |>
    pivot_wider(names_from=ID,values_from=value,values_fill=0) |>
    arrange(gene,transcript)

if(args$ASSAY=="M-IMPACT_v2") {
    geneCalls=geneCalls |>
        left_join(mm.genes,by=c(gene="MGI.symbol")) |>
        select(gene,HGNC.gene,everything())
}

write_csv(geneCalls,file.path(args$ODIR,paste0("GeneMatrix.csv")))

#
# GeneTable.xlsx: one row per pair and called gene
#

geneTable=calls |>
    select(ID,gene,transcript,call,chrom,loc.start,loc.end,seg.mean,
           gene.mean,pValue=pCall,nBins,fracAmp,fracDel)

if(args$ASSAY=="M-IMPACT_v2") {
    geneTable=geneTable |>
        left_join(mm.genes,by=c(gene="MGI.symbol")) |>
        select(ID,gene,HGNC.gene,everything())
}

require(openxlsx)
pID=basename(gsub("/$","",args$ODIR))
write.xlsx(geneTable,file.path(args$ODIR,paste0(pID,"___","GeneTable.xlsx")))

cat("\ncalls:",sum(calls$call=="AMP"),"AMP,",sum(calls$call=="DEL"),"DEL in",
    n_distinct(calls$ID),"of",len(outDirs),"samples\n\n")
