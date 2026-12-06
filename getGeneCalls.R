#
# getGeneCalls.R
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

VERSION="7.2.0"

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
    MINBINS="0"
    )

cat("###############################################################\n")
cat("#\n# Version:",VERSION,"\n")

args=parseArgs(args)

if(is.null(args)) {

    cat(readLines(file.path(SDIR,"docs","usage",paste0(SNAME,".doc"))),sep="\n")
    cat("\n\n")
    quit()

}

#############################################################################
library(data.table)

if(args$ODIR!="." && !dir.exists(args$ODIR)) {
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
    {
        cat("\n\n    FATAL ERROR: getGeneCalls: unknown genome [",genome,"]\n\n",sep="")
        quit(status=1)
    })

geneAnnoteFile=file.path(
    SDIR,
    glb$geneAnnotationsDir,
    args$ASSAY,
    genome,
    "gene_annotations.txt.gz")

geneDb=fread(cmd=paste0("zcat ", geneAnnoteFile))
geneDb$chrom=as.character(geneDb$chrom)
geneDb=geneDb[chrom %in% autosomes]

setkey(geneDb,chrom,start,stop)

getSegFileFromOutDir <- function(odir) {
    segFile=dir(odir,pattern="_seqSeg.seg",full.names=T)
}

#
# Calling rule. MINBINS=0 (default): FDR < QCUT and |seg.mean| >=
# LOGR_CUT. MINBINS=n, n > 0: the same, and at least n usable 100 bp
# bins in the segment. PIPE.sh sets MINBINS for IMPACT505 with its bin
# list. The cutoff is inclusive (>=) so that, in a pure clonal diploid
# tumor, a 1-copy loss (log2 1/2 = -1) and a gain to 4 copies (log2
# 4/2 = 1) are called.
#
# The number of usable 100 bp bins of each segment is not in the .seg
# file: seqSegment saves it in the _seqSeg.rda next to it
# (out$param$num.bins100, one value per row of the .seg). It is read
# only when MINBINS > 0, as the column num.bins100, and is removed
# again before the tables are written, so the tables have the same
# columns under both rules.
#
# MINBINS defaults to a string so that parseArgs keeps the value as
# given: with an integer default it would apply as.integer, which
# reads 1.5 as 1 and abc as NA.
#

MINBINS=args$MINBINS
if(!str_detect(MINBINS,"^[0-9]+$")) {
    cat("\n\n    FATAL ERROR: getGeneCalls: MINBINS [",MINBINS,
        "] must be a whole number, 0 or more\n\n",sep="")
    quit(status=1)
}
MINBINS=as.integer(MINBINS)

readSegs <- function(odir) {
    seg=fread(getSegFileFromOutDir(odir))
    if(MINBINS>0) {
        rdaFile=dir(odir,pattern="_seqSeg.rda",full.names=T)
        bins100=NULL
        if(len(rdaFile)==1) {
            rdaEnv=new.env()
            load(rdaFile,envir=rdaEnv)
            bins100=rdaEnv$out$param$num.bins100
        }
        if(is.null(bins100) || len(bins100)!=nrow(seg)) {
            cat("\n\n    FATAL ERROR: getGeneCalls: MINBINS needs num.bins100 in the",
                "_seqSeg.rda of [",odir,"]; rerun seqSegment (stage SEG) with this version\n\n")
            quit(status=1)
        }
        seg$num.bins100=bins100
    }
    seg
}

segs=rbindlist(lapply(outDirs,readSegs))

segs$chrom=as.character(segs$chrom)
segs=segs[chrom %in% autosomes]
setkey(segs,chrom,loc.start,loc.end)


ff=foverlaps(geneDb,segs)

# Get rid of overlaps that do not intersect segments
ff=ff[!is.na(ID)]


#
# DEL priority over DIPLOID over AMP
# ie partial DEL is called but not partial AMP
#

ff=ff[order(ff$seg.mean),]
ff=ff[!duplicated(ff,by=c("ID","gene"))]

suppressPackageStartupMessages({
    require(dtplyr)
    require(dplyr)
    require(tidyr)
    require(tibble)
    require(readr)
})

chromOrder=c(seq(1:99),"X","Y","M","MT")

QCUT=0.05
LOGR_CUT=1

if(MINBINS>0) {
    ffCalled <- as_tibble(ff) %>%
        filter(FDR<QCUT & abs(seg.mean)>=LOGR_CUT & num.bins100>=MINBINS) %>%
        select(-num.bins100)
} else {
    ffCalled <- as_tibble(ff) %>%
        filter(FDR<QCUT & abs(seg.mean)>=LOGR_CUT)
}

geneEvents <- ffCalled %>%
    mutate(seg.mean=round(seg.mean,3)) %>%
    spread(ID,seg.mean,fill=NA) %>%
    mutate(chrom=factor(chrom,levels=chromOrder)) %>%
    arrange(chrom,loc.start)

if(nrow(geneEvents)==0) {
    readmeFile=file.path(args$ODIR,"README.txt")
    msg=paste0("\n    No significant copy number changes in the ",args$ASSAY," genes\n\n")
    cat(msg,file=readmeFile)
    cat(msg)
    quit()
}


write_csv(geneEvents,file.path(args$ODIR,paste0("SegmentMatrix.csv")),na="")

robustMin <- function(xx) {

    x1=as.numeric((xx[!is.na(xx) & xx!=""]))
    ifelse(len(x1)>0,min(x1),0)

}

#
# Canonical isoforms for Exome: the vcf2maf v1.6.12 override lists,
# vendored in resources/vcf2maf/v1.6.12/ (they were read from
# /opt/common on the LSF clusters). They are human transcripts, so they
# do not apply to Exome on mm10.
#
if(args$ASSAY %in% c("Exome") && genome=="b37") {
    isoDir=file.path(SDIR,"resources/vcf2maf/v1.6.12")
    iso1=read_tsv(file.path(isoDir,"isoform_overrides_uniprot"),show_col_types=FALSE)
    iso2=read_tsv(file.path(isoDir,"isoform_overrides_at_mskcc"),show_col_types=FALSE)
    canonicalIsoforms=union(iso1[[1]],iso2[[1]])
} else {
    canonicalIsoforms=sort(unique(geneEvents$transcript))
}

geneCalls <- geneEvents %>%
    filter(transcript %in% canonicalIsoforms) %>%
    group_by(gene,transcript) %>%
    summarize_at(vars(matches("^s_")),robustMin)

if(args$ASSAY=="M-IMPACT_v2") {
    mm.genes=convertGeneSymbolsMouseToHuman(geneCalls$gene) %>%
        tibble %>%
        distinct(MGI.symbol,.keep_all=T)

    geneCalls=geneCalls %>%
        left_join(mm.genes,by=c(gene="MGI.symbol")) %>%
        select(gene,HGNC.gene=HGNC.symbol,everything())
}

write_csv(geneCalls,file.path(args$ODIR,paste0("GeneMatrix.csv")))

geneTable <- ffCalled %>%
    filter(transcript %in% canonicalIsoforms) %>%
    arrange(seg.mean) %>%
    distinct(ID,gene,transcript,.keep_all=T) %>%
    select(ID,gene,transcript,chrom,loc.start,loc.end,seg.mean,FDR) %>%
    mutate(chrom=factor(chrom,levels=chromOrder)) %>%
    mutate(seg.mean=round(seg.mean,3)) %>%
    arrange(ID,chrom,loc.start)


if(args$ASSAY=="M-IMPACT_v2") {
    geneTable=geneTable %>%
        left_join(mm.genes,by=c(gene="MGI.symbol")) %>%
        select(ID,gene,HGNC.gene=HGNC.symbol,everything())
}

require(openxlsx)
pID=basename(gsub("/$","",args$ODIR))
write.xlsx(geneTable,file.path(args$ODIR,paste0(pID,"___","GeneTable.xlsx")))
