#
# getPairedCounts.R
#

VERSION="7.2.0"

SNAME=Sys.getenv("SNAME")
SDIR=Sys.getenv("SDIR")
SDIR=ifelse(SDIR=="","seqCNA",SDIR)
source(file.path(SDIR,"include/parseArgs.R"))
source(file.path(SDIR,"include/tools.R"))
source(file.path(SDIR,"include/clusterSegs.R"))

args=list(
    COUNTS=NULL,
    ODIR=".",
    BINSIZE="auto",
    BINLIST="",
    MINBINCOUNT=35,
    YLIM=5,
    TUMORID="",
    SEED=42L
    )

cat("###############################################################\n")
cat("#\n# Version:",VERSION,"\n")

args=parseArgs(args)

if(is.null(args)) {

    cat(readLines(file.path(SDIR,"docs","usage",paste0(SNAME,".doc"))),sep="\n")
    cat("\n\n")
    quit()

}

if(args$ODIR!="." && !dir.exists(args$ODIR)) {
    dir.create(args$ODIR,recursive=T)
}

################################################################
# Load rest of libraries after args checkout
#

library(RJSONIO)
suppressPackageStartupMessages(library(seqDNAcopy))
cat("# Version(seqDNAcopy):",packageDescription("seqDNAcopy")$Version,"\n")
keys=sort(names(args))
for(key in keys) {
    cat("#",key,"=",args[[key]],"\n")
}

################################################################

load(args$COUNTS)
sampleId=counts$param$sampleId
bb=counts$bb
cArgs=counts$args

#
# X is 23 (human) or 20 (mouse); NA for any other genome.
#

XChr=NA
if(cArgs$GENOME %in% c("hg19","b37"))
    XChr=23
if(cArgs$GENOME %in% c("mm10"))
    XChr=20

#
# Bin list (BINLIST=file): a table with the columns chrom and pos, the
# 100 bp bins of the autosomes to keep, as in counts$bb. Every other
# autosomal bin is removed before segmentation. X is not filtered: the
# list has no X bins, and X is not called (it stays in sd.logr, the
# X.seg.mean.* values and the plot). Without BINLIST nothing is
# removed.
#

binList=args$BINLIST
if(binList!="") {

    if(is.na(XChr)) {
        cat("\n\n\tFATAL ERROR BINLIST is not supported for genome [",cArgs$GENOME,"]\n\n",sep="")
        quit(status=1)
    }
    if(!file.exists(binList)) {
        cat("\n\n\tFATAL ERROR no BINLIST file [",binList,"]\n\n",sep="")
        quit(status=1)
    }

    keepBins=read.delim(binList)
    if(!all(c("chrom","pos") %in% colnames(keepBins))) {
        cat("\n\n\tFATAL ERROR BINLIST [",binList,"] needs the columns chrom and pos\n\n",sep="")
        quit(status=1)
    }

    binKey=function(chrom,pos) {as.numeric(chrom)*1e9+as.numeric(pos)}
    listed=binKey(bb$chrom,bb$pos) %in% binKey(keepBins$chrom,keepBins$pos)
    binList.listed=nrow(keepBins)
    binList.found=sum(listed)
    if(binList.found==0) {
        cat("\n\n\tFATAL ERROR no bin of BINLIST [",binList,"] is in the counts\n\n",sep="")
        quit(status=1)
    }

    numBins100.all=nrow(bb)
    bb=bb[listed | as.numeric(bb$chrom)>=XChr,]
    cat("# binList =",binList,"\n")
    cat("# binList: ",binList.found," of ",binList.listed," listed bins are in the counts; ",
        nrow(bb)," of ",numBins100.all," 100 bp bins kept (X included)\n",sep="")

}


if(tolower(args$BINSIZE)=="auto") {

    binSize=50000
    bins=bb$chrom + floor(bb$pos/binSize)*binSize/2^28
    nCounts=tapply(bb$normal,bins,sum)
    if(quantile(nCounts,.25)<1) {
        cat("\n\n\tInitial binSize guess to small, trying again with binSize=500000\n\n")
        binSize=500000
        bins=bb$chrom + floor(bb$pos/binSize)*binSize/2^28
        nCounts=tapply(bb$normal,bins,sum)
        if(quantile(nCounts,.25)<1) {
            cat("\n\n\tFATAL ERROR unable to get auto binsize to work\n\n")
            rlang::abort()
        }
    }

    binSize=100*floor(binSize/quantile(nCounts,.25))

    cat("# adjusted binSize =",binSize,"\n")

} else {
    binSize=as.numeric(args$BINSIZE)
    cat("# manually set binsize =",binSize,"\n")
}

undo.SD=2

#
# DNAcopy::segment computes its p-values by permutation, so without a
# fixed seed a rerun on the same counts can move breakpoints.
#

seed=args$SEED
set.seed(seed)
out=seqsegment(bb,sampleid=sampleId,
                binSize=binSize,minBinCount=args$MINBINCOUNT,
                undo.splits="sdundo",undo.SD=undo.SD)

#
# DNAcopy::CNA puts the sample id through make.names (data.frame
# check.names), so s_A-1__s_N becomes s_A.1__s_N in out$data and
# out$output$ID. Restore the pair id: the .seg, getGeneCalls and
# redactDeliverables.R (pairing.tsv) must all use the same id.
# plot.DNAcopy needs the two to match.
#

colnames(out$data)[3]=sampleId
out$output$ID=sampleId

clusterThreshold=0.04
out.seqseg=out
out=clustersegs(out,threshold=clusterThreshold)

#
# Baseline: the zero is the median of the autosomal bins (see
# include/clusterSegs.R). X is 23 (human) or 20 (mouse), set above; for
# any other genome every bin is used.
#

if(is.na(XChr)) {
    autoBins=rep(TRUE,nrow(out$data))
} else {
    autoBins=as.numeric(out$data$chrom)<XChr
}

out=centerOnBinMedian(out,autoBins)

out$param=list()
out$param$binSize=binSize
out$param$sampleId=sampleId
out$param$countFile=args$COUNTS
out$param$arg.binsize=args$BINSIZE
out$param$minBinCount=args$MINBINCOUNT
out$param$undo=list(undo.splits="sdundo",undo.SD=undo.SD)
out$param$genome=cArgs$GENOME
out$param$clusterThreshold=clusterThreshold
out$param$baseline="bin.median.AUTO"
out$param$seed=seed
if(binList!="") {
    out$param$binList=binList
}

#
# probe.seg.values is the segment means projected
# back on to probe space
#

probe.seg.values=double(nrow(out$dat))
probe.cluster.number=integer(nrow(out$dat))
for(ii in seq(nrow(out$output))) {
    probe.seg.values[out$segRows[ii,1]:out$segRows[ii,2]]=out$output$seg.mean[ii]
    probe.cluster.number[out$segRows[ii,1]:out$segRows[ii,2]]=out$output$cluster[ii]
}

global.mad=mad(out$dat[,3]-probe.seg.values)
rms.derivative.noise=sqrt(mean(diff(out$dat[,3])^2))
sum.logr.sq=sum(out$dat[,3]^2)
rms.logr=sqrt(mean(out$dat[,3]^2))
rms.logr.flat=sqrt(mean((out$dat[,3]-probe.seg.values)^2))
frac.logR.ltNeg2=mean(out$dat[,3] < -2)

#
# sd.logr: SD of every bin, X included. selectBestMatch keeps the normal
# with the lowest value. Unlike rms.logr it does not depend on where the
# zero is.
#

sd.logr=sd(out$data[is.finite(out$data[,3]),3])

#
# mean of diploid cluster and sd for dmp-style significance
#

cl0.mean <- mean(out$data[probe.cluster.number==out$cluster$diploidClusterNum,3])
cl0.sd <- sd(out$data[probe.cluster.number==out$cluster$diploidClusterNum,3])
pVal <- 2*pnorm(abs(out$output$seg.mean-cl0.mean),sd=cl0.sd,lower.tail=F)
FDR <- p.adjust(pVal,"fdr")

numSegments=nrow(out$output)

#
# num.bins100: the number of usable 100 bp bins (normal count above
# MINBINCOUNT, after the bin list) in the windows of each segment. A
# window of BINSIZE bp is one row of out$data and holds one or more
# 100 bp bins, so this measures the size of a segment in the same unit
# at every BINSIZE; num.mark counts windows. It is saved in the
# _seqSeg.rda as out$param$num.bins100, one value per row of
# out$output, and read from there by getGeneCalls MINBINS=. It is not
# written to the .seg file, whose columns do not change.
#
# A row of out$data is matched to its window by
# floor(maploc*1e6/binSize). That holds because seqsegment() puts each
# window at its center, binSize*(k+0.5)/1e6 Mb for window k; if it ever
# put it at the start or the end, rounding could match the next or the
# previous window. Stop if any row is not at a window center. A window
# whose normal count is above MINBINCOUNT only as a sum has no usable
# 100 bp bin and counts 0; the log gives the number of such windows.
#

winPos=out$data$maploc*1e6/binSize
if(any(abs(winPos-floor(winPos)-0.5)>1e-6)) {
    cat("\n\n\tFATAL ERROR num.bins100: the rows of out$data are not at the centers",
        " of the ",binSize," bp windows\n\n",sep="")
    quit(status=1)
}

winKey=function(chrom,pos) {as.numeric(chrom)*1e9+floor(as.numeric(pos)/binSize)}
usableWin=winKey(bb$chrom[bb$normal>args$MINBINCOUNT],bb$pos[bb$normal>args$MINBINCOUNT])
usableWins=sort(unique(usableWin))
usablePerWin=tabulate(match(usableWin,usableWins),nbins=length(usableWins))
dataBins100=usablePerWin[match(winKey(out$data$chrom,out$data$maploc*1e6),usableWins)]
dataBins100[is.na(dataBins100)]=0
cat("# num.bins100: ",sum(dataBins100==0)," of ",length(dataBins100),
    " windows have no usable 100 bp bin\n",sep="")
num.bins100=integer(numSegments)
for(ii in seq(numSegments)) {
    num.bins100[ii]=sum(dataBins100[out$segRows[ii,1]:out$segRows[ii,2]])
}
out$param$num.bins100=num.bins100

save(out,file=file.path(args$ODIR,paste0(sampleId,"_seqSeg",".rda")),compress=T)
output=out$output
output$loc.start=output$loc.start*1.e6
output$loc.end=output$loc.end*1.e6
output$pValue=pVal
output$FDR=FDR
write.table(output,
            file=file.path(args$ODIR,paste0(sampleId,"_seqSeg",".seg")),
            sep="\t",eol="\n",quote=F,row.names=F)


##################################################################################
##################################################################################

outFile=file.path(args$ODIR,paste0(sampleId,"_seqSeg",".out"))
writeVariable<-function(varName) {
    cat(varName,"=",get(varName),"\n",file=outFile,append=T)
}
cat("##############################################\n",file=outFile)

writeVariable("VERSION")
GITTag=getGITTag(SDIR)
writeVariable("GITTag")
writeVariable("sampleId")
countFile=args$COUNTS
writeVariable("countFile")
genome=cArgs$GENOME
writeVariable("genome")
arg.binsize=args$BINSIZE
writeVariable("arg.binsize")
writeVariable("binSize")
if(binList!="") {
    writeVariable("binList")
    writeVariable("binList.listed")
    writeVariable("binList.found")
}
numBins=nrow(out$data)
writeVariable("numBins")
writeVariable("undo.SD")
writeVariable("seed")
baseline="bin.median.AUTO"
writeVariable("baseline")
baseline.shift=out$cluster$baselineShift
writeVariable("baseline.shift")
writeVariable("global.mad")
writeVariable("rms.derivative.noise")
writeVariable("sum.logr.sq")
writeVariable("rms.logr")
writeVariable("rms.logr.flat")
writeVariable("frac.logR.ltNeg2")
writeVariable("sd.logr")

numSegments=nrow(output)
writeVariable("numSegments")

RMSD.seg.mean=sqrt(mean(output$seg.mean^2))
autoII=output$chrom!=XChr
numSegments.AUTO=length(which(autoII))

RMSD.seg.mean.AUTO=sqrt(mean(output$seg.mean[autoII]^2))

wiAuto=output$num.mark[autoII]/sum(output$num.mark[autoII])

wRMSD.seg.mean.AUTO=sqrt(sum( wiAuto*(output$seg.mean[autoII]^2) ))
max.abs.seg.mean.AUTO=max(abs(output$seg.mean[autoII]))

writeVariable("numSegments.AUTO")
writeVariable("RMSD.seg.mean")
writeVariable("RMSD.seg.mean.AUTO")
writeVariable("wRMSD.seg.mean.AUTO")
writeVariable("max.abs.seg.mean.AUTO")

xII=output$chrom==XChr
X.seg.mean.max=max(output$seg.mean[xII])
writeVariable("X.seg.mean.max")
X.seg.mean.min=min(output$seg.mean[xII])
writeVariable("X.seg.mean.min")

wiX=output$num.mark[xII]/sum(output$num.mark[xII])
X.seg.mean.avg=sum(wiX*output$seg.mean[xII])
writeVariable("X.seg.mean.avg")

YLIM=args$YLIM
plot2Panels <- function(out) {
    par(mfrow=c(2,1))

    plot(out,xmaploc=F,ylim=YLIM*c(-1,1),pt.cols=c("#B5D7E4","#BEBEBE"))

    abline(h=c(-1,1,log2(1.5)),lty=2,col="#333333",lwd=1)
    abline(h=global.mad*c(-1,1),lty=3,col=1)

    text(0.5,YLIM+.5-1,
        paste(
            "NumBins =",
            formatC(nrow(out$data),format="d",big.mark=","),
            "MAD =",
            formatC(global.mad,format="f"),
            "nSegs =",formatC(numSegments,format="d",big.mark=","),
            "RMSD.Segs.noX =",formatC(RMSD.seg.mean.AUTO,format="f")
            ),
        pos=4,cex=1.12)

    text(0.5,YLIM+.5-1.4,
        paste(
            "sd.logr =",
            formatC(sd.logr,format="f"),
            "rms.logr =",
            formatC(rms.logr,format="f"),
            "rms.logr.flat =",
            formatC(rms.logr.flat,format="f")
            ),
        pos=4,cex=1.12)

    plot(out,xmaploc=F,pt.cols=c("#B5D7E4","#BEBEBE"))
    abline(h=c(-2,2),lty=2,col="#333333",lwd=1)
}

plot1Panels <- function(out) {

    plot(out,xmaploc=T,ylim=YLIM*c(-1,1),pt.cols=c("#B5D7E4","#BEBEBE"))

    abline(h=c(-1,1,log2(1.5)),lty=2,col="#333333",lwd=1)
    abline(h=global.mad*c(-1,1),lty=3,col=1)

    chrom.max=tapply(out$data$maploc,out$data$chrom,max)
    abline(v=c(0,cumsum(chrom.max)),lty=2,lwd=2,col="#666666")
    text(cumsum(chrom.max)-chrom.max/2,-YLIM,unique(out$data$chrom),cex=0.8)



    label1=paste(
            "NumBins =",
            formatC(nrow(out$data),format="d",big.mark=","),
            "MAD =",
            formatC(global.mad,format="f"),
            "nSegs =",formatC(numSegments,format="d",big.mark=","),
            "RMSD.Segs.noX =",formatC(RMSD.seg.mean.AUTO,format="f")
            )

    label2=paste(
            "sd.logr =",
            formatC(sd.logr,format="f"),
            "rms.logr =",
            formatC(rms.logr,format="f"),
            "rms.logr.flat =",
            formatC(rms.logr.flat,format="f")
            )

    maxLabelLen=max(strwidth(label1,cex=1.12),strwidth(label2,cex=1.12))
    THEIGHT=strheight("XXX",cex=1.12)

    rect(-10,YLIM+.5-1+THEIGHT,maxLabelLen+0.5,YLIM+.5-1.4-THEIGHT,col="white",border=NA)

    rect(0,YLIM+.5-1+.1,maxLabelLen+0.5,YLIM+.5-1.4-.1,col="white",border=NA)

    text(0.5,YLIM+.5-1,label1,pos=4,cex=1.12)

    text(0.5,YLIM+.5-1.4,label2,pos=4,cex=1.12)

    box()

}

writePlot <- function(out,pFile) {
    png(file=pFile,type="cairo",width=1150,height=800,pointsize=16)
    plot1Panels(out)
    invisible(dev.off())
}

# png(file=pFile,type="cairo",height=1150,width=800,pointsize=16)
# plot2Panels(out)

writePlot(out,file.path(args$ODIR,paste0(sampleId,"_seqSeg",".png")))

#
# The same plot titled with the tumor id only, for the deliverable PDF,
# which must not show the normal. plot.DNAcopy takes the title from
# colnames(out$data)[3] and draws the segment means only where
# out$output$ID matches it.
#

if(args$TUMORID!="") {
    outRedacted=out
    colnames(outRedacted$data)[3]=args$TUMORID
    outRedacted$output$ID=args$TUMORID
    writePlot(outRedacted,file.path(args$ODIR,paste0(sampleId,"_seqSeg",".redacted.png")))
}

