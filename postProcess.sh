#!/bin/bash
#
# postProcess.sh AssayName [ProjectName [MinBins]]
#
# Collect the per-pair results under out/ into the project deliverables
# directory <ProjectName>/: the PNGs, the merged IGV .seg (X chromosome
# renamed by fixXChrom.R), the gene calls (getGeneCalls: GeneMatrix.csv,
# SegmentMatrix.csv, <ProjectName>___GeneTable.xlsx) and the PDF of all
# plots (<ProjectName>___seqSeg.pdf). One job in the POST stage of
# PIPE.sh; can be run by hand after selectBestMatch.
#
# The deliverables name each sample by its tumor id only: the tables are
# rewritten by redactDeliverables.R from pairing.tsv (selectBestMatch),
# and the PDF is built from the <pair>_seqSeg.redacted.png plots
# (seqSegment TUMORID=). The PNGs copied to <ProjectName>/ keep the pair
# id; they are for checking, not for delivery.
#
# Every R script runs through bin/rscript.sh, which checks the locked
# versions; bin/loadTools.sh provides samtools and ImageMagick (magick).
#

set -eu

export SDIR="$( cd "$( dirname "$0" )" && pwd )"

source $SDIR/bin/loadTools.sh

if [ "$#" -lt "1" ]; then
    echo "usage: postProcess.sh AssayName [ProjectName [MinBins]]"
    echo
    echo "Assays"
    ls -1 $SDIR/resources/geneAnnotations | fgrep -v src | awk '{print "   "$1}'
    echo
    exit 1
fi


if [ "$#" -ge "2" ]; then
    projectName=$2
else
    projectName=$($SDIR/extractProjectIDFromPath.py $(pwd -P))
fi
echo
echo projectName=$projectName
echo

#
# MinBins: the size rule of getGeneCalls (MINBINS=), added to the
# default rule, FDR < 0.05 and |seg.mean| >= 1. Not given: no size rule.
#
minBins=${3:-}
if [ -n "$minBins" ] && [[ ! "$minBins" =~ ^[0-9]+$ ]]; then
    echo "usage: postProcess.sh AssayName [ProjectName [MinBins]]"
    echo ""
    echo "MinBins [$minBins] must be a whole number, 0 or more"
    echo
    exit 1
fi

assay=$1
if [ ! -e "$SDIR/resources/geneAnnotations/$assay" ]; then
    echo "usage: postProcess.sh AssayName [ProjectName [MinBins]]"
    echo ""
    echo "[$assay] is not a valid assay name"
    echo
    ls -1 $SDIR/resources/geneAnnotations | fgrep -v src | awk '{print "   "$1}'
    echo
    exit 1
fi

PAIRING=pairing.tsv
if [ ! -s "$PAIRING" ]; then
    echo "postProcess.sh: no $PAIRING in $(pwd); run selectBestMatch first"
    exit 1
fi

mkdir -p $projectName
find out -name "*_seqSeg.png" -exec cp {} $projectName \;
find out | fgrep .seg | head -1  | xargs head -1 | cut -f-6 >$projectName/${projectName}___IGV.seg
find out | fgrep .seg | xargs cut -f-6 | fgrep -v "loc.start" >>$projectName/${projectName}___IGV.seg

# Try to infer genome and fix X chromosome
echo
echo "fixXChrom"
echo

$SDIR/bin/rscript.sh $SDIR/fixXChrom.R $projectName/${projectName}___IGV.seg

echo
echo "getGeneCalls"
echo

find out -type f  | fgrep .seg | perl -pe 's|/[^/]+$|\n|' >lodir

$SDIR/getGeneCalls ASSAY=$assay INPUTS=lodir ODIR=$projectName${minBins:+ MINBINS=$minBins}

echo
echo "redactDeliverables"
echo

$SDIR/bin/rscript.sh $SDIR/redactDeliverables.R $PAIRING $projectName

echo
echo "seqSeg.pdf"
echo

REDACTED_PNGS=$(find out -name "*_seqSeg.redacted.png" | sort)
if [ -z "$REDACTED_PNGS" ]; then
    echo "postProcess.sh: no *_seqSeg.redacted.png under out/ (seqSegment TUMORID=)"
    exit 1
fi
magick $REDACTED_PNGS $projectName/${projectName}___seqSeg.pdf
