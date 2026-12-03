#!/bin/bash
#SBATCH -J cnaDelCurve
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:00:00
#SBATCH -c 1
#SBATCH --mem=24G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/delCurve.%j.out

# DEL precision-recall curves on SetA only. SetB is not read.

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
VDIR=/data1/core001/work/bic/socci/Pipelines/FACETS/v2026/ValidationRun
mkdir -p "$WDIR/scorer4"

Rscript --vanilla "$WDIR/scorerFeatures.R" "$WDIR/scorer4" "$VDIR/SeqCNA" \
    "$WDIR/clin500" "$WDIR/clin500/geneMap.tsv"
Rscript --vanilla "$WDIR/scoreDelCurve.R" "$WDIR/scorer4" "$WDIR/clin500" \
    > "$WDIR/scorer4/delCurveReport.txt"
