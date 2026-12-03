#!/bin/bash
#SBATCH -J cnaDelDev
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:00:00
#SBATCH -c 1
#SBATCH --mem=24G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/delDev.%j.out

# DEL rule development on SetA only. SetB is not read here; it is kept
# for one check of whatever rule is chosen.

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
VDIR=/data1/core001/work/bic/socci/Pipelines/FACETS/v2026/ValidationRun
mkdir -p "$WDIR/scorer3"

Rscript --vanilla "$WDIR/scorerFeatures.R" "$WDIR/scorer3" "$VDIR/SeqCNA" \
    "$WDIR/clin500" "$WDIR/clin500/geneMap.tsv"
Rscript --vanilla "$WDIR/scoreDel.R" "$WDIR/scorer3" "$WDIR/clin500" \
    > "$WDIR/scorer3/delReport.txt"
