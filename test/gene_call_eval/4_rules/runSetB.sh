#!/bin/bash
#SBATCH -J cnaSetB
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:50:00
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/setB.%j.out

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
VDIR=/data1/core001/work/bic/socci/Pipelines/FACETS/v2026/ValidationRun
mkdir -p "$WDIR/clinB" "$WDIR/scorerB"

# check of the scoring script: SetA must reproduce the earlier numbers
Rscript --vanilla "$WDIR/scoreFrozen.R" "$WDIR/scorer" "$WDIR/clin500" \
    > "$WDIR/scorer/frozenReport.txt"

Rscript --vanilla "$WDIR/getClinical.R" "$WDIR/clinB" "$VDIR/SetB"
Rscript --vanilla "$WDIR/scorerFeatures.R" "$WDIR/scorerB" "$VDIR/SetB" \
    "$WDIR/clinB" "$WDIR/clin500/geneMap.tsv"
Rscript --vanilla "$WDIR/scoreFrozen.R" "$WDIR/scorerB" "$WDIR/clinB" \
    > "$WDIR/scorerB/frozenReport.txt"
