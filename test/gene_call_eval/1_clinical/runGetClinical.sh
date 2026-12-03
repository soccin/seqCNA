#!/bin/bash
#SBATCH -J cnaClin
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 00:30:00
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/getClinical.%j.out

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
mkdir -p "$WDIR/clin500"
Rscript --vanilla "$WDIR/getClinical.R" "$WDIR/clin500" \
    /data1/core001/work/bic/socci/Pipelines/FACETS/v2026/ValidationRun/SeqCNA
