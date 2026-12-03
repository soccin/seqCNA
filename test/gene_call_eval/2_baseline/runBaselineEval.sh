#!/bin/bash
#SBATCH -J cnaBaseEval
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 00:30:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/baselineEval.%j.out

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
RUNDIR=${1:?usage: sbatch runBaselineEval.sh RUNDIR}

hostname
which Rscript
Rscript --vanilla "$WDIR/baselineEval.R" "$WDIR" "$RUNDIR"
