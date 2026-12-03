#!/bin/bash
#SBATCH -J cnaBaseEval2
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:30:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/eval2.%A_%a.out
#
# usage: sbatch --array=0-(NTASK-1) runEval2.sh ODIR RUNDIR NTASK
#

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
ODIR=$1
RUNDIR=$2
NTASK=$3

mkdir -p "$ODIR"
hostname
Rscript --vanilla "$WDIR/baselineEval2.R" "$ODIR" "$RUNDIR" "$NTASK" "$SLURM_ARRAY_TASK_ID"
