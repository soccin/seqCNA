#!/bin/bash
#SBATCH -J cnaSweep2
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:30:00
#SBATCH -c 1
#SBATCH --mem=24G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/scorerSweep2.%j.out

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
Rscript --vanilla "$WDIR/scorerSweep2.R" "$WDIR/scorer" "$WDIR/clin500"
Rscript --vanilla "$WDIR/scorerBoot.R" "$WDIR/scorer" > "$WDIR/scorer/bootReport.txt"
