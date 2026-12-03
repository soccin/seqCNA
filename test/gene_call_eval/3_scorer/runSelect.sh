#!/bin/bash
#SBATCH -J cnaSelect
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:00:00
#SBATCH -c 1
#SBATCH --mem=48G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/select.%j.out

# Score the best-normal selection metrics on SetA; runs after the
# all-pairs feature array.

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering

Rscript --vanilla "$WDIR/scoreSelect.R" "$WDIR/scorerAll" "$WDIR/clin500" \
    > "$WDIR/scorerAll/selectReport.txt"
