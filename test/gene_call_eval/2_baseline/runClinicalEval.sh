#!/bin/bash
#SBATCH -J cnaClinEval
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/clinicalEval.%j.out

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
VDIR=/data1/core001/work/bic/socci/Pipelines/FACETS/v2026/ValidationRun
Rscript --vanilla "$WDIR/clinicalEval.R" "$WDIR/clin500" "$VDIR/SeqCNA" \
    "$WDIR/clin500" "$VDIR/dmp/IMPACT505_CNA_Genes.txt"
