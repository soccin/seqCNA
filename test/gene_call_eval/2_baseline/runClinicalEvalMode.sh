#!/bin/bash
#SBATCH -J cnaClinEval
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/clinicalEval.%j.out
#
# usage: sbatch runClinicalEvalMode.sh MODE    (fixed | flat | nearest)
#

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

MODE=$1
WDIR=/scratch/core001/bic/socci/seqCNA_centering
VDIR=/data1/core001/work/bic/socci/Pipelines/FACETS/v2026/ValidationRun
mkdir -p "$WDIR/clin500_$MODE"
Rscript --vanilla "$WDIR/clinicalEval.R" "$WDIR/clin500_$MODE" "$VDIR/SeqCNA" \
    "$WDIR/clin500" "$WDIR/clin500/geneMap.tsv" "$MODE"
