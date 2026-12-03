#!/bin/bash
#SBATCH -J cnaAllPairs
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH --array=1-25
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/allPairs.%A_%a.out

# Features for every pair of the SetA run (500 tumors x 25 normals), 20
# tumors per array task.

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
VDIR=/data1/core001/work/bic/socci/Pipelines/FACETS/v2026/ValidationRun
ODIR=$WDIR/scorerAll/chunk_$(printf '%02d' "$SLURM_ARRAY_TASK_ID")
mkdir -p "$ODIR"

Rscript --vanilla "$WDIR/scorerFeatures.R" "$ODIR" "$VDIR/SeqCNA" \
    "$WDIR/clin500" "$WDIR/clin500/geneMap.tsv" "$SLURM_ARRAY_TASK_ID" 25
