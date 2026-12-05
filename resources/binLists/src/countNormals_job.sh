#!/bin/bash
#SBATCH -J seqCNA_countNormal
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:30:00
#SBATCH -c 1
#SBATCH --mem=12G

#
# countNormals_job.sh BAM_LIST OUTDIR
#
# Step 1 of building a bin list (docs/dev/BIN_LISTS.md): one array task
# per normal BAM. BAM_LIST has one BAM path per line (anything after a
# tab or comma is ignored); task n counts line n and writes
# OUTDIR/<n>.rds. Submit from the directory that holds the checkout as
# seqCNA/, with R 4.5.1 on PATH:
#
#   N=$(wc -l <BAM_LIST)
#   /usr/bin/sbatch --array=1-$N -o LOGDIR/%A_%a.out \
#       seqCNA/resources/binLists/src/countNormals_job.sh BAM_LIST OUTDIR
#
# Temp files stay off the node's /tmp, in a directory of the task that
# is removed when the task ends, as in bin/runStage.sh.
#

set -eu

if [ "$#" -ne 2 ]; then
    echo "usage: countNormals_job.sh BAM_LIST OUTDIR  (sbatch --array=1-N)"
    exit 1
fi

export TMPDIR=/localscratch/$USER/seqCNA_binList/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p $TMPDIR
trap 'rm -rf "$TMPDIR"' EXIT

SDIR=${SEQCNA_SDIR:-$SLURM_SUBMIT_DIR/seqCNA}
BAM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1 | sed 's/[\t,].*$//')

$SDIR/bin/rscript.sh $SDIR/resources/binLists/src/countNormal.R \
    $BAM $2/$SLURM_ARRAY_TASK_ID.rds
