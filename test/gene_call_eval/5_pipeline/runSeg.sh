#!/bin/bash
#SBATCH -J cnaSeg2
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 02:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/seg2.%A_%a.out

# Rerun seqSegment with the feat/center-genecalls code on the counts of
# an existing run. 50 pairs per array task. The counts files are linked,
# not copied, into a new run folder; the existing run is only read.
#
# usage: sbatch --array=1-N runSeg.sh RUN SRC
#   RUN  new run folder; RUN/out/pipeline_info/pairs.tsv must exist
#   SRC  existing run folder (counts in SRC/outAll/...)

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir -p "$TMPDIR"

RUN=$1
SRC=$2
SDIR=/data1/core001/work/bic/socci/Pipelines/SeqCNA/261202/seqCNA
PER_TASK=50

cd "$RUN"

first=$(( (SLURM_ARRAY_TASK_ID - 1) * PER_TASK + 2 ))
last=$(( first + PER_TASK - 1 ))

sed -n "${first},${last}p" out/pipeline_info/pairs.tsv > "$TMPDIR/pairs.tsv"

while IFS=$'\t' read -r pair _ _ odir _ _; do
    counts=$odir/${pair}_Counts.rda
    mkdir -p "$odir"
    if [ ! -e "$counts" ]; then
        ln -s "$SRC/outAll/${odir#out/}/${pair}_Counts.rda" "$counts"
    fi
    if [ -s "$odir/${pair}_seqSeg.png" ]; then
        continue
    fi
    "$SDIR/seqSegment" BINSIZE=100 ODIR="$odir" COUNTS="$counts" \
        > "$odir/${pair}_seqSeg.log" 2>&1
done < "$TMPDIR/pairs.tsv"

echo "done task $SLURM_ARRAY_TASK_ID"
