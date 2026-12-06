#!/bin/bash
#SBATCH -J seqCNA_countNormal
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:30:00
#SBATCH -c 1
#SBATCH --mem=12G
#SBATCH -o SLM/countNormal.%j.out

#
# countNormals_job.sh OUTDIR BAM
#
# Step 1 of building a bin list (docs/dev/BIN_LISTS.md): counts one
# normal BAM and writes OUTDIR/<base>.rds, where <base> is the BAM file
# name without .bam. One job per BAM; the BAM is the last argument so
# that xargs can append it. Submit with ~/bin/sbatch, which exports
# SBATCH_SCRIPT_DIR, from which the script finds the checkout. R 4.5.1
# must be on PATH:
#
#   xargs -n 1 sbatch \
#       seqCNA/resources/binLists/src/countNormals_job.sh OUTDIR <BAM_LIST
#
# BAM_LIST is a text file with one BAM path per line and nothing else:
# no header, no blank lines, no comments. Example:
#
#   /path/to/normals/s_N001.bam
#   /path/to/normals/s_N002.bam
#   /path/to/normals/s_N003.bam
#
# The log of each job is SLM/countNormal.<jobid>.out in the directory
# the job was submitted from.
#
# Temp files stay off the node's /tmp, in a directory of the job that
# is removed when the job ends, as in bin/runStage.sh.
#

set -eu

if [ "$#" -ne 2 ]; then
    echo "usage: sbatch countNormals_job.sh OUTDIR BAM"
    echo "  or:  xargs -n 1 sbatch countNormals_job.sh OUTDIR <BAM_LIST"
    echo "  BAM_LIST: one BAM path per line; no header, blank lines or comments"
    exit 1
fi

OUTDIR=$1
BAM=$2
OUT=$OUTDIR/$(basename "$BAM" .bam).rds

if [ -e "$OUT" ]; then
    echo "FATAL ERROR: $OUT exists (an earlier build, or two BAMs with the same name)"
    exit 1
fi

if [ -z "${SBATCH_SCRIPT_DIR:-}" ]; then
    echo "FATAL ERROR: SBATCH_SCRIPT_DIR is not set"
    echo "submit with ~/bin/sbatch, which exports it"
    exit 1
fi
SDIR=$(cd "$SBATCH_SCRIPT_DIR/../../.." && pwd)
if [ ! -e "$SDIR/getPairedCounts" ]; then
    echo "FATAL ERROR: no seqCNA checkout at SDIR=[$SDIR]"
    exit 1
fi

export TMPDIR=/localscratch/$USER/seqCNA_binList/$SLURM_JOB_ID
mkdir -p $TMPDIR
trap 'rm -rf "$TMPDIR"' EXIT

$SDIR/bin/rscript.sh $SDIR/resources/binLists/src/countNormal.R "$BAM" "$OUT"
