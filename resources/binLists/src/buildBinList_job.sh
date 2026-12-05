#!/bin/bash
#SBATCH -J seqCNA_buildBinList
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:00:00
#SBATCH -c 1
#SBATCH --mem=48G
#SBATCH -o SLM/buildBinList.%j.out

#
# buildBinList_job.sh COUNTS_DIR TARGETS_BED OUT_TSV_GZ [KEY=VALUE ...]
#
# Step 2 of building a bin list (docs/dev/BIN_LISTS.md): runs
# buildBinList.R on the counts of step 1. The arguments are passed to
# buildBinList.R as given, so the optional parameters (MINBINCOUNT=,
# SHARE=, VARIABLE=, PAD=) go after the three paths.
#
# Submit with ~/bin/sbatch, which exports SBATCH_SCRIPT_DIR, from which
# the script finds the checkout. R 4.5.1 must be on PATH:
#
#   sbatch seqCNA/resources/binLists/src/buildBinList_job.sh \
#       COUNTS_DIR TARGETS_BED OUT_TSV_GZ
#
# The log is SLM/buildBinList.<jobid>.out in the directory the job was
# submitted from.
#
# Temp files stay off the node's /tmp, in a directory of the job that
# is removed when the job ends, as in bin/runStage.sh.
#

set -eu

if [ "$#" -lt 3 ]; then
    echo "usage: sbatch buildBinList_job.sh COUNTS_DIR TARGETS_BED OUT_TSV_GZ [KEY=VALUE ...]"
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

$SDIR/bin/rscript.sh $SDIR/resources/binLists/src/buildBinList.R "$@"
