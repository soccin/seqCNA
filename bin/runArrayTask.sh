#!/bin/bash
#
# runArrayTask.sh TASKFILE
#
# One task of a stage job array (seqSubArray in PIPE.sh): run line
# $SLURM_ARRAY_TASK_ID of TASKFILE through bin/runStage.sh, which writes
# the #SEQCNA_EXIT=<rc> trailer. Each line is a command and its
# arguments, split on whitespace; PIPE.sh CHECK rejects BAM paths with
# whitespace. Tasks are numbered from 1, so task N is line N.
#
# PIPE.sh submits this with --wrap and its full path: Slurm runs a batch
# script from its spool directory, where dirname "$0" would not find
# runStage.sh.
#

SEQCNA_BIN=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

if [ -z "${SLURM_ARRAY_TASK_ID:-}" ] || [ ! -r "${1:-}" ]; then
    echo "#SEQCNA_EXIT=1 usage: runArrayTask.sh TASKFILE, in a job array task" >&2
    exit 1
fi

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1")
if [ -z "$LINE" ]; then
    echo "#SEQCNA_EXIT=1 no line $SLURM_ARRAY_TASK_ID in $1" >&2
    exit 1
fi

read -r -a CMD <<<"$LINE"
exec "$SEQCNA_BIN/runStage.sh" "${CMD[@]}"
