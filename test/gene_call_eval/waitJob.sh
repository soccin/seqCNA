#!/bin/bash
# Wait until the given SLURM jobs leave the queue, then print their
# accounting summary. usage: waitJob.sh JOBID[,JOBID...]
while [ -n "$(squeue -h -j "$1" 2>/dev/null)" ]; do
    sleep 30
done
sacct -j "$1" -n -X -o State | sort | uniq -c
