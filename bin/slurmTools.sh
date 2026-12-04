#!/bin/bash
#
# slurmTools.sh -- helpers for the control-job style PIPE.sh on IRIS/Slurm
#
# Usage: source slurmTools.sh
#
# Jobs are submitted with ~/bin/bsub (the SchedMD openlava shim with local
# patches: -W in sbatch time format, -M for memory, -o DIR/ for per-job
# logs) and waited on by job name with bin/bSync (see bSync below).
#
# Slurm writes nothing of its own into a job's log, so a job that was
# OOM-killed, timed out or exited non-zero leaves a log that can look like
# a good one. "Did it work" is therefore answered by sacct, matched on
# State: anything but COMPLETED is a failure. Match State, never ExitCode:
# an OOM kill reports State=OUT_OF_MEMORY with ExitCode=0:125.
#
# Job names embed the control job's $$ and pids recycle, so every sacct
# query is bounded by SEQCNA_START. PIPE.sh exports it before the first
# submission; standalone use falls back to the last hour.
#

SEQCNA_START=${SEQCNA_START:-$(date -d '-1 hour' +%Y-%m-%dT%H:%M:%S)}

# bSync JOBNAME
#
# Block until no job of this user with exactly that name is pending or
# running. bin/bSync takes a regex, so anchor it: unanchored, JOBNAME would
# also match JOBNAME<more digits> from a concurrent run.
#
# bin/bSync is a copy of ~/Code/SLURM/bSync (commit 1d0a706), kept here so
# that changes to the personal copy cannot break the pipeline. Its exit
# status (1 job not COMPLETED, 3 squeue or sacct failed) is ignored: under
# set -e it would end the caller here, before bCheck records which jobs
# failed. bCheck makes the decision.
#
# bin/bSync runs in the background and is waited on. scancel and the time
# limit send SIGTERM to the batch shell only, and bash runs a trap only
# after its foreground child exits, so with bSync in the foreground the
# caller's trap never ran before the SIGKILL KillWait (30 s) later. The
# wait builtin returns as soon as a trapped signal arrives. BSYNC_PID lets
# the trap stop the orphaned bSync.
#
SEQCNA_BIN=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

bSync() {
    "$SEQCNA_BIN/bSync" "^$1\$" &
    BSYNC_PID=$!
    wait $BSYNC_PID || true
}

# expandArrayRows
#
# Filter for sacct -P output: a row for array tasks that have not
# started is one row with a task range, ID_[1-5,8%100]; print it once per
# task as ID_1 ... ID_5, ID_8, with the other fields unchanged (%N, the
# throttle, is dropped). A range with a step, 1-9:2, gives every second
# task; PIPE.sh submits no steps, but Slurm accepts them. Other rows pass
# through. Every caller then has one row per task, as for a plain job.
#
expandArrayRows() {
    awk -F'|' -v OFS='|' '
        $1 ~ /^[0-9]+_\[/ {
            base = $1
            sub(/_\[.*/, "", base)
            spec = $1
            sub(/^[0-9]+_\[/, "", spec)
            sub(/\].*/, "", spec)
            sub(/%.*/, "", spec)
            n = split(spec, parts, ",")
            for (i = 1; i <= n; i++) {
                step = 1
                if (split(parts[i], rs, ":") == 2) {
                    parts[i] = rs[1]
                    step = rs[2] + 0
                    if (step < 1) {
                        step = 1
                    }
                }
                if (split(parts[i], ab, "-") == 2) {
                    lo = ab[1]; hi = ab[2]
                } else {
                    lo = parts[i]; hi = parts[i]
                }
                for (t = lo + 0; t <= hi + 0; t += step) {
                    $1 = base "_" t
                    print
                }
            }
            next
        }
        { print }
    '
}

# sacctByName JOBNAME
#
# One line per job, or per array task, with that name since
# SEQCNA_START:
#   JobID|JobName|State|ExitCode|Elapsed
#
# Returns 1 if sacct fails (the pipe would hide it).
#
sacctByName() {
    local out
    out=$(sacct -X -n -P -u "$USER" -S "$SEQCNA_START" --name="$1" \
              --format=JobID,JobName,State,ExitCode,Elapsed) || return 1
    if [ -n "$out" ]; then
        printf '%s\n' "$out" | expandArrayRows
    fi
}

# bCheck JOBNAME [NJOBS]
#
# Call immediately after bSync JOBNAME. Aborts the calling script if any
# job with that name ended in a state other than COMPLETED. NJOBS, when
# given, is the number of jobs submitted under that name.
#
# Neither bSync nor sacct is taken at its word. bin/bSync gives up after
# 3 failed squeue calls (controller timeout) and returns early,
# so a job sacct still shows as active sends bCheck back into bSync
# rather than counting as a failure. A failed sacct call, no rows, or
# fewer rows than NJOBS (accounting lags the queue) is retried every 30 s
# for up to SEQCNA_SACCT_WAIT seconds (default 1800) before it is fatal.
# Only a job in a final state other than COMPLETED fails the stage.
#
# Sleeps run in the background and are waited on, as in bSync, so a
# SIGTERM reaches the caller's trap at once.
#
# Before it exits, bCheck leaves the reason for the caller's EXIT trap:
# BCHECK_FAILED holds the sacct rows of the failed jobs, BCHECK_ERROR a
# one-line reason when the accounting records never arrived.
#
BCHECK_FAILED=""
BCHECK_ERROR=""

bCheck() {
    local jobname=$1
    local njobs=${2:-1}
    local limit=${SEQCNA_SACCT_WAIT:-1800}
    local waited=0
    local rows nrows n_active n_bad

    while true; do
        if ! rows=$(sacctByName "$jobname"); then
            rows=""
            echo "bCheck: sacct failed for [$jobname]"
        fi
        nrows=$(echo "$rows" | awk 'NF > 0' | wc -l)

        if [ "$nrows" -lt "$njobs" ]; then
            if [ "$waited" -ge "$limit" ]; then
                BCHECK_ERROR="$nrows of $njobs accounting records for [$jobname] after ${waited}s"
                echo
                echo "    FATAL: $nrows of $njobs accounting records for [$jobname]" \
                     "since $SEQCNA_START after ${waited}s"
                echo
                exit 1
            fi
            echo "bCheck: $nrows of $njobs accounting records for [$jobname]; retry in 30s"
            sleep 30 &
            wait $!
            waited=$((waited + 30))
            continue
        fi

        n_active=$(echo "$rows" \
            | awk -F'|' 'NF > 0 && $3 ~ /^(PENDING|RUNNING|COMPLETING|SUSPENDED|REQUEUED|CONFIGURING|RESIZING|SIGNALING|STAGE_OUT)/' \
            | wc -l)
        if [ "$n_active" -eq 0 ]; then
            break
        fi

        echo "bCheck: $n_active job(s) of [$jobname] still active in sacct; waiting again"
        bSync "$jobname"
        sleep 30 &
        wait $!
    done

    n_bad=$(echo "$rows" | awk -F'|' 'NF > 0 && $3 !~ /^COMPLETED/' | wc -l)
    if [ "$n_bad" -gt 0 ]; then
        BCHECK_FAILED=$(echo "$rows" | awk -F'|' 'NF > 0 && $3 !~ /^COMPLETED/')
        echo
        echo "    FATAL: $n_bad job(s) failed for [$jobname]"
        echo "$rows" \
            | awk -F'|' '$3 !~ /^COMPLETED/ {printf "    %-10s %-14s %-8s %-10s %s\n", $1, $3, $4, $5, $2}'
        echo
        exit 1
    fi

    echo "bCheck: [$jobname] $(echo "$rows" | wc -l) job(s) COMPLETED"
}

# logReason LOG
#
# The line of a stage log that says why the job failed: the first line
# with FATAL, else the first with error or fail in any case. This also
# catches the "error: *** JOB ... DUE TO TIME LIMIT ***" line Slurm
# writes into the log of a job it kills (probe job 18919113). Whitespace
# squeezed, cut to 160 characters. Prints nothing if
# the log is missing or has no such line.
#
logReason() {
    local line=""
    if [ ! -r "$1" ]; then
        return 0
    fi
    line=$(grep -m1 FATAL "$1" || true)
    if [ -z "$line" ]; then
        line=$(grep -m1 -i -E 'error|fail' "$1" || true)
    fi
    echo "$line" | tr -s '[:space:]' ' ' | sed 's/^ //; s/ $//' | cut -c1-160
}

# failedJobsMessage STAGE JOBS_TSV
#
# One line for MESSAGE in the status file, built from what bCheck left
# in BCHECK_FAILED and BCHECK_ERROR: for each failed job (at most 3) its
# sample, job id, sacct state and the logReason of its log, found in
# JOBS_TSV (job id, stage, sample, log). Prints nothing if bCheck left
# no reason.
#
failedJobsMessage() {
    local stage=$1
    local jobs=$2
    local max=3
    local n=0
    local msg=""
    local id name state code elapsed sample logf reason

    if [ -n "$BCHECK_ERROR" ]; then
        echo "$stage: $BCHECK_ERROR"
        return 0
    fi
    if [ -z "$BCHECK_FAILED" ]; then
        return 0
    fi

    while IFS='|' read -r id name state code elapsed; do
        if [ -z "$id" ]; then
            continue
        fi
        n=$((n + 1))
        if [ "$n" -gt "$max" ]; then
            continue
        fi
        sample=$(awk -F'\t' -v id="$id" '$1 == id {print $3}' "$jobs")
        logf=$(awk -F'\t' -v id="$id" '$1 == id {print $4}' "$jobs")
        reason=$(logReason "$logf")
        msg="$msg${msg:+ | }${sample:-?} job $id ${state%% *}${reason:+: $reason}"
    done <<<"$BCHECK_FAILED"

    if [ "$n" -gt "$max" ]; then
        msg="$msg | $((n - max)) more"
    fi
    echo "$stage failed: $msg"
}

# bCheckAll REGEX
#
# Print every job since SEQCNA_START whose name matches REGEX and that is
# not COMPLETED. Prints nothing when all is well. This is the Slurm
# version of the old "find LSF* | parseLSF.py | fgrep -v Successfully"
# sweep at the end of PIPE.sh.
#
bCheckAll() {
    sacct -X -n -P -u "$USER" -S "$SEQCNA_START" \
        --format=JobID,JobName,State,ExitCode,Elapsed \
        | expandArrayRows \
        | awk -F'|' -v re="$1" \
            '$2 ~ re && $3 !~ /^COMPLETED/ {printf "    %-10s %-14s %-8s %-10s %s\n", $1, $3, $4, $5, $2}'
}

# bKill REGEX
#
# scancel every queued or running job of this user whose name matches
# REGEX. PIPE.sh calls it from its EXIT trap so an aborted run does not
# leave the rest of the stage in the queue. %F is the array job id (the
# job id of a plain job), so one scancel per array covers all its tasks.
#
bKill() {
    squeue -h -u "$USER" -o "%F %j" \
        | awk -v re="$1" '$2 ~ re && !seen[$1]++ {print $1}' \
        | xargs -r scancel
}
