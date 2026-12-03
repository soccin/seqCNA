#!/bin/bash
#SBATCH -J cnaReport
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:30:00
#SBATCH -c 1
#SBATCH --mem=48G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/report.%j.out

# Numbers for the evaluation report: measured before and after from the
# pipeline tables, error breakdown, run statistics, and reruns of the
# earlier tallies whose output was not saved. Reads only; writes text
# files to report/.

set -uo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
VDIR=/data1/core001/work/bic/socci/Pipelines/FACETS/v2026/ValidationRun
ODIR=$WDIR/report
mkdir -p "$ODIR"

run() {
    local out=$1
    shift
    Rscript --vanilla "$@" > "$ODIR/$out" 2> "$ODIR/$out.err"
    echo "$out exit $?"
}

run finalA.txt "$WDIR/scoreFinal.R" "$VDIR/SeqCNA/SeqCNA/SeqCNA___GeneTable.xlsx" \
    "$VDIR/SeqCNA/pairing.tsv" "$WDIR/runA2" "$WDIR/scorer" "$WDIR/clin500" \
    "$WDIR/clin500/geneMap.tsv"
run finalB.txt "$WDIR/scoreFinal.R" "$VDIR/SetB/SetB/SetB___GeneTable.xlsx" \
    "$VDIR/SetB/pairing.tsv" "$WDIR/runB2" "$WDIR/scorerB" "$WDIR/clinB" \
    "$WDIR/clin500/geneMap.tsv" "$WDIR/scorerB/sharedPatientTumors.rds"
run statsA.txt "$WDIR/runStats.R" "$WDIR/runA2"
run statsB.txt "$WDIR/runStats.R" "$WDIR/runB2"
run errorsA.txt "$WDIR/errorAnalysis.R" "$WDIR/scorerAll" "$WDIR/clin500"
run delBySize.txt "$WDIR/delBySize.R" "$WDIR/scorer4" "$WDIR/clin500"
run tallyEval2.txt "$WDIR/tallyEval2.R" "$WDIR/val500"
run tallyClinical.txt "$WDIR/tallyClinical.R" "$WDIR/clin500"
run tallyClinical_fixed.txt "$WDIR/tallyClinical.R" "$WDIR/clin500_fixed" "$WDIR/clin500"
run tallyClinical_flat.txt "$WDIR/tallyClinical.R" "$WDIR/clin500_flat" "$WDIR/clin500"
