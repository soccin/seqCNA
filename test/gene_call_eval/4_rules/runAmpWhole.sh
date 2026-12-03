#!/bin/bash
#SBATCH -J cnaAmpWhole
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 01:50:00
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/ampWhole.%j.out

# Features with the fraction of each gene amplified, then the scoring
# with the whole-gene constraint on AMP. New output folders; the earlier
# scorer/ and scorerB/ are left as they are.

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

WDIR=/scratch/core001/bic/socci/seqCNA_centering
VDIR=/data1/core001/work/bic/socci/Pipelines/FACETS/v2026/ValidationRun
mkdir -p "$WDIR/scorer2" "$WDIR/scorerB2"

Rscript --vanilla "$WDIR/scorerFeatures.R" "$WDIR/scorer2" "$VDIR/SeqCNA" \
    "$WDIR/clin500" "$WDIR/clin500/geneMap.tsv"
Rscript --vanilla "$WDIR/scoreFrozen.R" "$WDIR/scorer2" "$WDIR/clin500" \
    > "$WDIR/scorer2/ampWholeReport.txt"

Rscript --vanilla "$WDIR/scorerFeatures.R" "$WDIR/scorerB2" "$VDIR/SetB" \
    "$WDIR/clinB" "$WDIR/clin500/geneMap.tsv"
Rscript --vanilla "$WDIR/scoreFrozen.R" "$WDIR/scorerB2" "$WDIR/clinB" \
    > "$WDIR/scorerB2/ampWholeReport.txt"
