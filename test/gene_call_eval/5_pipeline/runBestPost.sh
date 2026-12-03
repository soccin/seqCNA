#!/bin/bash
#SBATCH -J cnaBest2
#SBATCH -p cpushort,cmobic_short
#SBATCH -t 02:00:00
#SBATCH -c 1
#SBATCH --mem=48G
#SBATCH -o /scratch/core001/bic/socci/seqCNA_centering/SLM/best2.%j.out

# After runSeg.sh: selectBestMatch, then getGeneCalls with the default
# settings (calls/) and with micro deletions on (callsMicro/), then the
# scores against the clinical calls.
#
# usage: sbatch runBestPost.sh RUN FEATDIR CLINDIR

set -euo pipefail

export TMPDIR=/localscratch/soccin/seqCNA_centering/$SLURM_JOB_ID
mkdir -p "$TMPDIR"

RUN=$1
FEATDIR=$2
CLINDIR=$3
WDIR=/scratch/core001/bic/socci/seqCNA_centering
SDIR=/data1/core001/work/bic/socci/Pipelines/SeqCNA/261202/seqCNA

cd "$RUN"

"$SDIR/selectBestMatch" out > selectBestMatch.log
cp bestMatches____out lodir

"$SDIR/getGeneCalls" ASSAY=Exome INPUTS=lodir ODIR=calls
"$SDIR/getGeneCalls" ASSAY=Exome INPUTS=lodir ODIR=callsMicro MINDELBINS=1

for d in calls callsMicro; do
    Rscript --vanilla "$WDIR/scorePipeline.R" "$d/${d}___GeneTable.xlsx" \
        pairing.tsv "$FEATDIR" "$CLINDIR" "$WDIR/clin500/geneMap.tsv" \
        > "$d/score.txt"
done
