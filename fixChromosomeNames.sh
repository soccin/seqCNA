#!/bin/bash
#
# fixChromosomeNames.sh BAM
#
# Write bamRelabel/<base>/<base>__relabel.bam with "chr" stripped from
# the contig names (b37 BAMs are symlinked with their index instead).
# One job per BAM in the FIX stage of PIPE.sh; can be run by hand. An
# existing output is reused if it passes the checks in reusable().
#

set -eu

SDIR="$( cd "$( dirname "$0" )" && pwd )"

source $SDIR/bin/loadTools.sh

IBAM=$1
BASE=$(basename $IBAM | sed 's/.bam//')
OBAM=${BASE}__relabel.bam
ODIR=bamRelabel/${BASE}

mkdir -p $ODIR

#
# sourceId
#
# The source of a relabeled copy: realpath, size in bytes and
# modification time of $IBAM. Written to $ODIR/$OBAM.source with the
# copy. Two runs can give different BAMs with the same base name (from
# another directory, or delivered again with an older time); the base
# name alone would then reuse the copy of the other BAM.
#
sourceId() {
    local src
    src=$(realpath $IBAM)
    echo "$src $(stat -c '%s %Y' $src)"
}

#
# reusable
#
# Return 0 if $ODIR/$OBAM from an earlier run can be used for $IBAM:
# - a symlink (b37) must point at $IBAM and have an index;
# - a relabeled copy must be newer than $IBAM (so not from an older
#   version of it), have been made from this $IBAM ($OBAM.source, see
#   sourceId), have an index no older than itself, and pass samtools
#   quickcheck (header and EOF block, so not truncated).
# The copy and its index are moved into place only when complete (see
# below), but a copy from before that change may be partial; quickcheck
# catches it. A copy without $OBAM.source (made before 7.0.0) is made
# again.
#
reusable() {
    local src
    src=$(realpath $IBAM)

    if [ -L $ODIR/$OBAM ]; then
        [ "$(readlink $ODIR/$OBAM)" == "$src" ] \
            && [ -e $ODIR/${OBAM/.bam/.bai} ]
        return
    fi

    [ -f $ODIR/$OBAM ] \
        && [ $ODIR/$OBAM -nt $src ] \
        && [ -f $ODIR/$OBAM.source ] \
        && [ "$(cat $ODIR/$OBAM.source)" == "$(sourceId)" ] \
        && [ -f $ODIR/$OBAM.bai ] \
        && [ ! $ODIR/$OBAM.bai -ot $ODIR/$OBAM ] \
        && samtools quickcheck $ODIR/$OBAM
}

if reusable; then
    echo "$ODIR/$OBAM already exists and is complete, reusing"
    exit
fi

#
# Not reusable: remove what an earlier run left (each file by name).
#
for f in $OBAM $OBAM.bai ${OBAM/.bam/.bai} $OBAM.source $OBAM.partial $OBAM.partial.bai; do
    if [ -e $ODIR/$f ] || [ -L $ODIR/$f ]; then
        echo "removing stale $ODIR/$f"
        rm -f $ODIR/$f
    fi
done

GENOME=$($SDIR/GenomeData/getGenomeBuildBAM.sh $IBAM)

if [ "$GENOME" != "b37" ]; then

    #
    # Write and index under .partial names, then move into place, so
    # that $OBAM exists only when it is complete. The index is moved
    # last: a BAM without one is not reused. $OBAM.source records the
    # input (see sourceId).
    #
    samtools view -H $IBAM | egrep "^@(SQ|HD|RG|PG)" | sed 's/SN:chr/SN:/' >$ODIR/${BASE}.relabel.dict
    samtools reheader $ODIR/${BASE}.relabel.dict $IBAM >$ODIR/$OBAM.partial
    samtools index -o $ODIR/$OBAM.partial.bai $ODIR/$OBAM.partial
    mv $ODIR/$OBAM.partial $ODIR/$OBAM
    sourceId >$ODIR/$OBAM.source
    mv $ODIR/$OBAM.partial.bai $ODIR/$OBAM.bai

else

    #
    # B37 already in the right format just link up
    #

    ln -s $(realpath $IBAM) $ODIR/$OBAM
    if [ -e $(realpath ${IBAM/.bam/.bai}) ]; then
        ln -s $(realpath ${IBAM/.bam/.bai}) $ODIR/${OBAM/.bam/.bai}
    elif [ -e $(realpath ${IBAM}.bai) ]; then
        ln -s $(realpath ${IBAM}.bai) $ODIR/${OBAM/.bam/.bai}
    else
        echo -e "\n\tFATAL ERROR: No BAM INDEX File Found\n"
        echo -e "\t\t$IBAM\n\n"
        exit 1
    fi

fi
