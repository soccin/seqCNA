# Bin list code

These scripts build a bin list,
`resources/binLists/<ASSAY>/<genome>/keepBins.tsv.gz`: the 100 bp
autosomal bins that a targeted assay is segmented on.

How to build a new list or update one, check it and install it:
[docs/dev/BIN_LISTS.md](../../../docs/dev/BIN_LISTS.md), "Building a
list".

- `countNormals_job.sh`: step 1. A Slurm array that runs
  `countNormal.R` on each BAM of a list of normals.
- `countNormal.R`: counts one normal BAM in the 100 bp bins, as
  `getPairedCounts` counts the normal.
- `buildBinList.R`: step 2. From the counts of all the normals and
  the target BED, keeps the bins that are on target, usable in most
  normals and not among the most variable, and writes the list.

The header of each script gives its arguments.
