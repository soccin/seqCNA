#
# Clinical gene calls and segments for the tumors of the 500-tumor
# seqCNA run, keyed by the anonymized tumor ID (APID). Same sources
# as dmp/select_im7_matched_pairs.R, but the tumor list comes from
# the run's pairing.tsv. Read only on every input; scratch output.
#
# usage: Rscript getClinical.R ODIR RUNDIR
#

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly=TRUE)
odir <- args[1]
runDir <- args[2]

#
# CLIN_DIR: folder of the clinical data_cna.txt and .seg; ID_KEY: the
# file that maps clinical sample IDs to anonymized IDs. Both are set in
# the environment; their paths are not kept in the repo.
#
PDIR <- Sys.getenv("CLIN_DIR")
KEY <- Sys.getenv("ID_KEY")
if (PDIR == "" || KEY == "") {
    stop("set CLIN_DIR and ID_KEY")
}

run <- read_tsv(fs::path(runDir, "pairing.tsv"), show_col_types=FALSE) |>
    transmute(tumor=TUMOR, AID=str_extract(TUMOR, "[A-Z0-9]+-T$"),
              APID=str_remove(AID, "-T$"))

key <- read_csv(KEY, col_names=FALSE, show_col_types=FALSE) |>
    select(SAMPLE_ID=X1, AID=X2)

map <- run |> left_join(key, by="AID")
cat("run tumors:", nrow(run), " with a key row:", sum(!is.na(map$SAMPLE_ID)),
    " key rows per tumor max:", max(count(map, tumor)$n), "\n")

cna <- read_tsv(fs::path(PDIR, "data_cna.txt"), show_col_types=FALSE) |>
    filter(SAMPLE_ID %in% map$SAMPLE_ID) |>
    left_join(map |> select(SAMPLE_ID, APID), by="SAMPLE_ID") |>
    select(APID, GENE=HUGO_SYMBOL, ALTERATION)

seg <- read_tsv(fs::path(PDIR, "mskimpact_data_cna_hg19.seg"),
                show_col_types=FALSE) |>
    filter(ID %in% map$SAMPLE_ID) |>
    left_join(map |> select(SAMPLE_ID, APID), by=c("ID"="SAMPLE_ID")) |>
    mutate(ID=APID) |>
    select(-APID)

cat("tumors with calls:", n_distinct(cna$APID), " calls:", nrow(cna),
    " tumors with segments:", n_distinct(seg$ID), "\n")

write_csv(cna, fs::path(odir, "runGeneCalls.csv"))
write_tsv(seg, fs::path(odir, "runClinical.seg"))
write_tsv(map |> select(tumor, APID) |>
              mutate(hasSeg=APID %in% seg$ID, hasCalls=APID %in% cna$APID),
          fs::path(odir, "runTumors.tsv"))
