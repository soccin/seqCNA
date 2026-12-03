#
# Map the clinical panel gene symbols to the symbols of the seqCNA
# Exome b37 annotation (Ensembl 75), and mark which genes can be
# scored. Read only on inputs; scratch output.
#
# usage: Rscript buildGeneMap.R OUT.tsv SEQCNA_DIR GENELIST
#
# status:
#   ok          canonical autosomal exons under the same symbol
#   renamed     same, under the older symbol in annotGene
#   chrX        gene is not on an autosome (no seqCNA call by design)
#   absent      not in the annotation under either symbol
#

suppressPackageStartupMessages({
    library(tidyverse)
    library(data.table)
})

args <- commandArgs(trailingOnly=TRUE)
outTsv <- args[1]
sdir <- args[2]
genes <- read_lines(args[3])

# current HGNC symbol -> symbol used by Ensembl 75
older <- tribble(
    ~clinGene, ~oldGene,
    "ABRAXAS1", "FAM175A",
    "CCNQ", "FAM58A",
    "COP1", "RFWD2",
    "ELOC", "TCEB1",
    "EZHIP", "CXorf67",
    "H1-2", "HIST1H1C",
    "H1-3", "HIST1H1D",
    "H1-4", "HIST1H1E",
    "H2AC6", "HIST1H2AC",
    "H2AC11", "HIST1H2AG",
    "H2AC16", "HIST1H2AL",
    "H2AC17", "HIST1H2AM",
    "H2BC4", "HIST1H2BC",
    "H2BC5", "HIST1H2BD",
    "H2BC8", "HIST1H2BG",
    "H2BC11", "HIST1H2BJ",
    "H2BC12", "HIST1H2BK",
    "H3-3A", "H3F3A",
    "H3-3B", "H3F3B",
    "H3-4", "HIST3H3",
    "H3-5", "H3F3C",
    "H3C1", "HIST1H3A",
    "H3C2", "HIST1H3B",
    "H3C3", "HIST1H3C",
    "H3C4", "HIST1H3D",
    "H3C6", "HIST1H3E",
    "H3C7", "HIST1H3F",
    "H3C8", "HIST1H3G",
    "H3C10", "HIST1H3H",
    "H3C11", "HIST1H3I",
    "H3C12", "HIST1H3J",
    "H3C13", "HIST2H3D",
    "H3C14", "HIST2H3C",
    "KMT5A", "SETD8",
    "MRE11", "MRE11A",
    "NSD2", "WHSC1",
    "NSD3", "WHSC1L1",
    "PAK5", "PAK7",
    "PRKN", "PARK2",
    "TENT5C", "FAM46C",
    "CDKN2AP14ARF", "CDKN2A",
    "CDKN2AP16INK4A", "CDKN2A"
)

annot <- as_tibble(fread(cmd=str_glue(
    "zcat {sdir}/resources/geneAnnotations/Exome/b37/gene_annotations.txt.gz"))) |>
    mutate(chrom=as.character(chrom))
isoDir <- fs::path(sdir, "resources/vcf2maf/v1.6.12")
canon <- union(
    read_tsv(fs::path(isoDir, "isoform_overrides_uniprot"),
             show_col_types=FALSE)[[1]],
    read_tsv(fs::path(isoDir, "isoform_overrides_at_mskcc"),
             show_col_types=FALSE)[[1]]
)
perGene <- annot |>
    group_by(gene) |>
    summarize(
        chroms=str_c(sort(unique(chrom)), collapse=","),
        autoCanon=any(chrom %in% as.character(1:22) & transcript %in% canon),
        anyAuto=any(chrom %in% as.character(1:22)),
        .groups="drop")

map <- tibble(clinGene=genes) |>
    left_join(older, by="clinGene") |>
    mutate(annotGene=case_when(
        clinGene %in% perGene$gene ~ clinGene,
        oldGene %in% perGene$gene ~ oldGene,
        TRUE ~ NA_character_)) |>
    left_join(perGene, by=c("annotGene"="gene")) |>
    mutate(status=case_when(
        is.na(annotGene) ~ "absent",
        !anyAuto ~ "chrX",
        !autoCanon ~ "noCanonical",
        annotGene == clinGene ~ "ok",
        TRUE ~ "renamed")) |>
    # the two CDKN2A isoform rows never carry a clinical call of their
    # own; the clinic reports CDKN2A, so they are not scored separately
    mutate(status=if_else(clinGene %in% c("CDKN2AP14ARF", "CDKN2AP16INK4A"),
                          "isoformRow", status)) |>
    select(clinGene, annotGene, chroms, status)

write_tsv(map, outTsv)
print(count(map, status))
cat("\nrenamed:\n")
map |> filter(status == "renamed") |> print(n=Inf)
cat("\nabsent:", map |> filter(status == "absent") |> pull(clinGene), "\n")
cat("\nnot autosomal:\n")
map |> filter(status == "chrX") |> print(n=Inf)
