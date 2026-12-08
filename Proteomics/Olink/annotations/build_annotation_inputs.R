#!/usr/bin/env Rscript

# build_annotation_inputs.R
# Regenerates the vendored annotation CSVs used by the Olink pipeline:
#   annotations/uhlen_s2_tissue_enriched.csv
#   annotations/uniprot_to_ensembl.csv
#
# The pipeline itself only reads these CSVs, so it does not need readxl or
# org.Hs.eg.db at runtime. Re-run this script when the source table or the
# annotation database changes.
#
# Usage (from anywhere):
#   Rscript Code/pipeline/annotations/build_annotation_inputs.R [source_xlsx]

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  idx <- grep("^--file=", args)
  if (length(idx) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", args[idx[1]]))))
  }
  normalizePath(getwd())
}

script_dir <- get_script_dir()
project_root <- normalizePath(file.path(script_dir, "..", "..", ".."), mustWork = FALSE)

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args) >= 1) args[1] else file.path(project_root, "Data", "Uhlen_S2_tissue_enriched_basic.xlsx")
if (!file.exists(src)) stop("Source workbook not found: ", src)

if (!requireNamespace("readxl", quietly = TRUE)) stop("Install 'readxl' to read the workbook.")
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) stop("Install Bioconductor 'org.Hs.eg.db'.")
if (!requireNamespace("AnnotationDbi", quietly = TRUE)) stop("Install Bioconductor 'AnnotationDbi'.")

# --- Uhlen tissue-enriched table -------------------------------------------
u <- as.data.frame(readxl::read_excel(src), check.names = FALSE)
if (ncol(u) < 4) stop("Expected 4 columns in Uhlen workbook; got ", ncol(u))
names(u)[1:4] <- c("ensg_id", "description", "display_name", "enriched_tissue")
u <- u[, 1:4, drop = FALSE]
u$ensg_id <- toupper(trimws(sub("\\..*$", "", as.character(u$ensg_id))))
u <- u[!is.na(u$ensg_id) & nzchar(u$ensg_id), , drop = FALSE]
u <- u[!duplicated(u$ensg_id), , drop = FALSE]

uh_out <- file.path(script_dir, "uhlen_s2_tissue_enriched.csv")
utils::write.csv(u, uh_out, row.names = FALSE, na = "")
cat("Wrote", uh_out, "(", nrow(u), "rows )\n")

# --- UniProt -> Ensembl crosswalk ------------------------------------------
keys <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "UNIPROT")
map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = keys,
  keytype = "UNIPROT",
  columns = c("ENSEMBL")
))
map <- map[!is.na(map$ENSEMBL) & nzchar(map$ENSEMBL) & !is.na(map$UNIPROT) & nzchar(map$UNIPROT), , drop = FALSE]
map$ENSEMBL <- toupper(trimws(sub("\\..*$", "", map$ENSEMBL)))
map$UNIPROT <- toupper(trimws(as.character(map$UNIPROT)))
map$UNIPROT <- sub("-[0-9]+$", "", map$UNIPROT) # drop isoform suffix
map <- map[!duplicated(map[, c("UNIPROT", "ENSEMBL")]), , drop = FALSE]
map <- map[order(map$UNIPROT, map$ENSEMBL), c("UNIPROT", "ENSEMBL"), drop = FALSE]

u2e_out <- file.path(script_dir, "uniprot_to_ensembl.csv")
utils::write.csv(map, u2e_out, row.names = FALSE, na = "")
cat("Wrote", u2e_out, "(", nrow(map), "rows, ", length(unique(map$UNIPROT)), "unique UniProt )\n")
