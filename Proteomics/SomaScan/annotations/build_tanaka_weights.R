#!/usr/bin/env Rscript

# build_tanaka_weights.R
# Regenerates the vendored Tanaka 76-protein clock weights:
#   annotations/tanaka_76_weights.csv
#
# Source: Data/acel12799-sup-0005-tables4.xlsx (Tanaka et al., Aging Cell 2018,
# Table S4). The "76-protein predictor" column contains 76 protein coefficients
# plus the model intercept. Rows used only by the other predictors hold the
# literal string "NA" and are dropped.
#
# The pipeline itself only reads the CSV, so it needs no readxl at runtime.
#
# Usage (from anywhere):
#   Rscript Code/pipeline/annotations/build_tanaka_weights.R [source_xlsx]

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
src <- if (length(args) >= 1) args[1] else
  file.path(project_root, "Data", "acel12799-sup-0005-tables4.xlsx")
if (!file.exists(src)) stop("Source workbook not found: ", src)
if (!requireNamespace("readxl", quietly = TRUE)) stop("Install 'readxl' to read the workbook.")

d <- as.data.frame(readxl::read_excel(src, sheet = 1), check.names = FALSE)
need <- c("SeqId", "SOMAID", "Official Gene symbol", "76-protein predictor")
missing <- setdiff(need, names(d))
if (length(missing) > 0) {
  stop("Workbook is missing expected column(s): ", paste(missing, collapse = ", "))
}

# "NA" in this workbook is a literal string, not a missing cell.
w <- trimws(as.character(d[["76-protein predictor"]]))
w[w %in% c("NA", "")] <- NA_character_
num <- suppressWarnings(as.numeric(w))
keep <- !is.na(num)

out <- data.frame(
  Term         = as.character(d$SeqId[keep]),
  SomaId       = as.character(d$SOMAID[keep]),
  Gene         = as.character(d[["Official Gene symbol"]][keep]),
  Weight       = num[keep],
  Is_Intercept = as.integer(as.character(d$SeqId[keep]) == "(Intercept)"),
  stringsAsFactors = FALSE
)

n_terms <- sum(out$Is_Intercept == 0L)
if (sum(out$Is_Intercept == 1L) != 1L) {
  stop("Expected exactly one intercept row; found ", sum(out$Is_Intercept == 1L))
}
if (n_terms != 76L) {
  stop("Expected 76 protein terms; found ", n_terms)
}

dest <- file.path(script_dir, "tanaka_76_weights.csv")
utils::write.csv(out, dest, row.names = FALSE, na = "")
cat("Wrote", dest, "(", nrow(out), "rows;", n_terms, "protein terms )\n")
