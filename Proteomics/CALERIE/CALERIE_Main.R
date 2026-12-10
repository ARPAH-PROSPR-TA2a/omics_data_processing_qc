#!/usr/bin/env Rscript

# CALERIE_Main.R - run the unified SomaScan QC + OrganAge pipeline on CALERIE.
#
# This is a thin study runner. All pipeline code lives in ../SomaScan/ and the
# CALERIE-specific settings live in ./config_CALERIE.R next to this file.
#
# Usage (from the CALERIE project root, i.e. the folder containing Output/):
#   Rscript <path-to-repo>/Proteomics/CALERIE/CALERIE_Main.R
#
# Or point at the project root explicitly:
#   Rscript <path-to-repo>/Proteomics/CALERIE/CALERIE_Main.R /path/to/CALERIE/ARPAH
#
# The project root can also be set with CALERIE_PROJECT_ROOT. Relative paths in
# config_CALERIE.R (adat_file, output_root, phenotype, ...) resolve from it.
#
# Outputs (written by the pipeline):
#   Output/private_CALERIE/    subject-level data; do not share
#   Output/qc_share_CALERIE/   shareable QC tree; no subject-level data


# ============================================================================
# SETUP
# ============================================================================
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  idx <- grep("^--file=", args)
  if (length(idx) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", args[idx[1]]))))
  }
  normalizePath(getwd())
}

script_dir <- get_script_dir()
pipeline_dir <- normalizePath(file.path(script_dir, "..", "SomaScan"), mustWork = TRUE)
pipeline_main <- file.path(pipeline_dir, "Main.R")
config_file <- file.path(script_dir, "config_CALERIE.R")

if (!file.exists(pipeline_main)) {
  stop("Pipeline entry point not found: ", pipeline_main)
}
if (!file.exists(config_file)) {
  stop("CALERIE config not found: ", config_file)
}

# Project root: explicit arg > env var > current working directory.
args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1) {
  args[[1]]
} else {
  Sys.getenv("CALERIE_PROJECT_ROOT", unset = getwd())
}
project_root <- normalizePath(project_root, mustWork = TRUE)

# Let config_CALERIE.R resolve pipeline-bundled inputs (e.g. Tanaka weights)
# even when the pipeline has not been copied into the project root.
Sys.setenv(SOMASCAN_PIPELINE_DIR = pipeline_dir)

message("CALERIE project root: ", project_root)
message("Pipeline: ", pipeline_dir)
message("Config:   ", config_file)

# Relative paths in the config resolve from the project root, matching the
# documented `Rscript Code/pipeline/Main.R Code/pipeline/config.R` usage.
setwd(project_root)

status <- system2(
  file.path(R.home("bin"), "Rscript"),
  c(shQuote(pipeline_main), shQuote(config_file))
)

quit(status = status)
