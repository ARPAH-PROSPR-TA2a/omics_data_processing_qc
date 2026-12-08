## *****************************************************************************
## Description: Calculate biological age using proteomic organ aging clocks
##              (Goeminne et al., "organAging"). This is a reusable template.
##
## Inputs (per trial, provided in `trial_configs` below):
##   - A folder containing:
##       * A proteomics measurements file (wide: one row per SUBJID, one
##         column per protein `Assay` name, e.g. Olink UniProt symbols)
##       * A metadata file with at least SUBJID and either:
##            - a pre-computed AGE column (age in years at sample collection), or
##            - a birth date column and a sample collection / assessment date
##              column, from which AGE will be computed.
##       * Optionally, an analyte-level metadata file (ANALYTEID, Assay) used
##         to rename OlinkID columns to Assay names.
##
## Outputs (per trial):
##   - An RDS file containing:
##       * gen1        : predicted mortality-hazard age (linear, w/ intercept)
##       * gen2        : predicted mortality-hazard age (linear, no intercept)
##       * gen2_years  : gen2 converted to years using Gompertz law
##       * metadata    : per-sample metadata used for the fit (SUBJID, AGE)
##       * coverage    : per-organ count of clock proteins found in the data
## *****************************************************************************

# ==============================================================================
# Setup
# ==============================================================================

if (interactive()) rm(list = ls())

library(tidyverse)   # dplyr, tidyr, purrr, readr, lubridate, stringr
library(arrow)       # read_parquet (optional; only if inputs are parquet)
# library(haven)     # read_sas    (optional; only if inputs are SAS)

# ==============================================================================
# Trial Configurations
# ------------------------------------------------------------------------------
# Each entry describes ONE trial. Point `data_dir` at a folder that contains
# the inputs (measurements / metadata / optional analyte_meta).
# File formats are auto-detected from the extension
# (.parquet, .csv, .tsv, .rds, .sas7bdat).
# ==============================================================================

trial_configs <- list(

  EXAMPLE_TRIAL = list(
    # --- Input folder & file names ------------------------------------------
    data_dir              = "data/example_trial",
    measurements_file     = "measurements.parquet",   # wide, SUBJID + one col per protein Assay
    metadata_file         = "metadata.parquet",       # SUBJID + AGE (or birth date + sample date)
    analyte_meta_file     = "analyte_meta.parquet",   # optional; only needed for OlinkID renaming
    output_dir            = "results/example_trial",
    output_filename       = "predicted_ages.rds",

    # --- Age source ----------------------------------------------------------
    # Two options:
    #   "column" : use a pre-computed AGE column from the metadata file.
    #              Set `age_col` to the column name (default: "AGE").
    #   "dates"  : compute AGE from birth date + sample collection date.
    #              Set `birth_date_col`, `sample_date_col`, and `date_format`.
    age_source            = "dates",
    age_col               = "AGE",               # used when age_source = "column"
    birth_date_col        = "BRTHDTC",           # used when age_source = "dates"
    sample_date_col       = "ADT",               # used when age_source = "dates"
    # "ymd"     : both dates parsed as YYYY-MM-DD
    # "dmy_adt" : birth date parsed as YMD, sample date parsed as DMY
    date_format           = "ymd",

    # --- OlinkID -> Assay renaming (optional) --------------------------------
    # If measurements columns are OlinkIDs (e.g. "OID00123"), we rename them
    # to Assay names (e.g. UniProt symbols) using analyte_meta. Set to FALSE
    # if your measurements already have Assay names in the columns.
    rename_olinkid_to_assay = FALSE
  )

  # Add more trials here, e.g.:
  # ANOTHER_TRIAL = list(...)
)

# ==============================================================================
# Gompertz Law Parameters (shared across all trials)
# ==============================================================================

# From Goeminne et al. Fitted on population mortality data.
GOMPERTZ_INTERCEPT <- -9.94613787413831
GOMPERTZ_SLOPE     <-  0.0897860500778604

# Average baseline chronological age used to anchor the log-hazard -> years
# conversion. Override in the pipeline call if you want a cohort-specific value.
DEFAULT_AVG_BASELINE_AGE <- 57.29426

# ==============================================================================
# I/O Helpers
# ==============================================================================

#' Load a tabular file, auto-detecting the format from its extension.
#' Supports: .parquet, .csv, .tsv, .rds, .sas7bdat
read_table_auto <- function(path) {
  if (!file.exists(path)) {
    stop("File not found: ", path)
  }
  ext <- tolower(tools::file_ext(path))
  switch(
    ext,
    "parquet"   = arrow::read_parquet(path),
    "csv"       = readr::read_csv(path, show_col_types = FALSE),
    "tsv"       = readr::read_tsv(path, show_col_types = FALSE),
    "txt"       = readr::read_tsv(path, show_col_types = FALSE),
    "rds"       = readRDS(path),
    "sas7bdat"  = {
      if (!requireNamespace("haven", quietly = TRUE))
        stop("`haven` is required to read .sas7bdat files.")
      haven::read_sas(path)
    },
    stop("Unsupported file extension: .", ext, " (", path, ")")
  )
}

# ==============================================================================
# Aging Clock Data
# ==============================================================================

#' Load aging clock coefficients and organ proteins from the organAging repo.
#' Reference: https://github.com/ludgergoeminne/organAging
load_aging_clock_data <- function(
    coefficients_url =
      "https://raw.githubusercontent.com/ludgergoeminne/organAging/main/data/rds/coefficients.rds",
    organ_proteins_url =
      "https://raw.githubusercontent.com/ludgergoeminne/organAging/main/data/rds/organ_proteins.rds"
) {
  coefficients   <- readRDS(url(coefficients_url))
  organ_proteins <- readRDS(url(organ_proteins_url))

  # Bladder has no fitted coefficients in the published models — drop it.
  coefficients$gen1$Bladder <- NULL
  coefficients$gen2$Bladder <- NULL
  organ_proteins$Bladder    <- NULL

  list(coefficients = coefficients, organ_proteins = organ_proteins)
}

# ==============================================================================
# Biological Age Calculation
# ==============================================================================

#' Calculate biological age for a single organ / generation.
#'
#' @param data          A data frame with one row per sample; columns include
#'                      protein Assay names and an `AGE` column.
#' @param coefficients  Named numeric vector of protein coefficients for one
#'                      organ / generation. gen1 includes an "Intercept" entry.
#' @param generation    "gen1" (with intercept) or "gen2" (no intercept).
calculate_biological_age <- function(data, coefficients, generation = "gen1") {
  coef_names      <- names(coefficients)
  available_coefs <- coefficients[coef_names %in% colnames(data)]

  protein_matrix <- as.matrix(data[, names(available_coefs), drop = FALSE])

  predicted <- if (generation == "gen1") {
    coefficients["Intercept"] +
      rowSums(sweep(protein_matrix, 2, available_coefs, `*`))
  } else {
    rowSums(sweep(protein_matrix, 2, available_coefs, `*`))
  }

  residual <- resid(lm(predicted ~ data$AGE))

  list(predicted = predicted, residual = residual)
}

#' Convert Gen2 log-mortality hazard to biological age in years via Gompertz law.
convert_gen2_to_years <- function(gen2_predicted, avg_baseline_age) {
  avg_log_mort_hazard <- GOMPERTZ_INTERCEPT + GOMPERTZ_SLOPE * avg_baseline_age
  map(gen2_predicted,
      ~ (. - avg_log_mort_hazard) / GOMPERTZ_SLOPE - GOMPERTZ_INTERCEPT)
}

#' Parse age (in years) from birth date and sample collection date.
#'
#' @param df               Data frame containing `birth_date_col` and
#'                         `sample_date_col`.
#' @param birth_date_col   Column with the subject's date of birth.
#' @param sample_date_col  Column with the sample collection / assessment date.
#' @param date_format      "ymd" (both dates parsed as YMD) or "dmy_adt"
#'                         (birth YMD, sample DMY).
compute_age <- function(df, birth_date_col, sample_date_col, date_format = "ymd") {
  birth  <- ymd(df[[birth_date_col]])
  sample <- if (date_format == "dmy_adt") dmy(df[[sample_date_col]])
            else                          ymd(df[[sample_date_col]])
  time_length(interval(birth, sample), "years")
}

# ==============================================================================
# Protein / Clock Coverage
# ==============================================================================

#' Report how many proteins in the dataset overlap with each organ clock.
#'
#' Prints a per-organ summary and returns a tidy tibble with counts and the
#' list of missing proteins per organ.
report_clock_coverage <- function(data_cols, coefficients, generation = "gen2") {
  organ_names <- names(coefficients[[generation]])

  rows <- purrr::map_dfr(organ_names, function(organ) {
    # gen1 has an "Intercept" entry that is not a protein — exclude it.
    clock_proteins <- setdiff(names(coefficients[[generation]][[organ]]),
                              "Intercept")
    found   <- intersect(clock_proteins, data_cols)
    missing <- setdiff(clock_proteins, data_cols)
    tibble(
      organ         = organ,
      n_clock       = length(clock_proteins),
      n_found       = length(found),
      n_missing     = length(missing),
      pct_found     = if (length(clock_proteins) == 0) NA_real_
                      else round(100 * length(found) / length(clock_proteins), 1),
      missing_proteins = list(missing)
    )
  })

  message(sprintf("\n  Clock coverage (%s):", generation))
  message(paste(
    sprintf("    %-25s %4d / %4d proteins found (%5.1f%%)",
            rows$organ, rows$n_found, rows$n_clock, rows$pct_found),
    collapse = "\n"
  ))

  rows
}

# ==============================================================================
# Data Loading (from a folder)
# ==============================================================================

#' Load omics + metadata for one trial and build the analysis dataset.
#'
#' Expected inputs in `cfg$data_dir`:
#'   - measurements: wide table, SUBJID + one column per protein.
#'   - metadata:     SUBJID + birth date + sample collection date.
#'   - analyte_meta: (optional) ANALYTEID, Assay — used for OlinkID -> Assay
#'                   renaming.
load_trial_data <- function(cfg) {

  path <- function(f) file.path(cfg$data_dir, f)

  measurements <- read_table_auto(path(cfg$measurements_file))
  metadata     <- read_table_auto(path(cfg$metadata_file))

  analyte_meta <- if (!is.null(cfg$analyte_meta_file)) {
    read_table_auto(path(cfg$analyte_meta_file))
  } else {
    NULL
  }

  # --- Optional: rename OlinkIDs to Assay names -----------------------------
  if (isTRUE(cfg$rename_olinkid_to_assay)) {
    if (is.null(analyte_meta))
      stop("`analyte_meta_file` is required when rename_olinkid_to_assay = TRUE.")

    measurements <- measurements %>%
      rename_with(
        .fn   = ~ analyte_meta %>%
                    filter(ANALYTEID %in% colnames(measurements)) %>%
                    arrange(match(ANALYTEID,
                                  setdiff(colnames(measurements), "SUBJID"))) %>%
                    pull(Assay),
        .cols = -SUBJID
      )
  }

  # --- Resolve chronological AGE -------------------------------------------
  # Either take a pre-computed AGE column, or compute it from birth + sample
  # dates.
  age_source <- cfg$age_source %||% "dates"
  metadata <- if (age_source == "column") {
    age_col <- cfg$age_col %||% "AGE"
    if (!age_col %in% colnames(metadata))
      stop("age_source = 'column' but column '", age_col,
           "' not found in metadata.")
    metadata %>% mutate(AGE = .data[[age_col]])
  } else if (age_source == "dates") {
    metadata %>%
      mutate(AGE = compute_age(., cfg$birth_date_col, cfg$sample_date_col,
                               cfg$date_format %||% "ymd"))
  } else {
    stop("Unknown `age_source`: '", age_source,
         "'. Use 'column' or 'dates'.")
  }

  # --- Assemble the analysis dataset ----------------------------------------
  df_full <- measurements %>%
    left_join(metadata %>% select(SUBJID, AGE), by = "SUBJID")

  df_full
}

# ==============================================================================
# Pipeline
# ==============================================================================

#' Run the full biological-age pipeline for one trial.
run_bioage_pipeline <- function(trial_name, cfg, clock_data,
                                avg_baseline_age = DEFAULT_AVG_BASELINE_AGE) {

  message("\n========== Running: ", trial_name, " ==========")

  # --- Load data ---
  df_full <- load_trial_data(cfg)

  coefficients   <- clock_data$coefficients
  organ_proteins <- clock_data$organ_proteins

  # --- Clock coverage report (proteins present vs required per organ) ------
  coverage <- list(
    gen1 = report_clock_coverage(colnames(df_full), coefficients, "gen1"),
    gen2 = report_clock_coverage(colnames(df_full), coefficients, "gen2")
  )

  # --- Calculate biological ages for each organ x generation ---
  predicted_ages <- list(
    gen1 = list(predicted = list(), residual = list()),
    gen2 = list(predicted = list(), residual = list())
  )

  for (gen in c("gen1", "gen2")) {
    for (organ in names(organ_proteins)) {
      result <- calculate_biological_age(
        df_full,
        coefficients[[gen]][[organ]],
        generation = gen
      )
      predicted_ages[[gen]]$predicted[[organ]] <- result$predicted
      predicted_ages[[gen]]$residual[[organ]]  <- result$residual
    }
  }

  # --- Convert Gen2 log-hazard to years ---
  bioage_gen2_years <- convert_gen2_to_years(
    predicted_ages$gen2$predicted,
    avg_baseline_age
  )

  # --- Export ---
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  out_path <- file.path(cfg$output_dir, cfg$output_filename)

  saveRDS(
    list(
      gen1       = predicted_ages$gen1,
      gen2       = predicted_ages$gen2,
      gen2_years = bioage_gen2_years,
      metadata   = df_full %>% select(SUBJID, AGE),
      coverage   = coverage
    ),
    file = out_path
  )

  message("Saved: ", out_path)

  invisible(list(
    predicted_ages    = predicted_ages,
    bioage_gen2_years = bioage_gen2_years,
    coverage          = coverage,
    df_full           = df_full,
    output_path       = out_path
  ))
}

# ==============================================================================
# Main Execution
# ==============================================================================

# Load clock data once (shared across all trials)
clock_data <- load_aging_clock_data()

# Run the pipeline for every configured trial
results <- imap(
  trial_configs,
  ~ run_bioage_pipeline(.y, .x, clock_data)
)
