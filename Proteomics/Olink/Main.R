#!/usr/bin/env Rscript

# Main.R - Olink QC Pipeline (config-driven)
# Runs QC diagnostics on long-format Olink NPX data (CSV or Parquet), enforces
# quantitative QC gates, and (on pass) writes a deterministic trial-token-driven
# output tree: one private analysis-ready dataset, one core CDP upload folder
# (fast_qc_<trial>), and separate detail-only shareable diagnostics.

# Usage:
#   Rscript Main.R                # uses ./config.R (or an existing `config` object)
#   Rscript Main.R path/config.R  # uses specified config file

# ==============================================================================
# SETUP
# ==============================================================================

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  idx <- grep(file_arg, args)
  if (length(idx) > 0) {
    return(dirname(normalizePath(sub(file_arg, "", args[idx[1]]), winslash = "/", mustWork = FALSE)))
  }
  # Fallbacks (e.g. sourced interactively)
  if (!is.null(sys.frames()[[1]]$ofile)) {
    return(dirname(normalizePath(sys.frames()[[1]]$ofile, winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

script_dir <- get_script_dir()
source(file.path(script_dir, "olink_io_utils.R"))
source(file.path(script_dir, "output_paths.R"))
source(file.path(script_dir, "olink_sample_qc.R"))
source(file.path(script_dir, "olink_calculate_pca.R"))
source(file.path(script_dir, "olink_pca_plots.R"))
source(file.path(script_dir, "olink_annotation.R"))
source(file.path(script_dir, "clock_preprocess.R"))
source(file.path(script_dir, "clock_utils.R"))
source(file.path(script_dir, "clock_module.R"))

# Load config
args_trailing <- commandArgs(trailingOnly = TRUE)
if (length(args_trailing) >= 1 && nzchar(args_trailing[1])) {
  cfg_path <- args_trailing[1]
  if (!file.exists(cfg_path)) stop("Config file not found: ", cfg_path)
  source(cfg_path)
} else if (!exists("config", inherits = TRUE)) {
  default_cfg <- file.path(getwd(), "config.R")
  if (file.exists(default_cfg)) {
    source(default_cfg)
  } else if (file.exists(file.path(script_dir, "config.R"))) {
    source(file.path(script_dir, "config.R"))
  } else {
    stop("No config provided. Pass a config file path or create config.R defining `config`.")
  }
}
if (!exists("config") || !is.list(config)) {
  stop("Config must define a list named `config`.")
}

cfg_get <- function(name, default = NULL) {
  if (!is.null(config[[name]])) config[[name]] else default
}

write_df <- function(x, file) {
  ensure_dir(dirname(file))
  utils::write.csv(x, file, row.names = FALSE)
  file
}

write_matrix_csv <- function(mat, first_col, output_file) {
  wide <- data.frame(protein = rownames(mat), mat, stringsAsFactors = FALSE, check.names = FALSE)
  names(wide)[1] <- first_col
  ensure_dir(dirname(output_file))
  utils::write.csv(wide, file = output_file, row.names = FALSE)
  invisible(output_file)
}

# ==============================================================================
# CONFIGURATION & VALIDATION
# ==============================================================================
input_file <- cfg_get("input_file")
if (is.null(input_file) || !nzchar(input_file)) stop("config$input_file is required")
input_format <- cfg_get("input_format", "auto")

sample_col <- cfg_get("sample_col")
if (is.null(sample_col) || !nzchar(sample_col)) stop("config$sample_col is required")
value_col <- cfg_get("value_col", "NPX")
olink_id_col <- cfg_get("olink_id_col", "OlinkID")
assay_col <- cfg_get("assay_col", "Assay")
assay_type_col <- cfg_get("assay_type_col", "AssayType")
assay_keep <- cfg_get("assay_keep", "assay")
sample_type_col <- cfg_get("sample_type_col", "SampleType")
sample_type_keep <- cfg_get("sample_type_keep", "SAMPLE")

exclude_samples <- cfg_get("exclude_samples", character())
exclude_samples_file <- cfg_get("exclude_samples_file", NULL)

cutoff <- cfg_get("cutoff", 3)
min_pass_fraction <- cfg_get("min_pass_fraction", 0.80)

pca_color_vars <- cfg_get("pca_color_vars", c("PlateID", "SampleQC"))
show_legend <- isTRUE(cfg_get("show_legend", TRUE))
save_full_pca_object <- isTRUE(cfg_get("save_full_pca_object", TRUE))

protein_metadata_cols <- cfg_get("protein_metadata_cols", c("OlinkID", "Assay", "UniProt", "Panel"))
# Ensure key id columns included
protein_metadata_cols <- unique(c(olink_id_col, assay_col, protein_metadata_cols))

# One trial token drives both output roots and every CDP filename.
paths <- resolve_output_paths(config)
reset_output_tree(paths)

cat("=== Olink QC Pipeline ===\n")
cat("Trial token:", paths$trial_token, "\n")
cat("Input:", input_file, "\n")
cat("Value column:", value_col, "\n")
cat("Sample column:", sample_col, "\n")
cat("Shareable output root:", paths$share_root, "\n")
cat("Private output root (DO NOT SHARE):", paths$private_root, "\n")

# ==============================================================================
# LOAD, VALIDATE, EXCLUDE
# ==============================================================================
df <- read_olink_input(input_file, input_format)

required_cols <- unique(c(sample_col, value_col, olink_id_col, assay_type_col))
validate_required_columns(df, required_cols, context = "input data")

# Coerce value column to numeric if needed
if (!is.numeric(df[[value_col]])) {
  suppressWarnings(df[[value_col]] <- as.numeric(df[[value_col]]))
}

excl <- apply_sample_exclusions(df, sample_col, exclude_samples, exclude_samples_file)
df <- excl$df
if (length(excl$excluded_ids) > 0) {
  cat("Excluded samples (config):", length(excl$excluded_ids), "\n")
}

# ==============================================================================
# STEP 1: Quantitative QC diagnostics
# ==============================================================================
cat("\n=== Step 1: Sample QC (quantitative) ===\n")

qc_result <- olink_sample_qc(df,
                             sample_col = sample_col,
                             value_col = value_col,
                             assay_type_col = assay_type_col,
                             assay_keep = assay_keep,
                             cutoff = cutoff,
                             min_pass_fraction = min_pass_fraction,
                             max_prune = 0,
                             mask_sample_ids = TRUE,
                             output_dir = paths$share_sample_qc,
                             summary_filename = cdp_filename(paths, "olink_sample_qc_summary.csv"))

cat("Samples evaluated:", qc_result$summary$total_samples, "\n")
cat("Median metric pass:", qc_result$summary$n_pass_median, "/", qc_result$summary$total_samples,
    sprintf("(%.1f%%)", qc_result$summary$pct_pass_median), "\n")
cat("IQR metric pass:", qc_result$summary$n_pass_iqr, "/", qc_result$summary$total_samples,
    sprintf("(%.1f%%)", qc_result$summary$pct_pass_iqr), "\n")
cat("Fail median:", qc_result$summary$n_fail_median, sprintf("(%.1f%%)", qc_result$summary$pct_fail_median), "\n")
cat("Fail IQR (Q1 or Q3):", qc_result$summary$n_fail_iqr, sprintf("(%.1f%%)", qc_result$summary$pct_fail_iqr), "\n")
if (!is.null(qc_result$summary_file)) {
  cat("QC summary saved to:", qc_result$summary_file, "\n")
}

# Shareable per-sample QC: masked IDs only.
per_sample_file <- write_df(
  qc_result$per_sample,
  file.path(paths$share_sample_qc, cdp_filename(paths, "olink_qc_per_sample.csv"))
)
cat("Per-sample QC (masked) saved to:", per_sample_file, "\n")

# Private per-sample pass/fail detail: real IDs retained for action.
sample_details_file <- write_df(
  qc_result$failure_recommendations,
  file.path(paths$private_sample_qc_details, "Olink_sample_qc_details.csv")
)
cat("Private sample QC details (real IDs, DO NOT SHARE):", sample_details_file, "\n")

# Dataset-level gate: BOTH metrics must independently exceed the threshold.
dq <- qc_result$dataset_qc
median_ok <- isTRUE(dq$median_gate_pass)
iqr_ok <- isTRUE(dq$iqr_gate_pass)
quant_pass <- isTRUE(dq$dataset_qc_pass)

if (!quant_pass) {
  cat("\n==================================================\n")
  cat("WARNING: QUANTITATIVE QC THRESHOLDS NOT MET - STOPPING\n")
  cat(sprintf("Median metric (>%.1f%% pass, mean ± %s SD): %s (%d/%d pass, %.1f%%)\n",
              min_pass_fraction * 100, cutoff, ifelse(median_ok, "PASS", "FAIL"),
              dq$n_pass_median, dq$n_samples, dq$pct_pass_median))
  cat(sprintf("IQR metric   (>%.1f%% pass, Q1 and Q3 within mean ± %s SD): %s (%d/%d pass, %.1f%%)\n",
              min_pass_fraction * 100, cutoff, ifelse(iqr_ok, "PASS", "FAIL"),
              dq$n_pass_iqr, dq$n_samples, dq$pct_pass_iqr))

  rec <- qc_result$failure_recommendations
  failing <- rec[rec$median_fail | rec$iqr_fail, , drop = FALSE]
  cat("\nFailing samples / worst offenders (real IDs shown for action):\n")
  if (nrow(failing) == 0) {
    cat("  (none flagged individually; check criteria/rates above)\n")
  } else {
    show_n <- min(10, nrow(failing))
    for (i in seq_len(show_n)) {
      row <- failing[i, ]
      reasons <- c(
        if (isTRUE(row$median_fail)) "median",
        if (isTRUE(row$q1_fail)) "IQR-lower(Q1)",
        if (isTRUE(row$q3_fail)) "IQR-upper(Q3)"
      )
      cat(sprintf("  - %s [worst_rank %d, excess %.2f] %s\n",
                  row$sample_id, row$worst_rank, row$severity,
                  paste(reasons, collapse = "+")))
    }
    if (nrow(failing) > show_n) cat("  ... plus", nrow(failing) - show_n, "more (see private Olink_sample_qc_details.csv)\n")
  }

  cat(sprintf("\nMinimum removals to clear the median metric: %d\n", dq$n_to_remove_median))
  cat(sprintf("Minimum removals to clear the IQR metric:   %d\n", dq$n_to_remove_iqr))
  cat(sprintf("Minimum removals to clear BOTH metrics:     %d\n", dq$n_to_remove_both_gates))
  cat("Action: add the listed offending sample IDs to config$exclude_samples or")
  cat(" config$exclude_samples_file and rerun until both metrics exceed the threshold.\n")
  cat("QC diagnostics (shareable) saved in:", paths$share_root, "\n")
  cat("Private sample QC details (do not share):", sample_details_file, "\n")
  cat("Stopping before PCA, analysis-ready data, imputation, and clock outputs.\n")
  cat("==================================================\n")
  quit(status = 1)
}

cat("Quantitative QC PASSED (median and IQR metrics both exceed threshold).\n")
cat("Note: individual sample flags are diagnostic; downstream uses all samples remaining after explicit exclusions.\n")

# ==============================================================================
# STEP 2: PCA diagnostics + shareable/private outputs
# ==============================================================================
analysis_sample_ids <- if (length(qc_result$analysis_samples) > 0) {
  as.character(qc_result$analysis_samples)
} else {
  as.character(qc_result$passed_samples)
}
cat("\n=== Step 2: PCA Calculation (eligible dataset) ===\n")

df_pass <- df[as.character(df[[sample_col]]) %in% analysis_sample_ids, , drop = FALSE]

pca_result <- olink_calculate_pca(df_pass,
                                  sample_col = sample_col,
                                  olink_id_col = olink_id_col,
                                  value_col = value_col,
                                  assay_type_col = assay_type_col,
                                  assay_keep = assay_keep,
                                  sample_type_col = sample_type_col,
                                  sample_type_keep = sample_type_keep,
                                  impute_missing = TRUE,
                                  mask_sample_ids = TRUE)

# Use one consistent masked-ID map across QC and PCA shareable outputs.
pca_result$masked_scores$SampleID <- unname(
  qc_result$id_map[pca_result$scores$SampleID]
)

cat("Proteins used:", pca_result$n_proteins, "/", pca_result$n_proteins_total, "\n")
cat("Samples used:", pca_result$n_samples, "\n")
cat("Variance explained by PC1:", round(pca_result$variance_explained[1] * 100, 1), "%\n")
cat("Variance explained by PC2:", round(pca_result$variance_explained[2] * 100, 1), "%\n")

pca_summary <- data.frame(
  n_proteins = pca_result$n_proteins,
  n_proteins_total = pca_result$n_proteins_total,
  n_samples = pca_result$n_samples,
  proteins_removed = pca_result$proteins_removed
)
variance_df <- data.frame(
  PC = paste0("PC", seq_along(pca_result$variance_explained)),
  variance_explained = pca_result$variance_explained
)

pca_files <- c(
  write_df(pca_summary, file.path(paths$share_pca_info, cdp_filename(paths, "olink_pca_summary.csv"))),
  write_df(variance_df, file.path(paths$share_pca_info, cdp_filename(paths, "olink_variance_explained.csv"))),
  write_df(pca_result$loadings, file.path(paths$share_pca_info, cdp_filename(paths, "olink_pca_loadings.csv"))),
  write_df(pca_result$masked_scores, file.path(paths$share_pca_info, cdp_filename(paths, "olink_pca_scores.csv")))
)

# Core CDP upload payload: exact FAST QC filenames, no trial prefix. These are
# written from the same in-memory objects as the detail files above, so their
# contents mirror exactly while the filenames match the upload specification.
fast_qc_files <- c(
  write_df(qc_result$summary,
           file.path(paths$fast_qc_root, "olink_sample_qc_summary.csv")),
  write_df(qc_result$per_sample,
           file.path(paths$fast_qc_root, "sample_qc_per_sample_masked.csv")),
  write_df(variance_df,
           file.path(paths$fast_qc_root, "variance_explained.csv")),
  write_df(pca_result$masked_scores,
           file.path(paths$fast_qc_root, "pca_scores_masked.csv")),
  write_df(pca_result$loadings,
           file.path(paths$fast_qc_root, "pca_loadings_masked.csv"))
)
cat("Core CDP FAST QC folder:", paths$fast_qc_root, "\n")

# Private/quarantined sample-level PCA artifacts (real IDs retained).
invisible(write_df(pca_result$scores, file.path(paths$private_pca_details, "Olink_pca_scores.csv")))
invisible(write_df(pca_summary, file.path(paths$private_pca_details, "Olink_pca_summary.csv")))
if (save_full_pca_object) {
  saveRDS(pca_result$pca_object, file.path(paths$private_pca_details, "Olink_pca_object.rds"))
}

# ==============================================================================
# STEP 3: PCA plots (shareable diagnostics)
# ==============================================================================
cat("\n=== Step 3: PCA Plots ===\n")

metadata_cols_available <- intersect(unique(c(sample_col, pca_color_vars)), names(df_pass))
metadata <- df_pass[, metadata_cols_available, drop = FALSE]
metadata <- metadata[!duplicated(as.character(metadata[[sample_col]])), , drop = FALSE]

ensure_dir(paths$share_pca_plots)

if (length(intersect(pca_color_vars, names(metadata))) == 0) {
  cat("No PCA color variables found in metadata; skipping plots.\n")
} else {
  masked_by_real <- setNames(pca_result$masked_scores$SampleID, pca_result$scores$SampleID)
  plot_metadata <- metadata
  plot_metadata[[sample_col]] <- unname(masked_by_real[as.character(plot_metadata[[sample_col]])])
  pca_plot_input <- pca_result
  pca_plot_input$scores <- pca_result$masked_scores

  pca_plots <- olink_pca_plots(pca_plot_input,
                               plot_metadata,
                               sample_col = sample_col,
                               color_vars = pca_color_vars,
                               show_legend = show_legend)
  cat("Generated", length(pca_plots$plots), "plot(s)\n")
  for (name in names(pca_plots$plots)) {
    detail_plot <- file.path(paths$share_pca_plots, paste0("pca_", name, ".png"))
    ggplot2::ggsave(
      detail_plot,
      pca_plots$plots[[name]],
      width = 7, height = 5
    )
    # The core CDP payload contains only the two reference FAST QC plots.
    if (name %in% c("PlateID", "SampleQC")) {
      file.copy(detail_plot,
                file.path(paths$fast_qc_plots, paste0("pca_", name, ".png")),
                overwrite = TRUE)
    }
  }
}

# ==============================================================================
# STEP 4: One private analysis-ready dataset + shareable metadata
# ==============================================================================
cat("\n=== Step 4: Analysis-ready dataset ===\n")

# Built in memory only: no raw post-QC matrix or non-imputed duplicate is saved.
raw_ready <- build_analysis_matrix_from_long(
  df_long = df,
  sample_col = sample_col,
  olink_id_col = olink_id_col,
  value_col = value_col,
  passed_sample_ids = analysis_sample_ids,
  assay_type_col = assay_type_col,
  assay_keep = assay_keep,
  sample_type_col = sample_type_col,
  sample_type_keep = sample_type_keep
)

impute_analysis_ready <- isTRUE(cfg_get("impute_analysis_ready_matrix", TRUE))
final_matrix <- raw_ready$matrix
if (impute_analysis_ready) {
  imputation <- write_analysis_imputation_outputs(
    raw_mat = raw_ready$matrix,
    df_long = df,
    olink_id_col = olink_id_col,
    assay_col = assay_col,
    summary_file = file.path(paths$share_imputation_info,
                             cdp_filename(paths, "olink_imputation_summary.csv")),
    protein_file = file.path(paths$share_imputation_info,
                             cdp_filename(paths, "olink_imputed_proteins.csv")),
    details_file = file.path(paths$private_imputation_details, "Olink_imputation_details.csv"),
    report_file = file.path(paths$share_imputation_info,
                            cdp_filename(paths, "olink_imputation_report.txt")),
    method = cfg_get("analysis_impute_method", "knn"),
    k = cfg_get("analysis_impute_k", 10),
    scale = cfg_get("analysis_impute_scale", TRUE),
    weighted = cfg_get("analysis_impute_weighted", TRUE)
  )
  final_matrix <- imputation$matrix
  cat("Imputation summary (shareable, no SampleIDs):", imputation$summary_file, "\n")
  cat("Imputation details (PRIVATE, DO NOT SHARE):", imputation$details_file, "\n")
} else {
  cat("Analysis-ready imputation disabled by config; writing the matrix as-is.\n")
}

analysis_ready_file <- write_matrix_csv(
  final_matrix,
  olink_id_col,
  file.path(paths$private_analysis_ready, "Olink_analysis_ready.csv")
)
cat("Analysis-ready dataset (PRIVATE, DO NOT SHARE):", analysis_ready_file, "\n")

protein_meta <- build_protein_metadata(df, olink_id_col, protein_metadata_cols)
annotations_dir <- file.path(script_dir, "annotations")
protein_meta <- build_olink_annotation(protein_meta, annotations_dir)
protein_meta_file <- write_df(
  protein_meta,
  file.path(paths$share_protein_metadata, cdp_filename(paths, "olink_protein_metadata.csv"))
)
protein_meta_cov_file <- write_df(
  annotation_coverage(protein_meta),
  file.path(paths$share_protein_metadata, cdp_filename(paths, "olink_protein_metadata_coverage.csv"))
)
cat("Protein/analyte metadata (shareable):", protein_meta_file, "\n")
cat("Protein/analyte annotation coverage:", protein_meta_cov_file, "\n")
cat("  enriched_tissue annotated:",
    sum(protein_meta$tissue_annotation_status == "annotated"), "of", nrow(protein_meta), "\n")

# ==============================================================================
# STEP 5: Proteomic clocks (optional, pretrained; private/quarantined)
# ==============================================================================
run_clocks <- isTRUE(cfg_get("run_clocks", FALSE))
clock_run <- NULL
if (run_clocks) {
  cat("\n=== Step 5: Proteomic clocks (pretrained) ===\n")
  cat("Per-sample clock results stay PRIVATE; ID-free summaries/plots go to clock_info.\n")
  clock_run <- tryCatch(
    run_clock_module(
      df_long = df,
      qc_result = qc_result,
      config = config,
      sample_col = sample_col,
      olink_id_col = olink_id_col,
      assay_col = assay_col,
      assay_type_col = assay_type_col,
      assay_keep = assay_keep,
      sample_type_col = sample_type_col,
      sample_type_keep = sample_type_keep,
      paths = paths,
      pipeline_dir = script_dir
    ),
    error = function(e) {
      cat("Clock module failed:", conditionMessage(e), "\n")
      NULL
    }
  )
  if (is.null(clock_run)) {
    cat("Clock module did not complete successfully; see messages above.\n")
  }
}

# ==============================================================================
# COMPLETE
# ==============================================================================
cat("\n=== Pipeline Complete (quantitative QC passed) ===\n")
cat("CORE CDP UPLOAD FOLDER:", paths$fast_qc_root, "\n")
cat("Shareable detail directory:", paths$share_root, "\n")
cat("Private output directory (DO NOT SHARE):", paths$private_root, "\n")
cat("REMINDER: PCA must be visually reviewed for expected biological clustering and no anomalous batch structure before QC is considered complete.\n")
cat("Core CDP files: olink_sample_qc_summary.csv, sample_qc_per_sample_masked.csv,")
cat(" variance_explained.csv, pca_scores_masked.csv, pca_loadings_masked.csv,")
cat(" and plots/pca_PlateID.png + plots/pca_SampleQC.png.\n")
cat("Other shareable folders are detail-only diagnostics; there is no zip file.\n")
cat("Private outputs include one Olink_analysis_ready.csv dataset, sample QC details, PCA scores (real IDs),")
if (impute_analysis_ready) cat(" sample-level imputation details")
cat(", and (if enabled) the full PCA object")
if (run_clocks) cat(" plus combined Olink_clocks.csv and clock QC details")
cat(".\n")
