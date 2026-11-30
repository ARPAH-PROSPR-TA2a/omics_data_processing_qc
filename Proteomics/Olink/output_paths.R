# output_paths.R - deterministic, snake_case output layout for Olink QC runs.
#
# Every run writes to:
#   <output_root>/private_<trial_token>/
#   <output_root>/qc_share_<trial_token>/
#
# Inside the share tree, fast_qc_<trial_token>/ is the single core CDP upload
# folder. All other shareable artifacts are detail-only diagnostics.
#
# The trial token is the single study/run identifier and is never hardcoded in
# shared pipeline code.

resolve_output_paths <- function(config, trial_token = NULL) {
  token <- if (!is.null(trial_token)) trial_token else config[["trial_token"]]
  if (is.null(token) || !nzchar(as.character(token))) {
    stop("config$trial_token is required (single study/run identifier)")
  }
  token <- as.character(token)

  root <- config[["output_root"]]
  if (is.null(root) || !nzchar(root)) root <- "Output"

  private_root <- file.path(root, paste0("private_", token))
  share_root <- file.path(root, paste0("qc_share_", token))

  private_analysis_ready <- file.path(private_root, "analysis_ready")
  private_clocks <- file.path(private_analysis_ready, "clocks")
  private_qc_details <- file.path(private_root, "qc_details")
  private_sample_qc_details <- file.path(private_qc_details, "sample_qc_details")
  private_imputation_details <- file.path(private_qc_details, "imputation_details")
  private_clock_imputation_details <- file.path(private_imputation_details, "clock_imputation_details")
  private_clock_details <- file.path(private_qc_details, "clock_details")
  private_pca_details <- file.path(private_root, "pca_details")

  share_sample_qc <- file.path(share_root, "sample_qc")
  share_pca_info <- file.path(share_root, "pca_info")
  share_pca_plots <- file.path(share_pca_info, paste0(token, "_olink_qc_plots"))
  share_protein_metadata <- file.path(share_root, "protein_metadata")
  share_imputation_info <- file.path(share_root, "imputation_info")
  share_clock_info <- file.path(share_root, "clock_info")
  share_clock_plots <- file.path(share_clock_info, paste0(token, "_olink_clock_plots"))

  # Core CDP upload payload: one directory with the exact FAST QC filenames.
  fast_qc_root <- file.path(share_root, paste0("fast_qc_", token))
  fast_qc_plots <- file.path(fast_qc_root, "plots")

  list(
    output_root = root,
    trial_token = token,
    private_root = private_root,
    share_root = share_root,
    private_analysis_ready = private_analysis_ready,
    private_clocks = private_clocks,
    private_qc_details = private_qc_details,
    private_sample_qc_details = private_sample_qc_details,
    private_imputation_details = private_imputation_details,
    private_clock_imputation_details = private_clock_imputation_details,
    private_clock_details = private_clock_details,
    private_pca_details = private_pca_details,
    share_sample_qc = share_sample_qc,
    share_pca_info = share_pca_info,
    share_pca_plots = share_pca_plots,
    share_protein_metadata = share_protein_metadata,
    share_imputation_info = share_imputation_info,
    share_clock_info = share_clock_info,
    share_clock_plots = share_clock_plots,
    fast_qc_root = fast_qc_root,
    fast_qc_plots = fast_qc_plots
  )
}

cdp_filename <- function(paths, suffix) {
  paste0(paths$trial_token, "_", suffix)
}

reset_output_tree <- function(paths) {
  # Regenerate only this trial's derived outputs. Raw input Data/ is untouched.
  for (d in c(paths$private_root, paths$share_root)) {
    if (dir.exists(d)) unlink(d, recursive = TRUE, force = TRUE)
  }
  for (d in c(unlist(paths[grepl("^(private|share)_", names(paths))]),
              paths$fast_qc_root, paths$fast_qc_plots)) {
    ensure_dir(d)
  }
  invisible(paths)
}
