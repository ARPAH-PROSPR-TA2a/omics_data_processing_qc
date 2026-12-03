# output_paths.R - deterministic private / shareable output layout.
#
# Every run writes to:
#   <output_root>/private_<study_name>/     private: contains subject-level data
#   <output_root>/qc_share_<study_name>/    shareable: NO subject-level data
#
# The shareable tree is sanitized before writing (see somascan_outputs.R); the
# only link back to real identifiers is the private sample/subject ID map.

`%||%` <- function(a, b) if (is.null(a)) b else a

resolve_output_paths <- function(config) {
  study <- config$study_name
  if (is.null(study) || !nzchar(as.character(study))) {
    stop("config$study_name is required (single study/run identifier)")
  }
  study <- as.character(study)
  root <- config$output_root %||% "Output"
  if (!nzchar(as.character(root))) root <- "Output"

  private_root <- file.path(root, paste0("private_", study))
  share_root <- file.path(root, paste0("qc_share_", study))

  paths <- list(
    root = root,
    study_name = study,
    private_root = private_root,
    share_root = share_root,
    private_analysis = file.path(private_root, "analysis_ready"),
    private_organage = file.path(private_root, "organage"),
    private_organage_inputs = file.path(private_root, "organage", "inputs"),
    private_qc = file.path(private_root, "qc_details"),
    private_imputation_details = file.path(private_root, "qc_details", "imputation_details"),
    private_tanaka = file.path(private_root, "tanaka"),
    share_qc_core = file.path(share_root, "qc_core"),
    share_qc_plots = file.path(share_root, "qc_plots"),
    share_protein = file.path(share_root, "protein_metadata"),
    share_organage = file.path(share_root, "organage_info"),
    share_imputation_info = file.path(share_root, "imputation_info"),
    share_tanaka = file.path(share_root, "tanaka_info")
  )
  paths
}

ensure_output_dirs <- function(paths) {
  dirs <- c(
    paths$private_root, paths$private_analysis, paths$private_organage,
    paths$private_organage_inputs, paths$private_qc,
    paths$private_imputation_details, paths$private_tanaka,
    paths$share_root, paths$share_qc_core, paths$share_qc_plots,
    paths$share_protein, paths$share_organage,
    paths$share_imputation_info, paths$share_tanaka
  )
  for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  invisible(paths)
}

# Reset only this study's tree so stale files from a previous run do not linger.
reset_output_tree <- function(paths) {
  unlink(paths$private_root, recursive = TRUE, force = TRUE)
  unlink(paths$share_root, recursive = TRUE, force = TRUE)
  ensure_output_dirs(paths)
  invisible(paths)
}

# A simple tabular writer used throughout: empty string for NA, no row names.
write_csv_safe <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(df, path, row.names = FALSE, na = "")
  invisible(path)
}

write_lines_safe <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, con = path)
  invisible(path)
}
