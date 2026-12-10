#!/usr/bin/env Rscript

# Main.R - unified SomaScan QC + analysis-ready + OrganAge pipeline.
#
# Usage (from the project root):
#   Rscript Code/pipeline/Main.R                       # uses Code/pipeline/config.R
#   Rscript Code/pipeline/Main.R path/to/config.R      # uses a specific config
#
# Flow:
#   config -> ADAT -> exclusions -> phenotype -> annotation -> QC (always) ->
#   gate decision -> analysis-ready (human log2) -> OrganAge (Python) -> manifest
#
# QC is always computed. When config$ignore_FAST_QC = FALSE, a failed required
# gate stops before analysis-ready / OrganAge. When TRUE, everything runs but
# gate results are report-only.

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

source(file.path(script_dir, "output_paths.R"))
source(file.path(script_dir, "somascan_io.R"))
source(file.path(script_dir, "somascan_annotation.R"))
source(file.path(script_dir, "somascan_outputs.R"))
source(file.path(script_dir, "somascan_imputation.R"))
source(file.path(script_dir, "somascan_tanaka.R"))
source(file.path(script_dir, "somascan_qc_gate.R"))
source(file.path(script_dir, "somascan_qc_plots.R"))
source(file.path(script_dir, "somascan_lod_qc.R"))
source(file.path(script_dir, "somascan_norm_qc.R"))
source(file.path(script_dir, "somascan_techrep_cor.R"))
source(file.path(script_dir, "somascan_pca_plots.R"))

args <- commandArgs(trailingOnly = TRUE)
config_file <- if (length(args) >= 1) args[1] else file.path(script_dir, "config.R")
if (!file.exists(config_file)) stop("Config file not found: ", config_file)
source(config_file)
if (!exists("config") || !is.list(config)) stop("Config file did not define a `config` list.")

safe_name <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", as.character(x))

start_time <- Sys.time()
paths <- resolve_output_paths(config)
reset_output_tree(paths)

manifest <- character(0)
mf <- function(...) manifest <<- c(manifest, paste0(...))

write_run_manifest <- function() {
  txt <- c(manifest, "", "--- sessionInfo ---",
           capture.output(utils::sessionInfo()))
  write_lines_safe(txt, file.path(paths$private_root, "run_manifest.txt"))
  # Shareable manifest is the same content: it contains no subject-level IDs.
  write_lines_safe(txt, file.path(paths$share_root, paste0(paths$study_name, "_run_manifest.txt")))
}

mf("SomaScan + OrganAge pipeline")
mf("study_name: ", paths$study_name)
mf("started: ", format(start_time, "%Y-%m-%d %H:%M:%S"))
mf("config: ", normalizePath(config_file))
mf("private_root: ", paths$private_root)
mf("share_root: ", paths$share_root)
mf("")

message("Study: ", paths$study_name)

# ============================================================================
# LOAD ADAT
# ============================================================================
message("Reading ADAT: ", config$adat_file)
adat <- read_somascan_adat(config$adat_file)
ver <- detect_assay_version(adat, config$adat_file)
ai <- analyte_info(adat)
dat <- as.data.frame(adat, stringsAsFactors = FALSE)

mf("ADAT file: ", config$adat_file)
mf("Assay version: ",
   if (is.na(ver$version)) "UNKNOWN" else ver$version,
   " (raw: ", if (is.na(ver$raw)) "NA" else ver$raw,
   "; source: ", if (is.na(ver$source)) "NA" else ver$source, ")")
mf("Assay version supported by OrganAge: ", isTRUE(ver$supported))
anml <- detect_anml_normalized(adat)
mf("ANML-normalized (anmlSMP step in ReportConfig): ",
   if (is.na(anml)) "UNKNOWN" else anml)
mf("Analytes: ", nrow(ai))
mf("")

# ============================================================================
# EXCLUSIONS AND PHENOTYPE
# ============================================================================
ex <- apply_exclusions(dat, config)
dat <- ex$dat
mf("Exclusions requested: ", length(ex$requested))
mf("Exclusions applied: ", length(ex$excluded))
if (length(ex$not_found) > 0) {
  mf("Exclusion IDs not found in data: ", length(ex$not_found))
}
mf("")

pheno <- resolve_phenotype(dat, config)
dat <- attach_phenotype(dat, pheno, config)
assert_columns(dat, c(config$sample_id_col, config$sample_type_col, "Age", "Sex_F"), "working data")

sample_idx <- sample_rows(dat, config)
if (length(sample_idx) == 0) stop("No Sample rows remain after exclusions.")
sample_ids <- as.character(dat[[config$sample_id_col]][sample_idx])
if (anyDuplicated(sample_ids)) {
  stop("Duplicated sample IDs after exclusions; cannot build a sample-level matrix.")
}
id_map <- make_id_map(sample_ids)

n_pheno_complete <- sum(!is.na(dat$Age[sample_idx]) & !is.na(dat$Sex_F[sample_idx]))
mf("Sample rows: ", length(sample_ids))
mf("Phenotype complete (Age + Sex_F): ", n_pheno_complete)
mf("Sex_F counts: female=", sum(dat$Sex_F[sample_idx] == 1, na.rm = TRUE),
   ", male=", sum(dat$Sex_F[sample_idx] == 0, na.rm = TRUE),
   ", missing=", sum(is.na(dat$Sex_F[sample_idx])))
mf("Replicate QC configured: ", isTRUE(length(c(config$phenotype$replicate_subject_col,
                                               config$phenotype$replicate_time_col)) == 2 &&
                                         all(!is.na(c(config$phenotype$replicate_subject_col,
                                                      config$phenotype$replicate_time_col)))))
mf("")

# Refuse subject-level PCA color variables (they would leak into shareable plots).
forbidden <- unique(c(forbidden_subject_columns(config),
                      subject_like_cols(config$pca$color_vars)))
bad_colors <- intersect(config$pca$color_vars, forbidden)
if (length(bad_colors) > 0) {
  warning("Removing subject-level PCA color variable(s): ",
          paste(bad_colors, collapse = ", "))
  config$pca$color_vars <- setdiff(config$pca$color_vars, forbidden)
}

# ============================================================================
# ANNOTATION
# ============================================================================
message("Building analyte annotation ...")
annotations_dir <- file.path(script_dir, "annotations")
annot <- build_analyte_annotation(ai, annotations_dir)

p <- file.path(paths$share_protein, paste0(paths$study_name, "_analyte_annotation.csv"))
write_csv_safe(annot, p)
p <- file.path(paths$share_protein, paste0(paths$study_name, "_analyte_annotation_coverage.csv"))
write_csv_safe(annotation_coverage(annot), p)
mf("Annotation: ", nrow(annot), " analytes; ",
   sum(annot$tissue_annotation_status == "annotated"), " with enriched_tissue")
mf("")

# ============================================================================
# QC (always run)
# ============================================================================
message("Running QC checks ...")
qc <- run_qc_checks(dat, config, id_map)

write_private_qc(qc, config, paths, id_map)
write_share_qc(qc, dat, config, paths, id_map, ai)

# Diagnostic plots
save_qc_plot(plot_lod_pass_prop(qc$lod),
             file.path(paths$share_qc_plots, "lod_pass_prop_hist.png"))
save_qc_plot(plot_norm_scales(dat, config),
             file.path(paths$share_qc_plots, "norm_scale_by_dilution.png"))
save_qc_plot(plot_techrep_r(qc$techrep),
             file.path(paths$share_qc_plots, "techrep_r_distribution.png"))

# PCA plots are always generated, from masked scores only.
if (!is.null(qc$pca)) {
  sc <- qc$pca$scores
  if ("SampleId" %in% names(sc)) sc$SampleId <- mask_values(sc$SampleId, id_map)
  pca_plots <- plot_pca_scores(sc, config$pca$color_vars, qc$pca$variance_explained)
  for (cv in names(pca_plots)) {
    save_qc_plot(pca_plots[[cv]],
                 file.path(paths$share_qc_plots, paste0("pca_", safe_name(cv), ".png")))
  }
}

# Worst-offender recommendations (private: real IDs).
recs <- build_failure_recommendations(qc, config)
if (nrow(recs) > 0) {
  write_csv_safe(recs, file.path(paths$private_root, "qc_failure_recommendations.csv"))
}

mf("QC gate enforced: ", qc$gate_enforced)
for (i in seq_len(nrow(qc$gate_table))) {
  r <- qc$gate_table[i, ]
  val <- if (is.na(r$value)) "NA" else sprintf("%.4f", r$value)
  mf(sprintf("  %-22s %-16s value=%s threshold=%s%s",
             r$check, r$status, val,
             if (is.na(r$threshold)) "NA" else sprintf("%.2f", r$threshold),
             if (isTRUE(r$enforced)) "" else " [report-only]"))
}
mf("QC required checks passed: ", qc$required_pass)
mf("")

# ============================================================================
# GATE DECISION
# ============================================================================
if (!qc$overall_pass) {
  req <- qc$gate_table[qc$gate_table$required, , drop = FALSE]
  failed <- req$check[is.na(req$pass) | !req$pass]
  mf("STATUS: HALTED at QC gate")
  write_run_manifest()
  stop(
    "Required QC gate(s) failed: ", paste(failed, collapse = ", "), ".\n",
    "See ", paths$private_root, " for QC details and qc_failure_recommendations.csv.\n",
    "Add the recommended SampleIds to config$exclude_samples (or exclude_samples_file) and rerun,\n",
    "or set config$ignore_FAST_QC = TRUE to continue without gating."
  )
}
if (!qc$required_pass && !qc$gate_enforced) {
  mf("WARNING: required QC checks failed but ignore_FAST_QC = TRUE; continuing.")
}

# ============================================================================
# ANALYSIS-READY (human proteins, log2) + KNN IMPUTATION
# ============================================================================
message("Building analysis-ready matrix ...")
ar <- build_analysis_ready(dat, ai, config)

message("Imputing analysis-ready matrix (KNN, k = 10) ...")
imp <- impute_analysis_ready_matrix(ar$matrix, ar$seqids, k = 10,
                                    scale = TRUE, weighted = TRUE)
write_imputation_outputs(imp, config, paths)
ar$raw_matrix <- imp$raw
ar$matrix <- imp$matrix

write_analysis_ready(ar, annot, dat, config, paths)
mf("Analysis-ready: ", ar$n_samples, " samples x ", ar$n_proteins,
   " human proteins (log2); non-positive RFU set NA: ", ar$n_nonpositive)
mf("Imputation (KNN, k=10): ", imp$n_missing_before, " missing cells before; ",
   imp$n_missing_after, " after; ", nrow(imp$details), " cells filled; raw copy: ",
   if (isTRUE(config$write_raw_analysis_ready)) "written" else "not written")
mf("")

# ============================================================================
# TANAKA 76-PROTEIN CLOCK
# ============================================================================
tk_cfg <- config$tanaka %||% list()
run_tk <- isTRUE(tk_cfg$run_tanaka %||% TRUE)

if (!run_tk) {
  message("Tanaka skipped (run_tanaka = FALSE)")
  mf("Tanaka: SKIPPED (config$tanaka$run_tanaka = FALSE)")
  mf("")
} else {
  message("Running Tanaka 76-protein clock ...")
  wpath <- tk_cfg$weights_file %||%
    file.path(script_dir, "annotations", "tanaka_76_weights.csv")
  if (!file.exists(wpath)) {
    alt <- file.path(normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE), wpath)
    if (file.exists(alt)) wpath <- alt
  }
  tw <- load_tanaka_weights(wpath)
  mapped <- map_tanaka_to_seqid(tw$terms, ai)
  tk <- compute_tanaka(ar$matrix, ar$seqids, tw, mapped, dat, config,
                       k = 10, scale = TRUE, weighted = TRUE)
  write_tanaka_outputs(tk, config, paths, id_map)
  mf("Tanaka: ", tk$n_terms_mapped, "/", tk$n_terms_required,
     " terms mapped; ", sum(tk$scores$complete), " complete scores; r=",
     if (is.na(tk$summary$pearson_r)) "NA" else sprintf("%.3f", tk$summary$pearson_r),
     "; mean age gap=",
     if (is.na(tk$summary$mean_age_gap)) "NA" else sprintf("%.2f", tk$summary$mean_age_gap))
  mf("Tanaka fills: absent(zero)=", tk$summary$n_terms_absent_zero_filled,
     ", partial(KNN)=", tk$summary$n_terms_partial_knn)
  mf("")
}

# ============================================================================
# ORGANAGE
# ============================================================================
oa_cfg <- config$organage %||% list()
run_oa <- isTRUE(oa_cfg$run_organage)

if (!run_oa) {
  message("OrganAge skipped (run_organage = FALSE)")
  mf("OrganAge: SKIPPED (config$organage$run_organage = FALSE)")
  write_lines_safe(
    "OrganAge was skipped because config$organage$run_organage = FALSE.",
    file.path(paths$private_organage, "ORGANAGE_SKIPPED.txt")
  )
} else {
  if (!isTRUE(ver$supported)) {
    msg <- paste0(
      "OrganAge cannot run: assay version '", ver$raw, "' is not supported. ",
      "Supported versions: ", paste(ver$accepted, collapse = ", "), ".\n",
      "Set config$organage$run_organage = FALSE to run QC + analysis-ready outputs without OrganAge."
    )
    mf("STATUS: ERROR - ", msg)
    write_run_manifest()
    stop(msg)
  }

  if (isFALSE(anml)) {
    warning("ADAT ReportConfig has no anmlSMP step; OrganAge expects raw ANML-normalized RFU.",
            call. = FALSE)
    mf("WARNING: ADAT does not appear ANML-normalized (no anmlSMP step in ReportConfig).")
  }

  python_bin <- oa_cfg$python_bin %||% "organage_env/bin/python"
  project_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
  if (!file.exists(python_bin)) {
    alt <- file.path(project_root, python_bin)
    if (file.exists(alt)) {
      python_bin <- alt
    } else {
      found <- Sys.which(python_bin)
      if (nzchar(found)) python_bin <- found
    }
  }
  if (!file.exists(python_bin) && !nzchar(Sys.which(python_bin))) {
    msg <- paste0("OrganAge cannot run: Python not found at '", python_bin, "'.\n",
                  "Set config$organage$python_bin or config$organage$run_organage = FALSE.")
    mf("STATUS: ERROR - ", msg)
    write_run_manifest()
    stop(msg)
  }

  message("Preparing OrganAge inputs ...")
  oi <- build_organage_inputs(dat, ai, config)
  write_organage_inputs(oi, paths)
  write_organage_imputation_outputs(oi, config, paths)
  mf("OrganAge input: ", oi$n_samples, " samples x ", oi$n_proteins, " analytes")
  mf("OrganAge RFU rescue (KNN, k=10): ", oi$imputation$summary$n_imputed_cells,
     " cell(s) imputed (", oi$imputation$summary$n_knn_imputed_cells, " KNN, ",
     oi$imputation$summary$n_fallback_imputed_cells, " fallback); non-positive raw: ",
     oi$n_nonpositive)
  if (length(oi$dropped_analytes) > 0) {
    mf("  analytes dropped (entirely missing, cannot impute): ",
       length(oi$dropped_analytes))
  }

  outdir <- paths$private_organage
  log_path <- file.path(outdir, paste0(paths$study_name, "_organage_run.log"))
  metadata_csv <- file.path(paths$private_organage_inputs,
                            paste0(paths$study_name, "_organage_metadata.csv"))
  proteins_csv <- file.path(paths$private_organage_inputs,
                            paste0(paths$study_name, "_organage_proteins_rfu.csv"))
  script_py <- file.path(script_dir, "organage_run.py")

  message("Running OrganAge (", basename(python_bin), ") ...")
  py_args <- c(
    script_py,
    "--metadata", metadata_csv,
    "--proteins", proteins_csv,
    "--outdir", outdir,
    "--assay-version", ver$version,
    "--output-mode", oa_cfg$output_mode %||% "minimal",
    "--study-name", paths$study_name
  )
  if (!isTRUE(oa_cfg$include_cognition)) {
    py_args <- c(py_args, "--exclude-organ-prefix", "Cognition")
  }
  mf("OrganAge Cognition clocks: ",
     if (isTRUE(oa_cfg$include_cognition)) "included" else "excluded (default)")
  # Quote command and every argument so paths containing spaces work.
  cmd <- paste(
    shQuote(python_bin),
    paste(shQuote(py_args), collapse = " "),
    ">", shQuote(log_path), "2>&1"
  )
  status <- system(cmd)

  if (!identical(as.integer(status), 0L)) {
    log_tail <- tryCatch(readLines(log_path, warn = FALSE), error = function(e) character(0))
    log_tail <- utils::tail(log_tail, 40)
    msg <- paste0(
      "OrganAge failed (exit ", status, "). Log: ", log_path, "\n",
      paste(log_tail, collapse = "\n"), "\n\n",
      "Set config$organage$run_organage = FALSE to run QC + analysis-ready outputs without OrganAge."
    )
    mf("STATUS: ERROR - OrganAge failed (exit ", status, ")")
    write_run_manifest()
    stop(msg)
  }

  res_path <- file.path(outdir, paste0(paths$study_name, "_organage_results_long.csv"))
  if (!file.exists(res_path)) {
    msg <- paste0("OrganAge reported success but no results file was written: ", res_path,
                  "\nSet config$organage$run_organage = FALSE to run without OrganAge.")
    mf("STATUS: ERROR - missing OrganAge results")
    write_run_manifest()
    stop(msg)
  }

  res <- utils::read.csv(res_path, stringsAsFactors = FALSE, check.names = FALSE)
  has_gap <- "AgeGap" %in% names(res)
  agg <- do.call(rbind, lapply(split(res, res$Organ), function(d) {
    row <- data.frame(
      Organ = d$Organ[1],
      n_samples = nrow(d),
      n_with_prediction = sum(!is.na(d$Predicted_Age)),
      age_mean = mean(d$Age, na.rm = TRUE),
      age_sd = stats::sd(d$Age, na.rm = TRUE),
      predicted_age_mean = mean(d$Predicted_Age, na.rm = TRUE),
      predicted_age_sd = stats::sd(d$Predicted_Age, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    if (has_gap) row$age_gap_mean <- mean(d$AgeGap, na.rm = TRUE)
    row
  }))
  write_csv_safe(agg, file.path(paths$share_organage,
                                paste0(paths$study_name, "_organage_summary.csv")))

  cov_path <- file.path(outdir, paste0(paths$study_name, "_organage_organ_coverage.csv"))
  if (file.exists(cov_path)) {
    file.copy(cov_path,
              file.path(paths$share_organage,
                        paste0(paths$study_name, "_organage_organ_coverage.csv")),
              overwrite = TRUE)
  }

  mf("OrganAge: ", length(unique(res$Organ)), " organs predicted; ",
     nrow(res), " result rows")
  mf("")

  ac <- tryCatch({
    agg2 <- utils::read.csv(cov_path, stringsAsFactors = FALSE)
    list(pred = sum(agg2$status == "predictable"),
         skip = sum(agg2$status != "predictable"))
  }, error = function(e) list(pred = NA, skip = NA))
  if (!is.na(ac$pred)) {
    mf("OrganAge coverage: ", ac$pred, " predictable organs; ", ac$skip, " skipped")
  }
}

# ============================================================================
# FINISH
# ============================================================================
end_time <- Sys.time()
mf("")
mf("finished: ", format(end_time, "%Y-%m-%d %H:%M:%S"))
mf("duration: ", format(end_time - start_time))
mf("STATUS: COMPLETED")
write_run_manifest()

message("Done.")
message("  Private: ", paths$private_root)
message("  Share:   ", paths$share_root)
