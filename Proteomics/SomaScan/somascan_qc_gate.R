# somascan_qc_gate.R - fixed QC thresholds, gate evaluation, and worst-offender
# recommendations.
#
# QC is ALWAYS computed. Whether failures halt the pipeline is controlled by
# config$ignore_FAST_QC:
#   FALSE (default): required checks are enforced; a failure stops before
#                    analysis-ready / OrganAge outputs.
#   TRUE           : all checks still run and are written, but nothing halts;
#                    gate results are labelled "reported, not enforced".

# ---------------------------------------------------------------------------
# Fixed thresholds (intentionally not configurable)
# ---------------------------------------------------------------------------
QC_LOD_SNR              <- 2
QC_LOD_MIN_PROTEIN_FRAC <- 0.80   # >=80% of proteins above LOD per sample
QC_LOD_MIN_SAMPLE_FRAC  <- 0.80   # >=80% of samples pass
QC_NORM_LOWER           <- 0.4
QC_NORM_UPPER           <- 2.5
QC_NORM_MIN_SAMPLE_FRAC <- 0.95   # >=95% of samples within range on all dilutions
QC_TECHREP_MIN_R        <- 0.95

qc_constants <- function() {
  list(
    lod_snr = QC_LOD_SNR,
    lod_min_protein_frac = QC_LOD_MIN_PROTEIN_FRAC,
    lod_min_sample_frac = QC_LOD_MIN_SAMPLE_FRAC,
    norm_lower = QC_NORM_LOWER,
    norm_upper = QC_NORM_UPPER,
    norm_min_sample_frac = QC_NORM_MIN_SAMPLE_FRAC,
    techrep_min_r = QC_TECHREP_MIN_R
  )
}

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
make_id_map <- function(ids) {
  u <- unique(as.character(ids))
  stats::setNames(sprintf("Sample_%03d", seq_along(u)), u)
}

mask_values <- function(x, id_map) {
  x <- as.character(x)
  y <- unname(id_map[x])
  y[is.na(y)] <- x[is.na(y)]
  y
}

# Remove the minimum number of failing units to reach `target` pass fraction.
# `severity` is ordered worst-first (larger = worse). Only failing units are
# removed: removing a passing unit can lower the pass fraction.
recommend_min_removals <- function(ids, pass_vec, target, severity = NULL) {
  ids <- as.character(ids)
  pass <- as.logical(pass_vec)
  n <- length(pass)
  if (n == 0) {
    return(list(ids = character(0), n_remove = 0L, achievable = TRUE,
                final_fraction = NA_real_))
  }
  frac <- mean(pass, na.rm = TRUE)
  if (isTRUE(frac >= target)) {
    return(list(ids = character(0), n_remove = 0L, achievable = TRUE,
                final_fraction = frac))
  }

  fail_idx <- which(!pass | is.na(pass))
  if (length(fail_idx) == 0) {
    return(list(ids = character(0), n_remove = 0L, achievable = FALSE,
                final_fraction = frac))
  }
  if (!is.null(severity)) {
    sev <- severity[fail_idx]
    fail_idx <- fail_idx[order(sev, decreasing = TRUE, na.last = TRUE)]
  }

  removed <- integer(0)
  for (k in seq_along(fail_idx)) {
    removed <- c(removed, fail_idx[k])
    keep <- setdiff(seq_len(n), removed)
    if (length(keep) == 0) break
    new_frac <- mean(pass[keep], na.rm = TRUE)
    if (isTRUE(new_frac >= target)) {
      return(list(ids = ids[removed], n_remove = length(removed),
                  achievable = TRUE, final_fraction = new_frac))
    }
  }
  keep <- setdiff(seq_len(n), removed)
  list(
    ids = ids[removed],
    n_remove = length(removed),
    achievable = FALSE,
    final_fraction = if (length(keep)) mean(pass[keep], na.rm = TRUE) else NA_real_
  )
}

# ---------------------------------------------------------------------------
# Main QC runner
# ---------------------------------------------------------------------------
run_qc_checks <- function(dat, config, id_map = NULL) {
  sid <- config$sample_id_col
  st <- config$sample_type_col
  sv <- config$sample_type_value
  ph <- config$phenotype %||% list()

  is_sample <- dat[[st]] == sv
  sample_ids <- as.character(dat[[sid]][is_sample])

  # --- LOD ---------------------------------------------------------------
  lod <- NULL
  lod_error <- NA_character_
  lod <- tryCatch(
    somascan_lod_qc(
      dat,
      snr_thresh = QC_LOD_SNR,
      target_protein_prop = QC_LOD_MIN_PROTEIN_FRAC,
      target_sample_prop = QC_LOD_MIN_SAMPLE_FRAC,
      max_prune = 0,
      sample_type_col = st,
      sample_id_col = sid,
      sample_label = sv,
      mask_sample_ids = FALSE
    ),
    error = function(e) { lod_error <<- conditionMessage(e); NULL }
  )

  # --- Normalization -----------------------------------------------------
  norm <- NULL
  norm_error <- NA_character_
  norm <- tryCatch(
    somascan_norm_qc(
      dat,
      lower = QC_NORM_LOWER,
      upper = QC_NORM_UPPER,
      sample_type_col = st,
      sample_id_col = sid,
      sample_label = sv,
      mask_sample_ids = FALSE
    ),
    error = function(e) { norm_error <<- conditionMessage(e); NULL }
  )

  # --- Technical replicates ---------------------------------------------
  techrep <- NULL
  techrep_error <- NA_character_
  techrep_status <- "NOT_APPLICABLE"
  replicate_cols <- c(ph$replicate_subject_col, ph$replicate_time_col)
  replicate_configured <- length(replicate_cols) == 2 &&
    all(!is.na(replicate_cols)) && all(nzchar(as.character(replicate_cols)))

  if (replicate_configured) {
    subj_col <- as.character(ph$replicate_subject_col)
    time_col <- as.character(ph$replicate_time_col)
    if (!all(c(subj_col, time_col) %in% names(dat))) {
      techrep_status <- "ERROR"
      techrep_error <- paste0(
        "Replicate columns missing from the working data: ",
        paste(setdiff(c(subj_col, time_col), names(dat)), collapse = ", "),
        ". These are read from the phenotype file (config$phenotype$pheno_file) ",
        "via replicate_subject_col / replicate_time_col; check those names."
      )
    } else if (!"PlateId" %in% names(dat)) {
      techrep_status <- "ERROR"
      techrep_error <- "Replicate QC requires a PlateId column, which is absent."
    } else {
      techrep <- tryCatch(
        somascan_techrep_cor(
          dat,
          subject_id_col = subj_col,
          time_col = time_col,
          use_qc = FALSE,
          sample_type_col = st,
          plate_id_col = "PlateId",
          sample_id_col = sid,
          mask_sample_ids = FALSE
        ),
        error = function(e) { techrep_error <<- conditionMessage(e); NULL }
      )
      if (is.null(techrep)) {
        techrep_status <- "ERROR"
      } else if (techrep$n_replicate_groups == 0) {
        techrep_status <- "NOT_APPLICABLE"
        techrep_error <- "No replicate groups (>=2 samples per subject-timepoint) found."
      } else {
        techrep_status <- "OK"
      }
    }
  } else {
    techrep_error <- "Replicate subject/time columns not configured (NA)."
  }

  # --- PCA (always run; never gates) -------------------------------------
  pca <- NULL
  pca_error <- NA_character_
  pca <- tryCatch(
    suppressWarnings(somascan_pca_plots(
      dat,
      sample_type_col = st,
      sample_label = sv,
      sample_id_col = sid,
      color_vars = config$pca$color_vars %||% c("PlateId", "SlideId", "Sex_F"),
      pcs = c(1, 2),
      mask_sample_ids = FALSE
    )),
    error = function(e) { pca_error <<- conditionMessage(e); NULL }
  )

  # --- Replicate metrics -------------------------------------------------
  rep_metrics <- list(
    n_groups = NA_integer_, n_pairs = NA_integer_,
    min_r = NA_real_, median_r = NA_real_, mean_r = NA_real_,
    pairs_pass_prop = NA_real_, all_pairs_pass = NA
  )
  if (!is.null(techrep) && techrep$n_replicate_pairs > 0) {
    r <- techrep$results$r
    rep_metrics <- list(
      n_groups = techrep$n_replicate_groups,
      n_pairs = techrep$n_replicate_pairs,
      min_r = suppressWarnings(min(r, na.rm = TRUE)),
      median_r = suppressWarnings(stats::median(r, na.rm = TRUE)),
      mean_r = suppressWarnings(mean(r, na.rm = TRUE)),
      pairs_pass_prop = mean(!is.na(r) & r >= QC_TECHREP_MIN_R),
      all_pairs_pass = all(!is.na(r) & r >= QC_TECHREP_MIN_R)
    )
  }

  # --- Gate table --------------------------------------------------------
  enforced <- !isTRUE(config$ignore_FAST_QC)
  rows <- list()

  if (!is.null(lod)) {
    val <- lod$pct_samples_with_ge80pct_proteins
    pass <- is.finite(val) && val >= QC_LOD_MIN_SAMPLE_FRAC
    rows[[length(rows) + 1]] <- data.frame(
      check = "lod", status = if (pass) "PASS" else "FAIL",
      metric = "fraction_of_samples_with_ge80pct_proteins",
      value = val, threshold = QC_LOD_MIN_SAMPLE_FRAC,
      required = TRUE, pass = pass, enforced = enforced,
      detail = paste0("SNR > ", QC_LOD_SNR, "; >= ",
                      100 * QC_LOD_MIN_PROTEIN_FRAC, "% proteins per sample"),
      stringsAsFactors = FALSE
    )
  } else {
    rows[[length(rows) + 1]] <- data.frame(
      check = "lod", status = "ERROR", metric = NA_character_,
      value = NA_real_, threshold = QC_LOD_MIN_SAMPLE_FRAC,
      required = TRUE, pass = FALSE, enforced = enforced,
      detail = lod_error, stringsAsFactors = FALSE
    )
  }

  if (!is.null(norm)) {
    val <- norm$pass_counts$all_dilutions / norm$n_samples
    pass <- is.finite(val) && val >= QC_NORM_MIN_SAMPLE_FRAC
    rows[[length(rows) + 1]] <- data.frame(
      check = "normalization", status = if (pass) "PASS" else "FAIL",
      metric = "fraction_of_samples_all_dilutions_in_range",
      value = val, threshold = QC_NORM_MIN_SAMPLE_FRAC,
      required = TRUE, pass = pass, enforced = enforced,
      detail = paste0("NormScale in [", QC_NORM_LOWER, ", ", QC_NORM_UPPER, "]"),
      stringsAsFactors = FALSE
    )
  } else {
    rows[[length(rows) + 1]] <- data.frame(
      check = "normalization", status = "ERROR", metric = NA_character_,
      value = NA_real_, threshold = QC_NORM_MIN_SAMPLE_FRAC,
      required = TRUE, pass = FALSE, enforced = enforced,
      detail = norm_error, stringsAsFactors = FALSE
    )
  }

  if (techrep_status == "OK") {
    pass <- isTRUE(rep_metrics$all_pairs_pass)
    rows[[length(rows) + 1]] <- data.frame(
      check = "technical_replicates", status = if (pass) "PASS" else "FAIL",
      metric = "all_replicate_pairs_r", value = rep_metrics$min_r,
      threshold = QC_TECHREP_MIN_R, required = TRUE, pass = pass,
      enforced = enforced,
      detail = sprintf("n_groups=%d; n_pairs=%d; mean_r=%.3f; pairs_pass=%.1f%%",
                       rep_metrics$n_groups, rep_metrics$n_pairs,
                       rep_metrics$mean_r, 100 * rep_metrics$pairs_pass_prop),
      stringsAsFactors = FALSE
    )
  } else if (techrep_status == "ERROR") {
    rows[[length(rows) + 1]] <- data.frame(
      check = "technical_replicates", status = "ERROR", metric = NA_character_,
      value = NA_real_, threshold = QC_TECHREP_MIN_R, required = TRUE,
      pass = FALSE, enforced = enforced, detail = techrep_error,
      stringsAsFactors = FALSE
    )
  } else {
    rows[[length(rows) + 1]] <- data.frame(
      check = "technical_replicates", status = "NOT_APPLICABLE",
      metric = NA_character_, value = NA_real_, threshold = QC_TECHREP_MIN_R,
      required = FALSE, pass = TRUE, enforced = enforced,
      detail = techrep_error, stringsAsFactors = FALSE
    )
  }

  if (!is.null(pca)) {
    rows[[length(rows) + 1]] <- data.frame(
      check = "pca", status = "REVIEW_REQUIRED", metric = NA_character_,
      value = NA_real_, threshold = NA_real_, required = FALSE, pass = NA,
      enforced = enforced,
      detail = "Visual review only; PCA never gates.", stringsAsFactors = FALSE
    )
  } else {
    rows[[length(rows) + 1]] <- data.frame(
      check = "pca", status = "ERROR", metric = NA_character_,
      value = NA_real_, threshold = NA_real_, required = FALSE, pass = FALSE,
      enforced = enforced, detail = pca_error, stringsAsFactors = FALSE
    )
  }

  gate_table <- do.call(rbind, rows)

  req <- gate_table[gate_table$required, , drop = FALSE]
  required_pass <- all(!is.na(req$pass) & req$pass)
  overall_pass <- if (enforced) required_pass else TRUE

  list(
    lod = lod, lod_error = lod_error,
    norm = norm, norm_error = norm_error,
    techrep = techrep, techrep_error = techrep_error,
    techrep_status = techrep_status, rep_metrics = rep_metrics,
    pca = pca, pca_error = pca_error,
    gate_table = gate_table,
    required_pass = required_pass,
    gate_enforced = enforced,
    overall_pass = overall_pass,
    sample_ids = sample_ids,
    replicate_configured = replicate_configured,
    constants = qc_constants()
  )
}

# ---------------------------------------------------------------------------
# Worst-offender recommendations
# ---------------------------------------------------------------------------
build_failure_recommendations <- function(qc, config) {
  sid <- config$sample_id_col
  recs <- list()

  # LOD
  if (!is.null(qc$lod)) {
    ps <- qc$lod$per_sample
    val <- qc$lod$pct_samples_with_ge80pct_proteins
    if (is.finite(val) && val < QC_LOD_MIN_SAMPLE_FRAC) {
      plan <- recommend_min_removals(
        ids = ps$SampleId,
        pass_vec = ps$sample_pass,
        target = QC_LOD_MIN_SAMPLE_FRAC,
        severity = 1 - ps$proteins_pass_prop
      )
      if (length(plan$ids) > 0) {
        recs[[length(recs) + 1]] <- data.frame(
          check = "lod", SampleId = plan$ids,
          value = ps$proteins_pass_prop[match(plan$ids, ps$SampleId)],
          reason = sprintf("LOD: %d removal(s) needed; projected pass fraction %.3f%s",
                           plan$n_remove, plan$final_fraction,
                           if (plan$achievable) "" else " (target unreachable)"),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # Normalization
  if (!is.null(qc$norm)) {
    ps <- qc$norm$per_sample
    val <- qc$norm$pass_counts$all_dilutions / qc$norm$n_samples
    if (is.finite(val) && val < QC_NORM_MIN_SAMPLE_FRAC) {
      severity <- as.integer(ps$NormScale_20_fail) +
        as.integer(ps$NormScale_0_5_fail) +
        as.integer(ps$NormScale_0_005_fail)
      plan <- recommend_min_removals(
        ids = ps$SampleId,
        pass_vec = !ps$fail_any,
        target = QC_NORM_MIN_SAMPLE_FRAC,
        severity = severity
      )
      if (length(plan$ids) > 0) {
        recs[[length(recs) + 1]] <- data.frame(
          check = "normalization", SampleId = plan$ids,
          value = severity[match(plan$ids, ps$SampleId)],
          reason = sprintf("Normalization: %d removal(s) needed; projected pass fraction %.3f%s",
                           plan$n_remove, plan$final_fraction,
                           if (plan$achievable) "" else " (target unreachable)"),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # Technical replicates: recommend dropping samples in failing pairs.
  if (!is.null(qc$techrep) && qc$techrep$n_replicate_pairs > 0) {
    r <- qc$techrep$results
    bad <- r[!is.na(r$r) & r$r < QC_TECHREP_MIN_R, , drop = FALSE]
    if (nrow(bad) > 0) {
      ids <- unique(c(bad$Sample_i, bad$Sample_j))
      worst <- vapply(ids, function(id) {
        suppressWarnings(min(r$r[r$Sample_i == id | r$Sample_j == id], na.rm = TRUE))
      }, numeric(1))
      recs[[length(recs) + 1]] <- data.frame(
        check = "technical_replicates", SampleId = ids,
        value = unname(worst),
        reason = sprintf("In %d replicate pair(s) with r < %.2f",
                         vapply(ids, function(id) sum((r$Sample_i == id | r$Sample_j == id) &
                                                       !is.na(r$r) & r$r < QC_TECHREP_MIN_R), integer(1)),
                         QC_TECHREP_MIN_R),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(recs) == 0) {
    return(data.frame(check = character(0), SampleId = character(0),
                      value = numeric(0), reason = character(0),
                      stringsAsFactors = FALSE))
  }
  do.call(rbind, recs)
}
