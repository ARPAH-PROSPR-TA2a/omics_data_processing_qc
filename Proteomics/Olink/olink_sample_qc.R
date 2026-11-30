olink_sample_qc <- function(df,
                            sample_col = "SAMPLE_ID",
                            value_col = "NPX",
                            assay_type_col = "AssayType",
                            assay_keep = "assay",
                            cutoff = 3,
                            min_pass_fraction = 0.80,
                            max_prune = 0,
                            mask_sample_ids = FALSE,
                            output_dir = NULL,
                            summary_filename = "olink_sample_qc_summary.csv") {

  if (!is.data.frame(df)) {
    stop("df must be a data.frame")
  }
  if (!sample_col %in% names(df)) {
    stop(paste0("Column '", sample_col, "' not found in df"))
  }
  if (!value_col %in% names(df)) {
    stop(paste0("Column '", value_col, "' not found in df"))
  }
  if (!assay_type_col %in% names(df)) {
    stop(paste0("Column '", assay_type_col, "' not found in df"))
  }
  if (!is.numeric(cutoff) || length(cutoff) != 1 || is.na(cutoff)) {
    stop("cutoff must be a single numeric value")
  }
  if (!is.numeric(min_pass_fraction) || length(min_pass_fraction) != 1 ||
      !is.finite(min_pass_fraction) || min_pass_fraction <= 0 || min_pass_fraction >= 1) {
    stop("min_pass_fraction must be a single number between 0 and 1")
  }
  if (!is.numeric(max_prune) || max_prune < 0 || max_prune != floor(max_prune)) {
    stop("max_prune must be a non-negative integer")
  }

  band_stats <- function(x) {
    m <- mean(x, na.rm = TRUE)
    s <- stats::sd(x, na.rm = TRUE)
    if (!is.finite(s)) s <- 0
    list(mean = m, sd = s, low = m - cutoff * s, high = m + cutoff * s)
  }
  within_band <- function(x, b) x >= b$low & x <= b$high
  safe_z <- function(x, b) {
    if (is.finite(b$sd) && b$sd > 0) (x - b$mean) / b$sd else rep(0, length(x))
  }
  band_excess <- function(x, b) pmax(0, abs(safe_z(x, b)) - cutoff)

  # Recompute bands/flags after any pruning or simulated removals.
  update_flags <- function(s) {
    if (nrow(s) == 0) return(s)
    b_med <- band_stats(s$sample_median)
    b_q1 <- band_stats(s$sample_q1)
    b_q3 <- band_stats(s$sample_q3)
    b_iqr <- band_stats(s$sample_iqr)

    s$global_median <- b_med$mean
    s$global_median_sd <- b_med$sd
    s$global_iqr <- b_iqr$mean
    s$global_iqr_sd <- b_iqr$sd
    s$global_q1 <- b_q1$mean
    s$global_q1_sd <- b_q1$sd
    s$global_q3 <- b_q3$mean
    s$global_q3_sd <- b_q3$sd

    s$median_low <- b_med$low
    s$median_high <- b_med$high
    s$q1_low <- b_q1$low
    s$q1_high <- b_q1$high
    s$q3_low <- b_q3$low
    s$q3_high <- b_q3$high

    s$median_z <- safe_z(s$sample_median, b_med)
    s$iqr_z <- safe_z(s$sample_iqr, b_iqr)
    s$q1_z <- safe_z(s$sample_q1, b_q1)
    s$q3_z <- safe_z(s$sample_q3, b_q3)

    s$median_pass <- within_band(s$sample_median, b_med)
    s$median_fail <- !s$median_pass
    s$q1_pass <- within_band(s$sample_q1, b_q1)
    s$q1_fail <- !s$q1_pass
    s$q3_pass <- within_band(s$sample_q3, b_q3)
    s$q3_fail <- !s$q3_pass
    # IQR is a single metric: BOTH tails must be within their own 3-SD bands.
    s$iqr_pass <- s$q1_pass & s$q3_pass
    s$iqr_fail <- !s$iqr_pass
    s$any_fail <- s$median_fail | s$iqr_fail

    s$median_excess <- band_excess(s$sample_median, b_med)
    s$q1_excess <- band_excess(s$sample_q1, b_q1)
    s$q3_excess <- band_excess(s$sample_q3, b_q3)
    s$iqr_excess <- s$q1_excess + s$q3_excess
    s$severity <- s$median_excess + s$q1_excess + s$q3_excess
    s
  }

  compute_stats <- function(dat) {
    split_vals <- split(as.numeric(dat[[value_col]]), as.character(dat[[sample_col]]))
    sample_ids <- names(split_vals)
    sample_median <- vapply(split_vals, median, numeric(1), na.rm = TRUE)
    sample_q1 <- vapply(split_vals, function(x) {
      as.numeric(stats::quantile(x, probs = 0.25, na.rm = TRUE, names = FALSE))
    }, numeric(1))
    sample_q3 <- vapply(split_vals, function(x) {
      as.numeric(stats::quantile(x, probs = 0.75, na.rm = TRUE, names = FALSE))
    }, numeric(1))
    s <- data.frame(
      sample_id = sample_ids,
      sample_median = sample_median,
      sample_q1 = sample_q1,
      sample_q3 = sample_q3,
      sample_iqr = sample_q3 - sample_q1,
      stringsAsFactors = FALSE
    )
    update_flags(s)
  }

  gate_status <- function(s) {
    n <- nrow(s)
    if (n == 0) {
      return(list(n = 0, n_pass_median = 0, pct_pass_median = 0, median_gate_pass = FALSE,
                  n_pass_iqr = 0, pct_pass_iqr = 0, iqr_gate_pass = FALSE,
                  dataset_qc_pass = FALSE))
    }
    n_med <- sum(s$median_pass, na.rm = TRUE)
    n_iqr <- sum(s$iqr_pass, na.rm = TRUE)
    pct_med <- 100 * n_med / n
    pct_iqr <- 100 * n_iqr / n
    med_ok <- (n_med / n) > min_pass_fraction
    iqr_ok <- (n_iqr / n) > min_pass_fraction
    list(n = n, n_pass_median = n_med, pct_pass_median = pct_med,
         median_gate_pass = med_ok, n_pass_iqr = n_iqr, pct_pass_iqr = pct_iqr,
         iqr_gate_pass = iqr_ok, dataset_qc_pass = med_ok && iqr_ok)
  }

  median_ok <- function(s) nrow(s) > 0 && mean(s$median_pass) > min_pass_fraction
  iqr_ok <- function(s) nrow(s) > 0 && mean(s$iqr_pass) > min_pass_fraction
  both_ok <- function(s) median_ok(s) && iqr_ok(s)

  # Simulate removing the worst offenders until each gate clears the threshold.
  recommend_removals <- function(s) {
    remove_median <- character(0)
    cur <- update_flags(s)
    while (nrow(cur) > 0 && !median_ok(cur)) {
      cand <- cur[cur$median_fail, , drop = FALSE]
      if (nrow(cand) == 0) break
      cand <- cand[order(-cand$median_excess, cand$sample_id), , drop = FALSE]
      worst <- as.character(cand$sample_id[1])
      remove_median <- c(remove_median, worst)
      cur <- update_flags(cur[cur$sample_id != worst, , drop = FALSE])
    }

    remove_iqr <- character(0)
    cur <- update_flags(s)
    while (nrow(cur) > 0 && !iqr_ok(cur)) {
      cand <- cur[cur$iqr_fail, , drop = FALSE]
      if (nrow(cand) == 0) break
      cand <- cand[order(-cand$iqr_excess, cand$sample_id), , drop = FALSE]
      worst <- as.character(cand$sample_id[1])
      remove_iqr <- c(remove_iqr, worst)
      cur <- update_flags(cur[cur$sample_id != worst, , drop = FALSE])
    }

    remove_combined <- character(0)
    cur <- update_flags(s)
    while (nrow(cur) > 0 && !both_ok(cur)) {
      cand <- cur[cur$median_fail | cur$iqr_fail, , drop = FALSE]
      if (nrow(cand) == 0) break
      cand <- cand[order(-cand$severity, cand$sample_id), , drop = FALSE]
      worst <- as.character(cand$sample_id[1])
      remove_combined <- c(remove_combined, worst)
      cur <- update_flags(cur[cur$sample_id != worst, , drop = FALSE])
    }

    rec <- s[, c("sample_id", "sample_median", "sample_q1", "sample_q3", "sample_iqr",
                 "median_z", "q1_z", "q3_z", "iqr_z", "median_fail", "q1_fail",
                 "q3_fail", "iqr_fail", "any_fail", "median_excess", "q1_excess",
                 "q3_excess", "iqr_excess", "severity"), drop = FALSE]
    rec$remove_for_median <- rec$sample_id %in% remove_median
    rec$remove_for_iqr <- rec$sample_id %in% remove_iqr
    rec$remove_for_both_gates <- rec$sample_id %in% remove_combined
    rec <- rec[order(-rec$severity, rec$sample_id), , drop = FALSE]
    rec$worst_rank <- seq_len(nrow(rec))
    rownames(rec) <- NULL

    list(table = rec,
         n_median = length(remove_median),
         n_iqr = length(remove_iqr),
         n_combined = length(remove_combined),
         ids_median = remove_median,
         ids_iqr = remove_iqr,
         ids_combined = remove_combined)
  }

  dat <- df[
    !is.na(df[[assay_type_col]]) &
      df[[assay_type_col]] == assay_keep &
      !is.na(df[[sample_col]]) &
      !is.na(df[[value_col]]),
    c(sample_col, value_col)
  ]
  if (nrow(dat) == 0) {
    stop("No non-missing assay data available after filtering")
  }
  dat[[sample_col]] <- as.character(dat[[sample_col]])
  all_sample_ids <- unique(dat[[sample_col]])

  removed_samples <- character(0)
  iter <- 0
  sample_stats <- compute_stats(dat)

  # Legacy explicit pruning remains opt-in only; Main.R uses max_prune = 0.
  while (iter < max_prune && any(sample_stats$any_fail) && nrow(sample_stats) > 1) {
    iter <- iter + 1
    worst_idx <- order(-sample_stats$severity, sample_stats$sample_id)[1]
    removed <- as.character(sample_stats$sample_id[worst_idx])
    removed_samples <- c(removed_samples, removed)
    dat <- dat[dat[[sample_col]] != removed, , drop = FALSE]
    sample_stats <- compute_stats(dat)
  }

  total_samples <- nrow(sample_stats)
  n_fail_any <- sum(sample_stats$any_fail, na.rm = TRUE)
  pct_fail_any <- if (total_samples > 0) 100 * n_fail_any / total_samples else 0
  n_pass <- sum(!sample_stats$any_fail, na.rm = TRUE)
  pct_pass <- if (total_samples > 0) 100 * n_pass / total_samples else 0

  status <- gate_status(sample_stats)
  recs <- recommend_removals(sample_stats)

  summary_df <- data.frame(
    total_samples = total_samples,
    n_fail_median = sum(sample_stats$median_fail, na.rm = TRUE),
    pct_fail_median = if (total_samples > 0) 100 * sum(sample_stats$median_fail, na.rm = TRUE) / total_samples else 0,
    n_fail_iqr = sum(sample_stats$iqr_fail, na.rm = TRUE),
    pct_fail_iqr = if (total_samples > 0) 100 * sum(sample_stats$iqr_fail, na.rm = TRUE) / total_samples else 0,
    n_fail_iqr_lower_q1 = sum(sample_stats$q1_fail, na.rm = TRUE),
    pct_fail_iqr_lower_q1 = if (total_samples > 0) 100 * sum(sample_stats$q1_fail, na.rm = TRUE) / total_samples else 0,
    n_fail_iqr_upper_q3 = sum(sample_stats$q3_fail, na.rm = TRUE),
    pct_fail_iqr_upper_q3 = if (total_samples > 0) 100 * sum(sample_stats$q3_fail, na.rm = TRUE) / total_samples else 0,
    n_fail_any = n_fail_any,
    pct_fail_any = pct_fail_any,
    n_pass = n_pass,
    pct_pass = pct_pass,
    n_pass_median = status$n_pass_median,
    pct_pass_median = status$pct_pass_median,
    n_pass_iqr = status$n_pass_iqr,
    pct_pass_iqr = status$pct_pass_iqr,
    median_gate_pass = status$median_gate_pass,
    iqr_gate_pass = status$iqr_gate_pass,
    dataset_qc_pass = status$dataset_qc_pass,
    min_pass_fraction = min_pass_fraction,
    cutoff = cutoff,
    n_removed = length(removed_samples),
    n_to_remove_median = recs$n_median,
    n_to_remove_iqr = recs$n_iqr,
    n_to_remove_both_gates = recs$n_combined,
    stringsAsFactors = FALSE
  )

  dataset_qc <- list(
    cutoff = cutoff,
    min_pass_fraction = min_pass_fraction,
    n_samples = total_samples,
    n_pass_median = status$n_pass_median,
    pct_pass_median = status$pct_pass_median,
    median_gate_pass = status$median_gate_pass,
    n_pass_iqr = status$n_pass_iqr,
    pct_pass_iqr = status$pct_pass_iqr,
    iqr_gate_pass = status$iqr_gate_pass,
    dataset_qc_pass = status$dataset_qc_pass,
    n_to_remove_median = recs$n_median,
    n_to_remove_iqr = recs$n_iqr,
    n_to_remove_both_gates = recs$n_combined,
    failed_metrics = c(
      if (!status$median_gate_pass) "median",
      if (!status$iqr_gate_pass) "iqr"
    )
  )

  passed_samples <- sample_stats$sample_id[!sample_stats$any_fail]
  failed_samples <- sample_stats$sample_id[sample_stats$any_fail]
  analysis_samples <- unique(as.character(dat[[sample_col]]))

  out_per_sample <- data.frame(
    sample_id = sample_stats$sample_id,
    sample_median = sample_stats$sample_median,
    sample_q1 = sample_stats$sample_q1,
    sample_q3 = sample_stats$sample_q3,
    sample_iqr = sample_stats$sample_iqr,
    global_median = sample_stats$global_median,
    global_iqr = sample_stats$global_iqr,
    global_q1 = sample_stats$global_q1,
    global_q3 = sample_stats$global_q3,
    median_z = sample_stats$median_z,
    iqr_z = sample_stats$iqr_z,
    q1_z = sample_stats$q1_z,
    q3_z = sample_stats$q3_z,
    median_low = sample_stats$median_low,
    median_high = sample_stats$median_high,
    q1_low = sample_stats$q1_low,
    q1_high = sample_stats$q1_high,
    q3_low = sample_stats$q3_low,
    q3_high = sample_stats$q3_high,
    median_pass = sample_stats$median_pass,
    median_fail = sample_stats$median_fail,
    q1_pass = sample_stats$q1_pass,
    q1_fail = sample_stats$q1_fail,
    q3_pass = sample_stats$q3_pass,
    q3_fail = sample_stats$q3_fail,
    iqr_pass = sample_stats$iqr_pass,
    iqr_fail = sample_stats$iqr_fail,
    any_fail = sample_stats$any_fail,
    median_excess = sample_stats$median_excess,
    q1_excess = sample_stats$q1_excess,
    q3_excess = sample_stats$q3_excess,
    iqr_excess = sample_stats$iqr_excess,
    severity = sample_stats$severity,
    stringsAsFactors = FALSE
  )

  # Masked IDs in saved outputs; real IDs stay in returned diagnostic objects
  # and console warnings so the user can act on them.
  id_map <- setNames(paste0("Sample_", seq_along(all_sample_ids)), all_sample_ids)
  if (mask_sample_ids) {
    out_per_sample$sample_id <- unname(id_map[out_per_sample$sample_id])
  }

  summary_file <- NULL
  if (!is.null(output_dir) && nzchar(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    summary_file <- file.path(output_dir, summary_filename)
    write.csv(summary_df, summary_file, row.names = FALSE)
  }

  if (length(removed_samples) > 0 && max_prune > 0) {
    message("\n=== Olink Sample QC: Samples Removed ===")
    message("Number of samples removed: ", length(removed_samples))
    if (mask_sample_ids) {
      message("Sample IDs have been masked in saved outputs.")
    } else {
      message("Removed samples: ", paste(removed_samples, collapse = ", "))
    }
    message("\nSamples remaining: ", total_samples)
    message("To use only passing samples in subsequent steps, run:")
    message("  passed_sample_ids <- qc_result$passed_samples")
    message("==========================================\n")
  }

  list(
    summary = summary_df,
    per_sample = out_per_sample,
    passed_samples = passed_samples,
    failed_samples = failed_samples,
    analysis_samples = analysis_samples,
    removed_samples = removed_samples,
    dataset_qc = dataset_qc,
    failure_recommendations = recs$table,
    id_map = id_map,
    summary_file = summary_file
  )
}
