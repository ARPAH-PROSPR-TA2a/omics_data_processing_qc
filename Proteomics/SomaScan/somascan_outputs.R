# somascan_outputs.R - analysis-ready matrix, OrganAge inputs, private/share QC
# tables, and the subject-level sanitization guard.

# ---------------------------------------------------------------------------
# Matrix helpers
# ---------------------------------------------------------------------------
dedupe_matrix_by_name <- function(mat, names_vec, agg = c("mean", "first")) {
  agg <- match.arg(agg)
  names_vec <- as.character(names_vec)
  if (!anyDuplicated(names_vec)) {
    colnames(mat) <- names_vec
    return(mat)
  }
  u <- unique(names_vec)
  out <- matrix(NA_real_, nrow = nrow(mat), ncol = length(u),
                dimnames = list(rownames(mat), u))
  for (j in seq_along(u)) {
    cc <- which(names_vec == u[j])
    if (length(cc) == 1) {
      out[, j] <- mat[, cc]
    } else if (agg == "mean") {
      v <- rowMeans(mat[, cc, drop = FALSE], na.rm = TRUE)
      v[is.nan(v)] <- NA_real_
      out[, j] <- v
    } else {
      out[, j] <- mat[, cc[1]]
    }
  }
  out
}

# ---------------------------------------------------------------------------
# Analysis-ready: human proteins, log2, samples x SeqId
# ---------------------------------------------------------------------------
build_analysis_ready <- function(dat, ai, config) {
  sid <- config$sample_id_col
  hp <- ai[ai$Organism == "Human" & ai$Type == "Protein", , drop = FALSE]
  hp <- hp[hp$AptName %in% names(dat), , drop = FALSE]
  if (nrow(hp) == 0) stop("No human protein analytes found in the ADAT.")

  idx <- sample_rows(dat, config)
  if (length(idx) == 0) stop("No Sample rows available for the analysis-ready matrix.")

  X <- as.matrix(dat[idx, hp$AptName, drop = FALSE])
  storage.mode(X) <- "double"

  n_nonpositive <- sum(is.finite(X) & X <= 0)
  X[!is.finite(X)] <- NA_real_
  X[X <= 0] <- NA_real_

  L <- log2(X)
  L <- dedupe_matrix_by_name(L, hp$SeqId, agg = "mean")

  out <- data.frame(
    SampleId = as.character(dat[[sid]][idx]),
    L,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  list(
    matrix = out,
    seqids = colnames(L),
    n_samples = nrow(out),
    n_proteins = ncol(L),
    n_nonpositive = n_nonpositive,
    human_info = hp
  )
}

# ---------------------------------------------------------------------------
# OrganAge inputs: all analytes, raw RFU, phenotype-complete samples
# ---------------------------------------------------------------------------
build_organage_inputs <- function(dat, ai, config) {
  sid <- config$sample_id_col
  idx <- sample_rows(dat, config)
  idx <- idx[!is.na(dat$Age[idx]) & !is.na(dat$Sex_F[idx])]
  if (length(idx) == 0) {
    stop("No samples have both Age and Sex_F; OrganAge cannot run.\n",
         "Set config$organage$run_organage = FALSE to run QC + analysis-ready outputs without OrganAge.")
  }

  seq_cols <- grep("^seq\\.", names(dat), value = TRUE)
  if (length(seq_cols) == 0) stop("No analyte columns (seq.*) found.")

  map <- stats::setNames(as.character(ai$SeqId), as.character(ai$AptName))
  seqids <- unname(map[seq_cols])
  # Fallback for any column absent from analyte metadata.
  no_map <- is.na(seqids) | !nzchar(seqids)
  if (any(no_map)) {
    seqids[no_map] <- sub("\\.", "-", sub("^seq\\.", "", seq_cols[no_map]))
  }

  X <- as.matrix(dat[idx, seq_cols, drop = FALSE])
  storage.mode(X) <- "double"
  # as.matrix() keeps data-frame row names; make the sample IDs explicit so the
  # imputation details carry the same SampleId as the rest of the pipeline.
  rownames(X) <- as.character(dat[[sid]][idx])

  # OrganAge needs complete raw RFU. Rescue non-finite / non-positive cells with
  # the same KNN method used for the analysis-ready matrix, then drop only the
  # analytes that have no observed value at all (they cannot be imputed).
  oimp <- impute_organage_rfu_matrix(
    X, seqids = seqids, apt_names = seq_cols,
    k = 10, scale = TRUE, weighted = TRUE
  )
  dropped <- oimp$dropped_seqids
  X <- oimp$data
  seqids <- oimp$seqids
  if (ncol(X) == 0) stop("All analyte columns are incomplete; OrganAge cannot run.")

  X <- dedupe_matrix_by_name(X, seqids, agg = "mean")
  seqids <- colnames(X)

  proteins <- data.frame(
    SampleId = as.character(dat[[sid]][idx]),
    X,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  metadata <- data.frame(
    SampleId = as.character(dat[[sid]][idx]),
    Age = as.numeric(dat$Age[idx]),
    Sex_F = as.integer(dat$Sex_F[idx]),
    stringsAsFactors = FALSE
  )

  list(
    metadata = metadata,
    proteins = proteins,
    n_samples = nrow(metadata),
    n_proteins = ncol(X),
    dropped_analytes = dropped,
    imputation = oimp,
    n_nonpositive = oimp$n_nonpositive
  )
}

# ---------------------------------------------------------------------------
# Sanitization
# ---------------------------------------------------------------------------
forbidden_subject_columns <- function(config) {
  ph <- config$phenotype %||% list()
  cols <- c("SubjectID", "SubjectId", "subject_id", "Subject", "TimePoint", "Timepoint")
  extra <- c(ph$replicate_subject_col, ph$replicate_time_col)
  extra <- extra[!is.na(extra) & nzchar(as.character(extra))]
  unique(c(cols, as.character(extra)))
}

# Catch subject-like names even when they are not exactly one of the known
# spellings (e.g. ParticipantID, Donor_Id, patient id). Sample-level columns
# such as SampleId are deliberately not matched.
subject_like_cols <- function(cols) {
  cols <- as.character(cols)
  pat <- "(^|[ _.-])(subject|participant|donor|patient)([ _.-]?id)?($|[ _.-])"
  cols[grepl(pat, cols, ignore.case = TRUE)]
}

assert_share_safe <- function(df, config, label = "table") {
  forbidden <- unique(c(forbidden_subject_columns(config),
                        subject_like_cols(names(df))))
  hit <- intersect(names(df), forbidden)
  if (length(hit) > 0) {
    stop("Refusing to write shareable ", label,
         ": subject-level column(s) present: ", paste(hit, collapse = ", "))
  }
  invisible(TRUE)
}

drop_subject_columns <- function(df, config) {
  drop <- unique(c(forbidden_subject_columns(config),
                   subject_like_cols(names(df))))
  df[, setdiff(names(df), drop), drop = FALSE]
}

mask_pipe_ids <- function(x, id_map) {
  vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s)) return(NA_character_)
    paste(mask_values(strsplit(s, "|", fixed = TRUE)[[1]], id_map), collapse = "|")
  }, character(1))
}

# ---------------------------------------------------------------------------
# Private QC details (real identifiers allowed)
# ---------------------------------------------------------------------------
write_private_qc <- function(qc, config, paths, id_map) {
  out <- list()

  if (!is.null(qc$lod)) {
    p <- file.path(paths$private_qc, "lod_per_sample.csv")
    write_csv_safe(qc$lod$per_sample, p); out <- c(out, p)
  }
  if (!is.null(qc$norm)) {
    p <- file.path(paths$private_qc, "norm_per_sample.csv")
    write_csv_safe(qc$norm$per_sample, p); out <- c(out, p)
  }
  if (!is.null(qc$techrep)) {
    p <- file.path(paths$private_qc, "techrep_pairs.csv")
    write_csv_safe(qc$techrep$results, p); out <- c(out, p)
    p <- file.path(paths$private_qc, "techrep_groups.csv")
    write_csv_safe(qc$techrep$groups, p); out <- c(out, p)
  }
  if (!is.null(qc$pca)) {
    p <- file.path(paths$private_qc, "pca_scores.csv")
    write_csv_safe(qc$pca$scores, p); out <- c(out, p)
  }

  # ID map lives only in private.
  if (!is.null(id_map)) {
    p <- file.path(paths$private_qc, "sample_id_map.csv")
    write_csv_safe(
      data.frame(SampleId = names(id_map), MaskedSampleId = unname(id_map),
                 stringsAsFactors = FALSE),
      p
    )
    out <- c(out, p)
  }

  invisible(out)
}

# ---------------------------------------------------------------------------
# Shareable QC tables (masked; no subject-level columns)
# ---------------------------------------------------------------------------
write_share_qc <- function(qc, dat, config, paths, id_map, ai = NULL) {
  out <- list()

  # Gate summary
  p <- file.path(paths$share_qc_core, "qc_gate_summary.csv")
  write_csv_safe(qc$gate_table, p); out <- c(out, p)

  # LOD
  if (!is.null(qc$lod)) {
    lod_summary <- data.frame(
      pct_samples_with_ge80pct_proteins = qc$lod$pct_samples_with_ge80pct_proteins,
      target_sample_prop = qc$lod$target_sample_prop,
      target_protein_prop = qc$lod$target_protein_prop,
      snr_thresh = qc$lod$snr_thresh,
      n_samples_initial = qc$lod$n_samples_initial,
      n_samples_final = qc$lod$n_samples_final,
      n_pruned = qc$lod$n_pruned,
      stringsAsFactors = FALSE
    )
    p <- file.path(paths$share_qc_core, "lod_summary.csv")
    write_csv_safe(lod_summary, p); out <- c(out, p)

    # LOD per analyte (share-safe: analyte IDs + LOD only, no sample data).
    lod_vec <- qc$lod$lod_per_analyte
    if (!is.null(lod_vec) && length(lod_vec) > 0 && !is.null(names(lod_vec))) {
      apt <- names(lod_vec)
      lod_df <- data.frame(
        SeqId = sub("^seq\\.", "", apt),
        AptName = apt,
        LOD = as.numeric(lod_vec),
        stringsAsFactors = FALSE
      )
      if (!is.null(ai) && all(c("SeqId", "AptName") %in% names(ai))) {
        m <- match(lod_df$SeqId, as.character(ai$SeqId))
        lod_df$AptName <- ifelse(is.na(m), lod_df$AptName,
                                 as.character(ai$AptName)[m])
      }
      lod_df <- lod_df[order(suppressWarnings(as.numeric(lod_df$SeqId)),
                             lod_df$SeqId, na.last = TRUE), , drop = FALSE]
      assert_share_safe(lod_df, config, "LOD per-analyte table")
      p <- file.path(paths$share_qc_core, "lod_per_analyte.csv")
      write_csv_safe(lod_df, p); out <- c(out, p)
      p <- file.path(paths$share_qc_core, "lod_per_analyte.rds")
      saveRDS(lod_df, p); out <- c(out, p)
    }

    ps <- qc$lod$per_sample
    ps$SampleId <- mask_values(ps$SampleId, id_map)
    assert_share_safe(ps, config, "LOD per-sample table")
    p <- file.path(paths$share_qc_core, "lod_per_sample_masked.csv")
    write_csv_safe(ps, p); out <- c(out, p)
  }

  # Normalization
  if (!is.null(qc$norm)) {
    norm_summary <- data.frame(
      n_samples = qc$norm$n_samples,
      pass_NormScale_20 = qc$norm$pass_counts$NormScale_20,
      pass_NormScale_0_5 = qc$norm$pass_counts$NormScale_0_5,
      pass_NormScale_0_005 = qc$norm$pass_counts$NormScale_0_005,
      pass_all_dilutions = qc$norm$pass_counts$all_dilutions,
      fail_NormScale_20 = qc$norm$fail_counts$NormScale_20,
      fail_NormScale_0_5 = qc$norm$fail_counts$NormScale_0_5,
      fail_NormScale_0_005 = qc$norm$fail_counts$NormScale_0_005,
      fail_any_dilution = qc$norm$fail_counts$any_dilution,
      stringsAsFactors = FALSE
    )
    p <- file.path(paths$share_qc_core, "norm_summary.csv")
    write_csv_safe(norm_summary, p); out <- c(out, p)

    ps <- qc$norm$per_sample
    ps$SampleId <- mask_values(ps$SampleId, id_map)
    assert_share_safe(ps, config, "normalization per-sample table")
    p <- file.path(paths$share_qc_core, "norm_per_sample_masked.csv")
    write_csv_safe(ps, p); out <- c(out, p)
  }

  # Technical replicates
  if (!is.null(qc$techrep)) {
    m <- qc$rep_metrics
    rep_summary <- data.frame(
      status = qc$techrep_status,
      n_replicate_groups = m$n_groups,
      n_replicate_pairs = m$n_pairs,
      min_r = m$min_r,
      median_r = m$median_r,
      mean_r = m$mean_r,
      pairs_pass_prop = m$pairs_pass_prop,
      all_pairs_pass = m$all_pairs_pass,
      threshold_r = QC_TECHREP_MIN_R,
      stringsAsFactors = FALSE
    )
    p <- file.path(paths$share_qc_core, "techrep_summary.csv")
    write_csv_safe(rep_summary, p); out <- c(out, p)

    res <- qc$techrep$results
    if (nrow(res) > 0) {
      res$Sample_i <- mask_values(res$Sample_i, id_map)
      res$Sample_j <- mask_values(res$Sample_j, id_map)
      res <- drop_subject_columns(res, config)
      assert_share_safe(res, config, "tech-replicate pair table")
      p <- file.path(paths$share_qc_core, "techrep_pairs_masked.csv")
      write_csv_safe(res, p); out <- c(out, p)
    }

    grp <- qc$techrep$groups
    if (nrow(grp) > 0) {
      grp$SampleIds <- mask_pipe_ids(grp$SampleIds, id_map)
      grp <- drop_subject_columns(grp, config)
      assert_share_safe(grp, config, "tech-replicate group table")
      p <- file.path(paths$share_qc_core, "techrep_groups_masked.csv")
      write_csv_safe(grp, p); out <- c(out, p)
    }
  }

  # PCA
  if (!is.null(qc$pca)) {
    ve <- qc$pca$variance_explained
    n_show <- min(length(ve), as.integer(config$pca$n_pcs %||% 5))
    ve_df <- data.frame(
      PC = paste0("PC", seq_along(ve)),
      variance_explained = ve,
      cumulative_variance_explained = cumsum(ve),
      stringsAsFactors = FALSE
    )
    ve_df <- utils::head(ve_df, n_show)
    p <- file.path(paths$share_qc_core, "pca_variance_explained.csv")
    write_csv_safe(ve_df, p); out <- c(out, p)

    sc <- qc$pca$scores
    if ("SampleId" %in% names(sc)) sc$SampleId <- mask_values(sc$SampleId, id_map)
    sc <- drop_subject_columns(sc, config)
    assert_share_safe(sc, config, "PCA score table")
    p <- file.path(paths$share_qc_core, "pca_scores_masked.csv")
    write_csv_safe(sc, p); out <- c(out, p)
  }

  invisible(out)
}

# ---------------------------------------------------------------------------
# Write private analysis-ready + OrganAge inputs
# ---------------------------------------------------------------------------
write_analysis_ready <- function(ar, annot, dat, config, paths) {
  out <- list()
  study <- paths$study_name

  p <- file.path(paths$private_analysis, paste0(study, "_human_log2_seqid.csv"))
  write_csv_safe(ar$matrix, p); out <- c(out, p)

  # Optional non-imputed copy (private only).
  if (isTRUE(config$write_raw_analysis_ready) && !is.null(ar$raw_matrix)) {
    p <- file.path(paths$private_analysis, paste0(study, "_human_log2_seqid_raw.csv"))
    write_csv_safe(ar$raw_matrix, p); out <- c(out, p)
  }

  a <- annotation_for_seqids(annot, ar$seqids)
  p <- file.path(paths$private_analysis, paste0(study, "_human_log2_seqid_annotation.csv"))
  write_csv_safe(a, p); out <- c(out, p)

  idx <- sample_rows(dat, config)
  sid <- config$sample_id_col
  tech_cols <- intersect(
    c("PlateId", "SlideId", "PlatePosition", "Subarray", "ScannerID",
      "SampleGroup", "SampleType", "SubjectID", "TimePoint"),
    names(dat)
  )
  md <- data.frame(
    SampleId = as.character(dat[[sid]][idx]),
    Age = dat$Age[idx],
    Sex_F = dat$Sex_F[idx],
    dat[idx, tech_cols, drop = FALSE],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  p <- file.path(paths$private_analysis, paste0(study, "_sample_metadata.csv"))
  write_csv_safe(md, p); out <- c(out, p)

  invisible(out)
}

write_organage_inputs <- function(oi, paths) {
  out <- list()
  study <- paths$study_name
  p <- file.path(paths$private_organage_inputs, paste0(study, "_organage_metadata.csv"))
  write_csv_safe(oi$metadata, p); out <- c(out, p)
  p <- file.path(paths$private_organage_inputs, paste0(study, "_organage_proteins_rfu.csv"))
  write_csv_safe(oi$proteins, p); out <- c(out, p)
  invisible(out)
}

# OrganAge RFU rescue summary (shareable; per-cell details are private).
write_organage_imputation_outputs <- function(oi, config, paths) {
  study <- paths$study_name
  s <- oi$imputation$summary

  assert_share_safe(s, config, "OrganAge imputation summary")
  write_csv_safe(
    s,
    file.path(paths$share_imputation_info,
              paste0(study, "_organage_imputation_summary.csv"))
  )

  write_lines_safe(
    c(
      "SomaScan OrganAge input imputation (shareable; no sample IDs)",
      paste("method:", s$imputation_method),
      paste("k:", s$k),
      paste("scale:", s$scale),
      paste("weighted:", s$weighted),
      paste("n_proteins:", s$n_proteins),
      paste("n_proteins_kept:", s$n_proteins_kept),
      paste("n_proteins_dropped:", s$n_proteins_dropped),
      paste("n_samples:", s$n_samples),
      paste("n_nonpositive_cells:", s$n_nonpositive_cells),
      paste("n_nonfinite_cells:", s$n_nonfinite_cells),
      paste("n_missing_cells_before:", s$n_missing_cells_before),
      paste("n_imputed_cells:", s$n_imputed_cells),
      paste("n_knn_imputed_cells:", s$n_knn_imputed_cells),
      paste("n_fallback_imputed_cells:", s$n_fallback_imputed_cells),
      paste("n_samples_with_any_imputation:", s$n_samples_with_any_imputation),
      paste("pct_missing_cells_before:", s$pct_missing_cells_before),
      paste("pct_missing_cells_after:", s$pct_missing_cells_after),
      paste("n_remaining_na:", s$n_remaining_na)
    ),
    file.path(paths$share_imputation_info,
              paste0(study, "_organage_imputation_report.txt"))
  )

  if (nrow(oi$imputation$dropped) > 0) {
    assert_share_safe(oi$imputation$dropped, config, "OrganAge dropped analytes")
    write_csv_safe(
      oi$imputation$dropped,
      file.path(paths$share_imputation_info,
                paste0(study, "_organage_dropped_analytes.csv"))
    )
  }

  # Per-cell details contain SampleIds: private only.
  write_csv_safe(
    oi$imputation$details,
    file.path(paths$private_imputation_details,
              paste0(study, "_organage_imputation_details.csv"))
  )
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# KNN imputation outputs
# ---------------------------------------------------------------------------
write_imputation_outputs <- function(imp, config, paths) {
  study <- paths$study_name

  assert_share_safe(imp$summary, config, "imputation summary")
  write_csv_safe(
    imp$summary,
    file.path(paths$share_imputation_info, paste0(study, "_imputation_summary.csv"))
  )

  assert_share_safe(imp$protein_report, config, "imputed protein report")
  write_csv_safe(
    imp$protein_report,
    file.path(paths$share_imputation_info, paste0(study, "_imputed_proteins.csv"))
  )

  s <- imp$summary
  write_lines_safe(
    c(
      "SomaScan analysis-ready matrix imputation (shareable; no sample IDs)",
      paste("method:", s$imputation_method),
      paste("k:", s$k),
      paste("scale:", s$scale),
      paste("weighted:", s$weighted),
      paste("n_proteins:", s$n_proteins),
      paste("n_samples:", s$n_samples),
      paste("n_missing_cells_before:", s$n_missing_cells_before),
      paste("n_imputed_cells:", s$n_imputed_cells),
      paste("n_proteins_imputed:", s$n_proteins_imputed),
      paste("n_samples_needing_imputation:", s$n_samples_needing_imputation),
      paste("pct_missing_before:", s$pct_missing_before),
      paste("pct_missing_after:", s$pct_missing_after),
      paste("n_remaining_na:", s$n_remaining_na)
    ),
    file.path(paths$share_imputation_info, paste0(study, "_imputation_report.txt"))
  )

  # Per-cell details contain SampleIds: private only.
  write_csv_safe(
    imp$details,
    file.path(paths$private_imputation_details, paste0(study, "_imputation_details.csv"))
  )
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Tanaka clock outputs
# ---------------------------------------------------------------------------
write_tanaka_outputs <- function(tk, config, paths, id_map) {
  study <- paths$study_name

  # Private: per-sample scores + model coverage.
  write_csv_safe(
    tk$scores,
    file.path(paths$private_tanaka, paste0(study, "_tanaka_76protein_scores.csv"))
  )
  write_csv_safe(
    tk$coverage,
    file.path(paths$private_tanaka, paste0(study, "_tanaka_76protein_coverage.csv"))
  )
  if (nrow(tk$imputation_details) > 0) {
    write_csv_safe(
      tk$imputation_details,
      file.path(paths$private_tanaka, paste0(study, "_tanaka_imputation_details.csv"))
    )
  }

  # Share: aggregate summary, coverage summary, and masked per-sample scores.
  assert_share_safe(tk$summary, config, "Tanaka summary")
  write_csv_safe(
    tk$summary,
    file.path(paths$share_tanaka, paste0(study, "_tanaka_summary.csv"))
  )
  assert_share_safe(tk$imputation_summary, config, "Tanaka imputation summary")
  write_csv_safe(
    tk$imputation_summary,
    file.path(paths$share_tanaka, paste0(study, "_tanaka_imputation_summary.csv"))
  )

  ms <- tk$scores
  ms$SampleId <- mask_values(ms$SampleId, id_map)
  assert_share_safe(ms, config, "Tanaka per-sample scores")
  write_csv_safe(
    ms,
    file.path(paths$share_tanaka, paste0(study, "_tanaka_scores_masked.csv"))
  )
  invisible(TRUE)
}
