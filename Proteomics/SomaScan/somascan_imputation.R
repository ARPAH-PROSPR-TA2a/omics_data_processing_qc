# somascan_imputation.R - KNN imputation for the SomaScan analysis-ready matrix
# and the Tanaka clock input.
#
# The two low-level helpers (`zscore_matrix`, `knn_impute_matrix`) mirror
# Olink/Code/pipeline/clock_preprocess.R exactly: k nearest neighbor samples,
# columns z-scored for distance, inverse-distance-weighted mean over features
# observed in both samples.
#
# Fill policy (same as the Olink pipeline):
#   * partial missing values      -> KNN
#   * required protein absent     -> 0 on the score scale (neutral: 0 * weight)
#   * anything KNN cannot fill    -> protein median, then cohort median, then 0

# ---------------------------------------------------------------------------
# Low-level helpers (mirrored from Olink/Code/pipeline/clock_preprocess.R)
# ---------------------------------------------------------------------------
zscore_matrix <- function(mat) {
  x <- as.matrix(mat)
  storage.mode(x) <- "double"
  mu <- colMeans(x, na.rm = TRUE)
  sdx <- apply(x, 2, stats::sd, na.rm = TRUE)
  sdx[!is.finite(sdx) | sdx == 0] <- NA_real_
  out <- sweep(x, 2, mu, "-")
  out <- sweep(out, 2, sdx, "/")
  if (!is.null(colnames(x))) colnames(out) <- colnames(x)
  if (!is.null(rownames(x))) rownames(out) <- rownames(x)
  out
}

knn_impute_matrix <- function(mat, k = 10, scale = TRUE, weighted = TRUE) {
  x <- as.matrix(mat)
  storage.mode(x) <- "double"
  n <- nrow(x)
  p <- ncol(x)
  if (n == 0 || p == 0) return(list(data = x, info = list(imputed = 0)))

  xd <- if (isTRUE(scale)) zscore_matrix(x) else x

  imputed_count <- 0
  out <- x

  for (i in seq_len(n)) {
    miss <- which(is.na(x[i, ]))
    if (length(miss) == 0) next

    dists <- rep(Inf, n)
    for (j in seq_len(n)) {
      if (j == i) next
      common <- !is.na(xd[i, ]) & !is.na(xd[j, ])
      if (!any(common)) next
      diff <- xd[i, common] - xd[j, common]
      dists[j] <- sqrt(mean(diff * diff))
    }

    ord <- order(dists, na.last = NA)
    ord <- ord[is.finite(dists[ord])]
    if (length(ord) == 0) next

    for (m in miss) {
      nb <- ord[!is.na(x[ord, m])]
      if (length(nb) == 0) next
      nb <- head(nb, k)
      vals <- x[nb, m]
      ds <- dists[nb]
      if (isTRUE(weighted)) {
        if (any(ds == 0, na.rm = TRUE)) {
          vals0 <- vals[ds == 0]
          out[i, m] <- mean(vals0, na.rm = TRUE)
        } else {
          w <- 1 / ds
          w[!is.finite(w)] <- 0
          if (sum(w) <= 0) out[i, m] <- mean(vals, na.rm = TRUE)
          else out[i, m] <- sum(w * vals) / sum(w)
        }
      } else {
        out[i, m] <- mean(vals, na.rm = TRUE)
      }
      imputed_count <- imputed_count + 1
    }
  }

  info <- list(
    imputed_values = imputed_count,
    remaining_na = sum(is.na(out)),
    k = k,
    scale = scale,
    weighted = weighted
  )
  if (!is.null(colnames(x))) colnames(out) <- colnames(x)
  if (!is.null(rownames(x))) rownames(out) <- rownames(x)
  list(data = out, info = info)
}

# ---------------------------------------------------------------------------
# Analysis-ready matrix imputation (samples x SeqId data.frame)
# ---------------------------------------------------------------------------
# `ar_matrix` is the data.frame returned by build_analysis_ready(): first column
# SampleId, remaining columns SeqId. Returns both the imputed and raw data
# frames so the orchestrator can optionally write a non-imputed copy.
impute_analysis_ready_matrix <- function(ar_matrix, seqids, k = 10,
                                         scale = TRUE, weighted = TRUE) {
  sid <- as.character(ar_matrix[[1]])
  x <- as.matrix(ar_matrix[, seqids, drop = FALSE])
  storage.mode(x) <- "double"
  x[!is.finite(x)] <- NA_real_

  n_total <- length(x)
  miss_idx <- which(is.na(x), arr.ind = TRUE)
  n_missing_before <- nrow(miss_idx)
  details <- list()

  imp <- knn_impute_matrix(x, k = k, scale = scale, weighted = weighted)
  imputed <- imp$data
  dimnames(imputed) <- dimnames(x)

  if (n_missing_before > 0) {
    filled <- !is.na(imputed[miss_idx])
    if (any(filled)) {
      idx <- miss_idx[filled, , drop = FALSE]
      details[[length(details) + 1]] <- data.frame(
        SampleId = sid[idx[, 1]],
        SeqId = colnames(x)[idx[, 2]],
        fill_method = "knn",
        n_neighbors = k,
        value_before = NA_real_,
        value_after = imputed[idx],
        stringsAsFactors = FALSE
      )
    }
  }

  # Last resort for values KNN cannot fill (e.g. a column that is all NA).
  cohort_median <- stats::median(as.numeric(x), na.rm = TRUE)
  if (!is.finite(cohort_median)) cohort_median <- 0
  rem_idx <- which(is.na(imputed), arr.ind = TRUE)
  if (nrow(rem_idx) > 0) {
    for (p in unique(rem_idx[, 2])) {
      rows <- rem_idx[rem_idx[, 2] == p, , drop = FALSE]
      med <- stats::median(imputed[, p], na.rm = TRUE)
      method_p <- "protein_median_fallback"
      if (!is.finite(med)) {
        med <- cohort_median
        method_p <- "cohort_median_fallback"
      }
      imputed[rows] <- med
      details[[length(details) + 1]] <- data.frame(
        SampleId = sid[rows[, 1]],
        SeqId = colnames(x)[p],
        fill_method = method_p,
        n_neighbors = NA_integer_,
        value_before = NA_real_,
        value_after = med,
        stringsAsFactors = FALSE
      )
    }
  }

  empty_details <- data.frame(
    SampleId = character(), SeqId = character(), fill_method = character(),
    n_neighbors = integer(), value_before = numeric(), value_after = numeric(),
    stringsAsFactors = FALSE
  )
  details_df <- if (length(details) > 0) do.call(rbind, details) else empty_details
  details_df <- details_df[order(details_df$SeqId, details_df$SampleId), , drop = FALSE]
  rownames(details_df) <- NULL

  proteins_imputed <- sort(unique(details_df$SeqId))
  protein_report <- data.frame(
    SeqId = proteins_imputed,
    n_imputed_values = as.integer(vapply(
      proteins_imputed, function(p) sum(details_df$SeqId == p), integer(1)
    )),
    stringsAsFactors = FALSE
  )
  rownames(protein_report) <- NULL

  n_missing_after <- sum(is.na(imputed))
  summary_df <- data.frame(
    n_proteins = ncol(x),
    n_samples = nrow(x),
    n_missing_cells_before = n_missing_before,
    n_imputed_cells = nrow(details_df),
    n_proteins_imputed = length(proteins_imputed),
    n_samples_needing_imputation = length(unique(details_df$SampleId)),
    pct_missing_before = round(100 * n_missing_before / n_total, 4),
    pct_missing_after = round(100 * n_missing_after / n_total, 4),
    n_remaining_na = n_missing_after,
    imputation_method = "knn",
    k = k,
    scale = scale,
    weighted = weighted,
    imputed_proteins = paste(proteins_imputed, collapse = "|"),
    stringsAsFactors = FALSE
  )

  imputed_df <- data.frame(SampleId = sid, imputed,
                           check.names = FALSE, stringsAsFactors = FALSE)
  raw_df <- data.frame(SampleId = sid, x,
                       check.names = FALSE, stringsAsFactors = FALSE)

  list(matrix = imputed_df, raw = raw_df, imputed = imputed,
       summary = summary_df, protein_report = protein_report,
       details = details_df,
       n_missing_before = n_missing_before,
       n_missing_after = n_missing_after)
}

# ---------------------------------------------------------------------------
# OrganAge input imputation (samples x SeqId raw RFU matrix)
# ---------------------------------------------------------------------------
# OrganAge reads raw ANML-normalized RFU. A non-finite or non-positive value
# makes the analyte unusable (OrganAge's add_data() drops any row with an NA),
# so rescue those cells with the same KNN method used for the analysis-ready
# matrix:
#   * log2-transform, KNN (k, z-scaled, inverse-distance weighted)
#   * protein median -> cohort median as a last resort for anything KNN misses
#   * back-transform to RFU (2^)
# Analytes with no observed value at all cannot be imputed and are returned in
# `dropped` so the caller can exclude just those and report them.
impute_organage_rfu_matrix <- function(mat, seqids, apt_names = NULL, k = 10,
                                       scale = TRUE, weighted = TRUE) {
  x0 <- as.matrix(mat)
  storage.mode(x0) <- "double"
  if (missing(seqids) || length(seqids) != ncol(x0)) {
    stop("impute_organage_rfu_matrix: `seqids` must have one value per column.")
  }
  seqids <- as.character(seqids)
  n <- nrow(x0)
  sid <- rownames(x0)
  if (is.null(sid)) sid <- as.character(seq_len(n))
  if (is.null(apt_names)) apt_names <- seqids
  apt_names <- as.character(apt_names)
  if (length(apt_names) != ncol(x0)) {
    stop("impute_organage_rfu_matrix: `apt_names` must have one value per column.")
  }

  missing_raw <- !is.finite(x0) | (is.finite(x0) & x0 <= 0)
  n_missing_before <- sum(missing_raw)
  n_nonpositive <- sum(is.finite(x0) & x0 <= 0)
  n_nonfinite <- sum(!is.finite(x0))

  x <- x0
  x[!is.finite(x)] <- NA_real_
  x[x <= 0] <- NA_real_

  # A column with no observed values cannot be KNN-imputed; it is dropped.
  observed_per_col <- colSums(!is.na(x))
  dropped <- which(observed_per_col == 0)
  keep <- which(observed_per_col > 0)

  details <- list()
  imp_log <- log2(x)
  if (length(keep) > 0) {
    sub <- imp_log[, keep, drop = FALSE]
    miss <- which(is.na(sub), arr.ind = TRUE)
    if (nrow(miss) > 0) {
      ki <- knn_impute_matrix(sub, k = k, scale = scale, weighted = weighted)
      filled <- ki$data

      filled_idx <- which(is.na(sub) & !is.na(filled), arr.ind = TRUE)
      if (nrow(filled_idx) > 0) {
        details[[length(details) + 1]] <- data.frame(
          SampleId = sid[filled_idx[, 1]],
          SeqId = seqids[keep][filled_idx[, 2]],
          AptName = apt_names[keep][filled_idx[, 2]],
          fill_method = "knn",
          n_neighbors = as.integer(k),
          value_before = x0[cbind(filled_idx[, 1], keep[filled_idx[, 2]])],
          value_after = 2^filled[filled_idx],
          stringsAsFactors = FALSE
        )
      }
      sub <- filled

      # Last resort for cells KNN could not fill.
      rem <- which(is.na(sub), arr.ind = TRUE)
      if (nrow(rem) > 0) {
        cohort_log <- stats::median(sub, na.rm = TRUE)
        if (!is.finite(cohort_log)) cohort_log <- log2(1)
        for (p in unique(rem[, 2])) {
          rows <- rem[rem[, 2] == p, , drop = FALSE]
          med <- stats::median(sub[, p], na.rm = TRUE)
          method_p <- "protein_median_fallback"
          if (!is.finite(med)) {
            med <- cohort_log
            method_p <- "cohort_median_fallback"
          }
          sub[rows] <- med
          details[[length(details) + 1]] <- data.frame(
            SampleId = sid[rows[, 1]],
            SeqId = seqids[keep][p],
            AptName = apt_names[keep][p],
            fill_method = method_p,
            n_neighbors = NA_integer_,
            value_before = x0[cbind(rows[, 1], keep[p])],
            value_after = 2^med,
            stringsAsFactors = FALSE
          )
        }
      }
      imp_log[, keep] <- sub
    }
  }

  # Back to the RFU scale; drop entirely-missing analytes.
  rfu <- 2^imp_log
  dimnames(rfu) <- list(sid, seqids)
  # Preserve observed values exactly (avoid log2/2^ round-trip drift).
  observed <- !is.na(x)
  rfu[observed] <- x0[observed]
  out <- rfu[, keep, drop = FALSE]

  # Positive floor for any residual NA in kept columns (defensive: KNN plus the
  # fallbacks above normally leave none).
  if (ncol(out) > 0) {
    floor_rfu <- suppressWarnings(min(out[is.finite(out) & out > 0], na.rm = TRUE))
    if (!is.finite(floor_rfu)) floor_rfu <- 1
    floor_rfu <- floor_rfu / 2
    rem <- which(is.na(out), arr.ind = TRUE)
    if (nrow(rem) > 0) out[rem] <- floor_rfu
  }

  empty_details <- data.frame(
    SampleId = character(), SeqId = character(), AptName = character(),
    fill_method = character(), n_neighbors = integer(),
    value_before = numeric(), value_after = numeric(),
    stringsAsFactors = FALSE
  )
  details_df <- if (length(details) > 0) do.call(rbind, details) else empty_details
  details_df <- details_df[order(details_df$SeqId, details_df$SampleId), , drop = FALSE]
  rownames(details_df) <- NULL

  n_remaining_na <- sum(is.na(out))
  total_cells <- n * ncol(x0)
  summary_df <- data.frame(
    n_proteins = ncol(x0),
    n_proteins_kept = ncol(out),
    n_proteins_dropped = length(dropped),
    n_samples = n,
    n_nonpositive_cells = n_nonpositive,
    n_nonfinite_cells = n_nonfinite,
    n_missing_cells_before = n_missing_before,
    n_knn_imputed_cells = sum(details_df$fill_method == "knn"),
    n_fallback_imputed_cells = sum(details_df$fill_method != "knn"),
    n_imputed_cells = nrow(details_df),
    n_samples_with_any_imputation = length(unique(details_df$SampleId)),
    pct_missing_cells_before = if (total_cells > 0)
      round(100 * n_missing_before / total_cells, 4) else 0,
    pct_missing_cells_after = if (length(out) > 0)
      round(100 * n_remaining_na / length(out), 4) else 0,
    n_remaining_na = n_remaining_na,
    imputation_method = "knn",
    k = k,
    scale = scale,
    weighted = weighted,
    imputed_seqids = paste(sort(unique(details_df$SeqId)), collapse = "|"),
    dropped_seqids = paste(seqids[dropped], collapse = "|"),
    stringsAsFactors = FALSE
  )

  dropped_df <- data.frame(
    SeqId = seqids[dropped],
    AptName = apt_names[dropped],
    n_samples = rep(n, length(dropped)),
    n_missing = rep(n, length(dropped)),
    stringsAsFactors = FALSE
  )

  list(
    data = out,
    seqids = seqids[keep],
    apt_names = apt_names[keep],
    dropped = dropped_df,
    dropped_seqids = seqids[dropped],
    details = details_df,
    summary = summary_df,
    n_missing_before = n_missing_before,
    n_nonpositive = n_nonpositive,
    n_nonfinite = n_nonfinite
  )
}

# ---------------------------------------------------------------------------
# Clock-specific matrix preparation (Tanaka 76 proteins)
# ---------------------------------------------------------------------------
# `mat` is a samples x proteins numeric matrix; colnames are SeqIds. Required
# proteins absent from `mat` are filled with 0 (neutral on the log10 scale used
# by Tanaka). Partial missingness is KNN-imputed. Returns the aligned matrix,
# per-cell details, a coverage summary, and which terms were absent/partial.
prepare_tanaka_matrix <- function(mat, required, k = 10,
                                  scale = TRUE, weighted = TRUE) {
  required <- unique(as.character(required))
  x <- as.matrix(mat)
  storage.mode(x) <- "double"
  present <- required %in% colnames(x)

  out <- matrix(NA_real_, nrow = nrow(x), ncol = length(required),
                dimnames = list(rownames(x), required))
  for (i in seq_along(required)) {
    if (present[i]) out[, i] <- x[, required[i]]
  }

  missing_entirely <- required[!present]
  partial_missing <- character(0)
  if (any(present)) {
    cols_present <- which(present)
    has_na <- apply(out[, cols_present, drop = FALSE], 2, anyNA)
    partial_missing <- required[cols_present][has_na]
  }

  details <- list()
  add_details <- function(idx, status, method, filled, value_after = NA_real_) {
    if (is.null(idx) || length(idx) == 0) return(invisible(NULL))
    details[[length(details) + 1]] <<- data.frame(
      SampleId = rownames(x)[idx[, 1]],
      SeqId = colnames(out)[idx[, 2]],
      status = status,
      fill_method = method,
      filled = filled,
      value_before = NA_real_,
      value_after = value_after,
      stringsAsFactors = FALSE
    )
    invisible(NULL)
  }

  # Required but absent from the panel: 0 gives no weight to this protein.
  if (length(missing_entirely) > 0) {
    for (p in missing_entirely) {
      out[, p] <- 0
      idx <- cbind(seq_len(nrow(out)), match(p, colnames(out)))
      add_details(idx, "missing_entirely", "zero", TRUE, 0)
    }
  }

  # Partially missing proteins: KNN across samples.
  if (anyNA(out)) {
    imp <- knn_impute_matrix(out, k = k, scale = scale, weighted = weighted)
    idx <- which(is.na(out) & !is.na(imp$data), arr.ind = TRUE)
    add_details(idx, "partial_missing", "knn", TRUE, imp$data[idx])
    out <- imp$data
  }

  # Last resort.
  rem_idx <- which(is.na(out), arr.ind = TRUE)
  if (nrow(rem_idx) > 0) {
    for (p in unique(rem_idx[, 2])) {
      rows <- rem_idx[rem_idx[, 2] == p, , drop = FALSE]
      med <- stats::median(out[, p], na.rm = TRUE)
      if (!is.finite(med) && colnames(out)[p] %in% missing_entirely) next
      method_p <- "protein_median_fallback"
      if (!is.finite(med)) {
        med <- 0
        method_p <- "zero_fallback"
      }
      out[rows] <- med
      add_details(rows, "knn_unfilled_fallback", method_p, TRUE, med)
    }
  }

  empty_details <- data.frame(
    SampleId = character(), SeqId = character(), status = character(),
    fill_method = character(), filled = logical(),
    value_before = numeric(), value_after = numeric(),
    stringsAsFactors = FALSE
  )
  details_df <- if (length(details) > 0) do.call(rbind, details) else empty_details
  details_df <- details_df[order(details_df$SeqId, details_df$SampleId), , drop = FALSE]
  rownames(details_df) <- NULL

  n_filled <- sum(details_df$filled)
  summary_df <- data.frame(
    clock = "tanaka_76protein",
    n_proteins_required = length(required),
    n_proteins_in_panel = length(required) - length(missing_entirely),
    imputation_used = n_filled > 0,
    imputation_method = if (nrow(details_df) > 0)
      paste(unique(details_df$fill_method), collapse = " + ") else "none",
    n_proteins_imputed = length(unique(details_df$SeqId[details_df$filled])),
    n_imputed_cells = n_filled,
    n_missing_cells = nrow(details_df),
    n_samples_with_any_imputation = length(unique(details_df$SampleId[details_df$filled])),
    n_proteins_missing_entirely = length(missing_entirely),
    n_proteins_partial_missing = length(partial_missing),
    missing_proteins = paste(missing_entirely, collapse = "|"),
    stringsAsFactors = FALSE
  )

  list(data = out, details = details_df, summary = summary_df,
       missing_entirely = missing_entirely, partial_missing = partial_missing,
       present = present)
}
