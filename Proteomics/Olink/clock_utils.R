# clock_utils.R - Helpers for proteomic clock module (analysis-eligible samples, private outputs)

# ------------------------------------------------------------------------------
# Sample metadata (Sample ID + Age only; no subject_id, no birth/sample dates)
# ------------------------------------------------------------------------------
normalize_sample_id_key <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x)] <- ""
  # normalize variants like "OKC001 - Pre" vs "OKC001-Pre"
  x <- gsub("\\s*-\\s*", "-", x)
  gsub("\\s+", "", x)
}

read_sample_age_metadata <- function(sample_meta_file,
                                     sample_meta_id_col,
                                     sample_meta_age_col) {
  if (is.null(sample_meta_file) || !nzchar(sample_meta_file)) {
    stop("config$sample_meta_file is required for clocks that need age")
  }
  if (!file.exists(sample_meta_file)) stop("sample_meta_file not found: ", sample_meta_file)

  ext <- tolower(tools::file_ext(sample_meta_file))
  if (ext %in% c("csv", "txt")) {
    meta <- utils::read.csv(sample_meta_file, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext == "tsv") {
    meta <- utils::read.delim(sample_meta_file, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext == "parquet") {
    meta <- read_parquet_file(sample_meta_file)
  } else {
    # try csv
    meta <- utils::read.csv(sample_meta_file, stringsAsFactors = FALSE, check.names = FALSE)
  }
  meta <- as.data.frame(meta, stringsAsFactors = FALSE, check.names = FALSE)

  if (!sample_meta_id_col %in% names(meta)) {
    stop("sample_meta_id_col '", sample_meta_id_col, "' not found in sample metadata")
  }
  if (!sample_meta_age_col %in% names(meta)) {
    stop("sample_meta_age_col '", sample_meta_age_col, "' not found in sample metadata")
  }

  out <- meta[, c(sample_meta_id_col, sample_meta_age_col), drop = FALSE]
  names(out) <- c("SampleID", "Age")
  out$SampleID <- trimws(as.character(out$SampleID))
  suppressWarnings(out$Age <- as.numeric(out$Age))
  # drop empty IDs
  out <- out[!is.na(out$SampleID) & nzchar(out$SampleID), , drop = FALSE]

  # dedupe by SampleID (exact), preferring rows with non-missing Age
  if (anyDuplicated(out$SampleID)) {
    dup_ids <- unique(out$SampleID[duplicated(out$SampleID)])
    for (id in dup_ids) {
      ages <- unique(out$Age[out$SampleID == id])
      ages <- ages[!is.na(ages)]
      if (length(ages) > 1) warning("Conflicting ages for SampleID ", id, "; using first non-missing.")
    }
    ord <- order(out$SampleID, is.na(out$Age))
    out <- out[ord, , drop = FALSE]
    out <- out[!duplicated(out$SampleID), , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

align_age_to_samples <- function(sample_ids, age_meta) {
  # sample_ids: character vector of analysis-eligible sample IDs (in desired order)
  sids <- as.character(sample_ids)
  meta_ids <- as.character(age_meta$SampleID)
  idx <- match(sids, meta_ids)
  ages <- age_meta$Age[idx]

  # fallback: normalized key match for ID format variants (e.g. "OKC001 - Pre" vs "OKC001-Pre")
  if (any(is.na(ages))) {
    s_key <- normalize_sample_id_key(sids)
    m_key <- normalize_sample_id_key(meta_ids)
    # prefer first non-missing age per normalized key
    meta_ord <- order(is.na(age_meta$Age))
    m_key_ord <- m_key[meta_ord]
    m_age_ord <- age_meta$Age[meta_ord]
    keep <- !duplicated(m_key_ord) & nzchar(m_key_ord)
    key_map <- stats::setNames(m_age_ord[keep], m_key_ord[keep])
    miss <- which(is.na(ages) & nzchar(s_key))
    if (length(miss) > 0) {
      ages[miss] <- unname(key_map[s_key[miss]])
    }
  }

  res <- data.frame(SampleID = sids, Age = ages, stringsAsFactors = FALSE)
  missing <- res$SampleID[is.na(res$Age)]
  list(data = res, missing_ids = missing)
}

# ------------------------------------------------------------------------------
# Protein/analyte mapping (OlinkID <-> Assay/UniProt/Panel)
# ------------------------------------------------------------------------------
resolve_protein_mapping <- function(df_long,
                                    protein_meta_file = NULL,
                                    olink_id_col = "OlinkID",
                                    assay_col = "Assay") {
  map_df <- NULL
  if (!is.null(protein_meta_file) && nzchar(protein_meta_file)) {
    if (!file.exists(protein_meta_file)) stop("protein_meta_file not found: ", protein_meta_file)
    ext <- tolower(tools::file_ext(protein_meta_file))
    if (ext %in% c("csv", "txt")) {
      map_df <- utils::read.csv(protein_meta_file, stringsAsFactors = FALSE, check.names = FALSE)
    } else if (ext == "tsv") {
      map_df <- utils::read.delim(protein_meta_file, stringsAsFactors = FALSE, check.names = FALSE)
    } else if (ext == "parquet") {
      map_df <- as.data.frame(read_parquet_file(protein_meta_file), stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      map_df <- utils::read.csv(protein_meta_file, stringsAsFactors = FALSE, check.names = FALSE)
    }
  } else {
    cols <- intersect(unique(c(olink_id_col, assay_col, "UniProt", "Panel")), names(df_long))
    if (length(cols) == 0) {
      map_df <- data.frame()
    } else {
      map_df <- df_long[, cols, drop = FALSE]
    }
  }
  map_df <- as.data.frame(map_df, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(map_df) > 0) {
    # dedupe by most specific key available
    key_col <- if (olink_id_col %in% names(map_df)) olink_id_col else if (assay_col %in% names(map_df)) assay_col else names(map_df)[1]
    map_df <- map_df[!duplicated(map_df[[key_col]]), , drop = FALSE]
    rownames(map_df) <- NULL
  }
  map_df
}

# ------------------------------------------------------------------------------
# Matrix builders (analysis-eligible samples, assay/SAMPLE rows)
# ------------------------------------------------------------------------------
filter_analysis_long <- function(df_long, sample_col, value_col,
                                 passed_sample_ids,
                                 assay_type_col = NULL, assay_keep = NULL,
                                 sample_type_col = NULL, sample_type_keep = NULL) {
  dat <- df_long[as.character(df_long[[sample_col]]) %in% as.character(passed_sample_ids), , drop = FALSE]
  if (!is.null(assay_type_col) && assay_type_col %in% names(dat) && !is.null(assay_keep)) {
    dat <- dat[!is.na(dat[[assay_type_col]]) & dat[[assay_type_col]] == assay_keep, , drop = FALSE]
  }
  if (!is.null(sample_type_col) && sample_type_col %in% names(dat) && !is.null(sample_type_keep)) {
    dat <- dat[!is.na(dat[[sample_type_col]]) & dat[[sample_type_col]] == sample_type_keep, , drop = FALSE]
  }
  # Retain NA values: clock preprocessing decides whether to KNN-impute,
  # median-fill, or let XGBoost handle them natively.
  dat <- dat[!is.na(dat[[sample_col]]), , drop = FALSE]
  dat
}

build_samples_by_feature_matrix <- function(df_long, sample_col, feature_col, value_col,
                                            passed_sample_ids,
                                            assay_type_col = NULL, assay_keep = NULL,
                                            sample_type_col = NULL, sample_type_keep = NULL,
                                            aggregate_fun = function(x) mean(x, na.rm = TRUE)) {
  dat <- filter_analysis_long(df_long, sample_col, value_col, passed_sample_ids,
                              assay_type_col, assay_keep, sample_type_col, sample_type_keep)
  if (!feature_col %in% names(dat)) stop("feature_col '", feature_col, "' not found in data")
  dat <- dat[!is.na(dat[[feature_col]]), c(sample_col, feature_col, value_col), drop = FALSE]
  if (nrow(dat) == 0) stop("No rows available to build samples-by-feature matrix")

  dat[[sample_col]] <- as.character(dat[[sample_col]])
  dat[[feature_col]] <- as.character(dat[[feature_col]])
  suppressWarnings(dat[[value_col]] <- as.numeric(dat[[value_col]]))

  key <- paste(dat[[sample_col]], dat[[feature_col]], sep = "\r")
  if (anyDuplicated(key)) {
    warning("Duplicate sample/feature pairs for '", feature_col, "'; aggregating.")
    dat <- stats::aggregate(dat[[value_col]],
                            by = list(s = dat[[sample_col]], f = dat[[feature_col]]),
                            FUN = aggregate_fun)
    names(dat) <- c(sample_col, feature_col, value_col)
    dat[[value_col]][!is.finite(dat[[value_col]])] <- NA_real_
  }

  # sample order: order of passed_sample_ids present
  sample_order <- intersect(as.character(passed_sample_ids), unique(dat[[sample_col]]))
  feature_order <- sort(unique(dat[[feature_col]]))

  mat <- matrix(NA_real_, nrow = length(sample_order), ncol = length(feature_order),
                dimnames = list(sample_order, feature_order))
  ri <- match(dat[[sample_col]], sample_order)
  ci <- match(dat[[feature_col]], feature_order)
  keep <- !is.na(ri) & !is.na(ci)
  mat[cbind(ri[keep], ci[keep])] <- as.numeric(dat[[value_col]][keep])
  mat
}

# Build samples x Assay matrix (common for clocks expecting protein symbols)
build_samples_by_assay_matrix <- function(df_long, sample_col, assay_col, value_col,
                                          passed_sample_ids,
                                          assay_type_col = NULL, assay_keep = NULL,
                                          sample_type_col = NULL, sample_type_keep = NULL) {
  build_samples_by_feature_matrix(df_long, sample_col, assay_col, value_col,
                                  passed_sample_ids, assay_type_col, assay_keep,
                                  sample_type_col, sample_type_keep)
}

# ------------------------------------------------------------------------------
# Coverage / reporting / manifests
# ------------------------------------------------------------------------------
write_coverage_report <- function(output_dir, coverage_df, filename = NULL) {
  ensure_dir(output_dir)
  if (is.null(filename)) stop("write_coverage_report: filename is required")
  path <- file.path(output_dir, filename)
  utils::write.csv(coverage_df, path, row.names = FALSE)
  invisible(path)
}

match_feature_names <- function(required, available, aliases = NULL) {
  # returns mapping from required -> matched available (or NA)
  avail_lower <- tolower(trimws(available))
  map <- setNames(rep(NA_character_, length(required)), required)
  for (r in required) {
    candidates <- unique(c(r, if (!is.null(aliases) && r %in% names(aliases)) aliases[[r]] else NULL))
    found <- NA_character_
    for (cand in candidates) {
      j <- match(tolower(trimws(cand)), avail_lower)
      if (!is.na(j)) { found <- available[j]; break }
    }
    if (is.na(found)) {
      # try replacing separators
      cand2 <- gsub("[^a-z0-9]", "", tolower(r))
      avail2 <- gsub("[^a-z0-9]", "", avail_lower)
      j <- match(cand2, avail2)
      if (!is.na(j)) found <- available[j]
    }
    map[r] <- found
  }
  map
}

# ------------------------------------------------------------------------------
# Missing-clock-feature handling (documented, explicit, and reported)
# ------------------------------------------------------------------------------
clock_feature_key <- function(x) {
  gsub("[^a-z0-9]", "", tolower(trimws(as.character(x))))
}

read_clock_reference_medians <- function(reference_file, id_col = NULL, value_col = NULL) {
  if (is.null(reference_file) || !nzchar(reference_file)) {
    return(stats::setNames(numeric(0), character(0)))
  }
  if (!file.exists(reference_file)) stop("clock_reference_medians_file not found: ", reference_file)
  ext <- tolower(tools::file_ext(reference_file))
  if (ext %in% c("csv", "txt")) {
    ref <- utils::read.csv(reference_file, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext == "tsv") {
    ref <- utils::read.delim(reference_file, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext == "parquet") {
    ref <- as.data.frame(read_parquet_file(reference_file), stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    ref <- utils::read.csv(reference_file, stringsAsFactors = FALSE, check.names = FALSE)
  }

  id_candidates <- c(id_col, "Assay", "assay", "feature", "Feature", "protein", "Protein",
                     "OlinkID", "UniProt")
  val_candidates <- c(value_col, "median", "Median", "reference_median", "ref_median",
                      "value", "Value")
  id_ok <- !is.na(id_candidates) & id_candidates %in% names(ref)
  val_ok <- !is.na(val_candidates) & val_candidates %in% names(ref)
  id_col_use <- id_candidates[id_ok][1]
  val_col_use <- val_candidates[val_ok][1]
  if (is.na(id_col_use) || is.na(val_col_use)) {
    stop("clock reference median file needs an ID column (Assay/feature/protein/OlinkID) ",
         "and a value column (median/value); found: ", paste(names(ref), collapse = ", "))
  }

  keys <- clock_feature_key(ref[[id_col_use]])
  vals <- suppressWarnings(as.numeric(ref[[val_col_use]]))
  keep <- nzchar(keys) & !is.na(vals)
  keys <- keys[keep]
  vals <- vals[keep]
  if (length(vals) == 0) return(stats::setNames(numeric(0), character(0)))
  ord <- order(!duplicated(keys))
  vals <- vals[ord]
  keys <- keys[ord]
  dup <- duplicated(keys)
  stats::setNames(vals[!dup], keys[!dup])
}

align_clock_features <- function(mat, required, aliases = NULL) {
  required <- unique(as.character(required))
  name_map <- match_feature_names(required, colnames(mat), aliases = aliases)
  out <- matrix(NA_real_, nrow = nrow(mat), ncol = length(required),
                dimnames = list(rownames(mat), required))
  for (i in seq_along(required)) {
    m <- name_map[[required[i]]]
    if (!is.na(m) && m %in% colnames(mat)) {
      out[, i] <- suppressWarnings(as.numeric(mat[, m]))
    }
  }
  missing_entirely <- required[is.na(name_map)]
  present <- required[!is.na(name_map)]
  partial_missing <- character(0)
  if (length(present) > 0) {
    partial_missing <- present[vapply(out[, present, drop = FALSE], anyNA, logical(1))]
  }
  list(data = out, name_map = name_map, missing_entirely = missing_entirely,
       partial_missing = partial_missing)
}

prepare_clock_matrix <- function(mat, required, clock_name,
                                 aliases = NULL,
                                 reference_medians = numeric(0),
                                 strategy = "neutral_fill",
                                 absent_fill = "zero",
                                 knn_k = 10, knn_scale = TRUE, knn_weighted = TRUE,
                                 keep_native_missing = FALSE,
                                 fill_assumption = "") {
  aligned <- align_clock_features(mat, required, aliases = aliases)
  out <- aligned$data
  missing_entirely <- aligned$missing_entirely
  partial_missing <- aligned$partial_missing
  details <- list()
  methods <- character(0)

  add_details <- function(idx, status, method, filled, value_after = NA_real_) {
    if (nrow(idx) == 0) return(invisible(NULL))
    details[[length(details) + 1]] <<- data.frame(
      SampleID = rownames(mat)[idx[, 1]],
      protein = colnames(out)[idx[, 2]],
      status = status,
      fill_method = method,
      filled = filled,
      value_before = NA_real_,
      value_after = value_after,
      stringsAsFactors = FALSE
    )
    methods <<- c(methods, method)
    invisible(NULL)
  }

  if (isTRUE(keep_native_missing) || identical(strategy, "strict")) {
    idx <- which(is.na(out), arr.ind = TRUE)
    native <- isTRUE(keep_native_missing)
    add_details(idx,
                status = if (native) "missing_left_native" else "missing_not_filled",
                method = if (native) "xgboost_native_missing" else "none",
                filled = FALSE,
                value_after = NA_real_)
  } else {
    # Proteins absent from the panel cannot be KNN-imputed; use an explicit fill.
    # "zero" gives that protein no weight in the score: 0 * beta = 0 for a linear
    # score, and exp(0) = 1 for the raw-NPX hazard models (Geominne/Kuo).
    if (length(missing_entirely) > 0) {
      for (p in missing_entirely) {
        key <- clock_feature_key(p)
        if (key %in% names(reference_medians)) {
          fill_value <- unname(reference_medians[key])
          method_p <- "reference_median"
        } else if (identical(absent_fill, "none")) {
          fill_value <- NA_real_
          method_p <- "none"
        } else {
          fill_value <- 0
          method_p <- "zero"
        }
        out[, p] <- fill_value
        idx <- cbind(seq_len(nrow(out)), match(p, colnames(out)))
        if (!is.na(fill_value)) {
          add_details(idx, status = "missing_entirely", method = method_p,
                      filled = TRUE, value_after = rep(fill_value, nrow(out)))
        } else {
          add_details(idx, status = "missing_entirely", method = method_p,
                      filled = FALSE, value_after = NA_real_)
        }
      }
    }

    # Partially missing proteins: KNN across analysis-eligible samples.
    if (anyNA(out)) {
      imp <- knn_impute_matrix(out, k = knn_k, scale = knn_scale, weighted = knn_weighted)
      idx <- which(is.na(out) & !is.na(imp$data), arr.ind = TRUE)
      add_details(idx, status = "partial_missing", method = "knn", filled = TRUE,
                  value_after = imp$data[idx])
      out <- imp$data
    }

    # Last resort for anything KNN could not fill.
    rem_idx <- which(is.na(out), arr.ind = TRUE)
    if (nrow(rem_idx) > 0) {
      for (p in unique(rem_idx[, 2])) {
        rows <- rem_idx[rem_idx[, 2] == p, , drop = FALSE]
        med <- stats::median(out[, p], na.rm = TRUE)
        # "none" leaves entirely absent proteins as NA; do not force a fill.
        if (!is.finite(med) && colnames(out)[p] %in% missing_entirely) next
        method_p <- "protein_median_fallback"
        if (!is.finite(med)) {
          med <- 0
          method_p <- "zero_fallback"
        }
        out[rows] <- med
        add_details(rows, status = "knn_unfilled_fallback", method = method_p,
                    filled = TRUE, value_after = rep(med, nrow(rows)))
      }
    }
  }

  if (length(details) > 0) {
    details_df <- do.call(rbind, details)
    details_df <- details_df[order(details_df$protein, details_df$SampleID), , drop = FALSE]
  } else {
    details_df <- data.frame(SampleID = character(), protein = character(), status = character(),
                             fill_method = character(), filled = logical(),
                             value_before = numeric(), value_after = numeric(),
                             stringsAsFactors = FALSE)
  }
  rownames(details_df) <- NULL

  filled <- details_df$filled
  n_imputed_cells <- sum(filled)
  n_proteins_imputed <- length(unique(details_df$protein[filled]))
  n_samples_with_any_imputation <- length(unique(details_df$SampleID[filled]))
  method_label <- if (length(methods) > 0) paste(unique(methods), collapse = " + ") else "none"

  summary_df <- data.frame(
    clock = clock_name,
    n_proteins_required = length(required),
    n_proteins_in_panel = length(required) - length(missing_entirely),
    imputation_used = n_imputed_cells > 0,
    imputation_method = method_label,
    n_proteins_imputed = n_proteins_imputed,
    n_imputed_cells = n_imputed_cells,
    n_missing_cells = nrow(details_df),
    n_samples_with_any_imputation = n_samples_with_any_imputation,
    n_proteins_missing_entirely = length(missing_entirely),
    n_proteins_partial_missing = length(partial_missing),
    missing_proteins = paste(missing_entirely, collapse = "|"),
    fill_assumption = fill_assumption,
    stringsAsFactors = FALSE
  )

  list(data = out, details = details_df, summary = summary_df,
       name_map = aligned$name_map, missing_entirely = missing_entirely,
       partial_missing = partial_missing)
}

write_clock_imputation_details <- function(output_dir, clock_name, details_df, filename = NULL) {
  ensure_dir(output_dir)
  if (is.null(filename)) {
    filename <- paste0(clock_name, "_clock_imputation_details.csv")
  }
  path <- file.path(output_dir, filename)
  utils::write.csv(details_df, path, row.names = FALSE)
  path
}

add_age_difference <- function(results_df, estimate_col, diff_col) {
  if (estimate_col %in% names(results_df) && "Age" %in% names(results_df)) {
    results_df[[diff_col]] <- as.numeric(results_df[[estimate_col]]) - as.numeric(results_df$Age)
  }
  results_df
}

age_adjusted_residual <- function(score, age) {
  out <- rep(NA_real_, length(score))
  ok <- !is.na(score) & !is.na(age)
  if (sum(ok) > 2 && stats::sd(age[ok], na.rm = TRUE) > 0) {
    fit <- stats::lm(score[ok] ~ age[ok])
    out[ok] <- as.numeric(stats::residuals(fit))
  }
  out
}

# ------------------------------------------------------------------------------
# Shareable diagnostic plots: Age vs clock estimates only (no IDs/metadata)
# ------------------------------------------------------------------------------
save_clock_plot <- function(plot, plot_dir, filename, formats = c("png", "pdf")) {
  for (fmt in formats) {
    ggplot2::ggsave(file.path(plot_dir, paste0(filename, ".", fmt)), plot,
                    width = 8, height = 5.5, dpi = 150)
  }
  invisible(file.path(plot_dir, filename))
}

write_clock_age_plots <- function(results, plot_dir,
                                  formats = c("png", "pdf")) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    warning("ggplot2 not installed; skipping clock-by-Age plots")
    return(invisible(NULL))
  }
  if (is.null(plot_dir) || !nzchar(plot_dir)) {
    stop("plot_dir is required for shareable clock plots")
  }
  ensure_dir(plot_dir)
  caveat <- "Exploratory data QC only; not clock validation. Only Age and clock estimates are plotted."

  make_scatter <- function(df, y_col, title, identity = FALSE) {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = Age, y = estimate)) +
      ggplot2::geom_point(alpha = 0.6, size = 1.6) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = title, subtitle = caveat, x = "Age", y = y_col)
    if (isTRUE(identity)) {
      p <- p + ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40")
    }
    p
  }
  make_diff <- function(df, title) {
    ggplot2::ggplot(df, ggplot2::aes(x = Age, y = difference)) +
      ggplot2::geom_point(alpha = 0.6, size = 1.6) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = title, subtitle = caveat, x = "Age", y = "clock - Age")
  }

  if (!is.null(results$kuo_pac$results)) {
    d <- results$kuo_pac$results
    if (all(c("Age", "PAC_proteomic_age") %in% names(d))) {
      plot_df <- data.frame(Age = d$Age, estimate = d$PAC_proteomic_age)
      plot_df <- plot_df[stats::complete.cases(plot_df), , drop = FALSE]
      if (nrow(plot_df) > 0) {
        save_clock_plot(make_scatter(plot_df, "PAC proteomic age", "Kuo PAC by Age", TRUE),
                        plot_dir, "kuo_pac_by_age", formats)
        if ("PAC_minus_age" %in% names(d)) {
          diff_df <- data.frame(Age = d$Age, difference = d$PAC_minus_age)
          diff_df <- diff_df[stats::complete.cases(diff_df), , drop = FALSE]
          if (nrow(diff_df) > 0) {
            save_clock_plot(make_diff(diff_df, "Kuo PAC minus Age by Age"),
                            plot_dir, "kuo_pac_minus_age_by_age", formats)
          }
        }
      }
    }
  }

  if (!is.null(results$protphenoage$results)) {
    d <- results$protphenoage$results
    if (all(c("Age", "protphenoage") %in% names(d))) {
      plot_df <- data.frame(Age = d$Age, estimate = d$protphenoage)
      plot_df <- plot_df[stats::complete.cases(plot_df), , drop = FALSE]
      if (nrow(plot_df) > 0) {
        save_clock_plot(make_scatter(plot_df, "ProtPhenoAge", "ProtPhenoAge by Age", TRUE),
                        plot_dir, "protphenoage_by_age", formats)
        if ("protphenoage_minus_age" %in% names(d)) {
          diff_df <- data.frame(Age = d$Age, difference = d$protphenoage_minus_age)
          diff_df <- diff_df[stats::complete.cases(diff_df), , drop = FALSE]
          if (nrow(diff_df) > 0) {
            save_clock_plot(make_diff(diff_df, "ProtPhenoAge minus Age by Age"),
                            plot_dir, "protphenoage_minus_age_by_age", formats)
          }
        }
      }
    }
  }

  if (!is.null(results$geominne_organage$results)) {
    d <- results$geominne_organage$results
    gen2_cols <- grep("^gen2_years_", names(d), value = TRUE)
    if ("Age" %in% names(d) && length(gen2_cols) > 0) {
      long_df <- do.call(rbind, lapply(gen2_cols, function(col) {
        data.frame(Age = d$Age, estimate = d[[col]],
                   organ = sub("^gen2_years_", "", col), stringsAsFactors = FALSE)
      }))
      long_df <- long_df[stats::complete.cases(long_df), , drop = FALSE]
      if (nrow(long_df) > 0) {
        p <- ggplot2::ggplot(long_df, ggplot2::aes(x = Age, y = estimate)) +
          ggplot2::geom_point(alpha = 0.5, size = 1.2) +
          ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
          ggplot2::facet_wrap(~ organ, scales = "free") +
          ggplot2::theme_minimal() +
          ggplot2::labs(title = "Geominne organ age (gen2) by Age", subtitle = caveat,
                        x = "Age", y = "Organ age (years)")
        save_clock_plot(p, plot_dir, "geominne_gen2_by_age_faceted", formats)

        diff_cols <- grep("^gen2_minus_age_", names(d), value = TRUE)
        if (length(diff_cols) > 0) {
          diff_long <- do.call(rbind, lapply(diff_cols, function(col) {
            data.frame(Age = d$Age, difference = d[[col]],
                       organ = sub("^gen2_minus_age_", "", col), stringsAsFactors = FALSE)
          }))
          diff_long <- diff_long[stats::complete.cases(diff_long), , drop = FALSE]
          if (nrow(diff_long) > 0) {
            pd <- ggplot2::ggplot(diff_long, ggplot2::aes(x = Age, y = difference)) +
              ggplot2::geom_point(alpha = 0.5, size = 1.2) +
              ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
              ggplot2::facet_wrap(~ organ, scales = "free") +
              ggplot2::theme_minimal() +
              ggplot2::labs(title = "Geominne organ age (gen2) minus Age", subtitle = caveat,
                            x = "Age", y = "clock - Age")
            save_clock_plot(pd, plot_dir, "geominne_gen2_minus_age_faceted", formats)
          }
        }
      }
    }
  }

  if (!is.null(results$garst_protfi$results)) {
    d <- results$garst_protfi$results
    if ("Age" %in% names(d)) {
      score_cols <- intersect(c("ProtFI", "ProtMort"), names(d))
      if (length(score_cols) > 0) {
        long_df <- do.call(rbind, lapply(score_cols, function(col) {
          data.frame(Age = d$Age, estimate = d[[col]], measure = col, stringsAsFactors = FALSE)
        }))
        long_df <- long_df[stats::complete.cases(long_df), , drop = FALSE]
        if (nrow(long_df) > 0) {
          p <- ggplot2::ggplot(long_df, ggplot2::aes(x = Age, y = estimate)) +
            ggplot2::geom_point(alpha = 0.6, size = 1.5) +
            ggplot2::facet_wrap(~ measure, scales = "free_y") +
            ggplot2::theme_minimal() +
            ggplot2::labs(title = "Garst scores by Age (NOT age estimates)",
                          subtitle = caveat, x = "Age", y = "score")
          save_clock_plot(p, plot_dir, "garst_scores_by_age", formats)
        }
      }
      resid_cols <- intersect(c("ProtFI_age_residual", "ProtMort_age_residual"), names(d))
      if (length(resid_cols) > 0) {
        long_df <- do.call(rbind, lapply(resid_cols, function(col) {
          data.frame(Age = d$Age, estimate = d[[col]],
                     measure = sub("_age_residual$", "", col), stringsAsFactors = FALSE)
        }))
        long_df <- long_df[stats::complete.cases(long_df), , drop = FALSE]
        if (nrow(long_df) > 0) {
          p <- ggplot2::ggplot(long_df, ggplot2::aes(x = Age, y = estimate)) +
            ggplot2::geom_point(alpha = 0.6, size = 1.5) +
            ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
            ggplot2::facet_wrap(~ measure, scales = "free_y") +
            ggplot2::theme_minimal() +
            ggplot2::labs(title = "Garst within-cohort age residuals (exploratory)",
                          subtitle = caveat, x = "Age", y = "residual")
          save_clock_plot(p, plot_dir, "garst_age_residuals_by_age", formats)
        }
      }
    }
  }

  invisible(plot_dir)
}

write_clock_definitions <- function(output_dir, filename = "clock_definitions.csv") {
  ensure_dir(output_dir)
  defs <- data.frame(
    clock = c("geominne_gen1", "geominne_gen2", "kuo_pac", "garst_protfi",
              "garst_protmort", "protphenoage"),
    output_columns = c("gen1_hazard_<organ>", "gen2_years_<organ>", "PAC_proteomic_age",
                       "ProtFI", "ProtMort", "protphenoage"),
    quantity_type = c("hazard_like_prediction_not_age_years", "age_years", "age_years",
                      "frailty_score_not_age", "mortality_risk_score_not_age", "age_years"),
    age_difference_computed = c(FALSE, TRUE, TRUE, FALSE, FALSE, TRUE),
    age_difference_columns = c("", "gen2_minus_age_<organ>", "PAC_minus_age",
                               "", "", "protphenoage_minus_age"),
    notes = c(
      "Gen1 is a linear mortality-risk/hazard-scale prediction; not interpreted as chronological age.",
      "Gen2 years use the published Gompertz conversion with cohort mean Age baseline; exploratory.",
      "PAC proteomic age in years; difference computed as clock - Age.",
      "Frailty-style score; Age and within-cohort age residuals provided, but score is not an age.",
      "Mortality-risk-style score; Age and within-cohort age residuals provided, but score is not an age.",
      "Phenotypic age in years; XGBoost native missing handling; difference computed as clock - Age."
    ),
    stringsAsFactors = FALSE
  )
  path <- file.path(output_dir, filename)
  utils::write.csv(defs, path, row.names = FALSE)
  path
}
