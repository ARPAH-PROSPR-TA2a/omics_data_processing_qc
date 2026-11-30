# olink_io_utils.R - Input/output helpers for Olink QC pipeline (long-format raw files)

read_olink_input <- function(input_file, input_format = "auto") {
  if (is.null(input_file) || !nzchar(input_file)) {
    stop("config$input_file is required")
  }
  if (!file.exists(input_file)) {
    stop("Input file not found: ", input_file)
  }

  fmt <- tolower(input_format)
  if (fmt == "auto") {
    ext <- tolower(tools::file_ext(input_file))
    if (ext == "csv") fmt <- "csv"
    else if (ext == "parquet") fmt <- "parquet"
    else stop("Could not infer input format from extension for: ", input_file,
              ". Set input_format to 'csv' or 'parquet'.")
  }

  if (fmt == "csv") {
    df <- utils::read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (fmt == "parquet") {
    df <- read_parquet_file(input_file)
  } else {
    stop("Unsupported input_format: ", input_format, ". Use 'auto', 'csv', or 'parquet'.")
  }

  as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
}

read_parquet_file <- function(path) {
  if (requireNamespace("arrow", quietly = TRUE)) {
    return(arrow::read_parquet(path))
  }
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    return(nanoparquet::read_parquet(path))
  }
  stop(
    "Reading .parquet requires the 'arrow' or 'nanoparquet' R package.\n",
    "Install one of them, e.g.: install.packages('arrow')"
  )
}

validate_required_columns <- function(df, required, context = "input data") {
  missing <- setdiff(required, names(df))
  if (length(missing) > 0) {
    stop("Missing required column(s) in ", context, ": ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

apply_sample_exclusions <- function(df, sample_col, exclude_samples = character(), exclude_samples_file = NULL) {
  ids <- character(0)
  if (!is.null(exclude_samples) && length(exclude_samples) > 0) {
    ids <- c(ids, as.character(exclude_samples))
  }
  if (!is.null(exclude_samples_file) && nzchar(exclude_samples_file)) {
    if (!file.exists(exclude_samples_file)) {
      stop("exclude_samples_file not found: ", exclude_samples_file)
    }
    ext <- tolower(tools::file_ext(exclude_samples_file))
    if (ext %in% c("csv", "tsv", "txt")) {
      ex_df <- utils::read.table(exclude_samples_file, header = TRUE, sep = if (ext == "tsv") "\t" else ",",
                                 stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE, comment.char = "")
      if (sample_col %in% names(ex_df)) {
        ids <- c(ids, as.character(ex_df[[sample_col]]))
      } else {
        ids <- c(ids, as.character(ex_df[[1]]))
      }
    } else {
      lines <- readLines(exclude_samples_file, warn = FALSE)
      ids <- c(ids, trimws(lines[nzchar(trimws(lines))]))
    }
  }
  ids <- unique(ids[!is.na(ids) & nzchar(ids)])
  if (length(ids) == 0) {
    return(list(df = df, excluded_ids = character(0)))
  }
  keep <- !(as.character(df[[sample_col]]) %in% ids)
  list(df = df[keep, , drop = FALSE], excluded_ids = ids)
}

build_protein_metadata <- function(df, olink_id_col, preferred_cols = character()) {
  if (!olink_id_col %in% names(df)) {
    stop("Cannot build protein metadata: olink_id_col '", olink_id_col, "' not found")
  }
  cols <- unique(c(olink_id_col, intersect(preferred_cols, names(df))))
  meta <- df[, cols, drop = FALSE]
  meta <- meta[!duplicated(meta[[olink_id_col]]), , drop = FALSE]
  meta <- meta[order(as.character(meta[[olink_id_col]])), , drop = FALSE]
  rownames(meta) <- NULL
  meta
}

build_assay_label_map <- function(df_long, olink_id_col, assay_col) {
  if (!olink_id_col %in% names(df_long) || !assay_col %in% names(df_long)) {
    return(setNames(character(0), character(0)))
  }
  map <- df_long[, c(olink_id_col, assay_col), drop = FALSE]
  map <- map[!is.na(map[[olink_id_col]]) & !is.na(map[[assay_col]]), , drop = FALSE]
  map[[olink_id_col]] <- as.character(map[[olink_id_col]])
  map[[assay_col]] <- as.character(map[[assay_col]])
  map <- map[order(map[[olink_id_col]]), , drop = FALSE]
  map <- map[!duplicated(map[[olink_id_col]]), , drop = FALSE]
  setNames(map[[assay_col]], map[[olink_id_col]])
}

build_analysis_matrix_from_long <- function(df_long, sample_col, olink_id_col, value_col,
                                            passed_sample_ids,
                                            assay_type_col = NULL, assay_keep = NULL,
                                            sample_type_col = NULL, sample_type_keep = NULL) {
  dat <- df_long
  dat <- dat[as.character(dat[[sample_col]]) %in% as.character(passed_sample_ids), , drop = FALSE]
  if (!is.null(assay_type_col) && assay_type_col %in% names(dat) && !is.null(assay_keep)) {
    dat <- dat[!is.na(dat[[assay_type_col]]) & dat[[assay_type_col]] == assay_keep, , drop = FALSE]
  }
  if (!is.null(sample_type_col) && sample_type_col %in% names(dat) && !is.null(sample_type_keep)) {
    dat <- dat[!is.na(dat[[sample_type_col]]) & dat[[sample_type_col]] == sample_type_keep, , drop = FALSE]
  }
  # Keep rows with NA values so missing cells remain explicit and can be imputed.
  dat <- dat[!is.na(dat[[sample_col]]) & !is.na(dat[[olink_id_col]]),
             c(sample_col, olink_id_col, value_col), drop = FALSE]
  if (nrow(dat) == 0) {
    stop("No data available to write analysis matrix after filtering to passing samples/assay rows")
  }

  dat[[sample_col]] <- as.character(dat[[sample_col]])
  dat[[olink_id_col]] <- as.character(dat[[olink_id_col]])
  suppressWarnings(dat[[value_col]] <- as.numeric(dat[[value_col]]))

  key <- paste(dat[[olink_id_col]], dat[[sample_col]], sep = "\r")
  if (anyDuplicated(key)) {
    warning("Duplicate OlinkID/sample pairs found when building analysis matrix; aggregating by mean.")
    dat <- stats::aggregate(
      dat[[value_col]],
      by = list(olink = dat[[olink_id_col]], sample = dat[[sample_col]]),
      FUN = function(x) {
        m <- mean(x, na.rm = TRUE)
        if (is.finite(m)) m else NA_real_
      }
    )
    names(dat) <- c(olink_id_col, sample_col, value_col)
    dat[[olink_id_col]] <- as.character(dat[[olink_id_col]])
    dat[[sample_col]] <- as.character(dat[[sample_col]])
  }

  proteins <- sort(unique(dat[[olink_id_col]]))
  present_samples <- unique(dat[[sample_col]])
  sample_order <- intersect(unique(as.character(passed_sample_ids)), present_samples)
  if (length(sample_order) == 0) sample_order <- present_samples
  if (length(proteins) == 0 || length(sample_order) == 0) {
    stop("Analysis matrix has no proteins or no samples after filtering")
  }

  mat <- matrix(NA_real_, nrow = length(proteins), ncol = length(sample_order),
                dimnames = list(proteins, sample_order))
  row_idx <- match(dat[[olink_id_col]], proteins)
  col_idx <- match(dat[[sample_col]], sample_order)
  keep <- !is.na(row_idx) & !is.na(col_idx)
  mat[cbind(row_idx[keep], col_idx[keep])] <- as.numeric(dat[[value_col]][keep])

  list(matrix = mat, samples = sample_order, proteins = proteins, long = dat)
}

write_analysis_matrix_csv <- function(df_long, sample_col, olink_id_col, value_col,
                                       passed_sample_ids, output_file,
                                       assay_type_col = NULL, assay_keep = NULL,
                                       sample_type_col = NULL, sample_type_keep = NULL) {
  built <- build_analysis_matrix_from_long(df_long, sample_col, olink_id_col, value_col,
                                           passed_sample_ids, assay_type_col, assay_keep,
                                           sample_type_col, sample_type_keep)
  mat <- built$matrix
  wide <- data.frame(protein = built$proteins, mat, stringsAsFactors = FALSE, check.names = FALSE)
  names(wide)[1] <- olink_id_col

  ensure_dir(dirname(output_file))
  utils::write.csv(wide, file = output_file, row.names = FALSE)
  invisible(list(file = output_file, matrix = mat, samples = built$samples,
                 proteins = built$proteins, build = built))
}

# Impute the analysis-ready matrix and write a shareable (ID-free) summary plus
# a private sample-level details file. `raw_mat` has proteins as rows and samples
# as columns; KNN treats samples as rows/proteins as columns.
write_analysis_imputation_outputs <- function(raw_mat, df_long, olink_id_col, assay_col,
                                              summary_file, protein_file, details_file,
                                              report_file = NULL, method = "knn", k = 10,
                                              scale = TRUE, weighted = TRUE) {
  if (!identical(tolower(method), "knn")) {
    stop("Only analysis_impute_method='knn' is supported (received: ", method, ")")
  }

  assay_map <- build_assay_label_map(df_long, olink_id_col, assay_col)
  assay_for <- function(ids) {
    vals <- unname(assay_map[ids])
    vals[is.na(vals)] <- ""
    vals
  }

  miss_idx <- which(is.na(raw_mat), arr.ind = TRUE)
  n_total <- length(raw_mat)
  n_missing_before <- nrow(miss_idx)
  details <- list()

  mat_t <- t(raw_mat)
  imp <- knn_impute_matrix(mat_t, k = k, scale = scale, weighted = weighted)
  imputed_mat <- t(imp$data)
  dimnames(imputed_mat) <- dimnames(raw_mat)

  if (n_missing_before > 0) {
    flat <- cbind(miss_idx[, 1], miss_idx[, 2])
    filled <- !is.na(imputed_mat[flat])
    if (any(filled)) {
      idx <- miss_idx[filled, , drop = FALSE]
      details[[length(details) + 1]] <- data.frame(
        SampleID = colnames(raw_mat)[idx[, 2]],
        OlinkID = rownames(raw_mat)[idx[, 1]],
        Assay = assay_for(rownames(raw_mat)[idx[, 1]]),
        fill_method = "knn",
        n_neighbors = k,
        value_before = NA_real_,
        value_after = imputed_mat[idx],
        stringsAsFactors = FALSE
      )
    }
  }

  # Last-resort fallback for values KNN cannot fill (e.g. a protein missing in
  # every sample): protein median when available, otherwise cohort median.
  cohort_median <- stats::median(as.numeric(raw_mat), na.rm = TRUE)
  if (!is.finite(cohort_median)) cohort_median <- 0
  rem_idx <- which(is.na(imputed_mat), arr.ind = TRUE)
  if (nrow(rem_idx) > 0) {
    for (p in unique(rem_idx[, 1])) {
      rows <- rem_idx[rem_idx[, 1] == p, , drop = FALSE]
      med <- stats::median(imputed_mat[p, ], na.rm = TRUE)
      method_p <- "protein_median_fallback"
      if (!is.finite(med)) {
        med <- cohort_median
        method_p <- "cohort_median_fallback"
      }
      imputed_mat[p, rows[, 2]] <- med
      details[[length(details) + 1]] <- data.frame(
        SampleID = colnames(raw_mat)[rows[, 2]],
        OlinkID = rep(rownames(raw_mat)[p], nrow(rows)),
        Assay = rep(assay_for(rownames(raw_mat)[p]), nrow(rows)),
        fill_method = method_p,
        n_neighbors = NA_integer_,
        value_before = NA_real_,
        value_after = rep(med, nrow(rows)),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(details) > 0) {
    details_df <- do.call(rbind, details)
    details_df <- details_df[order(details_df$OlinkID, details_df$SampleID), , drop = FALSE]
  } else {
    details_df <- data.frame(SampleID = character(), OlinkID = character(), Assay = character(),
                             fill_method = character(), n_neighbors = integer(),
                             value_before = numeric(), value_after = numeric(),
                             stringsAsFactors = FALSE)
  }
  rownames(details_df) <- NULL

  imputed_methods <- c("knn", "protein_median_fallback", "cohort_median_fallback")
  proteins_imputed <- sort(unique(details_df$OlinkID[details_df$fill_method %in% imputed_methods]))
  protein_report <- data.frame(
    OlinkID = proteins_imputed,
    Assay = assay_for(proteins_imputed),
    n_imputed_values = as.integer(vapply(proteins_imputed,
                                         function(p) sum(details_df$OlinkID == p), integer(1))),
    stringsAsFactors = FALSE
  )
  rownames(protein_report) <- NULL

  n_missing_after <- sum(is.na(imputed_mat))
  summary_df <- data.frame(
    n_proteins = nrow(raw_mat),
    n_samples = ncol(raw_mat),
    n_missing_cells_before = n_missing_before,
    n_imputed_cells = nrow(details_df),
    n_proteins_imputed = length(proteins_imputed),
    n_samples_needing_imputation = length(unique(details_df$SampleID)),
    pct_missing_before = round(100 * n_missing_before / n_total, 4),
    pct_missing_after = round(100 * n_missing_after / n_total, 4),
    n_remaining_na = n_missing_after,
    imputation_method = method,
    k = k,
    scale = scale,
    weighted = weighted,
    imputed_proteins = paste(proteins_imputed, collapse = "|"),
    stringsAsFactors = FALSE
  )

  ensure_dir(dirname(summary_file))
  ensure_dir(dirname(protein_file))
  ensure_dir(dirname(details_file))
  if (!is.null(report_file) && nzchar(report_file)) ensure_dir(dirname(report_file))

  utils::write.csv(summary_df, summary_file, row.names = FALSE)
  utils::write.csv(protein_report, protein_file, row.names = FALSE)
  utils::write.csv(details_df, details_file, row.names = FALSE)
  if (!is.null(report_file) && nzchar(report_file)) {
    writeLines(c(
      "Analysis-ready matrix imputation summary (shareable; no sample IDs)",
      paste("method:", method),
      paste("k:", k),
      paste("n_proteins:", summary_df$n_proteins),
      paste("n_samples:", summary_df$n_samples),
      paste("n_imputed_cells:", summary_df$n_imputed_cells),
      paste("n_proteins_imputed:", summary_df$n_proteins_imputed),
      paste("n_samples_needing_imputation:", summary_df$n_samples_needing_imputation),
      paste("remaining_na:", summary_df$n_remaining_na),
      "Sample-level imputation details are PRIVATE/QUARANTINED and not shared."
    ), report_file)
  }

  invisible(list(matrix = imputed_mat, summary = summary_df, details = details_df,
                 summary_file = summary_file, protein_file = protein_file,
                 details_file = details_file, report_file = report_file))
}

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}
