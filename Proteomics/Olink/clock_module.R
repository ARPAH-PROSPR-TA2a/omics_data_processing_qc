# clock_module.R - Proteomic clock runners and orchestrator
# Final results are combined into analysis_ready/Olink_clocks.csv with a README.
# Clock QC details go to qc_details/clock_details/<clock>/ and imputation
# details/summaries go to qc_details/imputation_details/clock_imputation_details/.
# All private detail filenames are labeled by clock key (e.g. garst_protfi_*).
# Shareable definitions/summaries/plots are written to clock_info/ only.

`%||%` <- function(a, b) if (!is.null(a)) a else b

safe_source <- function(path) {
  if (!file.exists(path)) stop("Required file not found: ", path)
  source(path, local = FALSE)
}

clear_stale_clock_errors <- function(output_dir) {
  stale <- list.files(output_dir, full.names = TRUE,
                      pattern = "(^ERROR[.]txt$|^WARNINGS[.]txt$|_error[.]txt$|_warnings[.]txt$)")
  for (p in stale) if (file.exists(p)) file.remove(p)
  invisible(NULL)
}

get_clock_paths <- function(pipeline_dir) {
  # All clock code/models/weights are vendored inside the pipeline folder so
  # Code/pipeline/ is self-contained and can be copied as a single unit.
  base <- file.path(pipeline_dir, "clocks")
  list(
    base = base,
    geominne = file.path(base, "code", "Geominne_OrganAging"),
    geominne_models = file.path(base, "code", "Geominne_OrganAging", "models"),
    kuo = file.path(base, "code", "Kuo_PAC"),
    garst = file.path(base, "code", "Garst_ProtFI"),
    garst_pkg = file.path(base, "code", "Garst_ProtFI", "ProtBiom"),
    protphenoage = file.path(base, "code", "ProtPhenoAge"),
    sources = file.path(base, "SOURCES.md")
  )
}

# ------------------------------------------------------------------------------
# Geominne OrganAge (local assets, Sample ID + Age, no dates)
# ------------------------------------------------------------------------------
load_geominne_clock_data_local <- function(models_dir) {
  coef_path <- file.path(models_dir, "coefficients.rds")
  prot_path <- file.path(models_dir, "organ_proteins.rds")
  if (!file.exists(coef_path)) stop("Geominne coefficients.rds not found: ", coef_path)
  if (!file.exists(prot_path)) stop("Geominne organ_proteins.rds not found: ", prot_path)
  coefficients <- readRDS(coef_path)
  organ_proteins <- readRDS(prot_path)
  # Bladder has no fitted coefficients in published models
  if (!is.null(coefficients$gen1$Bladder)) coefficients$gen1$Bladder <- NULL
  if (!is.null(coefficients$gen2$Bladder)) coefficients$gen2$Bladder <- NULL
  if (!is.null(organ_proteins$Bladder)) organ_proteins$Bladder <- NULL
  list(coefficients = coefficients, organ_proteins = organ_proteins)
}

geominne_calculate_biological_age <- function(data, coefficients, generation = "gen1") {
  coef_names <- names(coefficients)
  available_coefs <- coefficients[coef_names %in% colnames(data)]
  if (length(available_coefs) == 0) {
    predicted <- rep(NA_real_, nrow(data))
    residual <- rep(NA_real_, nrow(data))
    return(list(predicted = predicted, residual = residual))
  }
  protein_matrix <- as.matrix(data[, names(available_coefs), drop = FALSE])
  predicted <- if (generation == "gen1") {
    unname(coefficients["Intercept"]) + rowSums(sweep(protein_matrix, 2, available_coefs, `*`))
  } else {
    rowSums(sweep(protein_matrix, 2, available_coefs, `*`))
  }
  predicted <- as.numeric(predicted)
  residual <- tryCatch({
    as.numeric(stats::resid(stats::lm(predicted ~ data$AGE)))
  }, error = function(e) rep(NA_real_, length(predicted)))
  list(predicted = predicted, residual = residual)
}

geominne_convert_gen2_to_years <- function(gen2_predicted, avg_baseline_age) {
  # Gompertz parameters from Goeminne et al. (as in template)
  GOMPERTZ_INTERCEPT <- -9.94613787413831
  GOMPERTZ_SLOPE     <-  0.0897860500778604
  avg_log_mort_hazard <- GOMPERTZ_INTERCEPT + GOMPERTZ_SLOPE * avg_baseline_age
  lapply(gen2_predicted, function(x) (x - avg_log_mort_hazard) / GOMPERTZ_SLOPE - GOMPERTZ_INTERCEPT)
}

run_geominne_clock <- function(sample_assay_mat, age_df, details_dir,
                               imputation_dir, paths, value_col,
                               aliases = NULL, reference_medians = numeric(0),
                               strategy = "neutral_fill", absent_fill = "zero",
                               knn_k = 10, knn_scale = TRUE, knn_weighted = TRUE) {
  ensure_dir(details_dir)
  ensure_dir(imputation_dir)
  clear_stale_clock_errors(details_dir)
  clock_data <- load_geominne_clock_data_local(paths$geominne_models)
  coefficients <- clock_data$coefficients
  organ_proteins <- clock_data$organ_proteins

  # Prepare data: SampleID rows, Assay cols, AGE column
  ids_all <- rownames(sample_assay_mat)
  age_aligned <- align_age_to_samples(ids_all, age_df)
  dropped_age_ids <- unique(age_aligned$missing_ids)
  keep <- !(ids_all %in% dropped_age_ids)
  if (length(dropped_age_ids) > 0) {
    warning("Geominne: dropping ", length(dropped_age_ids), " SampleID(s) with missing Age")
  }
  if (!any(keep)) stop("Geominne: no samples with available Age")
  sample_assay_mat_use <- sample_assay_mat[keep, , drop = FALSE]
  ids <- rownames(sample_assay_mat_use)
  ages <- age_aligned$data$Age[match(ids, age_aligned$data$SampleID)]

  # Union of required proteins across all organs/generations.
  required <- unique(unlist(lapply(coefficients, function(gen) lapply(gen, names)), use.names = FALSE))
  required <- setdiff(required, "Intercept")
  prep <- prepare_clock_matrix(
    sample_assay_mat_use, required, clock_name = "geominne_organage",
    aliases = aliases, reference_medians = reference_medians,
    strategy = strategy, absent_fill = absent_fill,
    knn_k = knn_k, knn_scale = knn_scale, knn_weighted = knn_weighted,
    fill_assumption = paste0(
      "Partially missing proteins: KNN across analysis-eligible samples. ",
      "Proteins absent from panel: external reference median when supplied; otherwise set to 0 ",
      "(no contribution to the linear predictor; exp(0) = 1 on the hazard scale). ",
      "Gen1 is a hazard-scale prediction, not age; fills are exploratory for gen1."
    )
  )
  df <- as.data.frame(prep$data, stringsAsFactors = FALSE, check.names = FALSE)
  df$SampleID <- ids
  df$AGE <- ages

  # Coverage report (original panel availability + fill status)
  cov_rows <- list()
  for (gen in c("gen1", "gen2")) {
    for (organ in names(coefficients[[gen]])) {
      clock_proteins <- setdiff(names(coefficients[[gen]][[organ]]), "Intercept")
      mapped <- prep$name_map[clock_proteins]
      found <- clock_proteins[!is.na(mapped)]
      missing <- clock_proteins[is.na(mapped)]
      cov_rows[[length(cov_rows) + 1]] <- data.frame(
        generation = gen, organ = organ,
        n_clock = length(clock_proteins), n_found_in_panel = length(found),
        n_missing_in_panel = length(missing),
        n_partial_missing = sum(clock_proteins %in% prep$partial_missing),
        n_absent_filled = sum(clock_proteins %in% prep$missing_entirely),
        pct_found = if (length(clock_proteins) == 0) NA_real_ else round(100 * length(found) / length(clock_proteins), 1),
        missing_proteins = paste(missing, collapse = "|"),
        stringsAsFactors = FALSE
      )
    }
  }
  coverage_df <- do.call(rbind, cov_rows)

  predicted_ages <- list(gen1 = list(predicted = list(), residual = list()),
                         gen2 = list(predicted = list(), residual = list()))
  for (gen in c("gen1", "gen2")) {
    for (organ in names(coefficients[[gen]])) {
      res <- geominne_calculate_biological_age(df, coefficients[[gen]][[organ]], generation = gen)
      predicted_ages[[gen]]$predicted[[organ]] <- res$predicted
      predicted_ages[[gen]]$residual[[organ]] <- res$residual
    }
  }
  avg_baseline_age <- mean(df$AGE, na.rm = TRUE)
  bioage_gen2_years <- geominne_convert_gen2_to_years(predicted_ages$gen2$predicted, avg_baseline_age)

  # Per-sample wide result: gen1 hazard-like scores + gen2 years + gen2 - Age.
  # The orchestrator combines all clock results into Olink_clocks.csv.
  out_df <- data.frame(SampleID = ids, Age = ages, stringsAsFactors = FALSE)
  for (organ in names(predicted_ages$gen1$predicted)) {
    out_df[[paste0("gen1_hazard_", organ)]] <- as.numeric(predicted_ages$gen1$predicted[[organ]])
  }
  for (organ in names(bioage_gen2_years)) {
    out_df[[paste0("gen2_years_", organ)]] <- as.numeric(bioage_gen2_years[[organ]])
    out_df[[paste0("gen2_minus_age_", organ)]] <- as.numeric(bioage_gen2_years[[organ]]) - ages
  }

  ok <- any(!is.na(unlist(bioage_gen2_years)))
  list(ok = ok, n_samples = nrow(df), coverage = coverage_df,
       dropped_missing_age = dropped_age_ids, results = out_df,
       avg_baseline_age_used = avg_baseline_age,
       imputation_summary = prep$summary, imputation_details = prep$details)
}

# ------------------------------------------------------------------------------
# Kuo PAC
# ------------------------------------------------------------------------------
get_kuo_required_predictors <- function() {
  c("age","ada2", "adamts13", "adamts16", "adgrg2",
    "adm", "ager", "agr2", "apoe", "areg", "art3", "bag3",
    "bcam", "bcan", "brk1", "c7", "ca14", "ca4", "calca",
    "cblif", "cd248", "cd34", "cdcp1", "ceacam5", "ceacam6",
    "cela2a", "chad", "cndp1", "col24a1", "cpa2", "crh", "crisp3",
    "crtac1", "cthrc1", "ctrc", "dcxr", "ddc", "dkk4", "dsg4",
    "eda2r", "egfr", "epha4", "fap", "faslg", "fcrl1", "fgfbp1",
    "fgfbp2", "flt3", "fut3_fut5", "galnt5", "galnt7", "gdf15",
    "gfap", "gp2", "gzma", "havcr1", "hgf", "hpgds", "icam3",
    "icam5", "igfbp3", "igfbp7", "il1rl1", "il22", "il6", "itga2",
    "itgam", "itgav", "izumo1", "kit", "klk3", "klk4", "krt19",
    "lcp1", "lrrn1", "lrtm2", "ltbp2", "lto1", "mep1b", "mepe",
    "met", "mmp10", "mmp12", "mmp9", "ncan", "nefl", "nppb", "ntf4",
    "ntprobnp", "ocln", "odam", "optc", "pepd", "prg3", "prss8",
    "ptgr1", "ptn", "rbfox3", "reg3g", "ren", "scg2", "scg3",
    "scgb1a1", "scgb3a1", "sdc4", "selenop", "sell", "sez6l",
    "sfrp1", "sftpd", "skap1", "slitrk1", "slitrk2", "sost", "spock1",
    "spon1", "spp1", "tff3", "tnc", "tnfrsf10b", "tnfrsf6b",
    "tnn", "tnr", "tpk1", "ttr", "txndc15", "vgf", "wfdc2", "xg")
}

run_kuo_pac_clock <- function(sample_assay_mat, age_df, details_dir,
                              imputation_dir, paths, value_col,
                              aliases = NULL, reference_medians = numeric(0),
                              strategy = "neutral_fill", absent_fill = "zero",
                              knn_k = 10, knn_scale = TRUE, knn_weighted = TRUE) {
  ensure_dir(details_dir)
  ensure_dir(imputation_dir)
  clear_stale_clock_errors(details_dir)
  pac_script <- file.path(paths$kuo, "pac_proteomic_age.R")
  safe_source(pac_script)
  if (!exists("pac_proteomic_age", mode = "function")) stop("pac_proteomic_age() not found after sourcing")

  ids <- rownames(sample_assay_mat)
  age_aligned <- align_age_to_samples(ids, age_df)
  dropped_age_ids <- unique(age_aligned$missing_ids)
  keep <- !(ids %in% dropped_age_ids)
  if (length(dropped_age_ids) > 0) {
    warning("Kuo PAC: dropping ", length(dropped_age_ids), " SampleID(s) with missing Age")
  }
  if (!any(keep)) stop("Kuo PAC: no samples with available Age")
  sample_assay_mat_use <- sample_assay_mat[keep, , drop = FALSE]
  ids_use <- rownames(sample_assay_mat_use)
  ages_use <- age_aligned$data$Age[match(ids_use, age_aligned$data$SampleID)]

  prot_required <- setdiff(get_kuo_required_predictors(), "age")
  prep <- prepare_clock_matrix(
    sample_assay_mat_use, prot_required, clock_name = "kuo_pac",
    aliases = aliases, reference_medians = reference_medians,
    strategy = strategy, absent_fill = absent_fill,
    knn_k = knn_k, knn_scale = knn_scale, knn_weighted = knn_weighted,
    fill_assumption = paste0(
      "Partially missing predictors: KNN across analysis-eligible samples. ",
      "Predictors absent from panel: external reference median when supplied; otherwise set to 0 ",
      "(no contribution to the linear predictor; exp(0) = 1 on the hazard scale). ",
      "This allows estimation when 1-few predictors are absent; fills are assumptions, not measured values."
    )
  )

  cov <- data.frame(
    required = prot_required,
    matched_column = as.character(prep$name_map[prot_required]),
    found = !is.na(prep$name_map[prot_required]),
    status = ifelse(!is.na(prep$name_map[prot_required]),
                    ifelse(prot_required %in% prep$partial_missing, "partial_missing", "found"),
                    ifelse(prot_required %in% prep$missing_entirely, "absent_filled", "missing")),
    stringsAsFactors = FALSE
  )

  input <- data.frame(subject = ids_use, age = ages_use, prep$data,
                      stringsAsFactors = FALSE, check.names = FALSE)
  pred <- NULL
  err <- NULL
  pred <- tryCatch(pac_proteomic_age(input), error = function(e) { err <<- conditionMessage(e); NULL })

  res_use <- data.frame(SampleID = ids_use, Age = ages_use, stringsAsFactors = FALSE)
  res_use$PAC_proteomic_age <- if (!is.null(pred)) as.numeric(pred) else NA_real_
  res_use <- add_age_difference(res_use, "PAC_proteomic_age", "PAC_minus_age")

  # Include dropped samples in the result for traceability; the orchestrator
  # The orchestrator combines all clock results into Olink_clocks.csv.
  res <- res_use
  if (length(dropped_age_ids) > 0) {
    dropped_df <- data.frame(SampleID = dropped_age_ids, Age = NA_real_,
                             PAC_proteomic_age = NA_real_, PAC_minus_age = NA_real_,
                             stringsAsFactors = FALSE)
    res <- rbind(res_use, dropped_df)
    res <- res[match(ids, res$SampleID), , drop = FALSE]
  }

  ok <- !is.null(pred) && any(!is.na(res_use$PAC_proteomic_age))
  list(ok = ok, n_samples = nrow(res_use),
       missing = prep$missing_entirely, error = err, results = res,
       dropped_missing_age = dropped_age_ids, coverage = cov,
       imputation_summary = prep$summary, imputation_details = prep$details)
}

# ------------------------------------------------------------------------------
# Garst ProtFI / ProtMort (ProtBiom)
# ------------------------------------------------------------------------------
# ProtBiom warns when any predictor has SD != 1. Entirely absent proteins are
# intentionally set to the constant neutral z-score 0 (SD = 0), so muffle only
# that expected message; all other ProtBiom messages pass through.
protpredict_muffled <- function(expr) {
  withCallingHandlers(
    expr,
    message = function(m) {
      if (grepl("Predictors appear not standardized", conditionMessage(m), fixed = TRUE)) {
        invokeRestart("muffleMessage")
      }
    }
  )
}

load_protbiom <- function(pkg_dir) {
  # Try pkgload if available
  if (requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(pkg_dir, export_all = FALSE, quiet = TRUE)
    return(invisible(TRUE))
  }
  # Fallback: load data objects and source R code
  data_dir <- file.path(pkg_dir, "data")
  if (dir.exists(data_dir)) {
    rdas <- list.files(data_dir, pattern = "\\.rda$", full.names = TRUE)
    for (f in rdas) load(f, envir = .GlobalEnv)
  }
  r_dir <- file.path(pkg_dir, "R")
  r_files <- list.files(r_dir, pattern = "\\.R$", full.names = TRUE)
  # source data.R? not necessary (objects loaded), but harmless
  for (f in r_files) source(f)
  invisible(TRUE)
}

run_garst_clock <- function(sample_assay_mat, age_df, details_dir,
                            imputation_dir, paths, value_col,
                            impute_k = 5, scale = TRUE, aliases = NULL,
                            reference_medians = numeric(0), strategy = "neutral_fill",
                            knn_scale = TRUE, knn_weighted = TRUE) {
  ensure_dir(details_dir)
  ensure_dir(imputation_dir)
  clear_stale_clock_errors(details_dir)
  load_protbiom(paths$garst_pkg)

  ids <- rownames(sample_assay_mat)
  age_aligned <- align_age_to_samples(ids, age_df)
  dropped_age_ids <- unique(age_aligned$missing_ids)

  req_fi <- if (exists("ProtFIcoef_tbl", inherits = TRUE)) {
    as.character(get("ProtFIcoef_tbl", inherits = TRUE)$Protein)
  } else character(0)
  req_mort <- if (exists("ProtMortcoef_tbl", inherits = TRUE)) {
    as.character(get("ProtMortcoef_tbl", inherits = TRUE)$Protein)
  } else character(0)
  required <- setdiff(unique(c(req_fi, req_mort)), "age")
  # A raw reference median cannot be converted to a z-score without a reference
  # SD, so z-scored Garst uses the neutral zero for entirely absent proteins.
  ref_medians_use <- if (isTRUE(scale)) numeric(0) else reference_medians

  prep <- prepare_clock_matrix(
    sample_assay_mat, required, clock_name = "garst_protfi_protmort",
    aliases = aliases, reference_medians = ref_medians_use,
    strategy = strategy, absent_fill = "zero",
    knn_k = impute_k, knn_scale = knn_scale, knn_weighted = knn_weighted,
    fill_assumption = paste0(
      "Partially missing proteins: KNN (k=", impute_k, "). ",
      if (isTRUE(scale)) {
        paste0("Proteins absent from panel: set to 0 at the scaling step ",
               "(a constant column has SD = 0, so (x - mean)/SD is undefined); ",
               "the standardized value 0 contributes 0 * beta to the linear score. ")
      } else {
        "Proteins absent from panel: set to 0 (contributes 0 * beta to the linear score). "
      },
      "ProtBiom fallback correlations may be applied for required-but-absent proteins when available."
    )
  )
  prot_prep <- prep$data
  if (isTRUE(scale)) {
    # Scale only observed proteins. Entirely absent columns are constant
    # (0 or a reference median), so z-scoring them is undefined (SD = 0);
    # they are set directly to the neutral standardized value 0.
    observed_cols <- setdiff(colnames(prot_prep), prep$missing_entirely)
    if (length(observed_cols) > 0) {
      prot_prep[, observed_cols] <- zscore_matrix(prot_prep[, observed_cols, drop = FALSE])
    }
    if (length(prep$missing_entirely) > 0) {
      prot_prep[, prep$missing_entirely] <- 0
    }
  }
  data_in <- as.data.frame(prot_prep, stringsAsFactors = FALSE, check.names = FALSE)
  data_in$SampleID <- ids
  data_in$age <- age_aligned$data$Age
  data_in$AGE <- age_aligned$data$Age

  results <- data.frame(SampleID = ids, Age = age_aligned$data$Age, stringsAsFactors = FALSE)
  errors <- character(0)

  # ProtFI requires Age: score only samples with available Age
  if (length(dropped_age_ids) > 0) {
    warning("Garst ProtFI: dropping ", length(dropped_age_ids), " SampleID(s) with missing Age for ProtFI")
  }
  fi_keep <- !(ids %in% dropped_age_ids)
  if (!any(fi_keep)) {
    errors <- c(errors, "ProtFI: no samples with available Age")
    results$ProtFI <- NA_real_
  } else {
    fi_in <- data_in[fi_keep, , drop = FALSE]
    fi <- tryCatch(protpredict_muffled(predictProtFI(fi_in, id_col = "SampleID", scale = FALSE)),
                   error = function(e) { errors <<- c(errors, paste0("ProtFI: ", conditionMessage(e))); NULL })
    results$ProtFI <- NA_real_
    if (!is.null(fi) && "ProtFI" %in% names(fi)) {
      m <- match(results$SampleID, as.character(fi[[1]]))
      results$ProtFI[!is.na(m)] <- fi$ProtFI[m[!is.na(m)]]
    }
  }

  # ProtMort (age not required by coefs) - score all analysis-eligible samples
  mort <- tryCatch(protpredict_muffled(predictProtMort(data_in, id_col = "SampleID", scale = FALSE)),
                   error = function(e) { errors <<- c(errors, paste0("ProtMort: ", conditionMessage(e))); NULL })
  if (!is.null(mort) && "ProtMort" %in% names(mort)) {
    m <- match(results$SampleID, as.character(mort[[1]]))
    results$ProtMort <- mort$ProtMort[m]
  } else {
    results$ProtMort <- NA_real_
  }

  # Raw scores remain primary; residuals are exploratory within-cohort age context.
  results$ProtFI_age_residual <- age_adjusted_residual(results$ProtFI, results$Age)
  results$ProtMort_age_residual <- age_adjusted_residual(results$ProtMort, results$Age)


  # Coverage info from bundled coefs
  cov_rows <- list()
  for (nm in c("ProtFIcoef_tbl", "ProtMortcoef_tbl")) {
    if (exists(nm, inherits = TRUE)) {
      ct <- get(nm, inherits = TRUE)
      req <- as.character(ct$Protein)
      req <- setdiff(req, "age")
      mapped <- prep$name_map[req]
      cov_rows[[length(cov_rows) + 1]] <- data.frame(
        score = sub("coef_tbl", "", nm),
        n_required = length(req),
        n_found_in_panel = sum(!is.na(mapped)),
        n_missing_in_panel = sum(is.na(mapped)),
        n_partial_missing = sum(req %in% prep$partial_missing),
        n_absent_filled = sum(req %in% prep$missing_entirely),
        missing_proteins = paste(req[is.na(mapped)], collapse = "|"),
        stringsAsFactors = FALSE
      )
    }
  }
  coverage_df <- if (length(cov_rows) > 0) do.call(rbind, cov_rows) else NULL

  ok <- any(!is.na(results$ProtFI)) || any(!is.na(results$ProtMort))
  if (length(errors) > 0 && !ok) ok <- FALSE

  list(ok = ok, n_samples = nrow(results), errors = errors,
       results = results, dropped_missing_age = dropped_age_ids, coverage = coverage_df,
       imputation_summary = prep$summary, imputation_details = prep$details)
}

# ------------------------------------------------------------------------------
# ProtPhenoAge (Python, vendored model + script)
# ------------------------------------------------------------------------------
run_protphenoage_clock <- function(sample_assay_mat, details_dir, imputation_dir,
                                    paths, value_col, python_bin = "python3",
                                    age_df = NULL, aliases = NULL) {
  ensure_dir(details_dir)
  ensure_dir(imputation_dir)
  clear_stale_clock_errors(details_dir)
  script_path <- file.path(paths$protphenoage, "script", "ProtPhenoAge4UKB.py")
  model_path <- file.path(paths$protphenoage, "model", "ProtPhenoAge_UKB.json")
  if (!file.exists(script_path)) stop("ProtPhenoAge script not found: ", script_path)
  if (!file.exists(model_path)) stop("ProtPhenoAge model not found: ", model_path)

  feat_info <- tryCatch({
    lines <- readLines(script_path, warn = FALSE)
    st <- grep("^PROTEINS = \\[", lines)[1]
    en <- grep("^\\]", lines); en <- en[en >= st][1]
    if (!is.na(st) && !is.na(en)) {
      block <- paste(lines[st:en], collapse = "\n")
      m <- gregexpr("'[A-Za-z0-9_\\-\\.]+?'", block, perl = TRUE)
      feats <- regmatches(block, m)[[1]]
      gsub("^'|'$", "", feats)
    } else character(0)
  }, error = function(e) character(0))

  # No KNN here: XGBoost has learned default branches for missing values.
  prep <- prepare_clock_matrix(
    sample_assay_mat, feat_info, clock_name = "protphenoage",
    aliases = aliases, strategy = "native_missing", keep_native_missing = TRUE,
    fill_assumption = paste0(
      "No imputation by design. Missing model features stay NA so XGBoost uses its learned ",
      "missing/default split direction; arbitrary fills would override that learned behavior."
    )
  )
  rint_data <- rint_transform_matrix(prep$data)

  # Transient Python input/output live only in the R temp directory. They are
  # removed after the model call; no Preprocessed input copy is written to outputs.
  input_df <- as.data.frame(rint_data, stringsAsFactors = FALSE, check.names = FALSE)
  sample_ids <- rownames(rint_data)
  input_df <- cbind(data.frame(sample_id = sample_ids, stringsAsFactors = FALSE, check.names = FALSE), input_df)
  input_csv <- tempfile("protphenoage_input_", fileext = ".csv")
  output_csv <- tempfile("protphenoage_output_", fileext = ".csv")
  on.exit(unlink(c(input_csv, output_csv), force = TRUE), add = TRUE)
  utils::write.csv(input_df, input_csv, row.names = FALSE)

  cmd_out <- tryCatch({
    system2(python_bin,
            args = c(shQuote(script_path),
                     "--input", shQuote(input_csv),
                     "--model", shQuote(model_path),
                     "--output", shQuote(output_csv)),
            stdout = TRUE, stderr = TRUE)
  }, error = function(e) structure(conditionMessage(e), status = 1L))

  status <- attr(cmd_out, "status")
  if (is.null(status)) status <- 0L
  python_log <- c(paste("command_status:", status), cmd_out)

  ok <- identical(status, 0L) && file.exists(output_csv)
  res <- NULL
  if (ok) {
    res <- utils::read.csv(output_csv, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"SampleID" %in% names(res)) {
      if ("sample_id" %in% names(res)) {
        names(res)[names(res) == "sample_id"] <- "SampleID"
      } else if (ncol(res) >= 1 && names(res)[1] %in% c("id", "eid", "sample", "row")) {
        names(res)[1] <- "SampleID"
      }
    }
    if (!is.null(age_df) && "SampleID" %in% names(res)) {
      age_aligned <- align_age_to_samples(res$SampleID, age_df)
      res$Age <- age_aligned$data$Age
      res <- add_age_difference(res, "protphenoage", "protphenoage_minus_age")
    }
  }

  cov_df <- NULL
  if (length(feat_info) > 0) {
    mapped <- prep$name_map[feat_info]
    cov_df <- data.frame(
      feature = feat_info,
      matched_column = as.character(mapped),
      present_in_input = !is.na(mapped),
      missing_entirely = feat_info %in% prep$missing_entirely,
      partial_missing = feat_info %in% prep$partial_missing,
      stringsAsFactors = FALSE
    )
  }

  list(ok = ok, n_samples = nrow(sample_assay_mat), results = res,
       python_status = status, python_log = python_log, coverage = cov_df,
       imputation_summary = prep$summary, imputation_details = prep$details)
}

# ------------------------------------------------------------------------------
# Orchestrator
# ------------------------------------------------------------------------------
run_clock_module <- function(df_long,
                             qc_result,
                             config,
                             sample_col,
                             olink_id_col,
                             assay_col,
                             assay_type_col,
                             assay_keep,
                             sample_type_col,
                             sample_type_keep,
                             paths,
                             pipeline_dir = NULL) {

  if (!requireNamespace("stats", quietly = TRUE)) NULL
  if (is.null(pipeline_dir) || !nzchar(pipeline_dir)) {
    # Default: this file lives in Code/pipeline/, so pipeline_dir is its parent.
    args_cmd <- commandArgs(trailingOnly = FALSE)
    file_arg <- sub("^--file=", "", args_cmd[grep("^--file=", args_cmd)])
    pipeline_dir <- if (length(file_arg) > 0) dirname(normalizePath(file_arg[1])) else getwd()
  }
  asset_paths <- get_clock_paths(pipeline_dir)

  clock_details_root <- paths$private_clock_details
  clock_imputation_root <- paths$private_clock_imputation_details
  share_dir <- paths$share_clock_info
  plot_dir <- config$clock_plots_dir %||% paths$share_clock_plots
  for (d in c(clock_details_root, clock_imputation_root, share_dir, plot_dir)) {
    ensure_dir(d)
  }

  analysis_sample_ids <- if (!is.null(qc_result$analysis_samples) &&
                            length(qc_result$analysis_samples) > 0) {
    as.character(qc_result$analysis_samples)
  } else {
    as.character(qc_result$passed_samples)
  }
  clocks_value_col <- config$clocks_value_col %||% config$value_col %||% "NPX"

  # Shared missing-feature settings. Reference medians are optional; when absent,
  # entirely absent proteins are set to the neutral zero fill.
  aliases <- config$clock_protein_aliases %||% NULL
  strategy <- config$clock_missing_feature_strategy %||% "neutral_fill"
  absent_fill <- config$clock_absent_protein_fill %||% "zero"
  reference_medians <- read_clock_reference_medians(
    config$clock_reference_medians_file,
    config$clock_reference_medians_id_col,
    config$clock_reference_medians_value_col
  )
  clock_knn_k <- config$clock_knn_k %||% 10
  clock_knn_scale <- isTRUE(config$clock_knn_scale %||% TRUE)
  clock_knn_weighted <- isTRUE(config$clock_knn_weighted %||% TRUE)

  # Build shared matrices (analysis-eligible, assay/SAMPLE); NAs are intentionally kept.
  sample_assay_mat <- build_samples_by_assay_matrix(
    df_long = df_long,
    sample_col = sample_col,
    assay_col = assay_col,
    value_col = clocks_value_col,
    passed_sample_ids = analysis_sample_ids,
    assay_type_col = assay_type_col, assay_keep = assay_keep,
    sample_type_col = sample_type_col, sample_type_keep = sample_type_keep
  )

  # Age metadata: required for Geominne/Kuo/ProtFI, optional for ProtPhenoAge.
  any_clock <- any(c(config$clock_geominne_organage, config$clock_kuo_pac,
                     config$clock_garst_protfi, config$clock_protphenoage) %in% TRUE)
  age_required <- isTRUE(config$clock_geominne_organage) ||
    isTRUE(config$clock_kuo_pac) || isTRUE(config$clock_garst_protfi)
  age_df <- NULL
  age_err <- NULL
  if (any_clock && !is.null(config$sample_meta_file) && nzchar(config$sample_meta_file)) {
    age_df <- tryCatch(
      read_sample_age_metadata(config$sample_meta_file,
                               config$sample_meta_id_col %||% sample_col,
                               config$sample_meta_age_col %||% "Age"),
      error = function(e) { age_err <<- conditionMessage(e); NULL }
    )
  } else if (age_required) {
    age_err <- "Sample ID + Age metadata required (config$sample_meta_file)"
  }

  results <- list()

  write_private_df <- function(x, file) {
    ensure_dir(dirname(file))
    utils::write.csv(x, file, row.names = FALSE)
    file
  }

  run_one <- function(name, expr_fn) {
    cat("\n--- Clock:", name, "---\n")
    detail_dir <- file.path(clock_details_root, name)
    imp_dir <- file.path(clock_imputation_root, name)
    error_file <- file.path(detail_dir, paste0(name, "_clock_error.txt"))
    warnings_file <- file.path(detail_dir, paste0(name, "_clock_warnings.txt"))
    python_log_file <- file.path(detail_dir, paste0(name, "_clock_python_run.log"))
    for (d in c(detail_dir, imp_dir)) ensure_dir(d)

    res <- tryCatch(expr_fn(detail_dir, imp_dir), error = function(e) {
      ensure_dir(detail_dir)
      writeLines(conditionMessage(e), error_file)
      list(ok = FALSE, error = conditionMessage(e))
    })
    results[[name]] <<- res

    # QC and imputation details stay separate; every filename is clock-labeled.
    if (is.data.frame(res$coverage)) {
      write_coverage_report(detail_dir, res$coverage,
                            filename = paste0(name, "_clock_coverage_report.csv"))
    }
    if (is.data.frame(res$imputation_details)) {
      write_clock_imputation_details(imp_dir, name, res$imputation_details)
    }
    if (is.data.frame(res$imputation_summary)) {
      write_private_df(res$imputation_summary,
                       file.path(imp_dir, paste0(name, "_clock_imputation_summary.csv")))
    }
    if (length(res$dropped_missing_age) > 0) {
      write_private_df(
        data.frame(SampleID = as.character(res$dropped_missing_age),
                   reason = "missing_age", stringsAsFactors = FALSE),
        file.path(detail_dir, paste0(name, "_clock_dropped_samples_missing_age.csv"))
      )
    }
    if (!is.null(res[["error"]])) writeLines(res[["error"]], error_file)
    if (length(res[["errors"]]) > 0) writeLines(res[["errors"]], warnings_file)
    if (length(res[["python_log"]]) > 0) writeLines(res[["python_log"]], python_log_file)

    status <- if (isTRUE(res$ok)) "OK" else paste0("FAILED/INCOMPLETE",
      if (!is.null(res[["error"]])) paste0(": ", res[["error"]]) else "")
    cat("Result:", status, "\nDetails:", detail_dir, "\n")
    invisible(res)
  }

  # Geominne
  if (isTRUE(config$clock_geominne_organage)) {
    run_one("geominne_organage", function(detail_dir, imp_dir) {
      if (is.null(age_df)) stop(age_err %||% "Sample ID + Age metadata required for Geominne")
      run_geominne_clock(
        sample_assay_mat, age_df, detail_dir, imp_dir,
        asset_paths, clocks_value_col,
        aliases = aliases, reference_medians = reference_medians,
        strategy = strategy, absent_fill = absent_fill,
        knn_k = clock_knn_k, knn_scale = clock_knn_scale,
        knn_weighted = clock_knn_weighted
      )
    })
  }

  # Kuo PAC
  if (isTRUE(config$clock_kuo_pac)) {
    run_one("kuo_pac", function(detail_dir, imp_dir) {
      if (is.null(age_df)) stop(age_err %||% "Sample ID + Age metadata required for Kuo PAC")
      run_kuo_pac_clock(
        sample_assay_mat, age_df, detail_dir, imp_dir,
        asset_paths, clocks_value_col,
        aliases = aliases, reference_medians = reference_medians,
        strategy = strategy, absent_fill = absent_fill,
        knn_k = clock_knn_k, knn_scale = clock_knn_scale,
        knn_weighted = clock_knn_weighted
      )
    })
  }

  # Garst ProtFI/ProtMort
  if (isTRUE(config$clock_garst_protfi)) {
    run_one("garst_protfi", function(detail_dir, imp_dir) {
      if (is.null(age_df)) stop(age_err %||% "Sample ID + Age metadata required for Garst ProtFI")
      run_garst_clock(
        sample_assay_mat, age_df, detail_dir, imp_dir,
        asset_paths, clocks_value_col,
        impute_k = config$garst_impute_k %||% 5,
        scale = config$garst_scale %||% TRUE,
        aliases = aliases, reference_medians = reference_medians,
        strategy = strategy,
        knn_scale = clock_knn_scale, knn_weighted = clock_knn_weighted
      )
    })
  }

  # ProtPhenoAge
  if (isTRUE(config$clock_protphenoage)) {
    run_one("protphenoage", function(detail_dir, imp_dir) {
      run_protphenoage_clock(
        sample_assay_mat, detail_dir, imp_dir, asset_paths, clocks_value_col,
        python_bin = config$python_bin %||% "python3",
        age_df = age_df, aliases = aliases
      )
    })
  }

  # ----------------------------------------------------------------------------
  # One combined private clock result file (clock-labeled columns)
  # ----------------------------------------------------------------------------
  combine_clock_results <- function(results) {
    usable <- results[vapply(results, function(r) {
      is.data.frame(r$results) && nrow(r$results) > 0
    }, logical(1))]
    if (length(usable) == 0) return(NULL)

    base_ids <- unique(unlist(lapply(usable, function(r) {
      as.character(r$results$SampleID)
    }), use.names = FALSE))
    base_ids <- base_ids[!is.na(base_ids) & nzchar(base_ids)]
    out <- data.frame(SampleID = base_ids, stringsAsFactors = FALSE)

    # One shared Age column; take the first clock that supplies it.
    age_values <- rep(NA_real_, nrow(out))
    for (nm in names(usable)) {
      d <- usable[[nm]]$results
      if (!"Age" %in% names(d)) next
      ids <- as.character(d$SampleID)
      vals <- suppressWarnings(as.numeric(d$Age))
      idx <- match(out$SampleID, ids)
      found <- !is.na(idx)
      age_values[found] <- vals[idx[found]]
      if (any(found)) break
    }
    out$Age <- age_values

    for (nm in names(usable)) {
      d <- usable[[nm]]$results
      if (nm == "protphenoage" && "protphenoage" %in% names(d)) {
        names(d)[names(d) == "protphenoage"] <- "estimate"
      }
      value_cols <- setdiff(names(d), c("SampleID", "Age"))
      if (length(value_cols) == 0) next
      prefix <- paste0(nm, "_")
      new_names <- ifelse(startsWith(value_cols, prefix), value_cols,
                          paste0(prefix, value_cols))
      d2 <- d[, c("SampleID", value_cols), drop = FALSE]
      names(d2) <- c("SampleID", new_names)
      d2 <- d2[!duplicated(d2$SampleID), , drop = FALSE]
      out <- merge(out, d2, by = "SampleID", all.x = TRUE, sort = FALSE)
    }
    out <- out[match(base_ids, out$SampleID), , drop = FALSE]
    rownames(out) <- NULL
    out
  }

  combined_clocks <- combine_clock_results(results)
  if (is.null(combined_clocks)) {
    combined_clocks <- data.frame(SampleID = character(), Age = numeric(),
                                  stringsAsFactors = FALSE)
  }
  combined_clock_file <- write_private_df(
    combined_clocks,
    file.path(paths$private_analysis_ready, "Olink_clocks.csv")
  )

  clock_readme <- c(
    "# Olink clock results",
    "",
    "PRIVATE / QUARANTINED. Do not share.",
    "",
    "File: `Olink_clocks.csv`",
    "One row per analysis-eligible SampleID. A single shared `Age` column is",
    "included when age metadata are available. All non-key columns are prefixed",
    "with the exact clock key used by the pipeline.",
    "",
    "## Column groups",
    "- `garst_protfi_*`: Garst ProtFI/ProtMort frailty/mortality scores (NOT ages).",
    "  `*_age_residual` values are exploratory within-cohort residuals.",
    "- `geominne_organage_gen1_hazard_*`: hazard-like predictions (NOT ages).",
    "- `geominne_organage_gen2_years_*`: exploratory age estimates in years.",
    "- `geominne_organage_gen2_minus_age_*`: clock minus Age.",
    "- `kuo_pac_PAC_proteomic_age`: PAC proteomic age in years.",
    "- `kuo_pac_PAC_minus_age`: clock minus Age.",
    "- `protphenoage_estimate`: ProtPhenoAge estimate in years.",
    "- `protphenoage_minus_age`: clock minus Age.",
    "",
    "## Interpretation",
    "Only age-type columns should be read as years. Geominne gen1 and Garst",
    "ProtFI/ProtMort are scores, not ages. All estimates are exploratory QC",
    "outputs, not validated clinical measurements.",
    "",
    "Provenance and citations: `clocks/SOURCES.md` (vendored inside this pipeline folder)."
  )
  clock_readme_file <- file.path(paths$private_analysis_ready, "Olink_clocks_README.md")
  writeLines(clock_readme, clock_readme_file)
  cat("Combined clock results:", combined_clock_file, "\n")
  cat("Clock results README:", clock_readme_file, "\n")

  # ----------------------------------------------------------------------------
  # Shareable clock outputs (no SampleIDs): definitions, summaries, plots
  # ----------------------------------------------------------------------------
  defs_path <- write_clock_definitions(share_dir, cdp_filename(paths, "olink_clock_definitions.csv"))

  imp_cols <- c(
    "clock", "n_proteins_required", "n_proteins_in_panel",
    "imputation_used", "imputation_method", "n_proteins_imputed",
    "n_imputed_cells", "n_missing_cells", "n_samples_with_any_imputation",
    "n_proteins_missing_entirely", "n_proteins_partial_missing",
    "missing_proteins", "fill_assumption"
  )
  empty_imp_row <- function(name) {
    row <- as.list(setNames(rep(NA, length(imp_cols)), imp_cols))
    row$clock <- name
    row$imputation_used <- FALSE
    row$imputation_method <- "none"
    for (nm in c("n_proteins_required", "n_proteins_in_panel",
                 "n_proteins_imputed", "n_imputed_cells", "n_missing_cells",
                 "n_samples_with_any_imputation", "n_proteins_missing_entirely",
                 "n_proteins_partial_missing")) row[[nm]] <- 0L
    row$missing_proteins <- ""
    row$fill_assumption <- ""
    as.data.frame(row, stringsAsFactors = FALSE, check.names = FALSE)
  }
  imp_rows <- lapply(names(results), function(nm) {
    s <- results[[nm]]$imputation_summary
    if (is.null(s) || !is.data.frame(s) || nrow(s) == 0) return(empty_imp_row(nm))
    s <- as.data.frame(s, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"clock" %in% names(s)) s$clock <- nm
    for (col in imp_cols) if (!col %in% names(s)) s[[col]] <- NA
    s[1, imp_cols, drop = FALSE]
  })
  imp_summary <- if (length(imp_rows) > 0) {
    do.call(rbind, imp_rows)
  } else {
    as.data.frame(matrix(ncol = length(imp_cols), nrow = 0,
                         dimnames = list(NULL, imp_cols)), stringsAsFactors = FALSE)
  }
  rownames(imp_summary) <- NULL
  imp_summary_file <- file.path(share_dir, cdp_filename(paths, "olink_clock_imputation_summary.csv"))
  utils::write.csv(imp_summary, imp_summary_file, row.names = FALSE)

  clock_type <- c(
    geominne_organage = "gen1_hazard_like_not_age;gen2_age_years",
    kuo_pac = "age_years",
    garst_protfi = "frailty_and_mortality_scores_not_age",
    protphenoage = "age_years"
  )
  estimate_cols <- list(
    geominne_organage = "gen2_years_Adipose",
    kuo_pac = "PAC_proteomic_age",
    garst_protfi = c("ProtFI", "ProtMort"),
    protphenoage = "protphenoage"
  )
  n_scored <- function(nm, res) {
    d <- res$results
    if (is.null(d) || !is.data.frame(d)) return(NA_integer_)
    cols <- intersect(estimate_cols[[nm]], names(d))
    if (length(cols) == 0) return(NA_integer_)
    sum(!is.na(do.call(pmin, lapply(d[cols], as.numeric))))
  }
  imp_name_for <- function(nm) {
    if (identical(nm, "garst_protfi")) "garst_protfi_protmort" else nm
  }
  sum_rows <- lapply(names(results), function(nm) {
    r <- results[[nm]]
    imp_i <- match(imp_name_for(nm), imp_summary$clock)
    imp_val <- function(col) if (is.na(imp_i)) NA else imp_summary[[col]][imp_i]
    data.frame(
      clock = nm,
      status = if (isTRUE(r$ok)) "OK" else "FAILED/INCOMPLETE",
      quantity_type = clock_type[[nm]] %||% "",
      n_analysis_samples = length(analysis_sample_ids),
      n_samples_assay_ready = nrow(sample_assay_mat),
      n_samples_scored = n_scored(nm, r),
      n_dropped_missing_age = length(r$dropped_missing_age %||% character(0)),
      n_proteins_required = imp_val("n_proteins_required"),
      n_proteins_in_panel = imp_val("n_proteins_in_panel"),
      n_proteins_imputed = imp_val("n_proteins_imputed"),
      n_imputed_cells = imp_val("n_imputed_cells"),
      missing_proteins = imp_val("missing_proteins"),
      caveat = "Exploratory QC only; clock estimates are not validated here.",
      stringsAsFactors = FALSE
    )
  })
  clock_summary <- if (length(sum_rows) > 0) {
    do.call(rbind, sum_rows)
  } else {
    data.frame(clock = character(), status = character(), quantity_type = character(),
               n_analysis_samples = integer(), n_samples_assay_ready = integer(),
               n_samples_scored = integer(), n_dropped_missing_age = integer(),
               n_proteins_required = integer(), n_proteins_in_panel = integer(),
               n_proteins_imputed = integer(), n_imputed_cells = integer(),
               missing_proteins = character(), caveat = character(), stringsAsFactors = FALSE)
  }
  rownames(clock_summary) <- NULL
  clock_summary_file <- file.path(share_dir, cdp_filename(paths, "olink_clock_summary.csv"))
  utils::write.csv(clock_summary, clock_summary_file, row.names = FALSE)

  if (isTRUE(config$clock_create_plots %||% TRUE)) {
    write_clock_age_plots(results, plot_dir = plot_dir)
  }

  cat("\nCombined clock results (PRIVATE, DO NOT SHARE):", combined_clock_file, "\n")
  cat("Clock QC details (PRIVATE, DO NOT SHARE):", clock_details_root, "\n")
  cat("Shareable clock summaries/plots:", share_dir, "\n")
  cat("Clock attribution/sources:", asset_paths$sources, "\n")
  invisible(list(results = results,
                 shareable_files = c(defs_path, imp_summary_file, clock_summary_file),
                 shareable_plot_dir = if (isTRUE(config$clock_create_plots %||% TRUE)) plot_dir else NULL))
}
