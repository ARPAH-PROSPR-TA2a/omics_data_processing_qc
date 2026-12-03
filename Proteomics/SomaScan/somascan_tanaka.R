# somascan_tanaka.R - Tanaka 76-protein proteomic age clock.
#
# Source model: Tanaka et al., Aging Cell 2018 (Table S4), vendored as
# annotations/tanaka_76_weights.csv. The published score is
#
#   Predicted_Age = intercept + sum(weight_i * log10(RFU_i))
#
# The table's intercept is used as published (no recalibration). On data from a
# different assay version/cohort the absolute score carries a calibration
# offset; this is reported, not corrected.
#
# Missing proteins are handled the same way as the Olink clock pipeline:
# partial missingness is KNN-imputed, and a required protein absent from the
# panel is set to 0 on the log10 scale (so 0 * weight = 0).

# Read the vendored weights. Returns the intercept and the 76 protein terms.
load_tanaka_weights <- function(path) {
  if (!file.exists(path)) {
    stop("Tanaka weights file not found: ", path,
         "\nRun: Rscript Code/pipeline/annotations/build_tanaka_weights.R")
  }
  w <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  need <- c("Term", "SomaId", "Gene", "Weight", "Is_Intercept")
  missing <- setdiff(need, names(w))
  if (length(missing) > 0) {
    stop("Tanaka weights file is missing column(s): ", paste(missing, collapse = ", "))
  }
  w$Is_Intercept <- as.integer(w$Is_Intercept)
  w$Weight <- as.numeric(w$Weight)
  ic <- w$Weight[w$Is_Intercept == 1L]
  if (length(ic) != 1L || !is.finite(ic)) {
    stop("Tanaka weights file must contain exactly one finite intercept row.")
  }
  terms <- w[w$Is_Intercept == 0L, , drop = FALSE]
  if (nrow(terms) != 76L) {
    stop("Tanaka weights file must contain 76 protein terms; found ", nrow(terms))
  }
  list(intercept = as.numeric(ic), terms = terms, file = path)
}

# SeqId.11102.22_3 -> seq.11102.22 (the v4.1/v5 AptName).
tanaka_term_to_aptname <- function(term) {
  x <- sub("^SeqId[.]", "", as.character(term))
  x <- sub("_[0-9]+$", "", x)
  paste0("seq.", x)
}

# Map the model's identifiers onto the ADAT analyte table. AptName is primary
# (it survives SomaId changes between assay versions); SomaId is the fallback
# (e.g. ALB, whose v4.1 aptamer changed).
map_tanaka_to_seqid <- function(terms, ai) {
  apt <- vapply(terms$Term, tanaka_term_to_aptname, character(1))
  seq_apt <- ai$SeqId[match(apt, ai$AptName)]
  seq_som <- ai$SeqId[match(terms$SomaId, ai$SomaId)]

  seqid <- ifelse(!is.na(seq_apt), seq_apt, seq_som)
  mapped_by <- ifelse(!is.na(seq_apt), "aptname",
                      ifelse(!is.na(seq_som), "somaid", NA_character_))

  # AptName and SomaId often point at alternate aptamers for the same protein
  # after an assay-version update (e.g. PRL 2585-2 vs 10967-12). Only warn when
  # the two identifiers resolve to different genes: a genuine conflict.
  gene_col <- intersect(c("EntrezGeneSymbol", "GeneName", "Target", "Gene"),
                        names(ai))[1]
  diff_seq <- !is.na(seq_apt) & !is.na(seq_som) & seq_apt != seq_som
  if (!is.na(gene_col)) {
    gene_apt <- toupper(trimws(as.character(ai[[gene_col]][match(seq_apt, ai$SeqId)])))
    gene_som <- toupper(trimws(as.character(ai[[gene_col]][match(seq_som, ai$SeqId)])))
    conflict <- diff_seq & !is.na(gene_apt) & !is.na(gene_som) & gene_apt != gene_som
  } else {
    conflict <- diff_seq
  }
  if (any(conflict)) {
    warning("Tanaka term(s) where AptName and SomaId resolve to different genes; ",
            "using AptName: ", paste(terms$Term[conflict], collapse = ", "),
            call. = FALSE)
  }

  out <- terms
  out$AptName <- apt
  out$SeqId <- seqid
  out$mapped_by <- mapped_by
  out
}

# Compute the Tanaka score from the imputed log2 analysis-ready matrix.
compute_tanaka <- function(ar_matrix, seqids, weights, mapped, dat, config,
                           k = 10, scale = TRUE, weighted = TRUE) {
  sid_col <- config$sample_id_col
  sid <- as.character(ar_matrix[[1]])
  seqids <- as.character(seqids)
  mat <- as.matrix(ar_matrix[, seqids, drop = FALSE])
  rownames(mat) <- sid
  storage.mode(mat) <- "double"

  ok <- !is.na(mapped$SeqId)
  if (!any(ok)) {
    stop("None of the 76 Tanaka proteins map to this ADAT; check the assay ",
         "version/identifiers and annotations/tanaka_76_weights.csv.")
  }

  # Defensive: if two model terms resolve to the same SeqId, sum their weights.
  agg <- stats::aggregate(mapped$Weight[ok],
                          by = list(SeqId = mapped$SeqId[ok]), FUN = sum)
  names(agg)[2] <- "Weight"
  required <- as.character(agg$SeqId)
  wvec <- as.numeric(agg$Weight)

  prep <- prepare_tanaka_matrix(mat, required, k = k, scale = scale,
                                weighted = weighted)

  log10_mat <- prep$data / log2(10)
  score <- as.numeric(weights$intercept + log10_mat %*% wvec)

  idx <- match(sid, as.character(dat[[sid_col]]))
  age <- dat$Age[idx]
  sex_f <- dat$Sex_F[idx]
  gap <- score - age

  scores <- data.frame(
    SampleId = sid,
    Age = age,
    Sex_F = sex_f,
    Tanaka_Predicted_Age = score,
    Tanaka_AgeGap = gap,
    n_terms_used = as.integer(rowSums(!is.na(prep$data))),
    n_terms_zero_filled = length(prep$missing_entirely),
    n_terms_knn = length(prep$partial_missing),
    complete = is.finite(score),
    stringsAsFactors = FALSE
  )

  coverage <- mapped
  coverage$present_in_panel <- coverage$SeqId %in% colnames(mat)
  coverage$fill_method <- ifelse(
    is.na(coverage$SeqId), "unmapped",
    ifelse(coverage$SeqId %in% prep$missing_entirely, "zero",
           ifelse(coverage$SeqId %in% prep$partial_missing, "knn", "none"))
  )
  coverage$n_imputed_cells <- 0L
  if (nrow(prep$details) > 0) {
    for (i in seq_len(nrow(coverage))) {
      if (is.na(coverage$SeqId[i])) next
      coverage$n_imputed_cells[i] <- sum(
        prep$details$SeqId == coverage$SeqId[i] & prep$details$filled
      )
    }
  }

  n_complete <- sum(is.finite(score))
  r <- NA_real_
  if (sum(is.finite(score) & !is.na(age)) > 2) {
    r <- stats::cor(score, age, use = "complete.obs")
  }

  summary <- data.frame(
    n_samples = length(sid),
    n_complete = n_complete,
    n_age_available = sum(!is.na(age)),
    mean_age = mean(age, na.rm = TRUE),
    sd_age = stats::sd(age, na.rm = TRUE),
    mean_predicted_age = mean(score, na.rm = TRUE),
    sd_predicted_age = stats::sd(score, na.rm = TRUE),
    mean_age_gap = mean(gap, na.rm = TRUE),
    sd_age_gap = stats::sd(gap, na.rm = TRUE),
    pearson_r = r,
    n_terms_required = length(required),
    n_terms_mapped = sum(ok),
    n_terms_unmapped = sum(!ok),
    n_terms_absent_zero_filled = length(prep$missing_entirely),
    n_terms_partial_knn = length(prep$partial_missing),
    intercept = weights$intercept,
    log_transform = "log10",
    weights_file = weights$file,
    stringsAsFactors = FALSE
  )

  list(scores = scores, coverage = coverage, summary = summary,
       imputation_summary = prep$summary, imputation_details = prep$details,
       mapping = mapped, intercept = weights$intercept,
       n_terms_required = length(required), n_terms_mapped = sum(ok))
}
