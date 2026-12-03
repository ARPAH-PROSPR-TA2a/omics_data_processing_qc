# somascan_qc_plots.R - additional QC diagnostic plots and a share-safe PCA
# plot builder (plots are rebuilt from masked scores so no real IDs are carried
# inside the ggplot objects).

qc_require_ggplot <- function() {
  require_pkg("ggplot2", "QC plots")
  require_pkg("rlang", "QC plots")
}

save_qc_plot <- function(plot, path, width = 7, height = 5, dpi = 150) {
  if (is.null(plot)) return(invisible(NULL))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(filename = path, plot = plot, width = width, height = height, dpi = dpi)
  invisible(path)
}

plot_lod_pass_prop <- function(lod) {
  if (is.null(lod) || is.null(lod$per_sample)) return(NULL)
  qc_require_ggplot()
  df <- data.frame(prop = lod$per_sample$proteins_pass_prop)
  df <- df[is.finite(df$prop), , drop = FALSE]
  if (nrow(df) == 0) return(NULL)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$prop)) +
    ggplot2::geom_histogram(bins = 30, fill = "#4C78A8", color = "white") +
    ggplot2::geom_vline(xintercept = QC_LOD_MIN_PROTEIN_FRAC,
                        linetype = "dashed", color = "#E45756") +
    ggplot2::labs(
      title = "Per-sample protein detection above LOD",
      subtitle = paste0("Dashed line = ", 100 * QC_LOD_MIN_PROTEIN_FRAC,
                        "% proteins required per sample"),
      x = "Fraction of proteins above LOD", y = "Samples"
    ) +
    ggplot2::theme_classic()
}

plot_norm_scales <- function(dat, config) {
  qc_require_ggplot()
  st <- config$sample_type_col
  sv <- config$sample_type_value
  cols <- c("NormScale_20", "NormScale_0_5", "NormScale_0_005")
  if (!all(cols %in% names(dat))) return(NULL)
  d <- dat[dat[[st]] == sv, cols, drop = FALSE]
  if (nrow(d) == 0) return(NULL)
  long <- data.frame(
    scale = factor(rep(cols, each = nrow(d)), levels = cols),
    value = c(d[[cols[1]]], d[[cols[2]]], d[[cols[3]]])
  )
  long <- long[is.finite(long$value), , drop = FALSE]
  if (nrow(long) == 0) return(NULL)
  ggplot2::ggplot(long, ggplot2::aes(x = .data$value)) +
    ggplot2::geom_histogram(bins = 30, fill = "#54A24B", color = "white") +
    ggplot2::geom_vline(xintercept = QC_NORM_LOWER, linetype = "dashed", color = "#E45756") +
    ggplot2::geom_vline(xintercept = QC_NORM_UPPER, linetype = "dashed", color = "#E45756") +
    ggplot2::facet_wrap(~scale, scales = "free_y") +
    ggplot2::labs(
      title = "Median-normalization scale factors",
      subtitle = paste0("Acceptable range: ", QC_NORM_LOWER, " to ", QC_NORM_UPPER),
      x = "NormScale", y = "Samples"
    ) +
    ggplot2::theme_classic()
}

plot_techrep_r <- function(techrep) {
  if (is.null(techrep) || is.null(techrep$results) || techrep$n_replicate_pairs == 0) {
    return(NULL)
  }
  qc_require_ggplot()
  r <- techrep$results$r
  r <- r[is.finite(r)]
  if (length(r) == 0) return(NULL)
  df <- data.frame(r = r)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$r)) +
    ggplot2::geom_histogram(bins = 30, fill = "#F58518", color = "white") +
    ggplot2::geom_vline(xintercept = QC_TECHREP_MIN_R,
                        linetype = "dashed", color = "#E45756") +
    ggplot2::labs(
      title = "Technical replicate Pearson correlations",
      subtitle = paste0("Dashed line = r ", QC_TECHREP_MIN_R),
      x = "Pearson r", y = "Replicate pairs"
    ) +
    ggplot2::theme_classic()
}

# Rebuild PCA plots from an already-computed score table. Used for the
# shareable plots so the ggplot objects only ever contain masked labels.
plot_pca_scores <- function(scores, color_vars, ve, pcs = c(1, 2)) {
  qc_require_ggplot()
  xcol <- paste0("PC", pcs[1])
  ycol <- paste0("PC", pcs[2])
  if (!all(c(xcol, ycol) %in% names(scores))) {
    stop("PCA score table is missing ", xcol, " / ", ycol)
  }
  ve_lbl <- function(k) {
    val <- if (length(ve) >= k) 100 * ve[k] else NA_real_
    sprintf("PC%d (%.1f%%)", k, val)
  }
  used <- intersect(color_vars, names(scores))
  plots <- list()
  for (cv in used) {
    dfp <- scores[!is.na(scores[[cv]]), , drop = FALSE]
    if (nrow(dfp) == 0) next
    nlev <- length(unique(dfp[[cv]]))
    p <- ggplot2::ggplot(
      dfp, ggplot2::aes(x = .data[[xcol]], y = .data[[ycol]], color = .data[[cv]])
    ) +
      ggplot2::geom_point(alpha = 0.75, size = 2) +
      ggplot2::labs(
        title = paste0("PCA colored by ", cv),
        x = ve_lbl(pcs[1]), y = ve_lbl(pcs[2])
      ) +
      ggplot2::theme_classic()
    if (nlev > 50) p <- p + ggplot2::theme(legend.position = "none")
    plots[[cv]] <- p
  }
  plots
}
