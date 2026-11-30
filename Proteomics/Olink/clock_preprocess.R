# clock_preprocess.R - Preprocessing helpers for proteomic clock inputs
# - KNN imputation (samples x proteins matrix)
# - RINT (rank-based inverse normal transform) per protein column

#' Rank-based inverse normal transform (RINT) per column (protein)
#' @param mat Numeric matrix or data.frame (rows=samples, cols=proteins)
#' @return Matrix with same dims/names, RINT-transformed per column (NAs preserved)
rint_transform_matrix <- function(mat) {
  x <- as.matrix(mat)
  storage.mode(x) <- "double"
  out <- x
  for (j in seq_len(ncol(x))) {
    v <- x[, j]
    ok <- !is.na(v)
    n_ok <- sum(ok)
    if (n_ok == 0) next
    r <- rank(v[ok], ties.method = "average")
    q <- (r - 0.5) / n_ok
    # guard against 0/1 due to numerical issues
    q[q <= 0] <- 0.5 / n_ok
    q[q >= 1] <- 1 - 0.5 / n_ok
    out[ok, j] <- stats::qnorm(q)
    # if all same (sd 0) qnorm of 0.5 -> 0; acceptable
  }
  if (!is.null(colnames(x))) colnames(out) <- colnames(x)
  if (!is.null(rownames(x))) rownames(out) <- rownames(x)
  out
}

#' Z-score columns (proteins) using mean/sd from data (ignoring NAs)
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

#' KNN imputation for a samples x proteins matrix
#'
#' Imputes missing values using k nearest neighbor samples. Distances are
#' computed over features observed in both samples; optionally after column
#' scaling (recommended). Imputed value is the distance-weighted average of
#' neighbor values for that feature.
#'
#' @param mat Numeric matrix/data.frame (rows=samples, cols=proteins)
#' @param k Number of neighbors
#' @param scale Logical; scale columns (z-score, for distance) before computing distances
#' @param weighted Logical; use inverse-distance weights (else simple mean)
#' @return List with `data` (imputed matrix) and `info` (diagnostics)
knn_impute_matrix <- function(mat, k = 10, scale = TRUE, weighted = TRUE) {
  x <- as.matrix(mat)
  storage.mode(x) <- "double"
  n <- nrow(x)
  p <- ncol(x)
  if (n == 0 || p == 0) return(list(data = x, info = list(imputed = 0)))

  # matrix for distance computation
  xd <- if (isTRUE(scale)) zscore_matrix(x) else x

  imputed_count <- 0
  out <- x

  # Precompute: for efficiency with moderate sizes, compute pairwise distances row-wise on demand
  for (i in seq_len(n)) {
    miss <- which(is.na(x[i, ]))
    if (length(miss) == 0) next

    # distances from sample i to others
    dists <- rep(Inf, n)
    for (j in seq_len(n)) {
      if (j == i) next
      # features observed in both for distance
      common <- !is.na(xd[i, ]) & !is.na(xd[j, ])
      if (!any(common)) next
      diff <- xd[i, common] - xd[j, common]
      # mean squared difference over common features (scale-invariant to count)
      dists[j] <- sqrt(mean(diff * diff))
    }

    ord <- order(dists, na.last = NA)
    ord <- ord[is.finite(dists[ord])]
    if (length(ord) == 0) next

    for (m in miss) {
      # neighbors with observed value for feature m
      nb <- ord[!is.na(x[ord, m])]
      if (length(nb) == 0) next
      nb <- head(nb, k)
      vals <- x[nb, m]
      ds <- dists[nb]
      if (isTRUE(weighted)) {
        # inverse distance weights; handle zero distance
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

#' Convenience: impute then RINT per protein (ProtPhenoAge-style prep)
impute_rint_matrix <- function(mat, k = 10, scale = TRUE, weighted = TRUE) {
  imp <- knn_impute_matrix(mat, k = k, scale = scale, weighted = weighted)
  rint <- rint_transform_matrix(imp$data)
  list(data = rint, impute_info = imp$info)
}
