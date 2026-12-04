## SCORE: Spectral Clustering on Ratios-of-Eigenvectors.
## Select the K eigenvectors with largest eigenvalue magnitude, form ratios
## against the first, truncate at +/-log(n), and cluster those coordinates.

SCORE <- function(A, K, truncation = log(nrow(A)),
                  nstart = 100, seed = 1) {
  n <- nrow(A)
  stopifnot(n == ncol(A), K >= 2, K <= n,
            isSymmetric(A), truncation > 0,
            nstart >= 1, is.finite(seed))
  
  eig <- eigen(A, symmetric = TRUE)
  idx <- order(abs(eig$values), decreasing = TRUE)[seq_len(K)]
  U <- eig$vectors[, idx, drop = FALSE]
  
  denominator <- U[, 1]
  eps <- 1e-10
  small <- abs(denominator) < eps
  denominator[small] <- ifelse(denominator[small] < 0, -eps, eps)
  
  ratios <- U[, 2:K, drop = FALSE] / denominator
  ratios <- pmax(pmin(ratios, truncation), -truncation)
  ratios[!is.finite(ratios)] <- 0
  
  # Seed each Lloyd start from K distinct ratio-coordinate rows. Passing a
  # scalar `centers = K` lets stats::kmeans sample observations that may have
  # identical ratio coordinates, which can create empty clusters. Retain the
  # best warning-free fit; retry starts that still empty a cluster.
  unique_ratios <- unique(ratios)
  if (nrow(unique_ratios) < K) {
    stop("Fewer than K distinct ratio coordinates; cannot form K clusters.")
  }
  
  set.seed(seed)
  best_km <- NULL
  rejected_starts <- 0L
  for (start in seq_len(nstart)) {
    centers <- unique_ratios[sample.int(nrow(unique_ratios), K), , drop = FALSE]
    start_warnings <- character()
    candidate <- withCallingHandlers(
      stats::kmeans(
        ratios,
        centers = centers,
        iter.max = 100,
        algorithm = "Lloyd"
      ),
      warning = function(w) {
        start_warnings <<- c(start_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    if (length(start_warnings)) {
      rejected_starts <- rejected_starts + 1L
      next
    }
    if (is.null(best_km) || candidate$tot.withinss < best_km$tot.withinss) {
      best_km <- candidate
    }
  }
  if (is.null(best_km)) {
    stop("All k-means starts produced warnings; inspect ratio coordinates.")
  }
  
  list(
    labels = best_km$cluster,
    ratios = ratios,
    eigenvalues = eig$values[idx],
    eigenvectors = U,
    kmeans = best_km,
    truncation = truncation,
    nstart = nstart,
    seed = seed,
    valid_starts = nstart - rejected_starts,
    rejected_starts = rejected_starts
  )
}
