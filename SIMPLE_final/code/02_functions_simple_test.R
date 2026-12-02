# K largest-magnitude eigenpairs of symmetric A, with matching column order.
leading_eigensystem <- function(A, K) {
  eig <- eigen(A, symmetric = TRUE)
  keep <- order(abs(eig$values), decreasing = TRUE)[seq_len(K)]
  list(values = eig$values[keep], vectors = eig$vectors[, keep, drop = FALSE])
}

# One-step refinement in Fan et al. (2022), Section 3.3. Use A and the
# retained eigenpairs to estimate the correction for each entry of values.
refine_spiked_eigenvalues <- function(A, values, vectors) {
  H0 <- vectors %*% diag(values, nrow = length(values)) %*% t(vectors)
  W0 <- A - H0
  diag_w0_sq <- rowSums(W0^2)

  vapply(seq_along(values), function(k) {
    d_hat <- values[k]
    bias_term <- sum(vectors[, k]^2 * diag_w0_sq)
    denominator <- (1 / d_hat) + (bias_term / d_hat^3)
    1 / denominator
  }, numeric(1))
}

# Eigenvalue count for A from eq. (27), with an optional lower bound
# (use minimum = 2 for G). The main simulations supply the true K.
estimate_community_count <- function(A, minimum = 1L) {
  eig_values <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  max_degree <- max(rowSums(A))
  threshold_sq <- 2.01 * log(nrow(A)) * max_degree
  max(sum(eig_values^2 > threshold_sq), minimum)
}

# Numerical safeguard for Sigma. eigenvalue_floor sets the absolute cutoff
# for the positive-definite covariance used in the solve.
stabilize_covariance <- function(Sigma, eigenvalue_floor = 1e-10) {
  Sigma <- (Sigma + t(Sigma)) / 2
  sigma_eig <- eigen(Sigma, symmetric = TRUE)
  floor_value <- max(max(sigma_eig$values) * 1e-8, eigenvalue_floor)
  stable_values <- pmax(sigma_eig$values, floor_value)
  sigma_eig$vectors %*%
    diag(stable_values, nrow = length(stable_values)) %*%
    t(sigma_eig$vectors)
}

# Section 3.3 plug-in quantities from A and its retained eigenpairs:
# corrected eigenvalues, fitted signal, residuals, and squared residuals.
estimate_signal_and_variance <- function(A, values, vectors) {
  refined_values <- refine_spiked_eigenvalues(A, values, vectors)
  H_hat <- vectors %*%
    diag(refined_values, nrow = length(refined_values)) %*%
    t(vectors)
  W_hat <- A - H_hat
  sigma_sq <- W_hat^2
  diag(sigma_sq) <- 0
  list(
    refined_values = refined_values,
    H_hat = H_hat,
    W_hat = W_hat,
    sigma_sq = sigma_sq
  )
}

# Eq. (28) for the raw row difference at nodes i and j of A. Plug in the
# retained eigenpairs and residual variances. Denominators use raw d-hat;
# refined d is only for residual reconstruction (Section 3.3). The K-by-K
# estimate uses eigenvalue_floor for the solve.
estimate_sigma1 <- function(A, i, j, values, vectors,
                            eigenvalue_floor = 1e-10) {
  K <- length(values)
  plug_in <- estimate_signal_and_variance(A, values, vectors)
  refined_values <- plug_in$refined_values
  W_hat <- plug_in$W_hat
  sigma_sq <- plug_in$sigma_sq

  Sigma <- matrix(0, K, K)
  pair_weights <- sigma_sq[i, ] + sigma_sq[j, ]

  for (a in seq_len(K)) {
    for (b in seq_len(K)) {
      average_term <- sum(pair_weights * vectors[, a] * vectors[, b])
      shared_edge_term <- sigma_sq[i, j] * (
        vectors[j, a] * vectors[i, b] +
          vectors[i, a] * vectors[j, b]
      )
      Sigma[a, b] <-
        (average_term - shared_edge_term) /
        (values[a] * values[b])
    }
  }

  Sigma_stable <- stabilize_covariance(Sigma, eigenvalue_floor)

  list(
    Sigma = Sigma_stable,
    refined_values = refined_values,
    residual = W_hat
  )
}


# Ratio covariance for nodes i and j of A. Eq. (22) gives the coefficients
# below, and eq. (29) combines their edge variances with raw sample eigenvalue
# denominators. Needs at least two retained eigenpairs. The result holds the stabilized covariance
# (with eigenvalue_floor), refined eigenvalues, and residuals.
estimate_sigma2 <- function(A, i, j, values, vectors,
                            eigenvalue_floor = 1e-10) {
  K <- length(values)
  if (K < 2L) {
    stop("The degree-corrected SIMPLE test requires K >= 2.")
  }

  plug_in <- estimate_signal_and_variance(A, values, vectors)
  # Section 3.3: refinement is for residual variances; eq. (29) uses d-hat.
  d <- values
  sigma_sq <- plug_in$sigma_sq
  v1 <- vectors[, 1L]

  if (abs(v1[i]) < 1e-12 || abs(v1[j]) < 1e-12) {
    stop("The leading eigenvector is too close to zero at a tested node.")
  }

  q <- K - 1L
  coeff_i <- matrix(0, q, nrow(A))
  coeff_j <- matrix(0, q, nrow(A))

  for (a in seq_len(q)) {
    k <- a + 1L
    coeff_i[a, ] <-
      vectors[, k] / (d[k] * v1[i]) -
      vectors[i, k] * v1 / (d[1L] * v1[i]^2)
    coeff_j[a, ] <-
      -vectors[, k] / (d[k] * v1[j]) +
      vectors[j, k] * v1 / (d[1L] * v1[j]^2)
  }

  Sigma <- matrix(0, q, q)
  keep_i <- setdiff(seq_len(nrow(A)), j)
  keep_j <- setdiff(seq_len(nrow(A)), i)

  for (a in seq_len(q)) {
    for (b in seq_len(q)) {
      term_i <- sum(
        sigma_sq[i, keep_i] * coeff_i[a, keep_i] * coeff_i[b, keep_i]
      )
      term_j <- sum(
        sigma_sq[j, keep_j] * coeff_j[a, keep_j] * coeff_j[b, keep_j]
      )
      # Shared edge (i, j): combine coefficients before multiplying.
      shared_a <- coeff_i[a, j] + coeff_j[a, i]
      shared_b <- coeff_i[b, j] + coeff_j[b, i]
      shared <- sigma_sq[i, j] * shared_a * shared_b
      Sigma[a, b] <- term_i + term_j + shared
    }
  }

  list(
    Sigma = stabilize_covariance(Sigma, eigenvalue_floor),
    raw_Sigma = Sigma,
    refined_values = plug_in$refined_values,
    residual = plug_in$W_hat
  )
}

# T in eq. (11) for nodes i and j of symmetric A, using K raw coordinates.
# Output includes T, its p-value, the 5% decision, eigenvalues, and covariance.
simple_mmsb_test <- function(A, i, j, K = 3L) {
  spectral <- leading_eigensystem(A, K)
  covariance <- estimate_sigma1(
    A = A,
    i = i,
    j = j,
    values = spectral$values,
    vectors = spectral$vectors
  )

  delta <- spectral$vectors[i, ] - spectral$vectors[j, ]
  statistic <- as.numeric(
    t(delta) %*% solve(covariance$Sigma, delta)
  )
  p_value <- pchisq(statistic, df = K, lower.tail = FALSE)

  list(
    statistic = statistic,
    p_value = p_value,
    reject_05 = p_value < 0.05,
    eigenvalues = spectral$values,
    refined_eigenvalues = covariance$refined_values,
    covariance = covariance$Sigma
  )
}


# G in eq. (21) uses K - 1 spectral ratios from symmetric A.
# For nodes i and j, keep both ratio vectors alongside the test output.
simple_dcmm_test <- function(A, i, j, K = 3L) {
  spectral <- leading_eigensystem(A, K)
  covariance <- estimate_sigma2(
    A = A,
    i = i,
    j = j,
    values = spectral$values,
    vectors = spectral$vectors
  )

  ratios_i <- spectral$vectors[i, 2:K] / spectral$vectors[i, 1L]
  ratios_j <- spectral$vectors[j, 2:K] / spectral$vectors[j, 1L]
  delta <- ratios_i - ratios_j
  statistic <- as.numeric(
    t(delta) %*% solve(covariance$Sigma, delta)
  )
  p_value <- pchisq(statistic, df = K - 1L, lower.tail = FALSE)

  list(
    statistic = statistic,
    p_value = p_value,
    reject_05 = p_value < 0.05,
    eigenvalues = spectral$values,
    refined_eigenvalues = covariance$refined_values,
    covariance = covariance$Sigma,
    ratios_i = ratios_i,
    ratios_j = ratios_j
  )
}
