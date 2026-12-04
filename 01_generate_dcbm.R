## Generate a degree-corrected block-model network.
##
## The default preserves the original max-scaled lognormal design used by
## Experiments 1, 3, 4, and 5. Experiment 2 uses bounded_mean_one and a fixed
## target_mean_degree so heterogeneity changes without changing expected
## average degree.

generate_dcbm <- function(
    n = 500,
    K = 2,
    B = matrix(c(0.08, 0.02,
                 0.02, 0.08), nrow = 2),
    sigma = 0.55,
    proportions = rep(1 / K, K),
    theta_max = 2.5,
    theta_method = c("max_scaled_lognormal", "bounded_mean_one"),
    target_mean_degree = NULL
) {
  theta_method <- match.arg(theta_method)
  
  stopifnot(n > 1, K >= 2, all(dim(B) == c(K, K)))
  stopifnot(length(proportions) == K, all(proportions >= 0))
  stopifnot(abs(sum(proportions) - 1) < 1e-8)
  stopifnot(sigma >= 0)
  
  community_sizes <- as.vector(rmultinom(1, size = n, prob = proportions))
  z <- sample(rep(seq_len(K), times = community_sizes))
  
  if (theta_method == "max_scaled_lognormal") {
    theta <- rlnorm(n, meanlog = -sigma^2 / 2, sdlog = sigma)
    theta <- theta / max(theta) * theta_max
  } else {
    if (sigma > 1) {
      stop("bounded_mean_one requires sigma in [0, 1].")
    }
    # A bounded, mean-one degree sequence. Random permutation makes degree
    # parameters independent of the community labels.
    theta <- 1 + sigma * (2 * ((seq_len(n) - 0.5) / n) - 1)
    theta <- sample(theta, size = n, replace = FALSE)
  }
  
  P <- outer(theta, theta) * B[z, z]
  diag(P) <- 0
  
  density_scale <- 1
  if (!is.null(target_mean_degree)) {
    stopifnot(length(target_mean_degree) == 1,
              is.finite(target_mean_degree), target_mean_degree > 0)
    current_mean <- mean(rowSums(P))
    if (!is.finite(current_mean) || current_mean <= 0) {
      stop("Cannot normalize a network with zero expected mean degree.")
    }
    density_scale <- target_mean_degree / current_mean
    P <- density_scale * P
    diag(P) <- 0
  }
  
  if (any(!is.finite(P)) || any(P > 1) || any(P < 0)) {
    stop("Invalid edge probabilities; adjust B, theta, or target_mean_degree.")
  }
  
  A <- matrix(0L, nrow = n, ncol = n)
  upper <- upper.tri(A)
  A[upper] <- rbinom(sum(upper), size = 1, prob = P[upper])
  A[lower.tri(A)] <- t(A)[lower.tri(A)]
  
  list(
    A = A,
    z = z,
    theta = theta,
    P = P,
    community_sizes = community_sizes,
    theta_method = theta_method,
    theta_cv = sd(theta) / mean(theta),
    target_mean_degree = target_mean_degree,
    expected_mean_degree = mean(rowSums(P)),
    density_scale = density_scale
  )
}
