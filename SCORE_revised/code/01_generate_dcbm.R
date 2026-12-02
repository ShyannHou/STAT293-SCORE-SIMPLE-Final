## Generate a DCBM network

generate_dcbm <- function(
    n = 500,
    K = 2,
    B = matrix(c(0.08, 0.02,
                 0.02, 0.08), nrow = 2),
    sigma = 0.55,
    proportions = rep(1 / K, K),
    theta_max = 2.5
) {

  # Check inputs
  stopifnot(n > 1)
  stopifnot(K >= 2)
  stopifnot(all(dim(B) == c(K, K)))
  stopifnot(length(proportions) == K)
  stopifnot(all(proportions >= 0))
  stopifnot(abs(sum(proportions) - 1) < 1e-8)

  # Generate community sizes
  community_sizes <- as.vector(
    rmultinom(1, size = n, prob = proportions)
  )

  # Assign true community labels
  z <- rep(seq_len(K), times = community_sizes)

  # Randomize node ordering
  z <- sample(z)

  # Generate heterogeneous degree parameters
  theta <- rlnorm(
    n,
    meanlog = -sigma^2 / 2,
    sdlog = sigma
  )

  # Scale degree parameters
  theta <- theta / max(theta) * theta_max

  # Construct edge probability matrix
  P <- outer(theta, theta) * B[z, z]

  # Ensure probabilities are valid
  if (any(!is.finite(P)) ||
      any(P > 1) ||
      any(P < 0)) {
    stop("Invalid edge probabilities.")
  }

  # Generate an undirected adjacency matrix
  A <- matrix(0L, nrow = n, ncol = n)

  upper <- upper.tri(A)

  A[upper] <- rbinom(
    sum(upper),
    size = 1,
    prob = P[upper]
  )

  # Mirror upper triangle
  A[lower.tri(A)] <- t(A)[lower.tri(A)]

  # Return network and underlying parameters
  list(
    A = A,
    z = z,
    theta = theta,
    P = P,
    community_sizes = community_sizes
  )
}
