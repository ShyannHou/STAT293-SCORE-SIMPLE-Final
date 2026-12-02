# Profile design from Fan et al. (2022), Section 4. n0 pure nodes per group,
# with the remaining n - 3*n0 split among four mixed profiles. Keep indices
# alongside Pi so the simulation scripts can select the test pairs.
make_memberships <- function(n, n0 = floor(n / 6)) {
  K <- 3L
  if (3L * n0 >= n) {
    stop("n0 must leave room for mixed-membership nodes.")
  }

  pure <- rbind(
    matrix(rep(c(1, 0, 0), n0), ncol = K, byrow = TRUE),
    matrix(rep(c(0, 1, 0), n0), ncol = K, byrow = TRUE),
    matrix(rep(c(0, 0, 1), n0), ncol = K, byrow = TRUE)
  )

  mixed_profiles <- rbind(
    c(0.2, 0.6, 0.2),
    c(0.6, 0.2, 0.2),
    c(0.2, 0.2, 0.6),
    c(1 / 3, 1 / 3, 1 / 3)
  )

  n_mixed <- n - nrow(pure)
  group_sizes <- rep(n_mixed %/% 4L, 4L)
  if (n_mixed %% 4L > 0L) {
    group_sizes[seq_len(n_mixed %% 4L)] <-
      group_sizes[seq_len(n_mixed %% 4L)] + 1L
  }

  mixed <- do.call(
    rbind,
    lapply(seq_len(4L), function(g) {
      matrix(rep(mixed_profiles[g, ], group_sizes[g]),
             ncol = K, byrow = TRUE)
    })
  )

  Pi <- rbind(pure, mixed)
  rownames(Pi) <- paste0("node_", seq_len(n))

  starts <- 3L * n0 + cumsum(c(1L, head(group_sizes, -1L)))
  mixed_indices <- lapply(seq_len(4L), function(g) {
    starts[g]:(starts[g] + group_sizes[g] - 1L)
  })

  list(
    Pi = Pi,
    pure_indices = list(
      community_1 = seq_len(n0),
      community_2 = n0 + seq_len(n0),
      community_3 = 2L * n0 + seq_len(n0)
    ),
    mixed_indices = mixed_indices
  )
}

# K-by-K connectivity matrix, with unit diagonal and off-diagonals rho/|i-j|.
make_connectivity_matrix <- function(K = 3L, rho = 0.2) {
  P <- diag(K)
  for (i in seq_len(K)) {
    for (j in seq_len(K)) {
      if (i != j) {
        P[i, j] <- rho / abs(i - j)
      }
    }
  }
  P
}

# Model 1, eq. (10). theta is the report's eta and scales all edge probabilities.
# n and n0 select the profile counts, rho sets cross-community connectivity,
# and seed fixes the draw when supplied. Keep A, H, and the profile indices.
simulate_mmsb <- function(n = 400L, n0 = floor(n / 6),
                          theta = 0.5, rho = 0.2,
                          seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  membership <- make_memberships(n = n, n0 = n0)
  Pi <- membership$Pi
  P <- make_connectivity_matrix(K = ncol(Pi), rho = rho)
  H <- theta * Pi %*% P %*% t(Pi)
  diag(H) <- 0
  H <- pmin(pmax(H, 0), 1)

  A <- matrix(0, n, n)
  upper <- upper.tri(A)
  A[upper] <- rbinom(sum(upper), size = 1, prob = H[upper])
  A <- A + t(A)

  list(
    A = A,
    H = H,
    Pi = Pi,
    P = P,
    pure_indices = membership$pure_indices,
    mixed_indices = membership$mixed_indices,
    theta = theta,
    rho = rho
  )
}

# Model 2, eq. (6). With n nodes and n0 pure nodes per group, draw degree
# scales using r = sqrt(r2). rho and seed have the same roles as in simulate_mmsb.
# The result includes A, H, the memberships and indices, and the drawn theta.
simulate_dcmm <- function(n = 400L, n0 = floor(n / 6),
                          r2 = 0.5, rho = 0.2,
                          seed = NULL,
                          target_profiles = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  if (r2 <= 0 || r2 > 1) {
    stop("r2 must lie in (0, 1].")
  }

  membership <- make_memberships(n = n, n0 = n0)
  Pi <- membership$Pi
  if (!is.null(target_profiles)) {
    for (entry in target_profiles) {
      Pi[entry$index, ] <- entry$profile
    }
  }

  P <- make_connectivity_matrix(K = ncol(Pi), rho = rho)
  r <- sqrt(r2)
  inverse_theta <- runif(n, min = 1 / r, max = 2 / r)
  theta <- 1 / inverse_theta
  Theta <- diag(theta, nrow = n)
  H <- Theta %*% Pi %*% P %*% t(Pi) %*% Theta
  diag(H) <- 0
  H <- pmin(pmax(H, 0), 1)

  A <- matrix(0, n, n)
  upper <- upper.tri(A)
  A[upper] <- rbinom(sum(upper), size = 1, prob = H[upper])
  A <- A + t(A)

  list(
    A = A,
    H = H,
    Pi = Pi,
    P = P,
    theta = theta,
    pure_indices = membership$pure_indices,
    mixed_indices = membership$mixed_indices,
    r2 = r2,
    rho = rho
  )
}

# Generate one controlled DCMM graph and its latent parameters.
# The setting and repetition determine the seed shared across methods.
generate_controlled_network <- function(n, target_degree, c, alternative, repetition, setting_id) {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  graph_seed <- 293500000+setting_id*10000+repetition
  set.seed(graph_seed)
  Pi <- make_memberships(n,floor(n/6))$Pi
  Pi[1,] <- c(.2,.6,.2)
  Pi[2,] <- if(alternative) c(0,1,0) else Pi[1,]
  Pi[3,] <- if(alternative) c(.6,.4,0) else Pi[1,]
  U <- runif(n,1,c)
  Z0 <- Pi/U
  P <- make_connectivity_matrix(3)
  base_H <- tcrossprod(Z0 %*% P,Z0)
  base_degree <- (sum(base_H)-sum(diag(base_H)))/n
  density_scale <- target_degree/base_degree
  H <- density_scale*base_H
  diag(H) <- 0
  stopifnot(min(H)>=0,max(H)<=1,
            abs(mean(rowSums(H))-target_degree)<1e-8)
  A <- matrix(0,n,n)
  upper <- upper.tri(A)
  A[upper] <- rbinom(sum(upper),1,H[upper])
  A <- A+t(A)
  list(A=A,H=H,Pi=Pi,P=P,Z0=Z0,U=U,density_scale=density_scale,graph_seed=graph_seed)
}
