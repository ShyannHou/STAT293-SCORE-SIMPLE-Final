## Run one replication of the project's original DCBM experiments.
## Partner-shared DCMM networks use experiments/06_partner_shared_comparison.R.

run_one_simulation <- function(
    n = 500,
    K = 2,
    B = matrix(c(0.08, 0.02,
                 0.02, 0.08), 2),
    sigma = 0.55,
    proportions = rep(1 / K, K),
    theta_method = "max_scaled_lognormal",
    target_mean_degree = NULL,
    seed = 1,
    score_nstart = 100
) {
  set.seed(seed)
  sim <- generate_dcbm(
    n = n, K = K, B = B, sigma = sigma,
    proportions = proportions,
    theta_method = theta_method,
    target_mean_degree = target_mean_degree
  )
  
  score_seed <- seed + 1000000
  fit <- SCORE(
    A = sim$A, K = K,
    truncation = log(n),
    nstart = score_nstart,
    seed = score_seed
  )
  evaluation <- evaluate_clustering(
    true_labels = sim$z,
    estimated_labels = fit$labels,
    K = K
  )
  
  data.frame(
    simulation_seed = seed,
    score_seed = score_seed,
    n = n,
    K = K,
    sigma = sigma,
    theta_method = theta_method,
    target_mean_degree = if (is.null(target_mean_degree)) NA_real_ else target_mean_degree,
    expected_mean_degree = sim$expected_mean_degree,
    density_scale = sim$density_scale,
    theta_cv = sim$theta_cv,
    error_rate = evaluation$error_rate,
    errors = evaluation$errors,
    evaluated_nodes = evaluation$evaluated_nodes,
    ari = evaluation$ari,
    average_degree = mean(rowSums(sim$A)),
    degree_sd = sd(rowSums(sim$A)),
    density = mean(sim$A[upper.tri(sim$A)])
  )
}
