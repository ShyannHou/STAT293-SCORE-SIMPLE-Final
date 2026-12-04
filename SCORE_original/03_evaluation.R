## Evaluate hard-label clustering. Set pure_mask=net$is_pure for mixed-
## membership networks; mixed nodes have no hard truth label and are excluded.

evaluate_clustering <- function(true_labels, estimated_labels,
                                pure_mask = rep(TRUE, length(true_labels)),
                                K = NULL) {
  stopifnot(length(true_labels) == length(estimated_labels),
            length(pure_mask) == length(true_labels), !anyNA(pure_mask))
  keep <- which(pure_mask)
  if (!length(keep)) stop("No nodes were selected for evaluation.")
  
  truth <- as.integer(true_labels[keep])
  estimate <- as.integer(estimated_labels[keep])
  if (is.null(K)) K <- max(truth)
  stopifnot(K >= 2, all(truth %in% seq_len(K)),
            all(estimate %in% seq_len(K)))
  
  tab <- table(
    factor(truth, levels = seq_len(K)),
    factor(estimate, levels = seq_len(K))
  )
  
  assignment <- clue::solve_LSAP(tab, maximum = TRUE)
  mapping <- integer(K)
  mapping[as.integer(assignment)] <- seq_len(K)
  aligned <- mapping[estimate]
  
  error_rate <- mean(aligned != truth)
  choose2 <- function(x) x * (x - 1) / 2
  nij <- sum(choose2(tab))
  ai <- sum(choose2(rowSums(tab)))
  bj <- sum(choose2(colSums(tab)))
  total <- choose2(length(truth))
  expected <- ai * bj / total
  maximum <- (ai + bj) / 2
  ari <- if (maximum == expected) 1 else
    (nij - expected) / (maximum - expected)
  
  list(
    error_rate = error_rate,
    ari = ari,
    errors = sum(aligned != truth),
    evaluated_nodes = length(keep),
    aligned_labels = aligned,
    evaluated_indices = keep,
    confusion_matrix = tab
  )
}

## Repeat independent replications with a deterministic seed per replication.
run_repeated_simulations <- function(reps = 100, seed = 20261130, ...) {
  purrr::map_dfr(seq_len(reps), function(r) {
    result <- run_one_simulation(..., seed = seed + r - 1)
    result$replication <- r
    result
  })
}

## Summaries include between-network SD and Monte Carlo SE of the mean.
summarize_results <- function(results, group_vars = character()) {
  dplyr::summarise(
    dplyr::group_by(
      results,
      dplyr::across(dplyr::all_of(group_vars))
    ),
    repetitions = dplyr::n(),
    mean_error = mean(error_rate),
    sd_error = sd(error_rate),
    mcse_error = sd_error / sqrt(repetitions),
    mean_ari = mean(ari),
    sd_ari = sd(ari),
    mcse_ari = sd_ari / sqrt(repetitions),
    mean_degree = mean(average_degree),
    mean_density = mean(density),
    mean_expected_degree = mean(expected_mean_degree),
    mean_theta_cv = mean(theta_cv),
    .groups = "drop"
  )
}
