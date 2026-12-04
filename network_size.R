## Experiment 5 — Network size (n = 800 bridges to the partner design)
source("00_requirements.R")

network_sizes <- c(250, 500, 800, 1000, 2000)
replication_counts <- c(100, 100, 100, 100, 50)
B <- matrix(c(0.08, 0.02, 0.02, 0.08), nrow = 2)

size_results <- purrr::map2_dfr(
  network_sizes,
  replication_counts,
  function(n_value, reps_value) {
    result <- run_repeated_simulations(
      reps = reps_value, n = n_value, K = 2, B = B, sigma = 0.55,
      seed = 20261205
    )
    result$n <- n_value
    result
  }
)

size_summary <- summarize_results(size_results, group_vars = "n")
write.csv(size_results, "SCORE_results/tables/size_raw.csv", row.names = FALSE)
write.csv(size_summary, "SCORE_results/tables/size_summary.csv", row.names = FALSE)
print(size_summary)

p_size <- plot_error(
  size_summary, x_variable = "n", x_label = "Number of nodes",
  title = "SCORE performance as network size increases"
)
print(p_size)
ggplot2::ggsave("SCORE_results/plots/size_error.png", plot = p_size,
                width = 8, height = 5)
