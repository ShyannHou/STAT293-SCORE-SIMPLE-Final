## Experiment 2 — Degree heterogeneity at fixed expected mean degree.
## The bounded mean-one theta design avoids the old confounding where
## max-scaling made networks sparser as sigma increased.

source("00_requirements.R")

sigma_values <- c(0, 0.3, 0.55, 0.8, 1.0)
target_degree <- 24.92
base_seed <- 20261202

heterogeneity_results <- purrr::map_dfr(sigma_values, function(s) {
  result <- run_repeated_simulations(
    reps = 100,
    n = 500,
    K = 2,
    B = matrix(c(0.08, 0.02,
                 0.02, 0.08), 2),
    sigma = s,
    theta_method = "bounded_mean_one",
    target_mean_degree = target_degree,
    seed = base_seed
  )
  result$sigma <- s
  result
})

heterogeneity_summary <- summarize_results(
  heterogeneity_results,
  group_vars = "sigma"
)

write.csv(heterogeneity_results,
          "SCORE_results/tables/heterogeneity_raw.csv", row.names = FALSE)
write.csv(heterogeneity_summary,
          "SCORE_results/tables/heterogeneity_summary.csv", row.names = FALSE)

p_heterogeneity <- plot_error(
  heterogeneity_summary,
  x_variable = "sigma",
  x_label = expression(sigma),
  title = "SCORE under degree heterogeneity at fixed expected degree"
)
print(p_heterogeneity)
ggplot2::ggsave(
  "SCORE_results/plots/heterogeneity_error.png",
  plot = p_heterogeneity, width = 8, height = 5
)
print(heterogeneity_summary)
