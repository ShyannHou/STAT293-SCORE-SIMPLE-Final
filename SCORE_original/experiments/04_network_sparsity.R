## Experiment 4: Network Sparsity

source("00_requirements.R")

sparsity_values <- c(0.25, 0.5, 1, 1.5)

sparsity_results <- purrr::map_dfr(
  sparsity_values,
  function(c) {
    
    B <- c * matrix(
      c(0.08, 0.02,
        0.02, 0.08),
      nrow = 2
    )
    
    result <- run_repeated_simulations(
      reps = 100,
      n = 500,
      K = 2,
      B = B,
      sigma = 0.55,
      seed = 20261204
    )
    
    result$sparsity_factor <- c
    result
  }
)

sparsity_summary <- summarize_results(
  sparsity_results,
  group_vars = "sparsity_factor"
)

write.csv(
  sparsity_summary,
  "SCORE_results/tables/sparsity_summary.csv",
  row.names = FALSE
)

print(sparsity_summary)

p_sparsity <- plot_error(
  sparsity_summary,
  x_variable = "sparsity_factor",
  x_label = "Probability scaling factor",
  title = "SCORE under different network densities"
)
print(p_sparsity)

ggplot2::ggsave(
  "SCORE_results/plots/sparsity_error.png",
  plot = p_sparsity, width = 8, height = 5
)
