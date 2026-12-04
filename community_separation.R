## Experiment 3 — Community separation

source("00_requirements.R")

p_out_values <- c(
  0.005, 0.01, 0.02,
  0.04, 0.06, 0.08
)

separation_results <- purrr::map_dfr(
  p_out_values,
  function(p_out) {
    
    B <- matrix(
      c(0.08, p_out,
        p_out, 0.08),
      nrow = 2
    )
    
    result <- run_repeated_simulations(
      reps = 100,
      n = 500,
      K = 2,
      B = B,
      sigma = 0.55,
      seed = 20261203
    )
    
    result$p_out <- p_out
    result
  }
)

separation_summary <- summarize_results(
  separation_results,
  group_vars = "p_out"
)

write.csv(
  separation_summary,
  "SCORE_results/tables/separation_summary.csv",
  row.names = FALSE
)

print(separation_summary)

p_separation <- plot_error(
  separation_summary,
  x_variable = "p_out",
  x_label = expression(p[out]),
  title = "SCORE as communities become less separated"
)

print(p_separation)

ggplot2::ggsave(
  "SCORE_results/plots/separation_error.png",
  plot = p_separation,
  width = 8,
  height = 5
)
