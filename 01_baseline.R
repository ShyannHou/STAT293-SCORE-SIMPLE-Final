## Experiment 1 — Baseline DCBM simulation

source("00_requirements.R")

baseline <- run_repeated_simulations(
  reps = 100,
  n = 500,
  K = 2,
  B = matrix(c(0.08, 0.02,
               0.02, 0.08), 2),
  sigma = 0.55,
  seed = 20261130
)

baseline_summary <- summarize_results(baseline)

write.csv(
  baseline,
  "SCORE_results/tables/baseline_raw.csv",
  row.names = FALSE
)

write.csv(
  baseline_summary,
  "SCORE_results/tables/baseline_summary.csv",
  row.names = FALSE
)

print(baseline_summary)


