# Run the local SCORE experiments from the project root.
# Optional partner analyses run when their handoff paths are configured.

if (!file.exists("00_requirements.R")) {
  stop("Run this script from the Final_Project_updated project root.")
}

source("00_requirements.R")
dir.create("SCORE_results/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("SCORE_results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("SCORE_results/plots", recursive = TRUE, showWarnings = FALSE)

experiments <- c(
  "01_baseline.R",
  "02_degree_heterogeneity.R",
  "03_community_separation.R",
  "04_network_sparsity.R",
  "05_network_size.R"
)
for (experiment in experiments) {
  message("Running ", experiment)
  source(file.path("experiments", experiment), local = FALSE)
}

partner_root <- Sys.getenv("SCORE_PARTNER_DIR", "")
if (nzchar(partner_root)) {
  message("Running political-books SCORE analysis")
  Sys.setenv(SCORE_POLITICAL_BOOKS_DIR = file.path(partner_root, "01_political_books"))
  source("real_data/political_books.R", local = FALSE)
} else {
  message("Skipping political-books analysis; set SCORE_PARTNER_DIR to the unzipped STAT293_for_Zach folder.")
}

shared_dir <- Sys.getenv("SCORE_SHARED_DIR", "")
if (nzchar(shared_dir)) {
  message("Running partner shared-network comparison (2,000 networks)")
  source("experiments/06_partner_shared_comparison.R", local = FALSE)
} else {
  message("Skipping partner simulations; set SCORE_SHARED_DIR to STAT293_for_Zach/02_simulations to run them separately.")
}

message("Requested SCORE analyses completed.")
