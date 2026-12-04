## Run SCORE on the partner's shared networks using the folder layout observed
## on this computer. This script can be sourced from any working directory.
project_dir <- "C:/Users/zacha/Downloads/Final_Project"
partner_root <- "C:/Users/zacha/Downloads/STAT293_for_Zach/STAT293_for_Zach"
shared_dir <- file.path(partner_root, "02_simulations")

requirements_file <- file.path(project_dir, "00_requirements.R")
if (!file.exists(requirements_file)) {
  stop("Project file not found: ", requirements_file)
}
source(requirements_file)

if (!dir.exists(shared_dir)) {
  stop(
    "Shared simulation folder not found: ", shared_dir,
    "\nCheck that STAT293_for_Zach was extracted into Downloads."
  )
}

output_dir <- file.path(project_dir, "SCORE_results", "partner_shared")
score_fun <- function(A, K, seed) {
  SCORE(A, K, truncation = log(nrow(A)), nstart = 100, seed = seed)
}

run_partner_comparison <- function() {
  old_dir <- getwd()
  on.exit(setwd(old_dir), add = TRUE)
  setwd(shared_dir)
  source("code/02_run_comparison.R")
  run_score_comparison(
    score_fun,
    setting_ids = c(2, 5, 11, 12),
    repetitions = seq_len(500),
    truncation = "ratio coordinates clipped to [-log(n), log(n)]",
    nstart = 100,
    output_dir = output_dir
  )
}

partner_results <- run_partner_comparison()
print(partner_results$summary)
