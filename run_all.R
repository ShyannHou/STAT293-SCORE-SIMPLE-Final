# Run from the submission root. Use --fresh to ignore all condition caches.
if (!file.exists("FinalReport.Rmd")) stop("Run from the submission root.")
if ("--fresh" %in% commandArgs(trailingOnly=TRUE)) Sys.setenv(STAT293_FRESH="1")
root <- getwd()

# Run one script with Rscript from the given folder; stop if it fails.
run <- function(directory, script) {
  setwd(file.path(root, directory))
  on.exit(setwd(root))
  message(directory, "/", script)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script)))
  if (status != 0L) stop("Could not complete ", directory, "/", script)
}

run(".", "00_requirements.R")
for (script in c("../tests/check_simple.R", "code/10_final_analysis.R",
                 "code/11_controlled_analysis.R", "code/20_figures.R",
                 "code/21_controlled_figures.R", "code/22_size_adjusted_power.R")) {
  run("SIMPLE_final", script)
}
run(".", "11_refresh_shared_inputs.R")
for (script in c("../tests/check_score.R", "code/10_run_dcbm_experiments.R",
                 "code/11_run_shared_experiments.R", "code/12_political_books.R",
                 "code/20_make_figures.R")) {
  run("SCORE_revised", script)
}
run(".", "12_score_mixed_membership.R")
rmarkdown::render("FinalReport.Rmd", quiet=TRUE)
