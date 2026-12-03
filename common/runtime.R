# Run independent graph replicates. Windows uses the serial implementation.
replicate_graphs <- function(repetitions, run, workers=5L) {
  indices <- seq_len(repetitions)
  available <- parallel::detectCores()
  if (is.na(available)) available <- 1L
  cores <- min(workers, available)
  if (.Platform$OS.type == "windows" || cores == 1L) return(lapply(indices, run))
  parallel::mclapply(indices, run, mc.cores=cores)
}

# TRUE if a cached result file exists and --fresh was not requested.
reuse_results <- function(file) {
  file.exists(file) && Sys.getenv("STAT293_FRESH") != "1"
}
