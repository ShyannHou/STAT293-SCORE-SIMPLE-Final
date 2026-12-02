# Run from the submission root after regenerating the SIMPLE results.
# Record shared simulation settings, p-values and graph seeds in one manifest.
simple <- "SIMPLE_final/results"
dir.create("results", showWarnings = FALSE)
raw <- read.csv(file.path(simple, "controlled_raw.csv"))
fields <- c("setting_id", "repetition", "n", "target_degree", "c", "alternative",
            "observed_degree", "max_probability", "density_scale", "theta_cv",
            "p_known", "p_estimated", "p_rotated_known", "p_rotated_estimated", "K_raw")
manifest <- raw[fields]
manifest$graph_seed <- 293500000 + manifest$setting_id * 10000 + manifest$repetition
manifest$score_seed <- 393500000 + manifest$setting_id * 10000 + manifest$repetition
manifest$K <- 3L
stopifnot(nrow(manifest) == 6000L,
          !anyDuplicated(manifest[c("setting_id", "repetition")]))
write.csv(manifest, "results/network_manifest.csv", row.names = FALSE)
