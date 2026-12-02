# Run from the project root. Refit SCORE on the original four shared settings
# and save graph-level assignment proportions for each mixed profile.
project <- normalizePath(".")
score_dir <- file.path(project, "SCORE_revised")
setwd(score_dir)
source("../common/runtime.R")
source("code/02_score_algorithm.R")
source("code/03_evaluation.R")
source("code/04_shared_network.R")

manifest <- read.csv("../results/network_manifest.csv")
reference <- read.csv("results/SCORE_shared_raw.csv")
manifest <- subset(manifest, n == 800 & c == 2)
manifest <- merge(manifest, reference[c("setting_id", "repetition", "errors",
                                        "same_cluster_A", "same_cluster_B")],
                  by = c("setting_id", "repetition"))
stopifnot(nrow(manifest) == 2000L, !anyDuplicated(manifest[c("setting_id", "repetition")]))

output_file <- file.path(project, "results", "score_mixed_assignments.csv")
if (reuse_results(output_file)) {
  previous <- read.csv(output_file)
  expected_keys <- paste(manifest$setting_id, manifest$repetition)
  actual_keys <- paste(previous$setting_id, previous$repetition)
  fractions <- previous[c("cluster1", "cluster2", "cluster3")]
  if (nrow(previous) == 9000L && setequal(actual_keys, expected_keys) &&
      all(is.finite(as.matrix(fractions))) &&
      all(abs(rowSums(fractions) - 1) < 1e-12)) {
    message("Using saved SCORE assignment proportions.")
    quit(save="no", status=0L)
  }
}

# Input: one manifest row. Output: one row per mixed profile on that graph,
# with matched SCORE labels summarized over the nodes carrying the profile.
evaluate_mixed <- function(row) {
  net <- get_shared_network(row$setting_id, row$repetition)
  stopifnot(net$graph_seed == row$graph_seed, net$score_seed == row$score_seed,
            max(abs(net$diagnostics - unlist(row[names(net$diagnostics)]))) < 1e-12)
  fit <- SCORE(net$A, net$K, nstart = 30, seed = net$score_seed)
  matched <- evaluate_clustering(net$pure_community, fit$labels, net$is_pure, net$K)
  stopifnot(matched$errors == row$errors,
            (fit$labels[1] == fit$labels[2]) == row$same_cluster_A,
            (fit$labels[1] == fit$labels[3]) == row$same_cluster_B)
  pi <- net$Pi[!net$is_pure, , drop = FALSE]
  assigned <- matched$aligned_labels[!net$is_pure]
  profile <- apply(pi, 1, paste, collapse = ", ")
  do.call(rbind, lapply(split(seq_along(assigned), profile), function(indices) {
    weights <- pi[indices[1], ]
    dominant <- which(weights == max(weights))
    proportions <- tabulate(assigned[indices], nbins = net$K) / length(indices)
    data.frame(setting_id = row$setting_id, repetition = row$repetition,
               degree = row$target_degree, alternative = row$alternative,
               profile = profile[indices[1]], nodes = length(indices),
               dominant = if (length(dominant) == 1) dominant else NA_integer_,
               cluster1 = proportions[1], cluster2 = proportions[2],
               cluster3 = proportions[3])
  }))
}

runs <- replicate_graphs(nrow(manifest), function(i) evaluate_mixed(manifest[i, ]))
stopifnot(all(vapply(runs, is.data.frame, logical(1))))
raw <- do.call(rbind, runs)
stopifnot(all(abs(rowSums(raw[c("cluster1", "cluster2", "cluster3")]) - 1) < 1e-12))
write.csv(raw, output_file, row.names = FALSE)
