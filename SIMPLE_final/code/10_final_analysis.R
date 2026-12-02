# Run from SIMPLE_final with Rscript --vanilla code/10_final_analysis.R.
# Extends the midterm with separation, degree-heterogeneity, and sample-size checks.
source("../common/runtime.R")
source("../00_requirements.R")
source("../common/network_models.R")
source("code/02_functions_simple_test.R")
source("code/03_prepared_network.R")
dir.create("results", showWarnings = FALSE)

# Reuse the eigensystem and residual variances when testing several pairs.
# Shared helpers live in 03_prepared_network.R.

# One independent network. Profiles of nodes 1 and 2 are explicitly controlled.
# Return known-K and estimated-K results with the same null/alternative pair.
one_run <- function(n, r2, s, heterogeneity, repetition, setting_id) {
  set.seed(29300000 + setting_id * 10000 + repetition)
  membership <- make_memberships(n, floor(n / 6))
  Pi <- membership$Pi
  Pi[1, ] <- c(.2, .6, .2)
  Pi[2, ] <- c(s, 1 - 2*s, s)
  theta <- sqrt(r2) / runif(n, 1, heterogeneity)
  H <- tcrossprod((Pi %*% make_connectivity_matrix(3)) * theta, Pi * theta)
  stopifnot(all(H >= 0 & H <= 1))
  A <- matrix(0, n, n)
  upper <- upper.tri(A)
  A[upper] <- rbinom(sum(upper), 1, H[upper])
  A <- A + t(A)
  eig <- eigen(A, symmetric = TRUE)
  K_raw <- sum(eig$values^2 > 2.01 * log(n) * max(rowSums(A)))
  K_used <- max(K_raw, 2L)
  prepared <- prepare_network(A, 3, eig)
  known <- test_pair(prepared, 1, 2)
  estimated <- if (K_used == 3) known else test_pair(prepare_network(A, K_used, eig), 1, 2)
  data.frame(n, r2, s, heterogeneity, repetition,
             distance = sqrt(6) * abs(.2-s),
             null = abs(s-.2) < 1e-10, K_raw, K_used,
             G = known["statistic"], p_value = known["p_value"],
             estimated_p = estimated["p_value"],
             floor_active=known["floor_active"],
             mean_degree = mean(rowSums(A)))
}

settings <- unique(rbind(
  data.frame(n=420, r2=.55, s=c(.2,.15,.1,.05,0), heterogeneity=2),
  data.frame(n=c(800,1500), r2=.55, s=.2, heterogeneity=2),
  data.frame(n=420, r2=.55, s=.2, heterogeneity=c(1,4)),
  data.frame(n=1500, r2=.55, s=0, heterogeneity=2)
))
settings$setting_id <- seq_len(nrow(settings))
write.csv(settings, "results/final_simulation_settings.csv", row.names=FALSE)

results <- lapply(seq_len(nrow(settings)), function(k) {
  setting <- settings[k, ]
  cache <- sprintf("results/final_setting_%02d.csv", k)
  if (reuse_results(cache)) {
    stored <- read.csv(cache)
    matches <- nrow(stored)==500 &&
      all(stored$n==setting$n & stored$r2==setting$r2 &
          stored$s==setting$s & stored$heterogeneity==setting$heterogeneity) &&
      identical(sort(stored$repetition),seq_len(500))
    if (matches) return(stored)
  }
  message("Starting setting ", k)
  runs <- replicate_graphs(500, function(b) {
    do.call(one_run, c(as.list(setting), list(repetition=b)))
  }, workers=6L)
  stopifnot(all(vapply(runs,is.data.frame,logical(1))))
  output <- do.call(rbind, runs)
  write.csv(output, sprintf("results/final_setting_%02d.csv", k), row.names=FALSE)
  message("Finished setting ", k)
  output
})
stopifnot(all(vapply(results, is.data.frame, logical(1))))
raw <- do.call(rbind, results)
write.csv(raw, "results/final_simulation_raw.csv", row.names=FALSE)
summary <- raw |>
  dplyr::group_by(n,r2,s,heterogeneity,distance,null) |>
  dplyr::summarise(
    repetitions=dplyr::n(), rejection=mean(p_value<.05),
    mcse=sqrt(rejection*(1-rejection)/repetitions),
    estimated_rejection=mean(estimated_p<.05),
    K_correct=mean(K_raw==3), K_forced=mean(K_raw<2),
    mean_degree=mean(mean_degree), .groups="drop")
write.csv(summary, "results/final_simulation_summary.csv", row.names=FALSE)
print(summary, width=Inf)

# All book pairs, fixed K=2 as in Section 5.1. BY controls FDR under arbitrary
# dependence, assuming valid marginal p-values. Holm controls familywise error.
g <- igraph::read_graph("data/raw/polbooks.gml", "gml")
g <- igraph::simplify(igraph::as_undirected(g, mode="collapse"))
A <- as.matrix(igraph::as_adjacency_matrix(g, sparse=FALSE))
write.csv(A,"results/books_adjacency.csv",row.names=FALSE)
book_metadata <- data.frame(
  index=seq_len(nrow(A)),gml_id=igraph::V(g)$id,
  title=igraph::V(g)$label,label=igraph::V(g)$value,
  degree=igraph::degree(g))
write.csv(book_metadata,"results/books_for_SCORE.csv",row.names=FALSE)
prepared <- prepare_network(A, 2)
pair_indices <- t(combn(nrow(A), 2))
book_tests <- do.call(rbind, lapply(seq_len(nrow(pair_indices)), function(k) {
  i <- pair_indices[k,1]
  j <- pair_indices[k,2]
  output <- test_pair(prepared,i,j)
  stable <- test_pair(prepared,i,j, floor=1e-8)
  data.frame(i,j,G=output["statistic"],p_value=output["p_value"],
             p_floor_1e8=stable["p_value"],condition=output["condition"])
}))
book_tests$BY <- p.adjust(book_tests$p_value, "BY")
book_tests$Holm <- p.adjust(book_tests$p_value, "holm")
book_tests$label_i <- igraph::V(g)$value[book_tests$i]
book_tests$label_j <- igraph::V(g)$value[book_tests$j]
book_tests$title_i <- igraph::V(g)$label[book_tests$i]
book_tests$title_j <- igraph::V(g)$label[book_tests$j]
book_tests$pair_type <- vapply(seq_len(nrow(book_tests)), function(k) {
  paste(sort(c(book_tests$label_i[k], book_tests$label_j[k])),collapse="-")
}, character(1))
write.csv(book_tests,"results/political_books_pairwise.csv",row.names=FALSE)
book_summary <- book_tests |>
  dplyr::group_by(pair_type) |>
  dplyr::summarise(pairs=dplyr::n(),raw_rejections=sum(p_value<.05),
                   BY_rejections=sum(BY<.05),Holm_rejections=sum(Holm<.05),
                   median_p=median(p_value),.groups="drop")
write.csv(book_summary,"results/political_books_pair_summary.csv",row.names=FALSE)
diagnostics <- data.frame(
  nodes=nrow(A), edges=sum(A)/2,
  K_raw=estimate_community_count(A,minimum=0L),
  min_abs_denominator=min(abs(prepared$spectral$vectors[,1])),
  max_p_change=max(abs(book_tests$p_value-book_tests$p_floor_1e8)),
  raw_rejections=sum(book_tests$p_value<.05),
  BY_rejections=sum(book_tests$BY<.05),
  Holm_rejections=sum(book_tests$Holm<.05))
write.csv(diagnostics,"results/political_books_diagnostics.csv",row.names=FALSE)
print(diagnostics)
print(book_summary)
writeLines(capture.output(sessionInfo()),"results/sessionInfo.txt")
