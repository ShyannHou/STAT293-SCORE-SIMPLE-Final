source("../common/network_models.R")

# Select a controlled graph by setting and repetition. Return its adjacency,
# memberships, pure-node labels, and spectral experiment seeds.
get_shared_network <- function(setting_id,repetition,include_H=FALSE) {
  settings <- read.csv("../SIMPLE_final/results/controlled_settings.csv")
  setting <- settings[settings$setting_id==setting_id,]
  stopifnot(nrow(setting)==1,length(repetition)==1,
            repetition %in% seq_len(500))
  n <- setting$n
  net <- generate_controlled_network(n, setting$target_degree, setting$c,
                                     setting$alternative, repetition, setting_id)
  A <- net$A
  H <- net$H
  Pi <- net$Pi
  P <- net$P
  U <- net$U
  density_scale <- net$density_scale
  graph_seed <- net$graph_seed
  pure <- apply(Pi,1,max)>1-1e-12
  truth <- rep(NA_integer_,n)
  truth[pure] <- max.col(Pi[pure,,drop=FALSE],ties.method="first")
  out <- list(A=A,Pi=Pi,P=P,theta=sqrt(density_scale)/U,
              is_pure=pure,pure_community=truth,K=3L,setting=setting,
              repetition=repetition,graph_seed=graph_seed,
              score_seed=393500000+setting_id*10000+repetition,
              diagnostics=c(observed_degree=mean(rowSums(A)),
                max_probability=max(H),density_scale=density_scale,
                theta_cv=sd(1/U)/mean(1/U)))
  if(include_H) out$H <- H
  out
}
