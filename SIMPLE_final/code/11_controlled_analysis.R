# Run from SIMPLE_final. Hold conditional expected mean degree fixed while
# varying n or degree variation. Two equal-distance alternatives examine the
# direction of the difference, using the same simulated network.
source("../common/runtime.R")
source("../00_requirements.R")
source("../common/network_models.R")
source("code/02_functions_simple_test.R")
source("code/03_prepared_network.R")
dir.create("results/controlled",recursive=TRUE,showWarnings=FALSE)

# For symmetric low-rank H=Z P Z', QR reduces the population eigensystem to
# K by K. Return leading population vectors without an n-by-n decomposition.
population_coordinates <- function(Z,P) {
  decomposition <- qr(Z)
  Q <- qr.Q(decomposition)
  R <- qr.R(decomposition)
  small <- eigen(R %*% P %*% t(R),symmetric=TRUE)
  keep <- order(abs(small$values),decreasing=TRUE)
  list(values=small$values[keep],vectors=Q %*% small$vectors[,keep,drop=FALSE])
}

# n, target_degree and c define a setting; alternative selects equal profiles
# or two rotated alternatives. Each repetition has its own fixed seed.
# Return decisions and dimension/numerical diagnostics for this network.
controlled_run <- function(n,target_degree,c,alternative,repetition,setting_id) {
  net <- generate_controlled_network(n, target_degree, c, alternative, repetition, setting_id)
  A <- net$A
  H <- net$H
  P <- net$P
  Z0 <- net$Z0
  U <- net$U
  density_scale <- net$density_scale
  eig <- eigen(A,symmetric=TRUE)
  threshold <- 2.01*log(n)*max(rowSums(A))
  K_raw <- sum(eig$values^2>threshold)
  K_used <- max(2L,K_raw)
  known_network <- prepare_network(A,3,eig)
  estimated_network <- if(K_used==3) known_network else prepare_network(A,K_used,eig)
  # This benchmark changes only the edge variances. Eigenvectors and eigenvalue
  # denominators remain estimated.
  true_variance_network <- known_network
  truth_plug <- known_network$plug
  truth_plug$sigma_sq <- H*(1-H)
  truth_function <- estimate_sigma2
  environment(truth_function) <- list2env(
    list(estimate_signal_and_variance=function(...) truth_plug),
    parent=environment(estimate_sigma2))
  true_variance_network$covariance_function <- truth_function
  known <- test_pair(known_network,1,2)
  estimated <- test_pair(estimated_network,1,2)
  true_variance <- test_pair(true_variance_network,1,2)
  rotated_known <- test_pair(known_network,1,3)
  rotated_estimated <- test_pair(estimated_network,1,3)
  pop <- population_coordinates(sqrt(density_scale)*Z0,P)
  ratios <- pop$vectors[,-1,drop=FALSE]/pop$vectors[,1]
  gaps <- ratios[rep(1,2),,drop=FALSE]-ratios[2:3,,drop=FALSE]
  signal_values <- sort(abs(eig$values),decreasing=TRUE)[1:3]
  data.frame(n,target_degree,c,alternative,repetition,setting_id,
    K_raw,K_used,
    p_known=known["p_value"],p_estimated=estimated["p_value"],
    p_true_variance=true_variance["p_value"],
    p_rotated_known=rotated_known["p_value"],
    p_rotated_estimated=rotated_estimated["p_value"],
    G=known["statistic"],floor_active=known["floor_active"],
    condition=known["condition"],min_denominator=known["min_denominator"],
    observed_degree=mean(rowSums(A)),max_probability=max(H),
    theta_cv=sd(1/U)/mean(1/U),density_scale,
    third_threshold_ratio=signal_values[3]^2/threshold,
    population_gap_A_K2=abs(gaps[1,1]),
    population_gap_B_K2=abs(gaps[2,1]),
    population_gap_A_K3=sqrt(sum(gaps[1,]^2)),
    population_gap_B_K3=sqrt(sum(gaps[2,]^2)))
}

settings <- unique(rbind(
  expand.grid(n=c(420,800,1500),target_degree=45,c=2,alternative=c(FALSE,TRUE)),
  expand.grid(n=800,target_degree=45,c=c(1,4),alternative=c(FALSE,TRUE)),
  expand.grid(n=800,target_degree=90,c=2,alternative=c(FALSE,TRUE))))
settings$setting_id <- seq_len(nrow(settings))
write.csv(settings,"results/controlled_settings.csv",row.names=FALSE)
parts <- lapply(seq_len(nrow(settings)),function(k) {
  setting <- settings[k,]
  file <- sprintf("results/controlled/setting_%02d.csv",k)
  if(reuse_results(file)) {
    cached <- read.csv(file)
    if(nrow(cached)==500 &&
       identical(sort(cached$repetition),seq_len(500)) &&
       all(cached$n==setting$n & cached$target_degree==setting$target_degree &
           cached$c==setting$c & cached$alternative==setting$alternative)) return(cached)
  }
  message("Starting controlled setting ",k,"/",nrow(settings))
  runs <- replicate_graphs(500,function(b)
    do.call(controlled_run,c(as.list(setting),list(repetition=b))))
  stopifnot(all(vapply(runs,is.data.frame,logical(1))))
  output <- do.call(rbind,runs)
  write.csv(output,file,row.names=FALSE)
  message("Finished controlled setting ",k)
  output
})
raw <- do.call(rbind,parts)
write.csv(raw,"results/controlled_raw.csv",row.names=FALSE)

# Wilson intervals describe Monte Carlo uncertainty across independent graphs.
# The network is the unit for computing these intervals.
wilson <- function(x,B) {
  p <- x/B; z <- qnorm(.975)
  center <- (p+z^2/(2*B))/(1+z^2/B)
  half <- z*sqrt(p*(1-p)/B+z^2/(4*B^2))/(1+z^2/B)
  c(rate=p,lower=center-half,upper=center+half,mcse=sqrt(p*(1-p)/B))
}
methods <- c(known="p_known",estimated="p_estimated",true_variance="p_true_variance",
             rotated_known="p_rotated_known",rotated_estimated="p_rotated_estimated")
summary <- do.call(rbind,lapply(seq_len(nrow(settings)),function(k) {
  d <- subset(raw,setting_id==k)
  do.call(rbind,lapply(names(methods),function(method) {
    interval <- wilson(sum(d[[methods[[method]]]]<.05),nrow(d))
    data.frame(settings[k,],method,repetitions=nrow(d),
      rate=interval["rate"],lower=interval["lower"],upper=interval["upper"],
      mcse=interval["mcse"],mean_degree=mean(d$observed_degree),
      K_accuracy=mean(d$K_raw==3),K_mean=mean(d$K_raw),
      floor_rate=mean(d$floor_active),mean_theta_cv=mean(d$theta_cv),
      third_threshold_ratio=mean(d$third_threshold_ratio),
      population_gap_A_K2=mean(d$population_gap_A_K2),
      population_gap_B_K2=mean(d$population_gap_B_K2))
  }))
}))
write.csv(summary,"results/controlled_summary.csv",row.names=FALSE)
paired <- do.call(rbind,lapply(seq_len(nrow(settings)),function(k) {
  d <- subset(raw,setting_id==k)
  contrasts <- list(
    estimated_minus_known=as.numeric(d$p_estimated<.05)-as.numeric(d$p_known<.05),
    rotated_minus_original_estimated=as.numeric(d$p_rotated_estimated<.05)-as.numeric(d$p_estimated<.05))
  do.call(rbind,lapply(names(contrasts),function(name) {
    difference <- contrasts[[name]]
    se <- sd(difference)/sqrt(length(difference))
    data.frame(settings[k,],contrast=name,difference=mean(difference),mcse=se,
               lower=mean(difference)-qnorm(.975)*se,
               upper=mean(difference)+qnorm(.975)*se)
  }))
}))
write.csv(paired,"results/controlled_paired_contrasts.csv",row.names=FALSE)
print(subset(summary,method %in% c("known","estimated")),row.names=FALSE)
writeLines(capture.output(sessionInfo()),"results/controlled_sessionInfo.txt")
