# Two-community DCBM experiments. Each setting has its own graph and clustering seeds.
source("../common/runtime.R")
source("code/01_generate_dcbm.R")
source("code/02_score_algorithm.R")
source("code/03_evaluation.R")
dir.create("results/dcbm",recursive=TRUE,showWarnings=FALSE)
base <- data.frame(experiment="baseline",n=500,sigma=.55,p_in=.08,p_out=.02,scale=1,reps=100)
hetero <- base[rep(1,5),]; hetero$experiment <- "heterogeneity"; hetero$sigma <- c(0,.3,.55,.8,1)
separation <- base[rep(1,6),]; separation$experiment <- "separation"
separation$p_out <- c(.005,.01,.02,.04,.06,.08)
sparsity <- base[rep(1,4),]; sparsity$experiment <- "sparsity"; sparsity$scale <- c(.25,.5,1,1.5)
size <- base[rep(1,4),]; size$experiment <- "size"; size$n <- c(250,500,1000,2000)
size$reps <- c(100,100,100,50)
settings <- rbind(base,hetero,separation,sparsity,size)
settings$setting_id <- seq_len(nrow(settings))
write.csv(settings,"results/DCBM_settings.csv",row.names=FALSE)

# One graph in the original max-normalized lognormal model. Return scores,
# density diagnostics, actual initialization and any captured warning/error.
one_dcbm <- function(s,b) {
  graph_seed <- 293700000+s$setting_id*10000+b
  score_seed <- 393700000+s$setting_id*10000+b
  set.seed(graph_seed)
  B <- s$scale*matrix(c(s$p_in,s$p_out,s$p_out,s$p_in),2)
  net <- generate_dcbm(n=s$n,K=2,B=B,sigma=s$sigma)
  warnings <- character()
  start <- proc.time()["elapsed"]
  fit <- tryCatch(withCallingHandlers(SCORE(net$A,2,nstart=30,seed=score_seed),
    warning=function(w) {warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
    error=function(e) e)
  elapsed <- unname(proc.time()["elapsed"]-start)
  success <- !inherits(fit,"error")
  evaluation <- if(success) evaluate_clustering(net$z,fit$labels) else NULL
  data.frame(setting_id=s$setting_id,repetition=b,graph_seed,score_seed,
    experiment=s$experiment,n=s$n,sigma=s$sigma,p_in=s$p_in,p_out=s$p_out,scale=s$scale,
    success,error=if(success) "" else conditionMessage(fit),
    error_rate=if(success) evaluation$error_rate else NA_real_,
    ari=if(success) evaluation$ari else NA_real_,
    average_degree=mean(rowSums(net$A)),density=mean(net$A[upper.tri(net$A)]),
    expected_degree=(sum(net$P)-sum(diag(net$P)))/s$n,
    isolated_nodes=sum(rowSums(net$A)==0),
    denominator_clipped=if(success) fit$denominator_clipped else NA_integer_,
    elapsed_seconds=elapsed,nstart=30,initialization="multistart",
    warnings=paste(unique(warnings),collapse=" | "))
}
parts <- lapply(seq_len(nrow(settings)),function(k) {
  s <- settings[k,]
  file <- sprintf("results/dcbm/setting_%02d.csv",k)
  if(reuse_results(file)) {
    d <- read.csv(file,stringsAsFactors=FALSE)
    if(nrow(d)==s$reps &&
       all(d$n==s$n & d$sigma==s$sigma & d$p_in==s$p_in &
             d$p_out==s$p_out & d$scale==s$scale & d$experiment==s$experiment) &&
       identical(sort(d$repetition),seq_len(s$reps))) return(d[setdiff(names(d),"fingerprint")])
  }
  message("DCBM setting ",k,"/",nrow(settings))
  runs <- replicate_graphs(s$reps,function(b) one_dcbm(s,b))
  stopifnot(all(vapply(runs,is.data.frame,logical(1))))
  d <- do.call(rbind,runs);write.csv(d,file,row.names=FALSE);d
})
raw <- do.call(rbind,parts)
write.csv(raw,"results/DCBM_raw.csv",row.names=FALSE)
summary <- do.call(rbind,lapply(split(raw,raw$setting_id),function(d) {
  good <- d[d$success,]
  data.frame(settings[settings$setting_id==d$setting_id[1],],
    successes=nrow(good),failures=sum(!d$success),
    mean_error=mean(good$error_rate),sd_error=sd(good$error_rate),
    mcse_error=sd(good$error_rate)/sqrt(nrow(good)),
    mean_ari=mean(good$ari),sd_ari=sd(good$ari),
    mcse_ari=sd(good$ari)/sqrt(nrow(good)),
    mean_degree=mean(d$average_degree),mean_expected_degree=mean(d$expected_degree),
    mean_density=mean(d$density),mean_isolated=mean(d$isolated_nodes))
}))
write.csv(summary,"results/DCBM_summary.csv",row.names=FALSE)
print(summary,row.names=FALSE)
