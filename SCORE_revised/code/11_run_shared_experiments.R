# Fit SCORE to the same graphs used by SIMPLE in all controlled settings.
source("../common/runtime.R")
source("code/02_score_algorithm.R")
source("code/03_evaluation.R")
source("code/04_shared_network.R")
dir.create("results/shared",recursive=TRUE,showWarnings=FALSE)
manifest <- read.csv("../results/network_manifest.csv")

# Fit SCORE and record pure-node recovery and whether each pair co-clusters.
one_shared <- function(id,b) {
  net <- get_shared_network(id,b)
  reference <- manifest[manifest$setting_id==id & manifest$repetition==b,]
  differences <- net$diagnostics-unlist(reference[1,names(net$diagnostics)])
  stopifnot(nrow(reference)==1,max(abs(differences))<1e-12)
  warnings <- character()
  start <- proc.time()["elapsed"]
  fit <- withCallingHandlers(SCORE(net$A,3,nstart=30,seed=net$score_seed),
    warning=function(w) {warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
  elapsed <- unname(proc.time()["elapsed"]-start)
  evaluation <- evaluate_clustering(net$pure_community,fit$labels,mask=net$is_pure,K=3)
  data.frame(setting_id=id,repetition=b,graph_seed=net$graph_seed,score_seed=net$score_seed,
    n=net$setting$n,target_degree=net$setting$target_degree,c=net$setting$c,
    alternative=net$setting$alternative,K=3,errors=evaluation$errors,
    pure_nodes=evaluation$nodes_evaluated,error_rate=evaluation$error_rate,ari=evaluation$ari,
    elapsed_seconds=elapsed,nstart=30,truncation=fit$truncation,initialization="multistart",
    denominator_clipped=fit$denominator_clipped,
    same_cluster_A=fit$labels[1]==fit$labels[2],same_cluster_B=fit$labels[1]==fit$labels[3],
    warnings=paste(unique(warnings),collapse=" | "))
}
parts <- lapply(sort(unique(manifest$setting_id)),function(id) {
  file <- sprintf("results/shared/setting_%02d.csv",id)
  if(reuse_results(file)) {
    d <- read.csv(file,stringsAsFactors=FALSE)
    if(nrow(d)==500 &&
       identical(sort(d$repetition),seq_len(500))) return(d[setdiff(names(d),"fingerprint")])
  }
  message("Shared setting ",id," (500 graphs)")
  runs <- replicate_graphs(500,function(b) one_shared(id,b))
  stopifnot(all(vapply(runs,is.data.frame,logical(1))))
  d <- do.call(rbind,runs);write.csv(d,file,row.names=FALSE);d
})
raw <- do.call(rbind,parts)
write.csv(raw,"results/SCORE_shared_raw.csv",row.names=FALSE)
summary <- do.call(rbind,lapply(split(raw,raw$setting_id),function(d) {
  data.frame(setting_id=d$setting_id[1],n=d$n[1],target_degree=d$target_degree[1],
    c=d$c[1],alternative=d$alternative[1],repetitions=nrow(d),
    mean_error=mean(d$error_rate),monte_carlo_se=sd(d$error_rate)/sqrt(nrow(d)),
    mean_ari=mean(d$ari),same_cluster_A=mean(d$same_cluster_A),same_cluster_B=mean(d$same_cluster_B))
}))
write.csv(summary,"results/SCORE_shared_summary.csv",row.names=FALSE)
simple <- read.csv("../SIMPLE_final/results/controlled_summary.csv")
joint <- merge(summary,subset(simple,setting_id %in% summary$setting_id & method=="known",
  select=c(setting_id,rate,lower,upper)),by="setting_id")
names(joint)[names(joint)=="rate"] <- "SIMPLE_knownK_rejection"
write.csv(joint,"results/shared_joint_summary.csv",row.names=FALSE)
print(summary,row.names=FALSE)
