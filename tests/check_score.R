source("code/02_score_algorithm.R")
source("code/03_evaluation.R")
source("code/04_shared_network.R")
A <- as.matrix(read.csv("../SIMPLE_final/results/books_adjacency.csv",check.names=FALSE));dimnames(A)<-NULL
legacy <- SCORE(A,2,initialization="legacy_1d")
stopifnot(length(legacy$labels)==105, ncol(legacy$ratios)==1,
          length(unique(legacy$labels))==2)
net <- get_shared_network(12,1)
fit <- SCORE(net$A,3,nstart=30,seed=net$score_seed)
again <- SCORE(net$A,3,nstart=30,seed=net$score_seed)
stopifnot(length(fit$labels)==800,ncol(fit$ratios)==2,
          ncol(fit$kmeans$centers)==2,nrow(fit$kmeans$centers)==3,
          fit$nstart_effective==30,identical(fit$labels,again$labels))
truth <- c(1,1,2,2,3,3,NA)
labels <- c(3,3,1,1,2,2,1)
check <- evaluate_clustering(truth,labels,mask=!is.na(truth),K=3)
stopifnot(check$error_rate==0,check$ari==1,check$nodes_evaluated==6)
cat("SCORE checks passed.\n")
