# Label matching and clustering metrics for K=2 and K=3.

# Enumerate label permutations for small K (the project uses at most three).
label_permutations <- function(labels) {
  if(length(labels)==1) return(matrix(labels,nrow=1))
  do.call(rbind,lapply(seq_along(labels),function(i)
    cbind(labels[i],label_permutations(labels[-i]))))
}

# Compare label vectors after optimal permutation. An optional mask selects
# pure nodes; all observations are used for the DCBM experiments. Return
# error count/rate, adjusted Rand index, aligned labels and confusion matrix.
evaluate_clustering <- function(true_labels,estimated_labels,mask=rep(TRUE,length(true_labels)),K=NULL) {
  stopifnot(length(true_labels)==length(estimated_labels),length(mask)==length(true_labels),
            !anyNA(mask),any(mask),!anyNA(true_labels[mask]),!anyNA(estimated_labels))
  truth <- true_labels[mask]
  if(is.null(K)) K <- length(unique(truth))
  stopifnot(K %in% 2:3,all(truth %in% seq_len(K)))
  labels <- as.integer(factor(estimated_labels))
  stopifnot(max(labels)<=K)
  permutations <- label_permutations(seq_len(K))
  errors <- apply(permutations,1,function(p) sum(p[labels[mask]]!=truth))
  aligned <- permutations[which.min(errors),][labels]
  tab <- table(factor(truth,levels=seq_len(K)),factor(labels[mask],levels=seq_len(K)))
  choose2 <- function(x) x*(x-1)/2
  total <- choose2(length(truth))
  ai <- sum(choose2(rowSums(tab))); bj <- sum(choose2(colSums(tab)))
  expected <- ai*bj/total
  maximum <- (ai+bj)/2
  ari <- if(maximum==expected) 1 else (sum(choose2(tab))-expected)/(maximum-expected)
  list(errors=min(errors),nodes_evaluated=sum(mask),error_rate=min(errors)/sum(mask),
       ari=ari,aligned_labels=aligned,confusion_matrix=tab)
}
