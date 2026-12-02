# A is a symmetric adjacency matrix, K the number of groups. multistart uses
# nstart random initializations in K-1 dimensions; legacy_1d uses deterministic
# K=2 centers for sensitivity checks. Return labels and diagnostics.
SCORE <- function(A,K,truncation=log(nrow(A)),nstart=30,seed=NULL,
                  initialization=c("multistart","legacy_1d")) {
  initialization <- match.arg(initialization)
  A <- as.matrix(A)
  n <- nrow(A)
  stopifnot(n==ncol(A),all(is.finite(A)),isSymmetric(A),all(A>=0),
            length(K)==1,K==as.integer(K),K>=2,K<n,
            length(truncation)==1,is.finite(truncation),truncation>0,
            length(nstart)==1,nstart>=1,nstart==as.integer(nstart))
  if(!is.null(seed)) set.seed(seed)
  eig <- eigen(A,symmetric=TRUE)
  first <- which.max(eig$values)
  remaining <- setdiff(seq_along(eig$values),first)
  remaining <- remaining[order(abs(eig$values[remaining]),decreasing=TRUE)]
  idx <- c(first,head(remaining,K-1))
  U <- eig$vectors[,idx,drop=FALSE]
  denominator <- U[,1]
  small <- abs(denominator)<1e-10
  denominator[small] <- ifelse(denominator[small]<0,-1e-10,1e-10)
  raw_ratios <- U[,-1,drop=FALSE]/denominator
  R <- pmax(pmin(raw_ratios,truncation),-truncation)
  stopifnot(all(is.finite(R)),nrow(unique(as.data.frame(R)))>=K)
  if(initialization=="legacy_1d") {
    if(K!=2) stop("legacy_1d is defined only for K=2; use multistart for K>=3.")
    values <- sort(unique(R[,1]))
    centers <- matrix(values[c(1,length(values))],ncol=1)
    km <- kmeans(R,centers=centers,algorithm="Lloyd",iter.max=100)
    effective_nstart <- 1L
  } else {
    km <- kmeans(R,centers=K,nstart=nstart,algorithm="Lloyd",iter.max=100)
    effective_nstart <- nstart
  }
  list(labels=km$cluster,ratios=R,eigenvalues=eig$values[idx],
       eigenvectors=U,kmeans=km,initialization=initialization,
       nstart_effective=effective_nstart,truncation=truncation,
       denominator_clipped=sum(small),ratios_truncated=sum(abs(raw_ratios)>truncation),
       isolated_nodes=sum(rowSums(A)==0))
}
