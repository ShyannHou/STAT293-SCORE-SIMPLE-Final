# Helpers shared by the original and controlled final experiments.
# Source 01 and 02 first. None of these functions starts an experiment.

# A is symmetric adjacency; K is the retained dimension. Optional eigenpairs
# avoid a second decomposition. Return spectral estimates and a cached covariance.
prepare_network <- function(A, K, eigenpairs = NULL) {
  if (is.null(eigenpairs)) eigenpairs <- eigen(A, symmetric=TRUE)
  keep <- order(abs(eigenpairs$values), decreasing=TRUE)[seq_len(K)]
  spectral <- list(values=eigenpairs$values[keep],
                   vectors=eigenpairs$vectors[,keep,drop=FALSE])
  plug <- estimate_signal_and_variance(A, spectral$values, spectral$vectors)
  covariance_function <- estimate_sigma2
  environment(covariance_function) <- list2env(
    list(estimate_signal_and_variance = function(...) plug),
    parent = environment(estimate_sigma2))
  list(A=A,K=K,spectral=spectral,plug=plug,
       covariance_function=covariance_function)
}

# Test indices i,j in a prepared network. Report the p-value and numerical
# diagnostics, including whether covariance flooring changes an eigenvalue.
test_pair <- function(prepared, i, j, floor=1e-10) {
  V <- prepared$spectral$vectors
  covariance <- prepared$covariance_function(
    prepared$A,i,j,prepared$spectral$values,V,eigenvalue_floor=floor)
  delta <- V[i,-1]/V[i,1] - V[j,-1]/V[j,1]
  statistic <- as.numeric(crossprod(delta,solve(covariance$Sigma,delta)))
  raw_values <- eigen(covariance$raw_Sigma,symmetric=TRUE,only.values=TRUE)$values
  cutoff <- max(max(raw_values)*1e-8,floor)
  c(statistic=statistic,
    p_value=pchisq(statistic,df=prepared$K-1,lower.tail=FALSE),
    condition=kappa(covariance$Sigma,exact=TRUE),
    floor_active=any(raw_values<cutoff),
    min_denominator=min(abs(V[c(i,j),1])))
}
