# Formula checks for the final implementation. This is a small deterministic
# check, separate from the simulations used to estimate size and power.
source("../common/network_models.R")
source("code/02_functions_simple_test.R")
source("code/03_prepared_network.R")

set.seed(293040)
sim <- simulate_dcmm(n=90,n0=15,r2=.7)
A <- sim$A; K <- 3; i <- 47; j <- 48
prepared <- prepare_network(A,K)
V <- prepared$spectral$vectors; d <- prepared$spectral$values
formula_cov <- estimate_sigma2(A,i,j,d,V)$raw_Sigma

# Independently differentiate ratios of V + epsilon W V D^{-1}, one
# symmetric edge at a time. Sum edge-variance times derivative outer products.
incident <- which(upper.tri(A) &
  (row(A) %in% c(i,j) | col(A) %in% c(i,j)),arr.ind=TRUE)
# Return the selected row-ratio difference for a perturbed eigenvector matrix M.
ratio_difference <- function(M) M[i,-1]/M[i,1]-M[j,-1]/M[j,1]
B <- matrix(0,K-1,nrow(incident)); epsilon <- 1e-7
for(l in seq_len(nrow(incident))) {
  a <- incident[l,1]; b <- incident[l,2]
  direction <- matrix(0,nrow(A),K)
  direction[a,] <- V[b,]/d
  direction[b,] <- V[a,]/d
  B[,l] <- (ratio_difference(V+epsilon*direction)-
              ratio_difference(V-epsilon*direction))/(2*epsilon)
}
variance <- prepared$plug$sigma_sq[incident]
direct_cov <- (B*rep(variance,each=K-1)) %*% t(B)
relative_error <- norm(formula_cov-direct_cov,"F")/norm(formula_cov,"F")
stopifnot(relative_error<1e-7)

# Shared-edge and sign/index changes are common sources of silent errors.
shared <- which(incident[,1]==min(i,j) & incident[,2]==max(i,j))
stopifnot(length(shared)==1, sum(B[,shared]^2)>0)
swapped <- test_pair(prepared,j,i)
original <- test_pair(prepared,i,j)
stopifnot(abs(swapped["statistic"]-original["statistic"])<1e-8)
signed_eig <- eigen(A,symmetric=TRUE)
signed_eig$vectors <- sweep(signed_eig$vectors,2,
                           rep(c(-1,1),length.out=nrow(A)),"*")
signed <- test_pair(prepare_network(A,K,signed_eig),i,j)
stopifnot(abs(signed["statistic"]-original["statistic"])<1e-8)
permutation <- sample(seq_len(nrow(A)))
permuted <- test_pair(prepare_network(A[permutation,permutation],K),
                     match(i,permutation),match(j,permutation))
stopifnot(abs(permuted["statistic"]-original["statistic"])<1e-7)
direct <- simple_dcmm_test(A,i,j,K)
stopifnot(abs(direct$statistic-original["statistic"])<1e-8)
raw_K <- sum(eigen(A,symmetric=TRUE,only.values=TRUE)$values^2 >
               2.01*log(nrow(A))*max(rowSums(A)))
stopifnot(estimate_community_count(A,minimum=0)==raw_K)

cat("SIMPLE checks passed.\n")
