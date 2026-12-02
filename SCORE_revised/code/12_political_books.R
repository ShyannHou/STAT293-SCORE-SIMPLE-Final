# Recompute SCORE labels and join them to all 5,460 updated SIMPLE tests.
source("code/02_score_algorithm.R")
A <- as.matrix(read.csv("../SIMPLE_final/results/books_adjacency.csv",check.names=FALSE))
dimnames(A) <- NULL
metadata <- read.csv("../SIMPLE_final/results/books_for_SCORE.csv",stringsAsFactors=FALSE)
pairs <- read.csv("../SIMPLE_final/results/political_books_pairwise.csv",stringsAsFactors=FALSE)
stopifnot(nrow(A)==105,nrow(metadata)==105,sum(A)/2==441,nrow(pairs)==5460)
fit <- SCORE(A,2,nstart=30,seed=2932026)
legacy <- SCORE(A,2,initialization="legacy_1d")
labels <- metadata
labels$score_cluster <- fit$labels
labels$score_ratio <- fit$ratios[,1]
labels$legacy_cluster <- legacy$labels
write.csv(labels,"results/political_books_SCORE_labels.csv",row.names=FALSE)
pairs$same_SCORE_cluster <- fit$labels[pairs$i]==fit$labels[pairs$j]
write.csv(pairs,"results/political_books_joint_pairs.csv",row.names=FALSE)
comparison <- do.call(rbind,lapply(c(TRUE,FALSE),function(same) {
  d <- pairs[pairs$same_SCORE_cluster==same,]
  data.frame(same_SCORE_cluster=same,pairs=nrow(d),raw_rejections=sum(d$p_value<.05),
    BY_rejections=sum(d$BY<.05),Holm_rejections=sum(d$Holm<.05),
    raw_rejection_rate=mean(d$p_value<.05),BY_rejection_rate=mean(d$BY<.05))
}))
write.csv(comparison,"results/political_books_SCORE_SIMPLE_comparison.csv",row.names=FALSE)
agreement <- mean(outer(fit$labels,fit$labels,"==")==outer(legacy$labels,legacy$labels,"=="))
write.csv(data.frame(K=2,nstart=30,seed=2932026,truncation=fit$truncation,
  legacy_pairwise_agreement=agreement,denominator_clipped=fit$denominator_clipped),
  "results/political_books_SCORE_diagnostics.csv",row.names=FALSE)
saveRDS(list(A=A,fit=fit,legacy=legacy,metadata=metadata),"results/political_books_fit.rds")
print(comparison,row.names=FALSE)
