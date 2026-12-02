# Create final figures from the regenerated CSVs. No simulation is run here.
if(!requireNamespace("ggplot2",quietly=TRUE)) stop("Install ggplot2 to make figures.")
library(ggplot2)
dir.create("figures",showWarnings=FALSE)
blue <- "#003DA5"; red <- "#E4002B"
base <- theme_minimal(base_size=14)+theme(panel.grid.minor=element_blank(),legend.position="top")
dcbm <- read.csv("results/DCBM_summary.csv")

# Plot DCBM means with Monte Carlo intervals. These bars describe uncertainty
# in the mean, not the SD across individual random network realizations.
plot_dcbm <- function(experiment,x,xlabel,file) {
  d <- dcbm[dcbm$experiment==experiment,]
  points <- rbind(data.frame(x=d[[x]],rate=d$mean_error,se=d$mcse_error,metric="Clustering error"),
                  data.frame(x=d[[x]],rate=d$mean_ari,se=d$mcse_ari,metric="Adjusted Rand index"))
  p <- ggplot(points,aes(x,rate))+
    geom_line(color=blue)+geom_point(color=blue,size=2.5)+
    geom_errorbar(aes(ymin=pmax(ifelse(metric=="Adjusted Rand index",-1,0),rate-1.96*se),
                      ymax=pmin(1,rate+1.96*se)),width=0)+
    facet_wrap(~metric,scales="free_y")+
    labs(x=xlabel,y=NULL)+base
  ggsave(file,p,width=9,height=3.6,dpi=220)
}
plot_dcbm("heterogeneity","sigma","Lognormal sigma (also changes density)","figures/SCORE_heterogeneity.png")
plot_dcbm("separation","p_out","Between-community block probability","figures/SCORE_separation.png")
plot_dcbm("sparsity","scale","Block probability multiplier","figures/SCORE_sparsity.png")
plot_dcbm("size","n","Number of nodes (average degree also changes)","figures/SCORE_network_size.png")
hetero <- subset(dcbm,experiment=="heterogeneity")
p <- ggplot(hetero,aes(sigma,mean_degree))+geom_line(color=blue)+geom_point(color=blue,size=3)+
  labs(x="Lognormal sigma",y="Mean observed degree")+base
ggsave("figures/SCORE_heterogeneity_degree.png",p,width=7,height=3.6,dpi=220)

joint <- read.csv("results/shared_joint_summary.csv")
score <- data.frame(degree=joint$target_degree,scenario=ifelse(joint$alternative,"Alternative graphs","Null graphs"),
                    rate=joint$mean_error,se=joint$monte_carlo_se,metric="SCORE pure-node error")
simple <- data.frame(degree=joint$target_degree,scenario=ifelse(joint$alternative,"Alternative graphs","Null graphs"),
                     rate=joint$SIMPLE_knownK_rejection,se=NA_real_,metric="SIMPLE rejection rate")
combined <- rbind(score,simple)
combined$lower <- c(pmax(0,score$rate-1.96*score$se),joint$lower)
combined$upper <- c(pmin(1,score$rate+1.96*score$se),joint$upper)
p <- ggplot(combined,aes(factor(degree),rate,color=scenario,group=scenario))+
  geom_line()+geom_point(size=3,position=position_dodge(width=.1))+
  geom_errorbar(aes(ymin=lower,ymax=upper),width=.1,position=position_dodge(width=.1))+
  facet_wrap(~metric,scales="free_y")+
  scale_y_continuous(labels=scales::percent)+scale_color_manual(values=c(blue,red))+
  labs(x="Conditional expected mean degree",y=NULL,color=NULL)+base
ggsave("figures/SCORE_SIMPLE_shared.png",p,width=9,height=3.7,dpi=220)

comparison <- read.csv("results/political_books_SCORE_SIMPLE_comparison.csv")
p <- ggplot(comparison,aes(ifelse(same_SCORE_cluster,"Within SCORE clusters","Between SCORE clusters"),BY_rejection_rate))+
  geom_col(fill=blue,width=.55)+
  geom_text(aes(label=sprintf("%s / %s\n%.2f%%",BY_rejections,pairs,100*BY_rejection_rate)),vjust=-.2,size=4)+
  scale_y_continuous(limits=c(0,1.05),labels=scales::percent)+
  labs(x=NULL,y="BY rejection fraction")+base
ggsave("figures/political_books_joint_rates.png",p,width=8,height=3.8,dpi=220)
fit <- readRDS("results/political_books_fit.rds")
metadata <- fit$metadata
labels <- read.csv("results/political_books_SCORE_labels.csv")
ord <- order(labels$score_cluster,labels$score_ratio)
pairs <- read.csv("results/political_books_joint_pairs.csv")
matrix <- matrix(0,105,105)
matrix[cbind(pairs$i,pairs$j)] <- -log10(pmax(pairs$p_value,1e-15))
matrix <- matrix+t(matrix)
heat <- as.data.frame(as.table(matrix[ord,ord]));names(heat)<-c("i","j","value")
boundary <- sum(labels$score_cluster==min(labels$score_cluster))+.5
p <- ggplot(heat,aes(as.integer(i),as.integer(j),fill=value))+geom_raster()+coord_equal()+
  geom_vline(xintercept=boundary,color=red,linewidth=.4)+
  geom_hline(yintercept=boundary,color=red,linewidth=.4)+
  scale_fill_gradient(low="white",high=blue)+
  labs(x="Books ordered by SCORE cluster and ratio",y=NULL,fill="-log10(p)\ncap 15")+base
ggsave("figures/political_books_SCORE_ordered_heatmap.png",p,width=6.5,height=4.4,dpi=220)

# A reproducible illustration from an actual shared network, not invented data.
source("code/04_shared_network.R")
source("code/02_score_algorithm.R")
net <- get_shared_network(12,1)
example <- SCORE(net$A,3,nstart=30,seed=net$score_seed)
plot_data <- data.frame(ratio_2=example$ratios[,1],ratio_3=example$ratios[,2],
  type=ifelse(net$is_pure,paste("Pure community",net$pure_community),"Mixed nodes"))
p <- ggplot(plot_data,aes(ratio_2,ratio_3,color=type))+
  geom_point(alpha=.65,size=1.5)+labs(x="Second / first eigenvector",y="Third / first eigenvector",color=NULL)+base
ggsave("figures/SCORE_shared_ratio_geometry.png",p,width=8,height=4.2,dpi=220)

if(requireNamespace("igraph",quietly=TRUE)) {
  graph <- igraph::graph_from_adjacency_matrix(fit$A,mode="undirected",diag=FALSE)
  set.seed(2932026)
  coordinates <- igraph::layout_with_fr(graph)
  png("figures/political_books_SCORE_network.png",width=1600,height=1000,res=180)
  par(mar=c(0,0,0,0))
  plot(graph,layout=coordinates,vertex.label=NA,
       vertex.color=c(blue,red)[fit$fit$labels],vertex.frame.color="white",
       vertex.size=3+sqrt(igraph::degree(graph)),edge.color="#BDBDBD80",edge.width=.6)
  legend("topleft",legend=c("SCORE cluster 1","SCORE cluster 2"),pch=21,
         pt.bg=c(blue,red),col="white",pt.cex=1.8,bty="n")
  dev.off()
}

# Prespecified pairs on shared alternative graphs. These cluster-conditioned
# summaries are descriptive; no selectively valid test is asserted.
shared <- read.csv("results/SCORE_shared_raw.csv")
manifest <- read.csv("../results/network_manifest.csv")
calibrated <- read.csv("../SIMPLE_final/results/size_adjusted_power.csv")
joined <- merge(shared,manifest,by=c("setting_id","repetition"),suffixes=c("","_reference"))
alt <- joined[joined$alternative,]
pair_summary <- do.call(rbind,lapply(split(alt,alt$target_degree),function(d) {
  do.call(rbind,lapply(c("A","B"),function(pair) {
    p_known <- if(pair=="A") d$p_known else d$p_rotated_known
    p_estimated <- if(pair=="A") d$p_estimated else d$p_rotated_estimated
    cal <- calibrated[calibrated$setting_id==d$setting_id[1],]
    data.frame(setting_id=d$setting_id[1],target_degree=d$target_degree[1],pair,
      graphs=nrow(d),SCORE_same_cluster=mean(d[[paste0("same_cluster_",pair)]]),
      SIMPLE_knownK_raw_power=mean(p_known<.05),SIMPLE_estimatedK_raw_power=mean(p_estimated<.05),
      SIMPLE_knownK_calibrated_power=cal$adjusted_power[cal$method==if(pair=="A") "known" else "rotated_known"],
      SIMPLE_estimatedK_calibrated_power=cal$adjusted_power[cal$method==if(pair=="A") "estimated" else "rotated_estimated"])
  }))
}))
write.csv(pair_summary,"results/shared_pair_descriptive.csv",row.names=FALSE)
writeLines(capture.output(sessionInfo()),"results/sessionInfo.txt")
cat("Figures written from the regenerated results.\n")
