# Plots and tables for the controlled design. Run after 11_controlled_analysis.R.
source("../00_requirements.R")
dir.create("figures", showWarnings=FALSE)
dir.create("slides", showWarnings=FALSE)
summary <- read.csv("results/controlled_summary.csv")
raw <- read.csv("results/controlled_raw.csv")
blue <- "#003DA5"; red <- "#E4002B"
base <- theme_minimal(base_size=14)+
  theme(panel.grid.minor=element_blank(),legend.position="top",
        plot.margin=margin(8,14,8,8))
summary$target <- factor(ifelse(summary$alternative,"Power","Size"),levels=c("Size","Power"))
summary$method_label <- factor(summary$method,
  levels=c("known","estimated","true_variance","rotated_known","rotated_estimated"),
  labels=c("Known K = 3","Threshold K (minimum 2)","True edge variances",
           "Known K = 3, B","Threshold K, B"))

# Both size and power include Wilson intervals from 500 independent networks.
rate_plot <- function(d,x,xlabel,path,width=9,height=3.5) {
  p <- ggplot(d,aes(x=.data[[x]],y=rate,color=method_label,group=method_label))+
    geom_hline(data=data.frame(target=factor("Size",levels=c("Size","Power")),rate=.05),
               aes(yintercept=rate),linetype=2,color="gray50")+
    geom_line(linewidth=.7)+geom_point(size=2.5,position=position_dodge(width=.08))+
    geom_errorbar(aes(ymin=lower,ymax=upper),width=.06,
                  position=position_dodge(width=.08))+
    facet_wrap(~target,nrow=1,scales="free_y")+
    scale_color_manual(values=c(blue,red,"#666666"),drop=TRUE)+
    scale_y_continuous(labels=scales::percent,limits=c(0,NA))+
    scale_x_continuous(breaks=sort(unique(d[[x]])))+
    labs(x=xlabel,y="Rejection rate",color=NULL)+base
  ggsave(path,p,width=width,height=height,dpi=220)
}
primary <- subset(summary,method %in% c("known","estimated"))
rate_plot(subset(primary,target_degree==45 & c==2),"n","Network size",
          "figures/matched_network_size.png")
rate_plot(subset(primary,n==800 & target_degree==45),"c","Degree-scale bound c",
          "figures/matched_heterogeneity.png")
rate_plot(subset(primary,n==800 & c==2),"target_degree","Conditional expected mean degree",
          "figures/matched_density.png")
rate_plot(subset(summary,method %in% c("known","true_variance") &
                    target_degree==45 & c==2),"n","Network size",
          "figures/variance_benchmark.png")

geometry <- subset(summary,n==800 & c==2 & alternative &
                     method %in% c("known","estimated","rotated_known","rotated_estimated"))
geometry$direction <- factor(ifelse(grepl("rotated",geometry$method),"B: (.6, .4, 0)","A: (0, 1, 0)"),
                             levels=c("A: (0, 1, 0)","B: (.6, .4, 0)"))
geometry$dimension <- ifelse(grepl("estimated",geometry$method),"Threshold K (minimum 2)","Known K = 3")
p <- ggplot(geometry,aes(direction,rate,color=dimension,group=dimension))+
  geom_point(position=position_dodge(width=.3),size=3)+
  geom_errorbar(aes(ymin=lower,ymax=upper),position=position_dodge(width=.3),width=.12)+
  facet_wrap(~target_degree,labeller=labeller(target_degree=function(x) paste("Mean degree",x)))+
  scale_color_manual(values=c(blue,red))+
  scale_y_continuous(limits=c(0,1),labels=scales::percent)+
  labs(x="Alternative profile; reference = (.2, .6, .2)",y="Power",color=NULL)+base
ggsave("figures/alternative_direction.png",p,width=9,height=3.5,dpi=220)

# Null quantiles check the full reference shape, not only the 5% tail.
null <- subset(raw,!alternative & target_degree==45 & c==2)
qq <- do.call(rbind,lapply(split(null,null$n),function(d) {
  data.frame(n=d$n[1],theory=qchisq(ppoints(nrow(d)),df=2),observed=sort(d$G))
}))
p <- ggplot(qq,aes(theory,observed))+
  geom_abline(slope=1,intercept=0,linetype=2,color="gray50")+
  geom_point(color=blue,size=.8)+facet_wrap(~n,nrow=1,labeller=label_both)+
  labs(x="Chi-square(2) quantile",y="Observed G quantile")+base
ggsave("figures/null_qq.png",p,width=9,height=3.6,dpi=220)

dimension <- raw |>
  dplyr::group_by(n,target_degree,c,alternative,K_raw) |>
  dplyr::summarise(networks=dplyr::n(),.groups="drop")
write.csv(dimension,"results/controlled_dimension_counts.csv",row.names=FALSE)

# Presentation table: diagnostics from null networks, to avoid duplicate rows.
diagnostics <- subset(summary,!alternative & method=="known")
diagnostic_table <- diagnostics[,c("n","target_degree","c","mean_degree",
                                    "K_accuracy","K_mean","floor_rate","mean_theta_cv",
                                    "third_threshold_ratio")]
write.csv(diagnostic_table,"results/controlled_diagnostics.csv",row.names=FALSE)

# Write d as a complete tabular to path; columns/header are LaTeX specifications.
tex_table <- function(d,path,columns,header) {
  rows <- apply(d,1,function(x) paste0(paste(x,collapse=" & ")," \\\\"))
  writeLines(c(paste0("\\begin{tabular}{",columns,"}"),"\\toprule",
    paste0(header," \\\\"),"\\midrule",rows,"\\bottomrule","\\end{tabular}"),path)
}
tex_table(data.frame(n=diagnostics$n,degree=sprintf("%.1f",diagnostics$mean_degree),
                    c=diagnostics$c,K=sprintf("%.2f",diagnostics$K_mean),
                    floor=sprintf("%.1f\\%%",100*diagnostics$floor_rate)),
          "slides/controlled_diagnostics.tex","rrrrr",
          "$n$ & Degree & $c$ & Mean $\\widehat K$ & Floor")
geometry_table <- subset(summary,n==800 & target_degree==90 & c==2 & alternative &
                            method %in% c("estimated","rotated_estimated"))
tex_table(data.frame(profile=c("A","B"),
                     gap=sprintf("%.3f",c(geometry_table$population_gap_A_K2[1],
                                           geometry_table$population_gap_B_K2[1])),
                     power=sprintf("%.3f",geometry_table$rate)),
          "slides/geometry_rows.tex","lrr","Profile & Pop. gap ($K=2$) & Power")
cat("Controlled plots generated.\n")
