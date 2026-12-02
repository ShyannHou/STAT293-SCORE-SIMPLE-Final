# Diagnostic comparison after simulation-only null calibration. This does not
# replace the paper's chi-square test or provide a real-data calibration rule.
source("../00_requirements.R")
dir.create("figures", showWarnings=FALSE)
raw <- read.csv("results/controlled_raw.csv")
settings <- read.csv("results/controlled_settings.csv")
methods <- c(known="p_known",estimated="p_estimated",
             rotated_known="p_rotated_known",rotated_estimated="p_rotated_estimated")
set.seed(293220)
out <- lapply(which(settings$alternative),function(k) {
  setting <- settings[k,]
  alt <- subset(raw,setting_id==setting$setting_id)
  null <- subset(raw,n==setting$n & target_degree==setting$target_degree &
                   c==setting$c & !alternative)
  stopifnot(nrow(null)==500,nrow(alt)==500)
  thresholds <- vapply(methods,function(m) quantile(null[[m]],.05,type=8),numeric(1))
  rates <- vapply(names(methods),function(m)
    mean(alt[[methods[[m]]]]<thresholds[m]),numeric(1))
  # Resample whole graphs jointly across methods. Two independent samples
  # propagate both null-cutoff uncertainty and alternative rejection uncertainty.
  boot <- replicate(1000,{
    ni <- sample.int(500,500,replace=TRUE)
    ai <- sample.int(500,500,replace=TRUE)
    vapply(names(methods),function(m) {
      threshold <- quantile(null[[methods[[m]]]][ni],.05,type=8)
      mean(alt[[methods[[m]]]][ai]<threshold)
    },numeric(1))
  })
  do.call(rbind,lapply(names(methods),function(m) {
    interval <- quantile(boot[m,],c(.025,.975),names=FALSE)
    data.frame(setting,method=m,null_p_cutoff=thresholds[m],
               adjusted_power=rates[m],lower=interval[1],upper=interval[2],
               bootstrap_repetitions=1000)
  }))
})
adjusted <- do.call(rbind,out)
write.csv(adjusted,"results/size_adjusted_power.csv",row.names=FALSE)
d <- subset(adjusted,n==800 & c==2)
d$direction <- ifelse(grepl("rotated",d$method),"B: (.6, .4, 0)","A: (0, 1, 0)")
d$dimension <- ifelse(grepl("estimated",d$method),"Threshold K (minimum 2)","Known K = 3")
p <- ggplot(d,aes(direction,adjusted_power,color=dimension))+
  geom_point(position=position_dodge(width=.3),size=3)+
  geom_errorbar(aes(ymin=lower,ymax=upper),position=position_dodge(width=.3),width=.12)+
  facet_wrap(~target_degree,labeller=labeller(target_degree=function(x) paste("Mean degree",x)))+
  scale_color_manual(values=c("#003DA5","#E4002B"))+
  scale_y_continuous(limits=c(0,1),labels=scales::percent)+
  labs(x="Alternative profile; reference = (.2, .6, .2)",y="Calibrated power",color=NULL)+
  theme_minimal(base_size=14)+theme(legend.position="top",panel.grid.minor=element_blank())
ggsave("figures/size_adjusted_power.png",p,width=9,height=3.5,dpi=220)
print(adjusted,row.names=FALSE)
