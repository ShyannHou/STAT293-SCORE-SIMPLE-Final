# Run after 10_final_analysis.R. All plotted values come from saved CSVs.
source("../00_requirements.R")
dir.create("figures", showWarnings=FALSE)
dir.create("slides", showWarnings=FALSE)
summary <- read.csv("results/final_simulation_summary.csv")
book_tests <- read.csv("results/political_books_pairwise.csv")
diagnostics <- read.csv("results/political_books_diagnostics.csv")
blue <- "#003DA5"
base <- theme_minimal(base_size=15) +
  theme(panel.grid.minor=element_blank(),plot.margin=margin(10,18,10,10))

separation <- subset(summary,n==420 & heterogeneity==2)
p <- ggplot(separation,aes(distance,rejection)) +
  geom_hline(yintercept=.05,linetype=2,color="gray50") +
  geom_line(color=blue,linewidth=1) + geom_point(color=blue,size=3) +
  geom_errorbar(aes(ymin=pmax(0,rejection-1.96*mcse),
                    ymax=pmin(1,rejection+1.96*mcse)),width=.015) +
  scale_y_continuous(limits=c(0,1),labels=scales::percent) +
  labs(x="Euclidean distance between true membership profiles",
       y="Rejection rate at the 5% level") + base
ggsave("figures/membership_separation.png",p,width=8,height=4.5,dpi=220)

sizes <- subset(summary,s==.2 & heterogeneity==2)
sizes_long <- rbind(
  data.frame(n=sizes$n,rate=sizes$rejection,method="Known K = 3"),
  data.frame(n=sizes$n,rate=sizes$estimated_rejection,method="Threshold K (minimum 2)"))
p <- ggplot(sizes_long,aes(n,rate,color=method)) +
  geom_hline(yintercept=.05,linetype=2,color="gray50") +
  geom_line(linewidth=1) + geom_point(size=3) +
  scale_x_continuous(breaks=sizes$n) +
  scale_y_continuous(labels=scales::percent) +
  scale_color_manual(values=c(blue,"#E4002B")) +
  labs(x="Network size",y="Null rejection rate",color=NULL) + base +
  theme(legend.position="top")
ggsave("figures/network_size.png",p,width=8,height=4.5,dpi=220)

power_sizes <- subset(summary,s==0 & heterogeneity==2)
power_long <- rbind(
  data.frame(n=power_sizes$n,rate=power_sizes$rejection,
             se=power_sizes$mcse,method="Known K = 3"),
  data.frame(n=power_sizes$n,rate=power_sizes$estimated_rejection,
             se=sqrt(power_sizes$estimated_rejection*
                       (1-power_sizes$estimated_rejection)/power_sizes$repetitions),
             method="Threshold K (minimum 2)"))
p <- ggplot(power_long,aes(factor(n),rate,fill=method)) +
  geom_col(position="dodge",width=.65) +
  geom_errorbar(aes(ymin=pmax(0,rate-1.96*se),ymax=pmin(1,rate+1.96*se)),
                position=position_dodge(width=.65),width=.12) +
  scale_y_continuous(limits=c(0,1),labels=scales::percent) +
  scale_fill_manual(values=c(blue,"#E4002B")) +
  labs(x="Network size",y="Power at the 5% level",fill=NULL) + base +
  theme(legend.position="top")
ggsave("figures/power_network_size.png",p,width=8,height=4.5,dpi=220)

hetero <- subset(summary,n==420 & s==.2)
p <- ggplot(hetero,aes(heterogeneity,rejection)) +
  geom_hline(yintercept=.05,linetype=2,color="gray50") +
  geom_point(color=blue,size=3) +
  geom_errorbar(aes(ymin=pmax(0,rejection-1.96*mcse),
                    ymax=pmin(1,rejection+1.96*mcse)),width=.12) +
  scale_x_continuous(breaks=c(1,2,4)) +
  scale_y_continuous(labels=scales::percent) +
  labs(x="Upper bound on the degree-scale ratio",
       y="Null rejection rate") + base
ggsave("figures/degree_heterogeneity.png",p,width=8,height=4.5,dpi=220)

p <- ggplot(book_tests,aes(pair_type,-log10(pmax(p_value,1e-15)))) +
  geom_boxplot(fill="#C4D8EF",outlier.size=.8) +
  geom_hline(yintercept=-log10(.05),linetype=2,color="#E4002B") +
  labs(x="Label pairs (c = conservative, l = liberal, n = neutral)",
       y="-log10(p), capped at 15") + base
ggsave("figures/books_label_pairs.png",p,width=8,height=4.5,dpi=220)

n <- diagnostics$nodes
mat <- matrix(0,n,n)
mat[cbind(book_tests$i,book_tests$j)] <- -log10(pmax(book_tests$p_value,1e-15))
mat <- mat+t(mat)
g <- igraph::read_graph("data/raw/polbooks.gml","gml")
ordering <- order(igraph::V(g)$value,igraph::degree(g))
heat <- as.data.frame(as.table(mat[ordering,ordering]))
names(heat) <- c("row","col","value")
p <- ggplot(heat,aes(row,col,fill=value)) +
  geom_raster() + coord_equal() +
  scale_x_discrete(breaks=levels(heat$row)[c(25,71,99)],
                   labels=c("Conservative","Liberal","Neutral")) +
  scale_y_discrete(breaks=levels(heat$col)[c(25,71,99)],
                   labels=c("Conservative","Liberal","Neutral")) +
  scale_fill_gradient(low="white",high=blue) +
  labs(x=NULL,y=NULL,fill="-log10(p)\ncap 15") +
  theme_minimal(base_size=12) +
  theme(panel.grid=element_blank(),legend.position="right")
ggsave("figures/books_pvalues.png",p,width=7,height=5,dpi=220)

# Small tables for the deck, written directly from the results.
# d supplies table cells; write one LaTeX row per record to path.
tex_rows <- function(d, path) {
  writeLines(apply(d,1,function(x) paste0(paste(x,collapse=" & ")," \\\\")),path)
}
tex_rows(data.frame(
  n=sizes$n, size=sprintf("%.3f",sizes$rejection),
  se=sprintf("%.3f",sizes$mcse),
  K=sprintf("%.1f\\%%",100*sizes$K_correct),
  estimate=sprintf("%.3f",sizes$estimated_rejection)),
  "slides/size_rows.tex")
matched_power <- power_sizes[match(sizes$n,power_sizes$n), ]
tex_rows(data.frame(n=sizes$n, size=sprintf("%.3f",sizes$rejection),
                   power=ifelse(is.na(matched_power$n),"--",
                                sprintf("%.3f",matched_power$rejection)),
                   estimated=ifelse(is.na(matched_power$n),"--",
                                    sprintf("%.3f",matched_power$estimated_rejection))),
         "slides/size_compact_rows.tex")
book_summary <- read.csv("results/political_books_pair_summary.csv")
tex_rows(book_summary[,c("pair_type","pairs","raw_rejections","BY_rejections","Holm_rejections")],
         "slides/books_rows.tex")
tex_rows(book_summary[,c("pair_type","pairs","raw_rejections","BY_rejections")],
         "slides/books_compact_rows.tex")
tex_rows(data.frame(c=hetero$heterogeneity,degree=sprintf("%.1f",hetero$mean_degree),
                    size=sprintf("%.3f",hetero$rejection)),
         "slides/heterogeneity_rows.tex")
# Add a tabular wrapper and header around the previously written row file.
wrap_table <- function(file,columns,header) {
  rows <- readLines(file)
  writeLines(c(paste0("\\begin{tabular}{",columns,"}"),
               "\\toprule",paste0(header," \\\\"),"\\midrule",
               rows,"\\bottomrule","\\end{tabular}"),file)
}
wrap_table("slides/size_compact_rows.tex","rrrr",
           "$n$ & Size & Power & Est. power")
wrap_table("slides/books_compact_rows.tex","lrrr","Pair & Total & Raw & BY")
wrap_table("slides/heterogeneity_rows.tex","rrr","$c$ & Mean degree & Size")
cat("SEPARATION\n");print(separation)
cat("SAMPLE SIZE\n");print(sizes)
cat("BOOKS\n");print(book_summary);print(diagnostics)
large <- subset(power_sizes,n==1500)
writeLines(c(
  paste0("\\newcommand{\\largePower}{",sprintf("%.1f",100*large$rejection),"\\%}"),
  paste0("\\newcommand{\\largeEstimatedPower}{",
         sprintf("%.1f",100*large$estimated_rejection),"\\%}"),
  paste0("\\newcommand{\\byCross}{",
         subset(book_summary,pair_type=="c-l")$BY_rejections,"}")
),"slides/power_values.tex")
