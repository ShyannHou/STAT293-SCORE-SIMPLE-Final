# Join the two methods by graph, then summarize paired rejection indicators.
raw_simple <- read.csv("SIMPLE_final/results/controlled_raw.csv")
raw_score <- read.csv("SCORE_revised/results/SCORE_shared_raw.csv")
join_by <- c("setting_id","repetition","n","target_degree","c","alternative")
joint <- merge(raw_simple, raw_score, by=join_by)
stopifnot(nrow(joint)==6000L, !anyDuplicated(joint[join_by]))
pair_rows <- rbind(
  transform(joint, pair="A", score_decision=!same_cluster_A, simple_decision=p_known<.05),
  transform(joint, pair="B", score_decision=!same_cluster_B, simple_decision=p_rotated_known<.05)
)
pair_summary <- do.call(rbind, lapply(split(pair_rows, list(pair_rows$setting_id,pair_rows$pair)),
  function(d) {
    delta <- as.numeric(d$score_decision)-as.numeric(d$simple_decision)
    data.frame(d[1,c("setting_id","n","target_degree","c","alternative","pair")],
               score=mean(d$score_decision),simple=mean(d$simple_decision),
               difference=mean(delta),se=sd(delta)/sqrt(nrow(d)),reps=nrow(d))
  }))
stopifnot(all(pair_summary$reps==500))
# Format a proportion as a percentage string with the requested decimal places.
p <- function(x, digits=1) sprintf("%.*f%%",digits,100*x)
# Read one pair-wise summary row by its simulation setting and letter.
cell <- function(id, letter) {
  row <- subset(pair_summary,setting_id==id & pair==letter)
  stopifnot(nrow(row)==1)
  row
}

books <- read.csv("SCORE_revised/results/political_books_SCORE_labels.csv")
book_pairs <- read.csv("SCORE_revised/results/political_books_joint_pairs.csv")
lib_cluster <- as.integer(names(which.max(table(books$score_cluster[books$label=="l"]))))
books$group <- ifelse(books$score_cluster==lib_cluster,"Cluster 1","Cluster 2")
books$content <- c(c="Conservative",l="Liberal",n="Neutral")[books$label]
label_table <- table(books$content,books$group)
cross_books <- subset(books,label=="c" & group=="Cluster 1")
other_books <- subset(books,label=="c" & group=="Cluster 2")
cross_table <- do.call(rbind,lapply(seq_len(nrow(cross_books)),function(k) {
  book <- cross_books[k,]
  d <- subset(book_pairs,(i==book$index & j %in% other_books$index) |
                         (j==book$index & i %in% other_books$index))
  stopifnot(nrow(d)==nrow(other_books))
  data.frame(Book=book$title,Pairs=nrow(d),BY=sum(d$BY<.05),Holm=sum(d$Holm<.05))
}))
