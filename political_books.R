# K = 2 political-books analysis. Uses only base/recommended R packages.
project_dir <- "C:/Users/zacha/Downloads/Final_Project"
source(file.path(project_dir, "02_score_algorithm.R"))

books_dir <- Sys.getenv("SCORE_POLITICAL_BOOKS_DIR", "")
if (!nzchar(books_dir) || !dir.exists(books_dir)) {
  stop("Set SCORE_POLITICAL_BOOKS_DIR to STAT293_for_Zach/01_political_books.")
}

books <- read.csv(file.path(books_dir, "books_for_SCORE.csv"),
                  stringsAsFactors = FALSE)
A <- as.matrix(read.csv(file.path(books_dir, "books_adjacency.csv"),
                        check.names = FALSE))
dimnames(A) <- NULL
stopifnot(nrow(A) == nrow(books), ncol(A) == nrow(books),
          isSymmetric(A), all(diag(A) == 0), all(A %in% c(0, 1)))

fit <- SCORE(A, K = 2, truncation = log(nrow(A)), nstart = 100, seed = 293)
template <- read.csv(file.path(books_dir, "SCORE_labels_to_fill.csv"),
                     stringsAsFactors = FALSE)
stopifnot(nrow(template) == nrow(A),
          identical(as.integer(template$index), as.integer(seq_len(nrow(A)))))
template$score_cluster <- fit$labels
template$score_ratio <- fit$ratios[, 1]

output_dir <- "SCORE_results/political_books"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(template, file.path(output_dir, "SCORE_labels.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()),
           file.path(output_dir, "SCORE_sessionInfo.txt"))
message("Saved labels in unchanged node order to ", output_dir)
