source("scripts/example.R")
tab <- read.delim("results/tables/drought.tsv")
stopifnot(nrow(tab) == 10L, all(tab$genes == c(4739, 5252, 9058, 9405, 12523,
                                              5825, 5810, 9474, 9980, 13250)),
          all(tab$comparisons[tab$day == "any"] == c(28454, 31089)),
          file.size("results/figures/drought.png") > 5000)
toy <- data.frame(target_id = c(1, 1, 2), day = c(6, 9, 12),
                  adjusted_p = c(.009, .009, .01), log2fc = c(1, -1, 2))
out <- summarize_days(toy, .01)
stopifnot(out$genes[5] == 1, out$comparisons[5] == 2,
          inherits(try(summarize_days(rbind(toy, toy), .01), silent = TRUE), "try-error"))
cat("Counts, threshold boundaries and duplicate rejection verified.\n")
