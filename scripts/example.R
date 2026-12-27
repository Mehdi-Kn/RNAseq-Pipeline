# Count selected comparisons and distinct targets in the published supplement.
summarize_days <- function(d, cutoff, minimum = 1) {
    stopifnot(identical(names(d), c("target_id", "day", "adjusted_p", "log2fc")),
              nrow(d) > 0, !anyNA(d), !anyDuplicated(d[c("target_id", "day")]),
              all(d$day %in% c(6, 9, 12, 15)), all(is.finite(d$log2fc)),
              all(d$adjusted_p >= 0 & d$adjusted_p <= 1))
    keep <- d$adjusted_p < cutoff & abs(d$log2fc) >= minimum
    hits <- d[keep, ]
    counts <- vapply(c(6, 9, 12, 15), function(day) sum(hits$day == day), integer(1))
    data.frame(adjusted_p_below = cutoff, minimum_abs_log2fc = minimum,
               day = c("6", "9", "12", "15", "any"),
               comparisons = c(counts, nrow(hits)),
               genes = c(counts, length(unique(hits$target_id))))
}

main <- function() {
    d <- read.delim("data/example/t3.tsv")
    stopifnot(nrow(d) == 31089L)
    strict <- summarize_days(d, 0.01)
    wider <- summarize_days(d, 0.05)
    for (folder in c("results/tables", "results/figures"))
        dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    write.table(rbind(strict, wider), "results/tables/drought.tsv",
                sep = "\t", quote = FALSE, row.names = FALSE)
    png("results/figures/drought.png", width = 1600, height = 960, res = 160)
    on.exit(dev.off())
    par(mar = c(4, 5, 4, 1), las = 1, family = "sans", fg = "#17384B")
    values <- rbind(strict$genes, wider$genes)
    cols <- c("#12685E", "#A54820")
    pos <- barplot(values, beside = TRUE, names.arg = c("Day 6", "Day 9", "Day 12", "Day 15", "Any day"),
                   border = NA, ylim = c(0, 15800), col = cols,
                   main = "Distinct targets relative to day 0", cex.names = 0.9)
    text(pos, values + 500, labels = format(as.vector(values), big.mark = ",", trim = TRUE), cex = .76)
    legend("topleft", legend = c("Adjusted P < 0.01", "Adjusted P < 0.05"),
           fill = cols, bty = "n", cex = .85)
    mtext("Absolute log2 fold change of at least 1  |  Xu et al. (2023), Supplementary Table 3", side = 1, line = 2.6, cex = .77)
}

if (sys.nframe() == 0L) main()
