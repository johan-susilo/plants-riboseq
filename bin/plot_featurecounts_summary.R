#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: plot_featurecounts_summary.R <counts_summary_txt> <title> <outfile_pdf>")
}
summary_file <- args[[1]]
title <- args[[2]]
outfile <- args[[3]]

if (!file.exists(summary_file)) {
  pdf(outfile, width = 6, height = 4)
  plot.new(); title(main = paste0(title, " (missing featureCounts summary)"))
  dev.off(); quit(status = 0)
}

df <- tryCatch(read_tsv(summary_file, show_col_types = FALSE), error = function(e) NULL)
if (is.null(df) || nrow(df) == 0) {
  pdf(outfile, width = 6, height = 4)
  plot.new(); title(main = paste0(title, " (empty summary)"))
  dev.off(); quit(status = 0)
}

# featureCounts summary has rows per sample; we expect a single row file for this sample
row <- df[1,]
# Columns typically: Status, Assigned, Unassigned_Ambiguity, ... when in long format; but summary file is transposed.
# The standard "*_counts.txt.summary" has two columns: Status and <sample>, with many rows.
if (all(c("Status") %in% names(df))) {
  # Long format: barplot by Status
  names(df)[names(df) != "Status"] <- "value"
  df$value <- as.numeric(df$value)
  p <- ggplot(df, aes(x = Status, y = value)) +
    geom_col(fill = "#59A14F") +
    labs(title = title, x = NULL, y = "Reads") +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
  ggsave(outfile, p, width = 7, height = 4.5)
  quit(status = 0)
}

# If in wide format (unlikely here), just write a placeholder
pdf(outfile, width = 6, height = 4)
plot.new(); title(main = paste0(title, " (unsupported summary format)"))
dev.off()
