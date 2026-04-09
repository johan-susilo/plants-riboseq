#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(stringr)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: plot_star_log.R <Log.final.out> <title> <outfile_pdf>")
}
logfile <- args[[1]]
title <- args[[2]]
outfile <- args[[3]]

if (!file.exists(logfile)) {
  pdf(outfile, width = 6, height = 4)
  plot.new(); title(main = paste0(title, " (missing Log.final.out)"))
  dev.off(); quit(status = 0)
}

lines <- readLines(logfile, warn = FALSE)
get_val <- function(pattern){
  x <- lines[str_detect(lines, fixed(pattern))]
  if (length(x) == 0) return(NA_real_)
  # STAR formats like: "Uniquely mapped reads % | 80.00%"
  val <- sub(".*\\|\\s*", "", x[1])
  val <- trimws(val)
  val <- sub("%$", "", val)
  suppressWarnings(as.numeric(val))
}
get_int <- function(pattern){
  x <- lines[str_detect(lines, fixed(pattern))]
  if (length(x) == 0) return(NA_real_)
  val <- sub(".*\\|\\s*", "", x[1])
  suppressWarnings(as.numeric(gsub(",", "", val)))
}

uniq <- get_val("Uniquely mapped reads %")
mult <- get_val("% of reads mapped to multiple loci")
tooShort <- get_val("% of reads unmapped: too short")
mm <- get_val("% of reads unmapped: too many mismatches")
other <- get_val("% of reads unmapped: other")

df <- data.frame(
  category = factor(c("Unique","Multi","Unmapped: too short","Unmapped: mismatches","Unmapped: other"),
                    levels=c("Unique","Multi","Unmapped: too short","Unmapped: mismatches","Unmapped: other")),
  percent = c(uniq, mult, tooShort, mm, other)
)

df$percent[is.na(df$percent)] <- 0

p <- ggplot(df, aes(x = category, y = percent)) +
  geom_col(fill = "#4E79A7") +
  geom_text(aes(label = sprintf("%.1f%%", percent)), vjust = -0.4, size = 3.2) +
  ylim(0, max(100, max(df$percent, na.rm=TRUE) * 1.15)) +
  labs(title = title, x = NULL, y = "Reads (%)") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

ggsave(outfile, p, width = 7, height = 4.5)
