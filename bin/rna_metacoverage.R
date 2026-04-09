#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(GenomicFeatures)
  library(GenomicAlignments)
  library(Rsamtools)
  library(GenomicRanges)
  library(ggplot2)
  library(dplyr)
})

option_list <- list(
  make_option(c("-b","--bam"), type="character", help="Input BAM"),
  make_option(c("-g","--gtf"), type="character", help="Annotation GTF"),
  make_option(c("-o","--outdir"), type="character", default=".", help="Output dir"),
  make_option(c("-s","--sample"), type="character", default=NULL, help="Sample name"),
  make_option(c("--bins"), type="integer", default=100, help="Number of bins for metagene profile"),
  make_option(c("--min_len"), type="integer", default=100, help="Minimum transcript length to include")
)
opt <- parse_args(OptionParser(option_list=option_list))
stopifnot(!is.null(opt$bam), !is.null(opt$gtf))
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

sample_name <- if (!is.null(opt$sample) && nzchar(opt$sample)) opt$sample else tools::file_path_sans_ext(basename(opt$bam))

message("--- Building TxDb ---")
txdb <- suppressWarnings(makeTxDbFromGFF(opt$gtf, format = "gtf"))

# Use exons by transcript and only keep transcripts with sufficient length
exbytx <- exonsBy(txdb, by = "tx")
# Compute transcript lengths (sum of exon widths)
len <- sum(width(exbytx))
keep <- names(len)[len >= opt$min_len]
exbytx <- exbytx[keep]
if (length(exbytx) == 0) {
  warning("No transcripts pass length filter; writing empty plot")
  pdf(file.path(opt$outdir, paste0(sample_name, "_RNA_metacoverage.pdf")), width=7, height=4.5)
  plot.new(); title(main = paste0("RNA metacoverage - ", sample_name, " (no transcripts)"))
  dev.off(); quit(status=0)
}

message("--- Reading alignments ---")
param <- ScanBamParam(flag = scanBamFlag(isSecondaryAlignment = FALSE, isDuplicate = NA))
# Read in chunks to reduce memory for big BAMs
bam <- BamFile(opt$bam, yieldSize = 1e6)
open(bam)
# Use BAM header to get actual chromosome lengths (avoid huge IRanges)
hdr_targets <- tryCatch({ scanBamHeader(opt$bam)[[1]]$targets }, error = function(e) NULL)
chrom_lengths <- if (!is.null(hdr_targets)) setNames(as.numeric(hdr_targets), names(hdr_targets)) else c()
cv_list <- vector("list", length(exbytx))
names(cv_list) <- names(exbytx)
# Precompute coverage for chromosomes lazily
cov_cache <- new.env(parent = emptyenv())
get_cov <- function(seqname) {
  key <- as.character(seqname)
  if (exists(key, envir = cov_cache, inherits = FALSE)) return(get(key, envir = cov_cache))
  # compute coverage over this seqname
  len <- suppressWarnings(as.integer(chrom_lengths[[key]]))
  # Fallback/cap if length is missing or too large for Rle limit (~2^29)
  if (is.na(len) || len <= 0L) len <- 5e8
  len <- min(len, 536870912L)
  reads <- readGAlignments(bam, param = ScanBamParam(
    which = GRanges(seqname, IRanges(1, len)),
    flag = scanBamFlag(isSecondaryAlignment = FALSE)
  ))
  cov <- coverage(reads)
  assign(key, cov, envir = cov_cache)
  cov
}

message("--- Computing metagene profile ---")
nb <- opt$bins
prof_sum <- numeric(nb)
prof_n <- 0L

# Iterate transcripts (limit to, say, first 2000 to keep runtime reasonable)
max_tx <- min(length(exbytx), 2000L)
for (i in seq_len(max_tx)) {
  ex <- exbytx[[i]]
  # fetch per-chrom coverage
  cov <- get_cov(seqnames(ex)[1])
  # concatenate exons in transcription order depending on strand
  if (as.character(strand(ex)[1]) == "-") {
    ex <- rev(ex)
  }
  # Sample coverage across concatenated exons
  exon_cov <- numeric(sum(width(ex)))
  pos <- 1L
  for (j in seq_along(ex)) {
    gr <- ex[j]
    chr <- as.character(seqnames(gr))
    cv_chr <- cov[[chr]]
    if (is.null(cv_chr)) next
    s <- start(gr); e <- end(gr)
    # Ensure within vector bounds of coverage vector
    cov_len <- length(cv_chr)
    s_idx <- max(1L, min(as.integer(s), cov_len))
    e_idx <- max(0L, min(as.integer(e), cov_len))
    if (e_idx < s_idx) next
    vals <- as.numeric(cv_chr[s_idx:e_idx])
    L <- length(vals)
    if (L <= 0) next
    exon_cov[pos:(pos+L-1)] <- vals
    pos <- pos + L
  }
  L_tot <- length(exon_cov)
  if (L_tot < nb) next
  # Scale to nb bins with a grouping vector of length L_tot
  idx <- ceiling(seq_len(L_tot) * nb / L_tot)
  # Ensure idx within [1, nb]
  idx[idx < 1L] <- 1L
  idx[idx > nb] <- nb
  binned <- tapply(exon_cov, idx, mean)
  # Reindex to ensure we have exactly nb bins in order
  binned <- as.numeric(binned[as.character(seq_len(nb))])
  if (any(is.na(binned)) || length(binned) != nb) next
  prof_sum <- prof_sum + as.numeric(binned)
  prof_n <- prof_n + 1L
}
close(bam)

if (prof_n == 0) {
  warning("No transcripts processed; writing empty plot")
  pdf(file.path(opt$outdir, paste0(sample_name, "_RNA_metacoverage.pdf")), width=7, height=4.5)
  plot.new(); title(main = paste0("RNA metacoverage - ", sample_name, " (no data)"))
  dev.off(); quit(status=0)
}

prof <- prof_sum / prof_n
x <- seq_len(nb) / nb

df <- data.frame(position = x, coverage = prof)
p <- ggplot(df, aes(x = position, y = coverage)) +
  geom_line(color = "#E15759", linewidth = 0.8) +
  labs(title = paste0("RNA metacoverage - ", sample_name), x = "Relative position (5' \u2192 3')", y = "Mean coverage") +
  theme_minimal(base_size = 12)

ggsave(file.path(opt$outdir, paste0(sample_name, "_RNA_metacoverage.pdf")), p, width = 7, height = 4.5)
