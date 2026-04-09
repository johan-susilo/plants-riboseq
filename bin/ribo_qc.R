#!/usr/bin/env Rscript

# Enhanced riboWaltz QC Script with Metaplot Generation
# Focus: Generate metaplots showing codon periodicity around start/stop sites per read length

# Performance setup
options(device = "pdf")
Sys.setenv(OMP_NUM_THREADS = "16")
options(mc.cores = 16)

# User library path with fallback
user_lib_path <- "/nas/cluster_data/homes/johansusiloe/R/library"
if (dir.exists(user_lib_path)) {
  tryCatch({
    .libPaths(c(user_lib_path, .libPaths()))
    message("Using user R library: ", user_lib_path)
  }, error = function(e) {
    message("Warning: User library path issues, using system libraries")
    .libPaths(.libPaths()[.libPaths() != user_lib_path])
  })
} else {
  message("User library path not found, using system libraries")
}

# Load required packages with error handling
message("Loading required packages...")
required_packages <- c("optparse", "data.table", "GenomicAlignments", "GenomicRanges", 
                       "GenomicFeatures", "ggplot2", "riboWaltz", "parallel", "Rsamtools")

for (pkg in required_packages) {
  tryCatch({
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    message("✓ Loaded: ", pkg)
  }, error = function(e) {
    message("✗ Failed to load: ", pkg, " - ", e$message)
    stop("Critical package missing: ", pkg)
  })
}

# Performance settings
setDTthreads(16)
options(datatable.alloc.col = 1024)

# Command line options
option_list <- list(
  make_option(c("-t","--tx_bam"), type="character", help="Transcriptome BAM file (required)"),
  make_option(c("-g","--gtf"), type="character", help="Annotation GTF file (required)"),
  make_option(c("-o","--outdir"), type="character", default=".", help="Output directory"),
  make_option(c("--min_len"), type="integer", default=25, help="Min read length"),
  make_option(c("--max_len"), type="integer", default=35, help="Max read length"),
  make_option(c("-s","--sample"), type="character", default=NULL, help="Sample name"),
  make_option(c("--save_rdata"), action = "store_true", default = FALSE,
              help = "Save intermediate R data objects (boolean flag)"),
  make_option(c("--max_reads"), type="integer", default=1000000, help="Max reads for processing"),
  make_option(c("--window"), type="integer", default=50, help="Window around start/stop sites")
)

# Parse arguments
if (interactive() || length(commandArgs(trailingOnly = TRUE)) == 0) {
  message("Running in interactive mode...")
  opt <- list(
    tx_bam = "/bcst/MJL/johan/wd/2016_heat_Ara/heat_Ara_RPF_b1/mapping/heat_Ara_RPF_b1.tx.bam",
    gtf = "/homes/johansusiloe/wd/References/Arabidopsis/ensembl/Arabidopsis_thaliana.TAIR10.61.gtf",
    outdir = "/bcst/MJL/johan/wd/2016_heat_Ara/heat_Ara_RPF_b1/ribo_qc_metaplot_test",
    min_len = 25,
    max_len = 35,
    sample = "heat_Ara_RPF_b1",
    max_reads = 1000000,
    window = 50
  )
} else {
  opt <- parse_args(OptionParser(option_list=option_list))
}

# Validate required arguments
if (is.null(opt$tx_bam) || is.null(opt$gtf)) {
  stop("Error: Transcriptome BAM file and GTF file are required.")
}

if (!file.exists(opt$tx_bam)) {
  stop("Transcriptome BAM file not found: ", opt$tx_bam)
}

if (!file.exists(opt$gtf)) {
  # Try to resolve common reference locations if a basename was provided
  possible_paths <- c(
    opt$gtf,
    file.path("/homes/johansusiloe/wd/References/Arabidopsis/ensembl", opt$gtf),
    file.path("/homes/johansusiloe/wd/References/Arabidopsis", opt$gtf),
    file.path("/bcst/MJL/johan/wd/References/Arabidopsis/ensembl", opt$gtf),
    file.path(getwd(), opt$gtf)
  )
  found <- possible_paths[file.exists(possible_paths)]
  if (length(found) > 0) {
    opt$gtf <- found[1]
    message("Resolved GTF to: ", opt$gtf)
  } else {
    stop("GTF file not found: ", opt$gtf)
  }
}

# Set sample name
sample_name <- if (!is.null(opt$sample) && nzchar(opt$sample)) {
  opt$sample
} else {
  tools::file_path_sans_ext(basename(opt$tx_bam))
}

# Create output directory
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

message("=== riboWaltz QC Analysis with Metaplots ===")
message("Sample: ", sample_name)
message("Transcriptome BAM: ", opt$tx_bam)
message("GTF: ", opt$gtf)
message("Length range: ", opt$min_len, "-", opt$max_len, " nt")
message("Window size: ", opt$window, " nt")
message("Output directory: ", opt$outdir)

start_time <- Sys.time()

# Ensure BAM is indexed
bam_index_file <- paste0(opt$tx_bam, ".bai")
if (!file.exists(bam_index_file)) {
  message("Creating BAM index...")
  tryCatch({
    Rsamtools::indexBam(opt$tx_bam)
    message("BAM index created successfully")
  }, error = function(e) {
    stop("Failed to create BAM index: ", e$message)
  })
}

# Step 1: Create riboWaltz annotation
message("--- Step 1: Creating riboWaltz annotation ---")
annotation_dt <- create_annotation(opt$gtf)
message("Annotation created with ", nrow(annotation_dt), " transcripts")

# Step 2: Read transcriptome BAM
message("--- Step 2: Reading transcriptome BAM ---")

len_range <- seq(opt$min_len, opt$max_len)
param <- ScanBamParam(flag = scanBamFlag(isSecondaryAlignment = FALSE, isNotPassingQualityControls = FALSE))

message("Reading alignments from transcriptome BAM...")
bam_data <- readGAlignments(opt$tx_bam, param = param, use.names = TRUE)
message("Read ", length(bam_data), " alignments")

# Filter by read length
bam_data <- bam_data[width(bam_data) %in% len_range]
message("After length filtering (", opt$min_len, "-", opt$max_len, " nt): ", length(bam_data), " reads")

if (length(bam_data) == 0) {
  stop("No reads found in specified length range")
}

# Subsample if too many reads
if (length(bam_data) > opt$max_reads) {
  message("Subsampling to ", opt$max_reads, " reads...")
  bam_data <- bam_data[sample(length(bam_data), opt$max_reads)]
}

# Enhanced read name handling
read_names <- if (!is.null(names(bam_data)) && any(nzchar(names(bam_data)))) {
  names(bam_data)
} else {
  paste0("read_", seq_along(bam_data))
}

# Create reads data table for riboWaltz (transcriptome coordinates)
reads_dt <- data.table(
  transcript = as.character(seqnames(bam_data)),
  end5 = start(bam_data),
  end3 = end(bam_data),
  length = width(bam_data),
  read_id = read_names
)

message("Created reads data table with ", nrow(reads_dt), " reads")

# Filter to keep only transcripts present in annotation
unique_transcripts <- unique(reads_dt$transcript)
annotation_filtered <- annotation_dt[transcript %in% unique_transcripts]
reads_dt_filtered <- reads_dt[transcript %in% annotation_filtered$transcript]

message("After annotation filtering: ", nrow(reads_dt_filtered), " reads covering ", 
        length(unique(reads_dt_filtered$transcript)), " transcripts")

if (nrow(reads_dt_filtered) == 0) {
  stop("No reads overlap with annotated transcripts")
}

# Step 3: P-site calculation
message("--- Step 3: P-site calculation ---")

# Use riboWaltz psite function with minimal filtering
psite_success <- FALSE
tryCatch({
  psite_dt <- psite(reads_dt_filtered, flanking = 6, extremity = "auto")
  message("P-site calculation completed for ", nrow(psite_dt), " reads")
  psite_success <- TRUE
}, error = function(e) {
  message("P-site calculation failed: ", e$message)
  message("Using fixed offset approach...")
})

# Fallback to fixed offset if psite failed
if (!psite_success || !exists("psite_dt")) {
  message("Applying fixed 12nt offset for P-site...")
  reads_dt_filtered[, psite := end5 + 12]
  psite_dt <- copy(reads_dt_filtered)
  message("Fixed offset P-site calculation completed for ", nrow(psite_dt), " reads")
}

# Step 4: Generate metaplots using riboWaltz functions (CORRECTED APPROACH)
message("--- Step 4: Generating metaplots per read length (Corrected riboWaltz method) ---")

# Determine data type (RPF vs RNA-seq) based on read length distribution
rpf_lengths <- len_range[len_range >= 25 & len_range <= 35]  # Typical RPF lengths
rna_lengths <- len_range[len_range > 35 | len_range < 25]    # Atypical for RPF

data_type <- if (length(rpf_lengths) > length(rna_lengths)) "RPF" else "RNA"
message("Detected data type: ", data_type)

# Generate metaplots for each read length
metaplots_start <- list()
metaplots_stop <- list()

for (read_len in len_range) {
  message("Generating metaplot for ", read_len, " nt reads...")
  
  # Filter reads by length
  reads_len <- psite_dt[length == read_len]
  
  if (nrow(reads_len) < 100) {
    message("Skipping ", read_len, " nt - insufficient reads (", nrow(reads_len), ")")
    next
  }
  
  tryCatch({
    # Generate metaprofile using riboWaltz (creates both start and stop automatically)
    message("  - Generating metaprofiles (start and stop)...")
    
    # Use the original sample name from the data, not a modified one
    original_sample_names <- unique(reads_len$sample)
    main_sample <- if (length(original_sample_names) > 0) original_sample_names[1] else sample_name
    
    meta_profile <- metaprofile_psite(
      data = reads_len, 
      annotation = annotation_filtered, 
      sample = main_sample,              # Use actual sample name from data
      length_range = read_len,           # Single length
      utr5l = opt$window,               # Window upstream of start
      cdsl = opt$window,               # Window into CDS
      utr3l = opt$window               # Window into 3' UTR
    )
    
    if (!is.null(meta_profile) && nrow(meta_profile) > 0) {
      # Add metadata
      meta_profile[, read_length := read_len]
      meta_profile[, sample_name := sample_name]
      
      # Split into start and stop based on column names
      if ("distance_from_cds_start" %in% colnames(meta_profile)) {
        meta_start <- meta_profile[!is.na(distance_from_cds_start)]
        if (nrow(meta_start) > 0) {
          meta_start[, site_type := "start"]
          metaplots_start[[as.character(read_len)]] <- meta_start
          message("  ✓ Start metaprofile: ", nrow(meta_start), " positions")
        }
      }
      
      if ("distance_from_cds_stop" %in% colnames(meta_profile)) {
        meta_stop <- meta_profile[!is.na(distance_from_cds_stop)]
        if (nrow(meta_stop) > 0) {
          meta_stop[, site_type := "stop"]
          metaplots_stop[[as.character(read_len)]] <- meta_stop
          message("  ✓ Stop metaprofile: ", nrow(meta_stop), " positions")
        }
      }
    }
    
  }, error = function(e) {
    message("  ✗ Failed to generate metaprofile for ", read_len, " nt: ", e$message)
  })
}

# Process and plot results
if (length(metaplots_start) > 0) {
  message("--- Plotting START codon metaplots ---")
  
  # Combine all start metaplots
  combined_start <- rbindlist(metaplots_start, fill = TRUE)
  
  # Use riboWaltz plotting if possible
  tryCatch({
    # Create sample list for riboWaltz plotting
    sample_list <- unique(combined_start[, .(sample_name, read_length)])
    sample_names <- paste0(sample_list$sample_name, "_", sample_list$read_length, "nt")
    
    # riboWaltz metaplot (may need adjustment based on actual riboWaltz version)
    p_start_ribo <- metaplot(
      data = combined_start,
      sample = sample_names,
      plot_title = paste0("Start Codon Metaplot - ", sample_name, " (", data_type, ")"),
      colour_samples = TRUE
    )
    
    start_file_ribo <- file.path(opt$outdir, paste0(sample_name, "_start_metaplot_ribowaltz.pdf"))
    ggsave(start_file_ribo, p_start_ribo, width = 14, height = 10, dpi = 300)
    message("✓ riboWaltz start metaplot saved: ", start_file_ribo)
    
  }, error = function(e) {
    message("riboWaltz plotting failed, using custom plot: ", e$message)
    
    # Custom plotting as fallback
    if ("distance_from_cds_start" %in% colnames(combined_start)) {
      start_col <- "distance_from_cds_start"
    } else if ("distance" %in% colnames(combined_start)) {
      start_col <- "distance"
    } else {
      start_col <- names(combined_start)[grepl("distance|position", names(combined_start))][1]
    }
    
    if (!is.null(start_col) && start_col %in% colnames(combined_start)) {
      count_col <- if ("reads" %in% colnames(combined_start)) "reads" else 
                   if ("count" %in% colnames(combined_start)) "count" else
                   names(combined_start)[grepl("count|reads|freq", names(combined_start))][1]
      
      if (!is.null(count_col) && count_col %in% colnames(combined_start)) {
        p_start_custom <- ggplot(combined_start, aes_string(x = start_col, y = count_col)) +
          geom_line(aes(color = factor(read_length)), size = 1) +
          facet_wrap(~read_length, scales = "free_y", ncol = 3,
                     labeller = labeller(read_length = function(x) paste(x, "nt"))) +
          geom_vline(xintercept = 0, linetype = "dashed", color = "red", alpha = 0.7) +
          labs(title = paste0("Start Codon Metaplot - ", sample_name, " (", data_type, ")"),
               subtitle = "Position 0 = Start codon (AUG)",
               x = "Distance from Start Codon (nt)",
               y = "Read Count",
               color = "Read Length") +
          theme_minimal() +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"),
                plot.subtitle = element_text(hjust = 0.5),
                strip.text = element_text(face = "bold"))
        
        start_file_custom <- file.path(opt$outdir, paste0(sample_name, "_start_metaplot_custom.pdf"))
        ggsave(start_file_custom, p_start_custom, width = 15, height = 10, dpi = 300)
        message("✓ Custom start metaplot saved: ", start_file_custom)
      }
    }
  })
}

if (length(metaplots_stop) > 0) {
  message("--- Plotting STOP codon metaplots ---")
  
  # Combine all stop metaplots
  combined_stop <- rbindlist(metaplots_stop, fill = TRUE)
  
  # Use riboWaltz plotting if possible
  tryCatch({
    # Create sample list for riboWaltz plotting
    sample_list <- unique(combined_stop[, .(sample_name, read_length)])
    sample_names <- paste0(sample_list$sample_name, "_", sample_list$read_length, "nt")
    
    # riboWaltz metaplot
    p_stop_ribo <- metaplot(
      data = combined_stop,
      sample = sample_names,
      plot_title = paste0("Stop Codon Metaplot - ", sample_name, " (", data_type, ")"),
      colour_samples = TRUE
    )
    
    stop_file_ribo <- file.path(opt$outdir, paste0(sample_name, "_stop_metaplot_ribowaltz.pdf"))
    ggsave(stop_file_ribo, p_stop_ribo, width = 14, height = 10, dpi = 300)
    message("✓ riboWaltz stop metaplot saved: ", stop_file_ribo)
    
  }, error = function(e) {
    message("riboWaltz plotting failed, using custom plot: ", e$message)
    
    # Custom plotting as fallback
    if ("distance_from_cds_stop" %in% colnames(combined_stop)) {
      stop_col <- "distance_from_cds_stop"
    } else if ("distance" %in% colnames(combined_stop)) {
      stop_col <- "distance"
    } else {
      stop_col <- names(combined_stop)[grepl("distance|position", names(combined_stop))][1]
    }
    
    if (!is.null(stop_col) && stop_col %in% colnames(combined_stop)) {
      count_col <- if ("reads" %in% colnames(combined_stop)) "reads" else 
                   if ("count" %in% colnames(combined_stop)) "count" else
                   names(combined_stop)[grepl("count|reads|freq", names(combined_stop))][1]
      
      if (!is.null(count_col) && count_col %in% colnames(combined_stop)) {
        p_stop_custom <- ggplot(combined_stop, aes_string(x = stop_col, y = count_col)) +
          geom_line(aes(color = factor(read_length)), size = 1) +
          facet_wrap(~read_length, scales = "free_y", ncol = 3,
                     labeller = labeller(read_length = function(x) paste(x, "nt"))) +
          geom_vline(xintercept = 0, linetype = "dashed", color = "red", alpha = 0.7) +
          labs(title = paste0("Stop Codon Metaplot - ", sample_name, " (", data_type, ")"),
               subtitle = "Position 0 = Stop codon",
               x = "Distance from Stop Codon (nt)",
               y = "Read Count",
               color = "Read Length") +
          theme_minimal() +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"),
                plot.subtitle = element_text(hjust = 0.5),
                strip.text = element_text(face = "bold"))
        
        stop_file_custom <- file.path(opt$outdir, paste0(sample_name, "_stop_metaplot_custom.pdf"))
        ggsave(stop_file_custom, p_stop_custom, width = 15, height = 10, dpi = 300)
        message("✓ Custom stop metaplot saved: ", stop_file_custom)
      }
    }
  })
}

# RPF-specific analysis (only if data appears to be RPF)
if (data_type == "RPF") {
  message("--- RPF-specific Analysis ---")
  
  # Periodicity analysis around start/stop codons
  if (length(metaplots_start) > 0 || length(metaplots_stop) > 0) {
    all_metaplots <- rbindlist(list(
      if(length(metaplots_start) > 0) rbindlist(metaplots_start, fill = TRUE),
      if(length(metaplots_stop) > 0) rbindlist(metaplots_stop, fill = TRUE)
    ), fill = TRUE)
    
    if (nrow(all_metaplots) > 0) {
      # Find distance column
      dist_col <- names(all_metaplots)[grepl("distance", names(all_metaplots))][1]
      count_col <- names(all_metaplots)[grepl("reads|count", names(all_metaplots))][1]
      
      if (!is.null(dist_col) && !is.null(count_col)) {
        # Calculate frame
        all_metaplots[, frame := get(dist_col) %% 3]
        
        # Aggregate by frame around start/stop (±15 nt for good periodicity signal)
        period_data <- all_metaplots[abs(get(dist_col)) <= 15]
        
        if (nrow(period_data) > 0) {
          period_summary <- period_data[, .(total_reads = sum(get(count_col), na.rm = TRUE)), 
                                      by = .(read_length, site_type, frame)]
          period_summary[, frame_pct := total_reads / sum(total_reads) * 100, by = .(read_length, site_type)]
          
          p_periodicity <- ggplot(period_summary, aes(x = factor(frame), y = frame_pct, fill = factor(frame))) +
            geom_col(alpha = 0.8) +
            facet_grid(site_type ~ read_length, 
                       labeller = labeller(read_length = function(x) paste(x, "nt"),
                                         site_type = function(x) paste(toupper(x), "codon"))) +
            scale_fill_manual(values = c("0" = "#E74C3C", "1" = "#3498DB", "2" = "#2ECC71")) +
            labs(title = paste0("RPF Periodicity Analysis - ", sample_name),
                 subtitle = "Frame distribution around start/stop codons (±15 nt)",
                 x = "Reading Frame",
                 y = "Percentage of Reads",
                 fill = "Frame") +
            theme_minimal() +
            theme(plot.title = element_text(hjust = 0.5, face = "bold"),
                  plot.subtitle = element_text(hjust = 0.5),
                  strip.text = element_text(face = "bold"))
          
          periodicity_file <- file.path(opt$outdir, paste0(sample_name, "_RPF_periodicity.pdf"))
          ggsave(periodicity_file, p_periodicity, width = 16, height = 8, dpi = 300)
          message("✓ RPF periodicity analysis saved: ", periodicity_file)
        }
      }
    }
  }
}

# Quality assessment
message("--- Quality Assessment ---")

# Calculate frame_counts first (needed for quality assessment)
if ("psite" %in% colnames(psite_dt)) {
  psite_dt[, frame := (psite - 1) %% 3]
  frame_counts <- psite_dt[, .N, by = frame][order(frame)]
} else {
  reads_dt_filtered[, psite := end5 + 12]
  reads_dt_filtered[, frame := (psite - 1) %% 3]
  frame_counts <- reads_dt_filtered[, .N, by = frame][order(frame)]
}
frame_counts[, percentage := round(N / sum(N) * 100, 1)]

if (data_type == "RPF") {
  # Assess frame bias (should be strong for good RPF data)
  frame_0_pct <- frame_counts[frame == 0, percentage]
  
  qc_message <- if (frame_0_pct > 60) {
    "✓ Excellent frame bias - high quality RPF data"
  } else if (frame_0_pct > 40) {
    "⚠ Moderate frame bias - acceptable RPF data"
  } else {
    "✗ Poor frame bias - check sample preparation or P-site calculation"
  }
  
  message("Frame 0 bias: ", frame_0_pct, "% - ", qc_message)
  
  # Calculate length distribution for assessment
  len_counts <- reads_dt_filtered[, .N, by = length][order(length)]
  len_counts[, percentage := round(N / sum(N) * 100, 1)]
  
  # Assess read length distribution (should be narrow for RPF)
  dominant_length_pct <- max(len_counts$percentage)
  if (dominant_length_pct > 50) {
    message("✓ Good read length specificity: ", dominant_length_pct, "% in dominant length")
  } else {
    message("⚠ Broad read length distribution - may indicate RNA contamination")
  }
}

message("✓ Metaplot analysis completed for ", data_type, " data")

# Step 5: Additional riboWaltz QC analysis
message("--- Step 5: Additional riboWaltz QC Analysis ---")

# Codon usage analysis by read length
tryCatch({
  for (read_len in len_range) {
    reads_len <- psite_dt[length == read_len]
    if (nrow(reads_len) >= 100) {
      codon_usage <- codon_usage_psite(reads_len, annotation_filtered)
      
      # Save codon usage results
      codon_file <- file.path(opt$outdir, paste0(sample_name, "_", read_len, "nt_codon_usage.csv"))
      fwrite(codon_usage, codon_file)
      message("✓ Codon usage for ", read_len, " nt saved: ", codon_file)
    }
  }
}, error = function(e) {
  message("Warning: Codon usage analysis failed: ", e$message)
})

# Generate length-specific P-site offset plots
message("--- P-site offset verification by length ---")

# Plot P-site offsets by read length to verify optimal offsets
if (exists("psite_dt") && "psite_offset" %in% colnames(psite_dt)) {
  offset_summary <- psite_dt[, .(
    median_offset = median(psite_offset, na.rm = TRUE),
    mean_offset = mean(psite_offset, na.rm = TRUE),
    count = .N
  ), by = length]
  
  p_offsets <- ggplot(offset_summary, aes(x = factor(length), y = median_offset)) +
    geom_col(fill = "darkblue", alpha = 0.7) +
    geom_text(aes(label = round(median_offset, 1)), vjust = -0.5) +
    labs(title = paste0("P-site Offsets by Read Length - ", sample_name),
         subtitle = "Median offset from 5' end to P-site",
         x = "Read Length (nt)", 
         y = "P-site Offset (nt)") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  offset_file <- file.path(opt$outdir, paste0(sample_name, "_psite_offsets.pdf"))
  ggsave(offset_file, p_offsets, width = 10, height = 6, dpi = 300)
  message("✓ P-site offset plot saved: ", offset_file)
}

# Step 6: Basic QC plots (length and frame distribution)
message("--- Step 6: Generating basic QC plots ---")

# Length distribution (if not calculated in quality assessment)
if (!exists("len_counts")) {
  len_counts <- reads_dt_filtered[, .N, by = length][order(length)]
  len_counts[, percentage := round(N / sum(N) * 100, 1)]
}

p_length <- ggplot(len_counts, aes(x = factor(length), y = N)) +
  geom_col(fill = "steelblue", alpha = 0.7) +
  geom_text(aes(label = paste0(N, "\n(", percentage, "%)")), vjust = -0.5, size = 3) +
  labs(title = paste0("Read Length Distribution - ", sample_name),
       subtitle = paste0("Total reads: ", sum(len_counts$N)),
       x = "Read Length (nt)", y = "Number of Reads") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))

length_file <- file.path(opt$outdir, paste0(sample_name, "_length_distribution.pdf"))
ggsave(length_file, p_length, width = 12, height = 8, dpi = 300)
message("✓ Length distribution saved: ", length_file)

# Frame analysis (frame_counts already calculated in quality assessment)
p_frame <- ggplot(frame_counts, aes(x = factor(frame), y = percentage)) +
  geom_col(fill = c("#E74C3C", "#3498DB", "#2ECC71"), alpha = 0.8) +
  geom_text(aes(label = paste0(percentage, "%")), vjust = -0.5, size = 4, fontface = "bold") +
  labs(title = paste0("Frame Distribution - ", sample_name),
       subtitle = paste0("Total reads: ", sum(frame_counts$N), " | Frame 0: ", frame_counts[frame == 0, percentage], "%"),
       x = "Reading Frame", y = "Percentage of Reads") +
  ylim(0, max(frame_counts$percentage) * 1.1) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))

frame_file <- file.path(opt$outdir, paste0(sample_name, "_frame_distribution.pdf"))
ggsave(frame_file, p_frame, width = 10, height = 7, dpi = 300)
message("✓ Frame distribution saved: ", frame_file)

# Step 7: Generate summary
message("--- Step 7: Generating summary ---")

processing_time <- as.numeric(Sys.time() - start_time, units = "secs")

summary_file <- file.path(opt$outdir, paste0(sample_name, "_metaplot_summary.txt"))

cat("=== riboWaltz QC Analysis with Metaplots Summary ===\n", file = summary_file)
cat("Sample: ", sample_name, "\n", file = summary_file, append = TRUE)
cat("Processing time: ", round(processing_time, 2), " seconds\n", file = summary_file, append = TRUE)
cat("Transcriptome BAM: ", opt$tx_bam, "\n", file = summary_file, append = TRUE)
cat("Total reads analyzed: ", nrow(reads_dt_filtered), "\n", file = summary_file, append = TRUE)
cat("Length range: ", opt$min_len, "-", opt$max_len, " nt\n", file = summary_file, append = TRUE)
cat("Window size: ", opt$window, " nt\n", file = summary_file, append = TRUE)
cat("Transcripts covered: ", length(unique(reads_dt_filtered$transcript)), "\n", file = summary_file, append = TRUE)

if (length(metaplots_start) > 0 || length(metaplots_stop) > 0) {
  cat("riboWaltz metaplots generated - Start: ", length(metaplots_start), ", Stop: ", length(metaplots_stop), "\n", file = summary_file, append = TRUE)
  cat("Data type detected: ", data_type, "\n", file = summary_file, append = TRUE)
  if (data_type == "RPF") {
    frame_0_pct <- frame_counts[frame == 0, percentage]
    cat("Frame 0 bias: ", frame_0_pct, "%\n", file = summary_file, append = TRUE)
  }
}

cat("\nFrame Distribution:\n", file = summary_file, append = TRUE)
for (i in seq_len(nrow(frame_counts))) {
  cat("  Frame ", frame_counts[i, frame], ": ", frame_counts[i, N], " reads (", frame_counts[i, percentage], "%)\n", 
      file = summary_file, append = TRUE)
}

cat("\nLength Distribution:\n", file = summary_file, append = TRUE)
for (i in seq_len(nrow(len_counts))) {
  cat("  ", len_counts[i, length], " nt: ", len_counts[i, N], " reads (", len_counts[i, percentage], "%)\n", 
      file = summary_file, append = TRUE)
}

message("✓ Summary saved: ", summary_file)

# Final status
message("=== Analysis Complete ===")
message("Processing time: ", round(processing_time, 2), " seconds")
message("Generated metaplot files:")
if (exists("start_file_ribo")) message("  - ", start_file_ribo)
if (exists("stop_file_ribo")) message("  - ", stop_file_ribo)
if (exists("start_file_custom")) message("  - ", start_file_custom)
if (exists("stop_file_custom")) message("  - ", stop_file_custom)
if (exists("periodicity_file")) message("  - ", periodicity_file)
if (exists("offset_file")) message("  - ", offset_file)
message("Generated QC files:")
message("  - ", length_file)
message("  - ", frame_file)
message("  - ", summary_file)

message("✓ SUCCESS: riboWaltz QC analysis with metaplots completed successfully")
