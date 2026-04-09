install_and_load <- function(packages, bioc = FALSE) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message(paste("Installing package:", pkg))
      if (bioc) {
        BiocManager::install(pkg, update = FALSE, ask = FALSE)
      } else {
        install.packages(pkg, repos = "https://cloud.r-project.org")
      }
    }
    # Load the package quietly
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}


get_design_formula <- function(opt, te_model = FALSE) {
    base_design <- if (te_model) {
        paste(opt$assayTypeColumn, "+", opt$contrastFactor, "+", opt$assayTypeColumn, ":", opt$contrastFactor)
    } else {
        opt$contrastFactor
    }

    if (!is.null(opt$batchColumn)) {
        return(as.formula(paste("~", opt$batchColumn, "+", base_design)))
    } else {
        return(as.formula(paste("~", base_design)))
    }
}


run_deseq_core <- function(counts, coldata, design_formula, BPPARAM_obj) {
  tryCatch({
    stopifnot(is.matrix(counts) || is.data.frame(counts), nrow(coldata) >= 2, all(colnames(counts) %in% rownames(coldata)))

    # Report library sizes to aid debugging
    lib_sizes <- colSums(counts)
    message("Library sizes (sum of counts) for selected samples:")
    message(paste(paste0(names(lib_sizes), ": ", lib_sizes), collapse = "; "))

    non_zero_samples <- lib_sizes > 0
    if (!any(non_zero_samples)) {
        stop(paste0(
            "All selected samples have zero total counts.\n",
            "Samples: ", paste(colnames(counts), collapse=", "), "\n",
            "Assay/design subset may be mismatched or counts file lacks reads for these samples."
        ))
    }
    if (any(!non_zero_samples)) {
        warning(paste("Removing samples with zero total counts:", paste(colnames(counts)[!non_zero_samples], collapse=", ")))
        counts <- counts[, non_zero_samples, drop=FALSE]
        coldata <- coldata[colnames(counts), , drop=FALSE]
    }

    dds <- DESeqDataSetFromMatrix(countData = round(counts), colData = coldata, design = design_formula)
    keep <- filterByExpr(dds, design = model.matrix(design_formula, data=colData(dds)))
    genes_kept <- sum(keep)
    message(sprintf("Filtered %d low-count genes. %d genes retained for analysis.", sum(!keep), genes_kept))
    dds <- dds[keep,]

    dds <- DESeq(dds, parallel = (opt$cores > 1), BPPARAM = BPPARAM_obj)
    return(list(dds = dds, genes_kept = genes_kept))
  }, error = function(e) {
    stop(sprintf("DESeq2 analysis failed: %s\nCheck input data and design formula.", e$message))
  })
}


# Resolve the TE interaction coefficient name robustly from resultsNames.
# Falls back to intelligent pattern matching and provides clear errors if not found.
resolve_te_coef_name <- function(dds, opt) {
  rn <- tryCatch(resultsNames(dds), error = function(e) character())
  if (length(rn) == 0) {
    stop("resultsNames(dds) returned no names; DESeq might have failed or design is invalid.")
  }

  # Expected canonical name for interaction term e.g., "TypeRPF.ConditionB"
  expected <- paste0(opt$assayTypeColumn, "RPF.", opt$contrastFactor, opt$contrastNumerator)
  if (expected %in% rn) {
    message("Found TE interaction coefficient: ", expected)
    return(expected)
  }

  # Try common variants: dot or colon between interaction terms
  patt_exact <- paste0("^", opt$assayTypeColumn, "RPF[.:]", opt$contrastFactor, opt$contrastNumerator, "$")
  cand <- rn[grepl(patt_exact, rn, perl = TRUE)]
  if (length(cand) == 1) {
    message("Resolved TE coefficient via pattern: ", cand)
    return(cand)
  }

  # More relaxed: must contain assay type with RPF and the contrast factor + numerator
  cand2 <- rn[grepl(paste0(opt$assayTypeColumn, "RPF"), rn, fixed = TRUE) &
                grepl(paste0(opt$contrastFactor, ".*", opt$contrastNumerator), rn)]
  if (length(cand2) == 1) {
    message("Resolved TE coefficient via relaxed pattern: ", cand2)
    return(cand2)
  }

  # Last resort: case-insensitive search for both 'RPF' and numerator token
  cand3 <- rn[grepl("RPF", rn, ignore.case = TRUE) & grepl(opt$contrastNumerator, rn, ignore.case = TRUE)]
  if (length(cand3) >= 1) {
    message("Multiple possible TE coefficients found, choosing first: ", cand3[1])
    return(cand3[1])
  }

  stop(sprintf(
    "Could not resolve TE interaction coefficient. Looked for '%s'. Available names: %s",
    expected, paste(rn, collapse = ", ")
  ))
}


add_effect_sizes <- function(results_df, analysis_mode) {
  tryCatch({
    if (analysis_mode == "TE") {
      results_df <- results_df %>%
        mutate(
          effect_size_RNA = log2FoldChange_RNA / lfcSE_RNA,
          effect_size_RPF = log2FoldChange_RPF / lfcSE_RPF,
          effect_size_TE = log2FoldChange_TE / lfcSE_TE
        )
    } else {
      results_df <- results_df %>%
        mutate(
          effect_size = log2FoldChange / lfcSE,
          lfc_lower_ci = log2FoldChange - 1.96 * lfcSE,
          lfc_upper_ci = log2FoldChange + 1.96 * lfcSE
        )
    }
    return(results_df)
  }, error = function(e) {
    warning("Effect size calculation failed: ", e$message)
    return(results_df)
  })
}


write_log_file <- function(final_results, analysis_results, opt, analysis_mode) {
    log_file_path <- file.path(opt$outdir, "analysis_log.txt")
    sink(log_file_path)

    cat("Analysis run on:", format(Sys.time()), "\n")
    cat("\n--- Parameters Used ---\n")
    print(opt)

    cat("\n\n--- Summary Statistics ---\n")
    cat(sprintf("Genes retained after filtering: %d\n", analysis_results$genes_kept))

    sig_counts <- final_results %>%
        filter(Direction != "Not Significant") %>%
        count(Direction)

    up_count <- sig_counts %>% filter(Direction == "Upregulated") %>% pull(n)
    down_count <- sig_counts %>% filter(Direction == "Downregulated") %>% pull(n)

    cat(sprintf("Significantly upregulated genes: %d\n", ifelse(length(up_count)>0, up_count, 0)))
    cat(sprintf("Significantly downregulated genes: %d\n", ifelse(length(down_count)>0, down_count, 0)))

    if(analysis_mode == "TE") {
        cat("\n--- TE Category Counts ---\n")
        category_counts <- final_results %>%
            count(Plot_Category) %>%
            arrange(desc(n))
        for(i in 1:nrow(category_counts)) {
            cat(sprintf("%s: %d\n", category_counts$Plot_Category[i], category_counts$n[i]))
        }
    }

    cat("\n\n--- Session Info ---\n")
    print(sessionInfo())

    sink()
}


setup_fonts <- function(opt) {
  if (!is.null(opt$fontDir) && !is.na(opt$fontDir) && nzchar(opt$fontDir) && dir.exists(opt$fontDir)) {
    # Attempt to register typical Source Sans 3 files
    regular <- list.files(opt$fontDir, pattern = "(?i)SourceSans3-?Regular\\.ttf$", full.names = TRUE)
    bold <- list.files(opt$fontDir, pattern = "(?i)SourceSans3-?Bold\\.ttf$", full.names = TRUE)
    italic <- list.files(opt$fontDir, pattern = "(?i)SourceSans3-?Italic\\.ttf$", full.names = TRUE)
    bolditalic <- list.files(opt$fontDir, pattern = "(?i)SourceSans3-?BoldItalic\\.ttf$", full.names = TRUE)

    # Fallbacks in case of naming differences like "SourceSans3-SemiBold" etc.
    if (length(bold) == 0) bold <- list.files(opt$fontDir, pattern = "(?i)SourceSans3-?(SemiBold|Bold)\\.ttf$", full.names = TRUE)
    if (length(italic) == 0) italic <- list.files(opt$fontDir, pattern = "(?i)SourceSans3-?It\\.ttf$", full.names = TRUE)
    if (length(bolditalic) == 0) bolditalic <- list.files(opt$fontDir, pattern = "(?i)SourceSans3-?(SemiBold|Bold)It(alic)?\\.ttf$", full.names = TRUE)

    # Only proceed if at least regular exists
    if (length(regular) > 0) {
      try({
        sysfonts::font_add(
          family = opt$fontFamily,
          regular = regular[1],
          bold = if (length(bold) > 0) bold[1] else regular[1],
          italic = if (length(italic) > 0) italic[1] else regular[1],
          bolditalic = if (length(bolditalic) > 0) bolditalic[1] else if (length(bold) > 0 && length(italic) > 0) bold[1] else regular[1]
        )
        showtext::showtext_auto()
        message(sprintf("Registered local font '%s' from %s", opt$fontFamily, opt$fontDir))
      }, silent = TRUE)
    } else {
      message(sprintf("No regular font file found in %s; using system fonts.", opt$fontDir))
    }
  }
}
