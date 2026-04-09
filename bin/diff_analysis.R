run_dge_analysis <- function(count_matrix, coldata, opt, BPPARAM_obj) {
  assay_type <- trimws(unlist(strsplit(opt$assayTypeToSelect, ",")))
  message(paste("--- Running DGE analysis for assay type:", assay_type, "---"))

  coldata_sub <- coldata[coldata[[opt$assayTypeColumn]] == assay_type, ]
  count_matrix_sub <- count_matrix[, rownames(coldata_sub)]

  design_formula <- get_design_formula(opt, te_model = FALSE)
  deseq_run <- run_deseq_core(count_matrix_sub, coldata_sub, design_formula, BPPARAM_obj)
  dds <- deseq_run$dds

  coef_name <- paste0(opt$contrastFactor, "_", opt$contrastNumerator, "_vs_", opt$contrastDenominator)
  res_unshrunk <- results(dds, name=coef_name)
  res_shrunk <- lfcShrink(dds, coef=coef_name, type="apeglm")

  results_df <- as.data.frame(res_shrunk) %>%
    rownames_to_column("gene_id") %>%
    mutate(
        pvalue = res_unshrunk$pvalue[match(gene_id, rownames(res_unshrunk))],
        lfcSE = res_unshrunk$lfcSE[match(gene_id, rownames(res_unshrunk))]
    )

  return(list(dds = dds, results_df = results_df, genes_kept = deseq_run$genes_kept))
}


run_te_analysis <- function(count_matrix, coldata, opt, BPPARAM_obj) {
  message("--- Running Three-Model TE Analysis ---")

  coldata_rna <- coldata[coldata[[opt$assayTypeColumn]] == "RNA", ]
  dds_rna <- run_deseq_core(count_matrix[, rownames(coldata_rna)], coldata_rna, get_design_formula(opt), BPPARAM_obj)$dds
  res_rna_unshrunk <- results(dds_rna, name=paste0(opt$contrastFactor, "_", opt$contrastNumerator, "_vs_", opt$contrastDenominator))
  res_rna_shrunk <- lfcShrink(dds_rna, coef=paste0(opt$contrastFactor, "_", opt$contrastNumerator, "_vs_", opt$contrastDenominator), type="apeglm")

  coldata_rpf <- coldata[coldata[[opt$assayTypeColumn]] == "RPF", ]
  dds_rpf <- run_deseq_core(count_matrix[, rownames(coldata_rpf)], coldata_rpf, get_design_formula(opt), BPPARAM_obj)$dds
  res_rpf_unshrunk <- results(dds_rpf, name=paste0(opt$contrastFactor, "_", opt$contrastNumerator, "_vs_", opt$contrastDenominator))
  res_rpf_shrunk <- lfcShrink(dds_rpf, coef=paste0(opt$contrastFactor, "_", opt$contrastNumerator, "_vs_", opt$contrastDenominator), type="apeglm")
  
  coldata_te <- coldata[coldata[[opt$assayTypeColumn]] %in% c("RNA", "RPF"), ]
  coldata_te[[opt$assayTypeColumn]] <- factor(coldata_te[[opt$assayTypeColumn]], levels = c("RNA", "RPF"))
  deseq_run_te <- run_deseq_core(count_matrix[, rownames(coldata_te)], coldata_te, get_design_formula(opt, te_model = TRUE), BPPARAM_obj)
  dds_te <- deseq_run_te$dds

  # Resolve TE interaction coefficient robustly from resultsNames
  coef_te_name <- resolve_te_coef_name(dds_te, opt)
  res_te <- results(dds_te, name = coef_te_name)
  res_te_shrunk <- lfcShrink(dds_te, coef = coef_te_name, type = "apeglm")

  message("Combining results...")
  df_rna <- data.frame(gene_id = rownames(res_rna_unshrunk),
                         log2FoldChange_RNA = res_rna_shrunk$log2FoldChange,
                         lfcSE_RNA = res_rna_unshrunk$lfcSE,
                         pvalue_RNA = res_rna_unshrunk$pvalue,
                         padj_RNA = res_rna_unshrunk$padj)
  df_rpf <- data.frame(gene_id = rownames(res_rpf_unshrunk),
                         log2FoldChange_RPF = res_rpf_shrunk$log2FoldChange,
                         lfcSE_RPF = res_rpf_unshrunk$lfcSE,
                         pvalue_RPF = res_rpf_unshrunk$pvalue,
                         padj_RPF = res_rpf_unshrunk$padj)
                         
  df_te <- data.frame(gene_id = rownames(res_te),
                        log2FoldChange_TE = res_te_shrunk$log2FoldChange,
                        lfcSE_TE = res_te$lfcSE,
                        pvalue_TE = res_te$pvalue,
                        padj_TE = res_te$padj,
                        stat_TE = res_te$stat) 

  results_df <- data.frame(gene_id = rownames(dds_te)) %>%
    left_join(df_rna, by = "gene_id") %>% left_join(df_rpf, by = "gene_id") %>% left_join(df_te, by = "gene_id") %>%
    mutate(
      # Ensure numeric types after joins
      log2FoldChange_RNA = suppressWarnings(as.numeric(log2FoldChange_RNA)),
      log2FoldChange_RPF = suppressWarnings(as.numeric(log2FoldChange_RPF)),
      log2FoldChange_TE  = suppressWarnings(as.numeric(log2FoldChange_TE))
    ) %>%
    filter(!is.na(log2FoldChange_TE))

  return(list(dds = dds_te, results_df = results_df, genes_kept = deseq_run_te$genes_kept))
}


classify_genes <- function(results_df, analysis_mode, opt) {
  message("\n--- CLASSIFYING GENES ---")

  if (analysis_mode != "TE") {
    classified_df <- results_df %>%
      mutate(
        Direction = case_when(
          is.na(padj) | is.na(log2FoldChange) ~ "Not Significant",
          padj < opt$padj & log2FoldChange > opt$lfc ~ "Upregulated",
          padj < opt$padj & log2FoldChange < -opt$lfc ~ "Downregulated",
          TRUE ~ "Not Significant"
        ),
        Plot_Category = Direction,
        Regulatory_Category = Direction
      )
  } else {
    # This block handles all TE mode classifications
    if (opt$TE_significant_only) {
      message("TE_significant_only is TRUE. Simplifying TE categories.")
      classified_df <- results_df %>%
        mutate(
          sig_te = !is.na(padj_TE) & padj_TE < opt$padj,
          Plot_Category = case_when(
            sig_te & log2FoldChange_TE > opt$lfc ~ "TE_significant - Upregulated",
            sig_te & log2FoldChange_TE < -opt$lfc ~ "TE_significant - Downregulated",
            sig_te & log2FoldChange_TE > -opt$lfc & log2FoldChange_TE < opt$lfc ~ "TE_significant - Intermediate",
            !sig_te ~ "Not Significant"
          ),
          Regulatory_Category = if_else(Plot_Category != "Not Significant", "TE-significant", "Not Significant")
        )
    } else {
      message("TE_significant_only is FALSE. Using detailed TE categories.")
      classified_df <- results_df %>%
        mutate(
          is_unclassifiable = is.na(padj_RNA) | is.na(padj_RPF) | is.na(padj_TE) |
                                is.na(log2FoldChange_RNA) | is.na(log2FoldChange_RPF) | is.na(log2FoldChange_TE),

          sig_rna = !is.na(padj_RNA) & padj_RNA < opt$padj,
          sig_rpf = !is.na(padj_RPF) & padj_RPF < opt$padj,
          sig_te = !is.na(padj_TE) & padj_TE < opt$padj,

          Regulatory_Category = case_when(
            is_unclassifiable ~ "Not Significant",
            sig_te & !sig_rna & sig_rpf ~ "Exclusive",
            sig_te & sig_rna & !sig_rpf ~ "Buffered (Stabilized)",
            sig_te & sig_rna & sig_rpf & sign(log2FoldChange_RNA) != sign(log2FoldChange_TE) ~ "Buffered (Dampened)",
            sig_te & sig_rna & sig_rpf & sign(log2FoldChange_RNA) == sign(log2FoldChange_TE) ~ "Intensified",
            !sig_te & sig_rna & sig_rpf ~ "Forwarded",
            sig_rna & !sig_rpf & !sig_te ~ "RNA-specific",
            sig_rpf & !sig_rna & !sig_te ~ "RPF-specific",
            sig_te & !sig_rna & !sig_rpf ~ "TE-specific",
            sig_te ~ "Other-TE-significant",
            TRUE ~ "Not Significant"
          ),

          Plot_Category = case_when(
            Regulatory_Category == "Intensified" & log2FoldChange_RPF > 0 ~ "Intensified - Upregulated",
            Regulatory_Category == "Intensified" & log2FoldChange_RPF < 0 ~ "Intensified - Downregulated",
            Regulatory_Category == "Forwarded" & log2FoldChange_RNA > 0 ~ "Forwarded - Upregulated",
            Regulatory_Category == "Forwarded" & log2FoldChange_RNA < 0 ~ "Forwarded - Downregulated",
            Regulatory_Category == "Exclusive" & log2FoldChange_TE > 0 ~ "Exclusive - Upregulated",
            Regulatory_Category == "Exclusive" & log2FoldChange_TE < 0 ~ "Exclusive - Downregulated",
            Regulatory_Category == "Buffered (Dampened)" & sign(log2FoldChange_RNA) > 0 ~ "Buffered - Dampened (RNA Up)",
            Regulatory_Category == "Buffered (Dampened)" & sign(log2FoldChange_RNA) < 0 ~ "Buffered - Dampened (RNA Down)",
            Regulatory_Category == "Buffered (Stabilized)" & sign(log2FoldChange_RNA) > 0 ~ "Buffered - Stabilized (RNA Up)",
            Regulatory_Category == "Buffered (Stabilized)" & sign(log2FoldChange_RNA) < 0 ~ "Buffered - Stabilized (RNA Down)",
            Regulatory_Category == "RNA-specific" & log2FoldChange_RNA > 0 ~ "RNA-specific - Upregulated",
            Regulatory_Category == "RNA-specific" & log2FoldChange_RNA < 0 ~ "RNA-specific - Downregulated",
            Regulatory_Category == "RPF-specific" & log2FoldChange_RPF > 0 ~ "RPF-specific - Upregulated",
            Regulatory_Category == "RPF-specific" & log2FoldChange_RPF < 0 ~ "RPF-specific - Downregulated",
            Regulatory_Category == "TE-specific" & log2FoldChange_TE > 0 ~ "TE-specific - Upregulated",
            Regulatory_Category == "TE-specific" & log2FoldChange_TE < 0 ~ "TE-specific - Downregulated",
            Regulatory_Category == "Other-TE-significant" & log2FoldChange_TE > 0 ~ "Other-TE-significant - Upregulated",
            Regulatory_Category == "Other-TE-significant" & log2FoldChange_TE < 0 ~ "Other-TE-significant - Downregulated",
            TRUE ~ Regulatory_Category
          )
        )
    }

    # Add the final Direction column based on the calculated Plot_Category
    classified_df <- classified_df %>%
      mutate(
        Direction = case_when(
          grepl("Upregulated", Plot_Category, fixed = TRUE) ~ "Upregulated",
          grepl("Downregulated", Plot_Category, fixed = TRUE) ~ "Downregulated",
          grepl("(RNA Up)|(RPF Up)", Plot_Category) ~ "Upregulated",
          grepl("(RNA Down)|(RPF Down)", Plot_Category) ~ "Downregulated",
          TRUE ~ "Not Significant"
        )
      ) %>%
      dplyr::select(-any_of(c("is_unclassifiable", "sig_rna", "sig_rpf", "sig_te")))
  }

  write_csv(classified_df, file.path(opt$outdir, "all_genes_classified.csv"))
  return(classified_df)
}
