save_plot_multi <- function(plot, base_path, width, height, opt, dpi = 300) {
  formats <- if (!is.null(opt$outputFormats)) trimws(unlist(strsplit(opt$outputFormats, ","))) else c("png")
  if (length(formats) == 0) formats <- c("png")

  # Helper: enforce transparent plot backgrounds when requested/needed
  make_transparent <- function(p) {
    p + theme(
      panel.background = element_rect(fill = "transparent", colour = NA),
      plot.background = element_rect(fill = "transparent", colour = NA),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.box.background = element_rect(fill = "transparent", colour = NA)
    )
  }

  for (fmt in tolower(formats)) {
    out_path <- paste0(base_path, ".", fmt)
    if (fmt == "png") {
      bg_png <- if (!is.null(opt$transparentPNG) && isTRUE(opt$transparentPNG)) "transparent" else "white"
      plot_to_save <- if (identical(bg_png, "transparent")) make_transparent(plot) else plot
      ggsave(out_path, plot = plot_to_save, width = width, height = height, dpi = dpi, type = "cairo", bg = bg_png)
    } else if (fmt == "pdf") {
      # Always save PDFs with transparent background
      plot_to_save <- make_transparent(plot)
      ggsave(out_path, plot = plot_to_save, width = width, height = height, device = cairo_pdf, bg = "transparent")
    } else if (fmt == "svg") {
      plot_to_save <- make_transparent(plot)
      ggsave(out_path, plot = plot_to_save, width = width, height = height, device = svglite::svglite, bg = "transparent")
    } else {
      # Fallback to PNG for unknown formats
      bg_png <- if (!is.null(opt$transparentPNG) && isTRUE(opt$transparentPNG)) "transparent" else "white"
      plot_to_save <- if (identical(bg_png, "transparent")) make_transparent(plot) else plot
      ggsave(paste0(base_path, ".png"), plot = plot_to_save, width = width, height = height, dpi = dpi, type = "cairo", bg = bg_png)
    }
  }
}


get_color_palette <- function(config_path = NULL) {
  # Default to CLI-provided config if available
  if (is.null(config_path)) {
    if (exists("opt") && !is.null(opt$configFile)) {
      config_path <- opt$configFile
    } else {
      config_path <- "config.yaml"
    }
  }
  # Define a robust default palette covering all categories used in plots
  default_palette <- c(
    "Upregulated" = "#e44040ff",
    "Downregulated" = "#354eceff",
    "Not Significant" = "#A8A8A8",
    "Marker Gene" = "#7d00f1ff",
    # TE framework categories
    "Intensified - Upregulated" = "#ec811cff",
    "Intensified - Downregulated" = "#e7b382ff",
    "Forwarded - Upregulated" = "#4daf4a",
    "Forwarded - Downregulated" = "#66a61e",
    "Exclusive - Upregulated" = "#a50707ff",
    "Exclusive - Downregulated" = "#cc6f6fff",
    "Buffered - Dampened (RNA Up)" = "#16777aff",
    "Buffered - Dampened (RNA Down)" = "#7b9d9eff",
    "Buffered (Stabilized)" = "#9cd1d3ff",
    "TE-specific - Upregulated" = "#3b358aff",
    "TE-specific - Downregulated" = "#a7a1e2ff",
    "RPF-specific - Upregulated" = "#984ea3",
    "RPF-specific - Downregulated" = "#b3b3e6",
    "RNA-specific - Upregulated" = "#ff7f00",
    "RNA-specific - Downregulated" = "#ffbb78",
    'Other-TE-significant - Upregulated'= '#00A8A8',
    'Other-TE-significant - Downregulated'= '#7FD8DA',
    'TE_significant - Downregulated' = '#7FD8DA',
    'TE_significant - Intermediate' = '#003366',
    'TE_significant - Upregulated' = '#00A8A8'
  )

  if (!file.exists(config_path)) {
    warning(paste("Config file not found at:", config_path, ". Using default palette."))
    return(default_palette)
  }
  config <- yaml::read_yaml(config_path)
  yaml_colors <- tryCatch({ unlist(config$colors) }, error = function(e) NULL)
  if (is.null(yaml_colors)) yaml_colors <- c()

  # Ensure TE_significant defaults exist in YAML overlay for backward compat
  if (is.null(yaml_colors['TE_significant - Upregulated'])) yaml_colors['TE_significant - Upregulated'] <- '#00A8A8'
  if (is.null(yaml_colors['TE_significant - Downregulated'])) yaml_colors['TE_significant - Downregulated'] <- '#7FD8DA'

  # Merge: YAML overrides defaults where provided
  merged <- default_palette
  merged[names(yaml_colors)] <- yaml_colors
  return(merged)
}


get_theme_colors <- function(config_path = NULL) {
  if (is.null(config_path)) {
    if (exists("opt") && !is.null(opt$configFile)) {
      config_path <- opt$configFile
    } else {
      config_path <- "config.yaml"
    }
  }
  defaults <- list(primary = "#003366", accent = "#00A8A8", background = "#F9F9F9", text = "#333333")
  if (!file.exists(config_path)) return(defaults)
  config <- tryCatch(yaml::read_yaml(config_path), error = function(e) NULL)
  if (is.null(config) || is.null(config$theme)) return(defaults)
  theme <- config$theme
  for (k in names(defaults)) if (is.null(theme[[k]])) theme[[k]] <- defaults[[k]]
  return(theme)
}


apply_global_theme <- function(opt) {
  th <- get_theme_colors(opt$configFile)
  base_family <- ifelse(!is.null(opt$fontFamily), opt$fontFamily, "")
  base_size <- ifelse(!is.null(opt$fontSize), opt$fontSize, 14)
  ggplot2::theme_set(
    ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
      ggplot2::theme(
        text = ggplot2::element_text(color = th$text),
        plot.title = ggplot2::element_text(color = th$text, face = "bold"),
        plot.subtitle = ggplot2::element_text(color = th$text),
        axis.text = ggplot2::element_text(color = th$text),
        axis.title = ggplot2::element_text(color = th$text),
        legend.text = ggplot2::element_text(color = th$text),
        legend.title = ggplot2::element_text(color = th$text),
        panel.background = ggplot2::element_rect(fill = th$background, color = NA),
        plot.background = ggplot2::element_rect(fill = th$background, color = NA)
      )
  )
}


get_top_ranked_genes <- function(data, n_labels, padj_col, lfc_col, p_threshold, lfc_threshold, te_padj_col = NULL) {
  if (n_labels <= 0 || is.null(n_labels)) {
    return(data.frame()) # Return empty frame if no labels are requested
  }

  # --- Data Integrity Check ---
  # Define all potential value columns that must be complete (not NA)
  all_value_cols <- c("padj_RNA", "log2FoldChange_RNA", 
                      "padj_RPF", "log2FoldChange_RPF", 
                      "padj_TE", "log2FoldChange_TE")
                      
  # Find which of these columns actually exist in the input data
  cols_to_check <- intersect(all_value_cols, names(data))

  # Filter out any rows that have an NA in any of these critical columns
  if (length(cols_to_check) > 0) {
    data <- data %>%
      filter(if_all(all_of(cols_to_check), ~ !is.na(.)))
  }
  # --- End of Integrity Check ---

  # Ensure columns for ranking/filtering exist after the NA check
  required_cols <- c(padj_col, lfc_col)
  if (!is.null(te_padj_col)) {
    required_cols <- c(required_cols, te_padj_col)
  }
  if (!all(required_cols %in% names(data))) {
    warning("One or more required columns for labeling were not found in the data. Returning no labels.")
    return(data.frame())
  }
  
  # Create the pool of all possible genes to label by applying all significance filters
  candidate_genes <- data %>%
    filter(.data[[padj_col]] < p_threshold & abs(.data[[lfc_col]]) > lfc_threshold)

  # Apply the additional TE significance filter if requested
  if (!is.null(te_padj_col)) {
    candidate_genes <- candidate_genes %>%
      filter(.data[[te_padj_col]] < p_threshold)
  }

  if (nrow(candidate_genes) == 0) {
    return(data.frame()) # No genes left to label after filtering
  }

  # Allocate the number of labels to fetch from different categories.
  # We take roughly half based on p-value and half based on extreme LFC.
  n_pval <- ceiling(n_labels / 2)
  n_lfc <- floor(n_labels / 2)
  n_lfc_up <- ceiling(n_lfc / 2)
  n_lfc_down <- floor(n_lfc / 2)
  
  # 1. Select top N by smallest p-value
  top_by_pval <- candidate_genes %>%
    arrange(.data[[padj_col]]) %>%
    head(n_pval)
    
  # 2. Select top N by highest LFC (from up-regulated candidates)
  top_by_lfc_up <- candidate_genes %>%
    filter(.data[[lfc_col]] > 0) %>%
    arrange(desc(.data[[lfc_col]])) %>%
    head(n_lfc_up)
    
  # 3. Select top N by lowest LFC (from down-regulated candidates)
  top_by_lfc_down <- candidate_genes %>%
    filter(.data[[lfc_col]] < 0) %>%
    arrange(.data[[lfc_col]]) %>%
    head(n_lfc_down)
    
  # Combine all selected genes and remove duplicates to get the final set
  final_labels <- bind_rows(top_by_pval, top_by_lfc_up, top_by_lfc_down) %>%
    distinct(gene_id, .keep_all = TRUE)
    
  return(final_labels)
}


check_replicate_consistency <- function(dds, opt) {
  tryCatch({
    vsd <- vst(dds, blind = FALSE)
    sample_info <- as.data.frame(colData(dds))

    png(file.path(opt$outdir, "replicate_correlation_heatmap.png"), width=8, height=8, units="in", res=300, type="cairo", bg = if (!is.null(opt$transparentPNG) && opt$transparentPNG) "transparent" else "white")
    pheatmap(
      cor(assay(vsd)),
      main = "Sample-to-Sample Correlation Heatmap",
      fontsize = if (!is.null(opt$fontSize)) opt$fontSize else 12,
      fontsize_row = if (!is.null(opt$fontSize)) max(6, round(opt$fontSize * 0.6)) else 8,
      fontsize_col = if (!is.null(opt$fontSize)) max(8, round(opt$fontSize * 0.8)) else 10
    )
    dev.off()

    consistency_metrics <- list()
    for (condition in unique(sample_info[[opt$contrastFactor]])) {
      for (assay_type in unique(sample_info[[opt$assayTypeColumn]])) {
        samples <- sample_info[[opt$contrastFactor]] == condition & sample_info[[opt$assayTypeColumn]] == assay_type
        if (sum(samples) > 1) {
          sub_cor_matrix <- cor(assay(vsd)[, samples])
          consistency_metrics[[paste(condition, assay_type, sep = "_")]] <- mean(sub_cor_matrix[upper.tri(sub_cor_matrix)])
        }
      }
    }

    sink(file.path(opt$outdir, "replicate_consistency.txt"))
    cat("=== Replicate Consistency (Mean Pearson Correlation) ===\n")
    for (name in names(consistency_metrics)) {
      cat(sprintf("%s: %.4f\n", name, consistency_metrics[[name]]))
    }
    sink()

    return(consistency_metrics)
  }, error = function(e) {
    warning(sprintf("Replicate consistency check failed: %s", e$message))
    return(NULL)
  })
}


create_filtering_venn_diagram <- function(gene_sets, opt) {
    tryCatch({
        th <- get_theme_colors(opt$configFile)
        p <- ggvenn(
            gene_sets,
            fill_color = c(th$primary, th$accent, th$text, th$background),
            stroke_size = 0.5, set_name_size = 4
        ) +
        labs(title = "Overlap of Expressed Genes",
             subtitle = "Based on filterByExpr criteria for each assay type") +
        theme(plot.title = element_text(hjust = 0.5),
              plot.subtitle = element_text(hjust = 0.5))

        save_plot_multi(p, file.path(opt$outdir, "filtering_venn_diagram"), width = 8, height = 6, opt = opt, dpi = 300)
        message("Filtering Venn diagram saved to: ", file.path(opt$outdir, paste0("filtering_venn_diagram.", ifelse(is.null(opt$outputFormats), "png", strsplit(opt$outputFormats, ",")[[1]][1]))))
    }, error = function(e) {
        warning("Failed to create Venn diagram: ", e$message)
    })
}


create_category_barplot <- function(classified_results) {
  # Use only the genes provided to this function as the population baseline
  total_input <- nrow(classified_results)

  plot_data <- classified_results %>%
    dplyr::filter(!is.na(Plot_Category)) %>%
    dplyr::count(Plot_Category) %>%
    dplyr::mutate(Percent = (n / total_input) * 100)

  if (nrow(plot_data) == 0) return(NULL)

  plot_data <- plot_data %>% dplyr::mutate(Plot_Category = reorder(Plot_Category, -n))

  category_palette <- get_color_palette()
  used_colors <- category_palette[as.character(plot_data$Plot_Category)]

  plot_data <- plot_data %>%
    dplyr::mutate(
      Plot_Category_wrapped = stringr::str_wrap(as.character(Plot_Category), width = 18),
      Label = paste0(n, " (", round(Percent, 1), "%)")
    )
  x_labels <- setNames(plot_data$Plot_Category_wrapped, plot_data$Plot_Category)

  ymax <- max(plot_data$n, na.rm = TRUE)

  ggplot(plot_data, aes(x = Plot_Category, y = n, fill = Plot_Category)) +
    geom_col(color = "black") +
    geom_text(aes(label = Label), vjust = -0.3, size = 3) +
    scale_fill_manual(values = used_colors) +
    labs(
      title = "Genes by Detailed Regulatory Category (excluding Not Significant)",
      subtitle = paste0("Total input genes: ", total_input),
      x = "Regulatory Category",
      y = "Number of Genes"
    ) +
    coord_cartesian(ylim = c(0, ymax * 1.12)) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.y = element_blank(),
      plot.background = element_rect(fill = NA, colour = NA),
      panel.background = element_rect(fill = NA, colour = NA)
    ) +
    scale_x_discrete(labels = x_labels)
}


create_summary_count_barplot <- function(final_results, analysis_mode, total_genes_analyzed, opt) {
    color_palette <- get_color_palette()
    th <- get_theme_colors(opt$configFile)
    # Use theme accent/primary: accent highlights (e.g., up), primary as baseline (e.g., down)
    bar_colors <- c(Upregulated = th$accent, Downregulated = th$primary)

    if (analysis_mode == "TE") {
        count_data <- final_results %>%
            dplyr::select(gene_id, starts_with("log2FoldChange_"), starts_with("padj_")) %>%
            tidyr::pivot_longer(
                cols = -gene_id,
                names_to = c(".value", "Component"),
                names_pattern = "(.+)_(RNA|RPF|TE)"
            ) %>%
            dplyr::filter(!is.na(padj)) %>%
            dplyr::mutate(Direction = dplyr::case_when(
                padj < opt$padj & log2FoldChange > opt$lfc ~ "Upregulated",
                padj < opt$padj & log2FoldChange < -opt$lfc ~ "Downregulated",
                TRUE ~ "Not Significant"
            )) %>%
            dplyr::filter(Direction != "Not Significant") %>%
            dplyr::count(Component, Direction)
    } else {
        count_data <- final_results %>%
            filter(Direction != "Not Significant") %>%
            count(Direction) %>%
            mutate(Component = analysis_mode)
    }

    # Ensure only the desired directions are kept and ordered; compute total plotted
    count_data <- count_data %>%
      dplyr::filter(Direction %in% c("Upregulated", "Downregulated")) %>%
      dplyr::mutate(Direction = factor(Direction, levels = c("Upregulated", "Downregulated")))

    if (nrow(count_data) == 0) {
        message("No differentially expressed genes found to generate the summary count plot.")
        return(NULL)
    }

    total_genes_plotted <- sum(count_data$n)

    p <- ggplot(count_data, aes(x = Direction, y = n, fill = Direction)) +
        geom_bar(stat = "identity", position = "dodge", color = "black") +
        geom_text(aes(label = n), vjust = -0.5, size = 3.5) +
        labs(
            title = "Summary of Differentially Expressed Genes",
            subtitle = paste0("Total Genes Plotted: ", total_genes_plotted, " (of ", total_genes_analyzed, " analyzed)"),
            x = "Regulation",
            y = "Number of Genes"
        ) +
        scale_fill_manual(name = "Regulation", values = bar_colors) +
        theme_bw(base_size = if (!is.null(opt$fontSize)) opt$fontSize else 14) +
        theme(
          legend.position = "none",
          axis.text.x = element_text(angle = 0, hjust = 0.5),
          plot.title = element_text(face = "bold"),
          plot.background = element_rect(fill = NA, colour = NA),
          panel.background = element_rect(fill = NA, colour = NA)
        )

    if (analysis_mode == "TE") {
        p <- p + facet_wrap(~Component, scales = "free_y")
    }

    return(p)
}


create_gene_filtering_barplot <- function(
  total_genes,
  retained_genes,
  analysis_mode,
  color_palette = get_color_palette(),
  included_key = "Upregulated",
  excluded_key = "Downregulated",
  opt = NULL
) {
  plot_data <- data.frame(
    Category = c("Included in Analysis", "Filtered Out"),
    Count = c(retained_genes, total_genes - retained_genes)
  )

  if (nrow(plot_data) == 0) return(NULL)

  th <- if (!is.null(opt)) get_theme_colors(opt$configFile) else get_theme_colors(NULL)
  filter_colors <- c(
    "Included in Analysis" = th$primary,
    "Filtered Out" = th$accent
  )

  ggplot(plot_data, aes(x = Category, y = Count, fill = Category)) +
    geom_bar(stat = "identity", color = "black") +
    geom_text(aes(label = Count), vjust = -0.5, size = if (!is.null(opt$fontSize)) opt$fontSize/ggplot2::.pt else 5) +
    scale_fill_manual(values = filter_colors) +
    labs(
      title = paste("Gene Counts Before and After Filtering (", analysis_mode, "Mode )"),
      subtitle = paste("Total Genes Before Filtering:", total_genes),
      x = "",
      y = "Number of Genes"
    ) +
    theme_bw(base_size = if (!is.null(opt$fontSize)) opt$fontSize else 14) +
    theme(
      legend.position = "none",
      plot.background = element_rect(fill = NA, colour = NA),
      panel.background = element_rect(fill = NA, colour = NA)
    )
}


create_rna_rpf_scatter_plot <- function(classified_results, opt) {
    # Filter out genes with missing data needed for plotting or labeling
    plot_data <- classified_results %>%
      filter(!is.na(log2FoldChange_RNA) & !is.na(log2FoldChange_RPF) & !is.na(padj_TE))

    # Determine if a TE significance filter should be applied
    te_filter_col <- if ("padj_TE" %in% names(plot_data)) "padj_TE" else NULL

    marker_genes <- if (!is.null(opt$markerGenes)) trimws(unlist(strsplit(opt$markerGenes, ","))) else c()
    # Parse interest genes for exclusive labeling if provided
    interest_genes <- if (!is.null(opt$interestGenes)) trimws(unlist(strsplit(opt$interestGenes, ","))) else c()
    
    # Identify top-ranked genes, enforcing TE significance
    top_labels_df <- get_top_ranked_genes(
      data = plot_data %>% filter(!gene_id %in% marker_genes), # Exclude markers from the top N search
      n_labels = opt$topNLabels,
      padj_col = "padj_TE",
      lfc_col = "log2FoldChange_TE",
      p_threshold = opt$padj,
      lfc_threshold = opt$lfc,
      te_padj_col = te_filter_col 
    )

    # Identify user-provided marker genes without applying a significance filter (for labeling when no interest genes)
    marker_labels_df <- plot_data %>% 
      filter(gene_id %in% marker_genes | SYMBOL %in% marker_genes) %>%
      mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id))

    # Identify interest genes by gene_id or SYMBOL; when present, they will be the only labels
    interest_labels_df <- plot_data %>%
      filter(gene_id %in% interest_genes | SYMBOL %in% interest_genes) %>%
      mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id))
    
    # Add a 'text' column for ggplotly tooltips
    plot_data <- plot_data %>%
      mutate(text = paste("Gene:", SYMBOL,
                          "<br>Category:", Plot_Category,
                          "<br>RNA LFC:", round(log2FoldChange_RNA, 2),
                          "<br>RPF LFC:", round(log2FoldChange_RPF, 2),
                          "<br>TE LFC:", round(log2FoldChange_TE, 2),
                          "<br>p.adj (RNA):", format.pval(padj_RNA, digits=2, eps=0.001),
                          "<br>p.adj (RPF):", format.pval(padj_RPF, digits=2, eps=0.001),
                          "<br>p.adj (TE):", format.pval(padj_TE, digits=2, eps=0.001)))

    # (The rest of the plotting code is unchanged)
    category_counts <- plot_data %>% count(Plot_Category)
    legend_labels <- setNames(paste0(category_counts$Plot_Category, " (n: ", category_counts$n, ")"), category_counts$Plot_Category)
    insignificant_data <- plot_data %>% filter(Plot_Category == "Not Significant")
    significant_data <- plot_data %>% filter(Plot_Category != "Not Significant")
    lfc_cutoff <- opt$lfc
    #te_shift <- opt$teLineShift
    x_range <- range(plot_data$log2FoldChange_RNA, na.rm = TRUE)
    y_range <- range(plot_data$log2FoldChange_RPF, na.rm = TRUE)
    plot_limits_x <- c(floor(x_range[1]), ceiling(x_range[2]))
    plot_limits_y <- c(floor(y_range[1]), ceiling(y_range[2]))

    p_base <- if (isTRUE(opt$interactivePlots)) {
        ggplot() +
        geom_point(data = insignificant_data, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, color = Plot_Category, text = text), alpha = 0.5) +
        geom_point(data = significant_data, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, color = Plot_Category, text = text), alpha = 0.8) +
        scale_color_manual(values = get_color_palette(), name = "Regulatory Category", labels = legend_labels, drop = FALSE) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
        geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dotted", color = "black") +
        geom_hline(yintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dotted", color = "black") +
        labs(title = "RPF vs. Transcriptional Regulation", subtitle = paste(nrow(plot_data), "genes plotted"), x = "log2FC (RNA)", y = "log2FC (RPF)") +
        theme_bw(base_size = if (!is.null(opt$fontSize)) opt$fontSize else 14) +
        theme(legend.position = "bottom", legend.title = element_text(face = "bold"),
              panel.background = element_rect(fill = "grey92", colour = "grey92"), panel.grid.major = element_line(colour = "white"), panel.grid.minor = element_line(colour = "white")) +
        guides(color = guide_legend(nrow = 4, override.aes = list(alpha=1, size=3)))
    } else {
        ggplot() +
        geom_point(data = insignificant_data, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, color = Plot_Category), alpha = 0.5) +
        geom_point(data = significant_data, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, color = Plot_Category), alpha = 0.8) +
        scale_color_manual(values = get_color_palette(), name = "Regulatory Category", labels = legend_labels, drop = FALSE) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
        geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dotted", color = "black") +
        geom_hline(yintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dotted", color = "black") +
        labs(title = "RPF vs. Transcriptional Regulation", subtitle = paste(nrow(plot_data), "genes plotted"), x = "log2FC (RNA)", y = "log2FC (RPF)") +
        theme_bw(base_size = if (!is.null(opt$fontSize)) opt$fontSize else 14) +
        theme(legend.position = "bottom", legend.title = element_text(face = "bold"),
              panel.background = element_rect(fill = "grey92", colour = "grey92"), panel.grid.major = element_line(colour = "white"), panel.grid.minor = element_line(colour = "white")) +
        guides(color = guide_legend(nrow = 4, override.aes = list(alpha=1, size=3)))
    }

    th <- get_theme_colors(opt$configFile)

    if (nrow(interest_labels_df) > 0) {
      p_interactive <- p_base +
        geom_text(data = interest_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, label = Label), color = th$primary, fontface = "bold", size = 3, vjust = -1) +
        geom_text(data = marker_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, label = Label), color = th$accent, fontface = "bold", vjust = -1) +
        coord_cartesian(xlim = plot_limits_x, ylim = plot_limits_y, clip = "off")

      p_static <- p_base +
        geom_text_repel(data = interest_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, label = Label),
                        size = 4, max.overlaps = 50, box.padding = 0.6, color = th$primary, fontface = "bold") +
        geom_text_repel(data = marker_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, label = Label),
                        size = 4, max.overlaps = 20, box.padding = 0.6, color = th$accent, fontface = "bold") +
        coord_cartesian(xlim = plot_limits_x, ylim = plot_limits_y, clip = "off")
    } else {
      p_interactive <- p_base +
        geom_text(data = top_labels_df %>% mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, label = Label), size = 3, vjust = -1) +
        geom_text(data = marker_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, label = Label), color = th$accent, fontface = "bold", vjust = -1) +
        coord_cartesian(xlim = plot_limits_x, ylim = plot_limits_y, clip = "off")

      p_static <- p_base +
        geom_text_repel(data = top_labels_df %>% mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, label = Label),
                        size = 3, max.overlaps = 15, box.padding = 0.5) +
        geom_text_repel(data = marker_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_RPF, label = Label),
                        size = 4, max.overlaps = 20, box.padding = 0.6, color = th$accent, fontface = "bold") +
        coord_cartesian(xlim = plot_limits_x, ylim = plot_limits_y, clip = "off")
    }

    return(list(static_plot = p_static, interactive_ready_plot = p_interactive))
}


create_lfc_scatter_plot <- function(classified_results, opt) {
    # Filter out genes with missing data needed for plotting or labeling
    plot_data <- classified_results %>%
      filter(!is.na(log2FoldChange_RNA) & !is.na(log2FoldChange_TE) & !is.na(padj_TE))

    # Determine if a TE significance filter should be applied
    te_filter_col <- if ("padj_TE" %in% names(plot_data)) "padj_TE" else NULL

    marker_genes <- if (!is.null(opt$markerGenes)) trimws(unlist(strsplit(opt$markerGenes, ","))) else c()
    # Parse interest genes for exclusive labeling if provided
    interest_genes <- if (!is.null(opt$interestGenes)) trimws(unlist(strsplit(opt$interestGenes, ","))) else c()
    
    # Identify top-ranked genes, enforcing TE significance
    top_labels_df <- get_top_ranked_genes(
      data = plot_data %>% filter(!gene_id %in% marker_genes), # Exclude markers from the top N search
      n_labels = opt$topNLabels,
      padj_col = "padj_TE",
      lfc_col = "log2FoldChange_TE",
      p_threshold = opt$padj,
      lfc_threshold = opt$lfc,
      te_padj_col = te_filter_col
    )
    
    # Identify user-provided marker genes without applying a significance filter
    marker_labels_df <- plot_data %>% 
      filter(gene_id %in% marker_genes | SYMBOL %in% marker_genes) %>%
      mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id))

    # Identify interest genes by gene_id or SYMBOL; when present, they will be the only labels
    interest_labels_df <- plot_data %>%
      filter(gene_id %in% interest_genes | SYMBOL %in% interest_genes) %>%
      mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id))

    # Add a 'text' column for ggplotly tooltips
    plot_data <- plot_data %>%
      mutate(text = paste("Gene:", SYMBOL,
                          "<br>Category:", Plot_Category,
                          "<br>RNA LFC:", round(log2FoldChange_RNA, 2),
                          "<br>RPF LFC:", round(log2FoldChange_RPF, 2),
                          "<br>TE LFC:", round(log2FoldChange_TE, 2),
                          "<br>p.adj (RNA):", format.pval(padj_RNA, digits=2, eps=0.001),
                          "<br>p.adj (RPF):", format.pval(padj_RPF, digits=2, eps=0.001),
                          "<br>p.adj (TE):", format.pval(padj_TE, digits=2, eps=0.001)))
    
    # (The rest of the plotting code is unchanged)
    category_counts <- plot_data %>% count(Plot_Category)
    legend_labels <- setNames(paste0(category_counts$Plot_Category, " (n: ", category_counts$n, ")"), category_counts$Plot_Category)
    insignificant_data <- plot_data %>% filter(Plot_Category == "Not Significant")
    significant_data <- plot_data %>% filter(Plot_Category != "Not Significant")
    lfc_cutoff <- opt$lfc
    x_range <- range(plot_data$log2FoldChange_RNA, na.rm = TRUE)
    y_range <- range(plot_data$log2FoldChange_TE, na.rm = TRUE)
    plot_limits_x <- c(floor(x_range[1]), ceiling(x_range[2]))
    plot_limits_y <- c(floor(y_range[1]), ceiling(y_range[2]))

    p_base <- if (isTRUE(opt$interactivePlots)) {
        ggplot() +
        geom_point(data = insignificant_data, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, color = Plot_Category, text = text), alpha = 0.5) +
        geom_point(data = significant_data, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, color = Plot_Category, text = text), alpha = 0.8)
    } else {
        ggplot() +
        geom_point(data = insignificant_data, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, color = Plot_Category), alpha = 0.5) +
        geom_point(data = significant_data, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, color = Plot_Category), alpha = 0.8)
    }

    p_base <- p_base +
        scale_color_manual(values = get_color_palette(), name = "Regulatory Category", labels = legend_labels, drop = FALSE) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
        geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dotted", color = "black") +
        geom_hline(yintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dotted", color = "black") +
        labs(title = "Translational vs. Transcriptional Regulation", subtitle = paste(nrow(plot_data), "genes plotted"), x = "log2FC (RNA)", y = "log2FC (TE)") +
        theme_bw(base_size = 12) +
        theme(legend.position = "bottom", legend.title = element_text(size = 10, face = "bold"), legend.text = element_text(size = 9),
              panel.background = element_rect(fill = "grey92", colour = "grey92"), panel.grid.major = element_line(colour = "white"), panel.grid.minor = element_line(colour = "white")) +
        guides(color = guide_legend(nrow = 4, override.aes = list(alpha=1, size=3)))

    th <- get_theme_colors(opt$configFile)

    if (nrow(interest_labels_df) > 0) {
      p_interactive <- p_base +
        geom_text(data = interest_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, label = Label), color = th$primary, fontface = "bold", size = 3, vjust = -1) +
        geom_text(data = marker_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, label = Label), color = th$accent, fontface = "bold", vjust = -1) +
        coord_cartesian(xlim = plot_limits_x, ylim = plot_limits_y, clip = "off")

      p_static <- p_base +
        geom_text_repel(data = interest_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, label = Label),
                        size = 4, max.overlaps = 50, box.padding = 0.6, color = th$primary, fontface = "bold") +
        geom_text_repel(data = marker_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, label = Label),
                        size = 4, max.overlaps = 20, box.padding = 0.6, color = th$accent, fontface = "bold") +
        coord_cartesian(xlim = plot_limits_x, ylim = plot_limits_y, clip = "off")
    } else {
      p_interactive <- p_base +
        geom_text(data = top_labels_df %>% mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, label = Label), size = 3, vjust = -1) +
        geom_text(data = marker_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, label = Label), color = th$accent, fontface = "bold", vjust = -1) +
        coord_cartesian(xlim = plot_limits_x, ylim = plot_limits_y, clip = "off")

      p_static <- p_base +
        geom_text_repel(data = top_labels_df %>% mutate(Label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, label = Label),
                        size = 3, max.overlaps = 15, box.padding = 0.5) +
        geom_text_repel(data = marker_labels_df, aes(x = log2FoldChange_RNA, y = log2FoldChange_TE, label = Label),
                        size = 4, max.overlaps = 20, box.padding = 0.6, color = th$accent, fontface = "bold") +
        coord_cartesian(xlim = plot_limits_x, ylim = plot_limits_y, clip = "off")
    }

    return(list(static_plot = p_static, interactive_ready_plot = p_interactive))
}


create_3d_scatter_plot <- function(results_df, opt, config) {
     tryCatch({
        message("Generating interactive 3D LFC scatter plot for TE analysis.")
        plot_data_filtered <- results_df %>%
          filter(!is.na(log2FoldChange_RNA) & !is.na(log2FoldChange_RPF) & !is.na(log2FoldChange_TE))

        if (nrow(plot_data_filtered) == 0) {
          warning("No data available for 3D LFC plot after filtering for NA values.")
          return(NULL)
        }
        
        te_filter_col <- if ("padj_TE" %in% names(plot_data_filtered)) "padj_TE" else NULL

        # Identify top-ranked genes, enforcing TE significance
        top_ranked_genes <- get_top_ranked_genes(
            data = plot_data_filtered,
            n_labels = opt$topNLabels,
            padj_col = "padj_TE",
            lfc_col = "log2FoldChange_TE",
            p_threshold = opt$padj,
            lfc_threshold = opt$lfc,
            te_padj_col = te_filter_col
        )

        # Identify marker genes to also highlight, without a significance filter
        marker_genes <- if (!is.null(opt$markerGenes)) trimws(unlist(strsplit(opt$markerGenes, ","))) else c()
        marker_genes_df <- plot_data_filtered %>%
            filter(gene_id %in% marker_genes)

        # Combine the two sets of genes for highlighting
        genes_to_highlight_df <- bind_rows(top_ranked_genes, marker_genes_df) %>%
            distinct(gene_id, .keep_all = TRUE)

        # Prepare final plot data with highlighting info
        plot_data <- plot_data_filtered %>%
            mutate(
                text = paste(text = paste("Gene:", SYMBOL,
                          "<br>Category:", Plot_Category,
                          "<br>RNA LFC:", round(log2FoldChange_RNA, 2),
                          "<br>RPF LFC:", round(log2FoldChange_RPF, 2),
                          "<br>TE LFC:", round(log2FoldChange_TE, 2),
                          "<br>p.adj (RNA):", format.pval(padj_RNA, digits=2, eps=0.001),
                          "<br>p.adj (RPF):", format.pval(padj_RPF, digits=2, eps=0.001),
                          "<br>p.adj (TE):", format.pval(padj_TE, digits=2, eps=0.001))),
                highlight_size = if_else(gene_id %in% genes_to_highlight_df$gene_id, 8, 4),
                highlight_symbol = if_else(gene_id %in% genes_to_highlight_df$gene_id, 'diamond', 'circle')
            )

        color_map <- get_color_palette(opt$configFile)
        p <- plot_ly(
          data = plot_data,
          x = ~log2FoldChange_RNA, y = ~log2FoldChange_RPF, z = ~log2FoldChange_TE,
          color = ~Plot_Category, colors = color_map,
          text = ~text, hoverinfo = "text",
          type = "scatter3d", mode = "markers",
          marker = list(size = ~highlight_size, symbol = ~highlight_symbol, line = list(width = 0))
        ) %>% layout(
          title = '3D Scatter Plot of LFC (TE vs. RPF vs. RNA)',
          scene = list(xaxis = list(title = 'log2FC (RNA)'), yaxis = list(title = 'log2FC (RPF)'), zaxis = list(title = 'log2FC (TE)'))
        )
        return(p)

  }, error = function(e) {
    warning(paste("Failed to generate interactive 3D plot:", e$message))
    return(NULL)
  })
}


create_volcano_plot <- function(classified_results, opt, analysis_mode) {
  lfc_col <- if (analysis_mode == "TE") "log2FoldChange_TE" else "log2FoldChange"
  padj_col <- if (analysis_mode == "TE") "padj_TE" else "padj"

  plot_data <- classified_results %>%
    filter(!is.na(.data[[lfc_col]]) & !is.na(.data[[padj_col]]))

  # Determine if a TE significance filter should be applied
  # Important: do NOT enforce TE significance in DGE mode even if a padj_TE column exists
  te_filter_col <- if (analysis_mode == "TE" && "padj_TE" %in% names(plot_data)) "padj_TE" else NULL

  marker_genes <- if (!is.null(opt$markerGenes)) trimws(unlist(strsplit(opt$markerGenes, ","))) else c()
  interest_genes <- if (!is.null(opt$interestGenes)) trimws(unlist(strsplit(opt$interestGenes, ","))) else c()
  
  # Identify top-ranked genes, enforcing TE significance
  top_labels_df <- get_top_ranked_genes(
      data = plot_data %>% filter(!gene_id %in% marker_genes), # Exclude markers from the top N search
      n_labels = opt$topNLabels,
      padj_col = padj_col,
      lfc_col = lfc_col,
      p_threshold = opt$padj,
      lfc_threshold = opt$lfc,
      te_padj_col = te_filter_col
    )
    
  # Identify user-provided marker genes and interest genes without applying a significance filter
  marker_labels_df <- plot_data %>% filter(gene_id %in% marker_genes | SYMBOL %in% marker_genes)
  interest_labels_df <- plot_data %>% filter(gene_id %in% interest_genes | SYMBOL %in% interest_genes)

  # Build volcano plot using YAML-driven theme/colors and CLI styling options
  th <- get_theme_colors(opt$configFile)
  palette <- get_color_palette(opt$configFile)
  point_alpha <- if (!is.null(opt$volcanoAlpha)) opt$volcanoAlpha else 0.6
  point_size <- if (!is.null(opt$volcanoPointSize)) opt$volcanoPointSize else 2.5
  legend_rows <- if (!is.null(opt$legendRows)) opt$legendRows else 4
  legend_pos <- if (!is.null(opt$legendPosition)) opt$legendPosition else "bottom"
  label_size <- if (!is.null(opt$volcanoLabelSize)) opt$volcanoLabelSize else 3
  marker_label_size <- if (!is.null(opt$markerLabelSize)) opt$markerLabelSize else 4

  p_base <- ggplot(plot_data, aes(x = .data[[lfc_col]], y = -log10(.data[[padj_col]]),
                                   text = paste(
                                     "Gene:", ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id),
                                     "<br>LFC:", round(.data[[lfc_col]], 2),
                                     "<br>p.adj:", format.pval(.data[[padj_col]], digits=2)
                                   ))) +
    geom_point(aes(color = Plot_Category), alpha = point_alpha, size = point_size) +
    scale_color_manual(values = palette, name = "Regulatory Category", drop = FALSE) +
    geom_vline(xintercept = c(-opt$lfc, opt$lfc), linetype = "dashed", color = th$primary) +
    geom_hline(yintercept = -log10(opt$padj), linetype = "dashed", color = th$accent) +
    labs(
        title = sprintf("%s Analysis: Volcano Plot", analysis_mode),
        subtitle = paste(nrow(plot_data), "genes plotted"),
        x = "log2 Fold Change",
        y = "-log10(Adjusted P-value)"
    ) +
    theme(
        legend.position = legend_pos,
        legend.title = element_text(face = "bold"),
        legend.key.size = unit(0.6, "lines"),
        legend.key = element_blank()
    ) +
    guides(color = guide_legend(nrow = legend_rows, override.aes = list(alpha=1, size=3)))

    # Add labels for top-ranked, marker, and interest genes
    # If interest genes are provided, label ONLY interest and marker genes (suppress top labels)
    if (length(interest_genes) > 0) {
      p_interactive <- p_base +
        geom_text(data = interest_labels_df,
                  aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)),
                  color = th$primary, fontface = "bold", vjust = -1, size = marker_label_size) +
        geom_text(data = marker_labels_df,
                  aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)),
                  color = th$accent, fontface = "bold", vjust = -1, size = marker_label_size) +
        coord_cartesian(clip = "off")

      p_static <- p_base +
        geom_text_repel(data = interest_labels_df,
                        aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)),
                        size = marker_label_size, max.overlaps = 20, box.padding = 0.6,
                        color = th$primary, fontface = "bold") +
        geom_text_repel(data = marker_labels_df,
                        aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)),
                        size = marker_label_size, max.overlaps = 20, box.padding = 0.6,
                        color = th$accent, fontface = "bold") +
        coord_cartesian(clip = "off")
    } else {
      p_interactive <- p_base +
        geom_text(data = top_labels_df, aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), size = label_size, vjust = -1) +
        # Interest labels use THEME primary
        geom_text(data = interest_labels_df, aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), color = th$primary,
                  fontface = "bold", vjust = -1, size = marker_label_size) +
        # Marker labels use THEME accent
        geom_text(data = marker_labels_df, aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), color = th$accent,
                  fontface = "bold", vjust = -1, size = marker_label_size) +
        coord_cartesian(clip = "off")

      p_static <- p_base +
        geom_text_repel(data = top_labels_df, aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), size = label_size, max.overlaps = 15, box.padding = 0.5) +
        geom_text_repel(data = interest_labels_df, aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), size = marker_label_size, max.overlaps = 20, box.padding = 0.6,
                      color = th$primary, fontface = "bold") +
        # Marker labels use THEME accent
        geom_text_repel(data = marker_labels_df, aes(label = ifelse(!is.na(SYMBOL) & SYMBOL != "", SYMBOL, gene_id)), size = marker_label_size, max.overlaps = 20, box.padding = 0.6,
                      color = th$accent, fontface = "bold") +
        coord_cartesian(clip = "off")
    }
      return(list(static_plot = p_static, interactive_ready_plot = p_interactive))
}


create_per_replicate_heatmap <- function(dds, classified_results, opt) {
  tryCatch({
    heatmap_data <- classified_results

    # Parse interest genes once (before any filtering)
    interest_genes <- if (!is.null(opt$interestGenes)) trimws(unlist(strsplit(opt$interestGenes, ","))) else c()

    # Only apply category filtering when not in interest-only mode
    if (length(interest_genes) == 0 && !is.null(opt$heatmapCategories)) {
        selected_categories <- trimws(unlist(strsplit(opt$heatmapCategories, ",")))
        pattern <- paste(selected_categories, collapse = "|")
        heatmap_data <- heatmap_data %>% filter(grepl(pattern, Plot_Category))
        message(sprintf("Filtering heatmap for categories matching: '%s'", pattern))
        message(sprintf("Found %d genes in selected categories.", nrow(heatmap_data)))
    }

    if (length(interest_genes) > 0) {
      # Interest-only path: take only the requested genes (ID or SYMBOL), regardless of significance
      top_genes_df <- heatmap_data %>%
        filter(gene_id %in% interest_genes | SYMBOL %in% interest_genes)
      if (nrow(top_genes_df) == 0) {
        message("No interest genes found in the data for per-replicate heatmap.")
        return(NULL)
      }
      # Ensure Category exists for coloring; if missing/NA, set to 'Interest'
      if (!"Plot_Category" %in% colnames(top_genes_df)) top_genes_df$Plot_Category <- NA
      top_genes_df$Plot_Category[is.na(top_genes_df$Plot_Category) | top_genes_df$Plot_Category == ""] <- "Interest"
    } else {
      # Previous behavior: significant only, top 10 per category
      significant_genes_df <- heatmap_data %>%
        filter(Plot_Category != "Not Significant" & !is.na(padj_TE))
      if (nrow(significant_genes_df) == 0) {
        message("No significant genes to plot in heatmap for the selected categories. Falling back to top genes by |log2FoldChange_TE| across all genes.")
        # Fallback: pick top-N by |log2FoldChange_TE| from the full classified_results
        n_top <- if (!is.null(opt$topNLabels)) as.integer(opt$topNLabels) else 30
        fallback_df <- classified_results %>%
          filter(!is.na(log2FoldChange_TE)) %>%
          arrange(desc(abs(log2FoldChange_TE))) %>%
          slice_head(n = n_top)
        if (nrow(fallback_df) == 0) {
          warning("Heatmap fallback also found no genes with log2FoldChange_TE. Skipping heatmap.")
          return(NULL)
        }
        if (!"Plot_Category" %in% colnames(fallback_df)) fallback_df$Plot_Category <- NA
        fallback_df$Plot_Category[is.na(fallback_df$Plot_Category) | fallback_df$Plot_Category == ""] <- "Top-TE"
        top_genes_df <- fallback_df
      } else {
        top_genes_df <- significant_genes_df %>%
          group_by(Plot_Category) %>%
          arrange(padj_TE, .by_group = TRUE) %>%
          slice_head(n = 10) %>%
          ungroup()
      }
    }

    row_annotation_df <- top_genes_df %>%
        arrange(Plot_Category, desc(abs(log2FoldChange_TE))) %>%
        dplyr::select(gene_id, SYMBOL, Category = Plot_Category, `LFC_TE` = log2FoldChange_TE, `padj_TE` = padj_TE) %>%
        column_to_rownames("gene_id")

    # If interest genes provided, reorder rows to follow user input order
    if (length(interest_genes) > 0) {
        # Map user entries (gene_id or SYMBOL) to gene_id rows in the order given
        symbol_vec <- row_annotation_df$SYMBOL
        desired_ids <- c(
          intersect(interest_genes, rownames(row_annotation_df)),
          rownames(row_annotation_df)[match(interest_genes, symbol_vec, nomatch = 0)]
        )
        desired_ids <- unique(desired_ids[desired_ids %in% rownames(row_annotation_df)])
        if (length(desired_ids) > 0) {
          row_annotation_df <- row_annotation_df[desired_ids, , drop = FALSE]
        }
    }

    final_ordered_gene_ids <- rownames(row_annotation_df)
   
    vsd <- vst(dds, blind = FALSE)
    mat_ordered <- assay(vsd)[final_ordered_gene_ids, , drop = FALSE]

    # Row labels: prefer SYMBOL, fallback to gene_id
    sym_tmp <- row_annotation_df$SYMBOL
    row_labels <- ifelse(!is.na(sym_tmp) & sym_tmp != "", sym_tmp, rownames(row_annotation_df))
    row_annotation_df$SYMBOL <- NULL

    sample_annotation <- as.data.frame(colData(dds)[, c(opt$contrastFactor, opt$assayTypeColumn)])
    colnames(sample_annotation) <- c("Treatment", "Assay")

    palette <- get_color_palette()
    th <- get_theme_colors(opt$configFile)
    heatmap_color_gradient <- colorRampPalette(c(th$primary, "white", th$accent))(100)

    treatment_levels <- levels(factor(sample_annotation$Treatment))
    distinct_colors <- c("#FFC20A", "#0C7BDC", "#E66100", "#5D3A9B", "#1AFF1A", "#4B0092")
    if (length(treatment_levels) > length(distinct_colors)) {
        warning("More treatment levels than predefined colors. Colors may be recycled.")
        treatment_colors <- setNames(rep_len(distinct_colors, length.out = length(treatment_levels)), treatment_levels)
    } else {
        treatment_colors <- setNames(distinct_colors[1:length(treatment_levels)], treatment_levels)
    }

    category_colors <- get_color_palette()
    th <- get_theme_colors(opt$configFile)
    annotation_colors <- list(
        Treatment = treatment_colors,
        Assay = c("RNA" = th$primary, "RPF" = th$accent),
        Category = category_colors[names(category_colors) %in% unique(row_annotation_df$Category)],
        LFC_TE = colorRampPalette(c(th$primary, "white", th$accent))(100),
        padj_TE = colorRampPalette(c("gold", "darkblue"))(100)
    )

    # Helper to compute adaptive font sizes based on data and device size
    compute_heatmap_fonts <- function(base_size, n_rows, n_cols, width_in, height_in) {
      base <- if (is.null(base_size)) 12 else as.numeric(base_size)
      # Make scaling more conservative so text stays readable
      row_scale <- pmax(0.5, pmin(1, 60 / pmax(1, n_rows)))
      col_scale <- pmax(0.6, pmin(1, 60 / pmax(1, n_cols)))
      device_scale <- max(0.9, min(width_in / 11, height_in / 17))
      fs <- base * device_scale
      list(
        fontsize = round(max(10, min(36, fs))),
        fontsize_row = round(max(9, min(24, fs * 0.7 * row_scale))),
        fontsize_col = round(max(10, min(24, fs * 0.85 * col_scale)))
      )
    }

    # Device size (inches) used for consistent scaling
    .w_in <- as.numeric(opt$heatmapWidth); .h_in <- as.numeric(opt$heatmapHeight)
    fonts <- compute_heatmap_fonts(opt$fontSize, nrow(mat_ordered), ncol(mat_ordered), .w_in, .h_in)
    th <- get_theme_colors(opt$configFile)

    # Add gaps between category blocks unless plotting only interest genes
    cats <- row_annotation_df$Category
    gaps_r <- if (length(interest_genes) > 0) NULL else if (!is.null(cats) && length(cats) > 1) which(head(cats, -1) != tail(cats, -1)) else NULL

    # Determine formats and background behavior
    formats <- tolower(trimws(unlist(strsplit(opt$outputFormats, ","))))
    formats[formats == "jpeg"] <- "jpg"
    bg_for_fmt <- function(fmt) {
      if (fmt %in% c("png","jpg")) {
        if (isTRUE(opt$transparentPNG)) "transparent" else th$background
      } else if (fmt == "pdf") {
        if (isTRUE(opt$transparentPNG)) "transparent" else th$background
      } else {
        th$background
      }
    }

    for (fmt in formats) {
      if (fmt == "png") {
        png(file.path(opt$outdir, "TE_per_replicate_heatmap.png"), width=.w_in, height=.h_in, units="in", res=300, type="cairo", bg = bg_for_fmt(fmt))
      } else if (fmt == "jpg") {
        jpeg(file.path(opt$outdir, "TE_per_replicate_heatmap.jpg"), width=.w_in, height=.h_in, units="in", res=300, quality=95, bg = bg_for_fmt(fmt))
      } else if (fmt == "pdf") {
        pdf(file.path(opt$outdir, "TE_per_replicate_heatmap.pdf"), width=.w_in, height=.h_in, bg = bg_for_fmt(fmt), useDingbats = FALSE)
      } else {
        next
      }
      pheatmap(
        mat_ordered, annotation_col = sample_annotation, annotation_row = row_annotation_df,
        labels_row = row_labels,
        annotation_colors = annotation_colors,
        color = heatmap_color_gradient,
        cluster_rows = FALSE, cluster_cols = TRUE, scale = "row",
        show_rownames = TRUE,
        fontsize = fonts$fontsize,
        fontsize_row = fonts$fontsize_row,
        fontsize_col = fonts$fontsize_col,
        main = "Top TE-Regulated Genes (Per-Replicate)",
        border_color = th$background,
        gaps_row = gaps_r
      )
      dev.off()
    }
  }, error = function(e) {
    warning(sprintf("Per-replicate heatmap failed: %s", e$message))
  })
}


create_merged_heatmap <- function(dds, classified_results, opt) {
  tryCatch({
    heatmap_data <- classified_results

    # Parse interest genes first
    interest_genes <- if (!is.null(opt$interestGenes)) trimws(unlist(strsplit(opt$interestGenes, ","))) else c()

    # Only apply category filtering when not in interest-only mode
    if (length(interest_genes) == 0 && !is.null(opt$heatmapCategories)) {
        selected_categories <- trimws(unlist(strsplit(opt$heatmapCategories, ",")))
        pattern <- paste(selected_categories, collapse = "|")
        heatmap_data <- heatmap_data %>% filter(grepl(pattern, Plot_Category))
        message(sprintf("Filtering heatmap for categories matching: '%s'", pattern))
        message(sprintf("Found %d genes in selected categories.", nrow(heatmap_data)))
    }

    if (length(interest_genes) > 0) {
      # Interest-only path (ignore significance), keep user order
      top_genes_df <- heatmap_data %>%
        filter(gene_id %in% interest_genes | SYMBOL %in% interest_genes)
      if (nrow(top_genes_df) == 0) {
        message("No interest genes found in the data for merged heatmap.")
        return(NULL)
      }
      if (!"Plot_Category" %in% colnames(top_genes_df)) top_genes_df$Plot_Category <- NA
      top_genes_df$Plot_Category[is.na(top_genes_df$Plot_Category) | top_genes_df$Plot_Category == ""] <- "Interest"
    } else {
      # Previous behavior: require significance and take top 10 per category
      significant_genes_df <- heatmap_data %>%
        filter(Plot_Category != "Not Significant" & !is.na(padj_TE))
      if (nrow(significant_genes_df) == 0) {
        message("No significant genes to plot in merged heatmap for the selected categories. Falling back to top genes by |log2FoldChange_TE| across all genes.")
        # Fallback: pick top-N by |log2FoldChange_TE| from the full classified_results
        n_top <- if (!is.null(opt$topNLabels)) as.integer(opt$topNLabels) else 30
        fallback_df <- classified_results %>%
          filter(!is.na(log2FoldChange_TE)) %>%
          arrange(desc(abs(log2FoldChange_TE))) %>%
          slice_head(n = n_top)
        if (nrow(fallback_df) == 0) {
          warning("Merged heatmap fallback also found no genes with log2FoldChange_TE. Skipping heatmap.")
          return(NULL)
        }
        if (!"Plot_Category" %in% colnames(fallback_df)) fallback_df$Plot_Category <- NA
        fallback_df$Plot_Category[is.na(fallback_df$Plot_Category) | fallback_df$Plot_Category == ""] <- "Top-TE"
        top_genes_df <- fallback_df
      } else {
        top_genes_df <- significant_genes_df %>%
          group_by(Plot_Category) %>%
          arrange(padj_TE, .by_group = TRUE) %>%
          slice_head(n = 10) %>%
          ungroup()
      }
    }

    row_annotation_df <- top_genes_df %>%
        arrange(Plot_Category, desc(abs(log2FoldChange_TE))) %>%
        dplyr::select(gene_id, SYMBOL, Category = Plot_Category, `LFC_TE` = log2FoldChange_TE, `padj_TE` = padj_TE) %>%
        column_to_rownames("gene_id")

    # If interest genes provided, reorder rows to follow user input order
    if (length(interest_genes) > 0) {
        symbol_vec <- row_annotation_df$SYMBOL
        desired_ids <- c(
          intersect(interest_genes, rownames(row_annotation_df)),
          rownames(row_annotation_df)[match(interest_genes, symbol_vec, nomatch = 0)]
        )
        desired_ids <- unique(desired_ids[desired_ids %in% rownames(row_annotation_df)])
        if (length(desired_ids) > 0) {
          row_annotation_df <- row_annotation_df[desired_ids, , drop = FALSE]
        }
    }

    final_ordered_gene_ids <- rownames(row_annotation_df)

    vsd_mat <- assay(vst(dds, blind = FALSE))
    coldata_df <- as.data.frame(colData(dds))
    coldata_df$group <- paste(coldata_df[[opt$assayTypeColumn]], coldata_df[[opt$contrastFactor]], sep = "_")

    mean_expr_list <- lapply(unique(coldata_df$group), function(g) {
      samples_in_group <- rownames(coldata_df[coldata_df$group == g,])
      list(means = rowMeans(vsd_mat[final_ordered_gene_ids, samples_in_group, drop = FALSE]), n = length(samples_in_group))
    })

    merged_mat_ordered <- do.call(cbind, lapply(mean_expr_list, `[[`, "means"))
    replicate_counts <- sapply(mean_expr_list, `[[`, "n")
    colnames(merged_mat_ordered) <- paste0(unique(coldata_df$group), " (n=", replicate_counts, ")")

    # Row labels: prefer SYMBOL, fallback to gene_id
    sym_tmp <- row_annotation_df$SYMBOL
    row_labels <- ifelse(!is.na(sym_tmp) & sym_tmp != "", sym_tmp, rownames(row_annotation_df))
    row_annotation_df$SYMBOL <- NULL

    # --- CORRECTED COLOR SECTION ---
    # Get theme colors for consistency and the full palette for categories
    th <- get_theme_colors(opt$configFile)
    category_colors <- get_color_palette(opt$configFile)

    # Use the THEME colors (primary/accent) for the main heatmap gradient
    heatmap_color_gradient <- colorRampPalette(c(th$primary, "white", th$accent))(100)
   
    # Define annotation colors, also using theme colors for the LFC bar
    annotation_colors <- list(
        Category = category_colors[names(category_colors) %in% unique(row_annotation_df$Category)],
        LFC_TE = colorRampPalette(c(th$primary, "white", th$accent))(100),
        padj_TE = colorRampPalette(c("gold", "darkblue"))(100)
    )
    # --- END OF CORRECTION ---

    heatmap_df_to_write <- data.frame(
        gene_id = rownames(merged_mat_ordered),
        SYMBOL = row_labels
    ) %>%
    bind_cols(as.data.frame(merged_mat_ordered))
    write_csv(heatmap_df_to_write, file.path(opt$outdir, "heatmap_data.csv"))
    message("Heatmap data saved to: ", file.path(opt$outdir, "heatmap_data.csv"))


    # Adaptive fonts and category gaps for averaged heatmap
    .w_in <- as.numeric(if (!is.null(opt$heatmapWidth)) opt$heatmapWidth else 13)
    .h_in <- as.numeric(if (!is.null(opt$heatmapHeight)) opt$heatmapHeight else 18)
    # Helper function to compute adaptive font sizes
    compute_heatmap_fonts <- function(base_size, n_rows, n_cols, width_in, height_in) {
      base <- if (is.null(base_size)) 12 else as.numeric(base_size)
      # Scale down fonts as rows/cols increase, but keep reasonable minimums
      row_scale <- pmax(0.5, pmin(1, 60 / pmax(1, n_rows)))
      col_scale <- pmax(0.6, pmin(1, 60 / pmax(1, n_cols)))
      # Device scaling relative to a nominal 11x17 in reference
      device_scale <- max(0.9, min(width_in / 11, height_in / 17))
      fs <- base * device_scale
      list(
        fontsize = round(max(10, min(36, fs))),
        fontsize_row = round(max(9, min(24, fs * 0.7 * row_scale))),
        fontsize_col = round(max(10, min(24, fs * 0.85 * col_scale)))
      )
    }
    fonts_avg <- compute_heatmap_fonts(opt$fontSize, nrow(merged_mat_ordered), ncol(merged_mat_ordered), .w_in, .h_in)
    cats <- row_annotation_df$Category
    gaps_r <- if (length(interest_genes) > 0) NULL else if (!is.null(cats) && length(cats) > 1) which(head(cats, -1) != tail(cats, -1)) else NULL

    # Determine formats and background behavior
    formats <- tolower(trimws(unlist(strsplit(opt$outputFormats, ","))))
    formats[formats == "jpeg"] <- "jpg"
    bg_for_fmt <- function(fmt) {
      if (fmt %in% c("png","jpg")) {
        if (isTRUE(opt$transparentPNG)) "transparent" else th$background
      } else if (fmt == "pdf") {
        if (isTRUE(opt$transparentPNG)) "transparent" else th$background
      } else {
        th$background
      }
    }

    for (fmt in formats) {
      if (fmt == "png") {
        png(file.path(opt$outdir, "TE_group_averaged_heatmap.png"), width=.w_in, height=.h_in, units="in", res=300, type="cairo", bg = bg_for_fmt(fmt))
      } else if (fmt == "jpg") {
        jpeg(file.path(opt$outdir, "TE_group_averaged_heatmap.jpg"), width=.w_in, height=.h_in, units="in", res=300, quality=95, bg = bg_for_fmt(fmt))
      } else if (fmt == "pdf") {
        pdf(file.path(opt$outdir, "TE_group_averaged_heatmap.pdf"), width=.w_in, height=.h_in, bg = bg_for_fmt(fmt), useDingbats = FALSE)
      } else {
        next
      }
      pheatmap(
        merged_mat_ordered, annotation_row = row_annotation_df,
        labels_row = row_labels,
        annotation_colors = annotation_colors,
        color = heatmap_color_gradient,
        cluster_rows = FALSE, cluster_cols = FALSE, scale = "row",
        show_rownames = TRUE,
        fontsize = fonts_avg$fontsize,
        fontsize_row = fonts_avg$fontsize_row,
        fontsize_col = fonts_avg$fontsize_col,
        main = "Top TE-Regulated Genes (Group Averages)",
        border_color = th$background,
        gaps_row = gaps_r
      )
      dev.off()
    }

    return(list(matrix = merged_mat_ordered, row_annot = row_annotation_df, colors = annotation_colors, full_data = top_genes_df))

  }, error = function(e) {
    warning(sprintf("Group-averaged heatmap failed: %s", e$message))
    return(NULL)
  })
}


generate_additional_qc_plots <- function(dds, opt, analysis_mode) {
    tryCatch({
        suppressPackageStartupMessages({
            library(dendextend)
            library(RColorBrewer)
        })

        qc_dir <- file.path(opt$outdir, "qc_plots")
        dir.create(qc_dir, showWarnings = FALSE, recursive = TRUE)

        # Get metadata from the DESeq object
        coldata_df <- as.data.frame(colData(dds))

        # *** NEW: Dynamically calculate the number of clusters based on experimental design ***
        num_assay_types <- length(unique(coldata_df[[opt$assayTypeColumn]]))
        num_treatments <- length(unique(coldata_df[[opt$contrastFactor]]))
        num_clusters <- num_assay_types * num_treatments

        message(sprintf(
          "QC Clustering: Dynamically setting num_clusters to %d (%d assay type(s) x %d treatment(s)).",
          num_clusters,
          num_assay_types,
          num_treatments
        ))
        
        vsd <- vst(dds, blind = FALSE)
        
        variances <- matrixStats::rowVars(assay(vsd))
        top_var_genes <- head(order(variances, decreasing = TRUE), 1000)
        vsd_top_genes_matrix <- assay(vsd)[top_var_genes, ]

        pca <- prcomp(t(vsd_top_genes_matrix))
        percentVar <- round(100 * summary(pca)$importance[2, ])

        sample_dist_pca <- dist(pca$x[, 1:2]) 
        hclust_result <- hclust(sample_dist_pca, method = "ward.D2")
        clusters <- cutree(hclust_result, k = num_clusters)
        
        # Prepare data for plotting, creating a combined group for better visualization
        plot_data <- data.frame(pca$x) %>%
            tibble::rownames_to_column("sampleName") %>%
            left_join(coldata_df %>% rownames_to_column("sampleName"), by = "sampleName") %>%
            mutate(
                Group = paste(!!sym(opt$contrastFactor), !!sym(opt$assayTypeColumn), sep="-"),
                PC_Cluster = as.factor(clusters[sampleName])
            )

        # Create a flexible color palette
        palette_brewer <- RColorBrewer::brewer.pal(n = max(3, num_clusters), name = "Set1")
        
        # Enhanced PCA plot using the new 'Group' variable for color
        pca_plot_gg <- ggplot(plot_data, aes(x = PC1, y = PC2, color = Group, shape = !!sym(opt$assayTypeColumn))) +
            geom_point(size = 5, alpha = 0.8) +
            geom_text_repel(aes(label = sampleName), max.overlaps = Inf, box.padding = 0.8, size = 3.5) +
            scale_shape_manual(name = "Assay Type", values = c("RNA" = 16, "RPF" = 17, "TE" = 15)) +
            scale_color_manual(name = "Experimental Group", values = palette_brewer) +
            xlab(paste0("PC1: ", percentVar[1], "% variance")) +
            ylab(paste0("PC2: ", percentVar[2], "% variance")) +
            ggtitle(paste0("PCA of Top ", length(top_var_genes), " Genes")) +
            theme_bw(base_size = if (!is.null(opt$fontSize)) opt$fontSize else 14)

        save_plot_multi(pca_plot_gg, file.path(qc_dir, paste0(analysis_mode, "_PCA_plot")), width=11, height=9, opt=opt, dpi=300)

        dend <- as.dendrogram(hclust_result)
        dend <- dendrapply(dend, function(n) {
            if(is.leaf(n)) {
                attr(n, "nodePar") <- list(lab.cex = 0.9, pch = NA, lab.srt = 90, adj = c(1, 0.5))
            }
            return(n)
        })
        
        png(file.path(qc_dir, paste0(analysis_mode, "_SampleDendrogram.png")), width=10, height=7, units="in", res=300, bg = if (!is.null(opt$transparentPNG) && opt$transparentPNG) "transparent" else "white")
        par(mar = c(12, 4, 4, 2) + 0.1)
        plot(dend, main = "Sample Dendrogram (on PC1-2)", ylab = "Height", xlab = "", sub = "")
        mtext("Samples", side = 1, line = 8, cex = 1)
        rect.hclust(hclust_result, k = num_clusters, border = palette_brewer[1:num_clusters])
        dev.off()
        
        # MA plot logic remains unchanged
        res_for_ma <- NULL
        title_ma <- paste("MA Plot:", analysis_mode)
    if (analysis_mode == "TE") {
      # Robustly resolve the TE interaction coefficient name
      coef_te_name <- resolve_te_coef_name(dds, opt)
      res_for_ma <- results(dds, name = coef_te_name)
      title_ma <- paste("MA Plot: TE Interaction (", opt$contrastNumerator, " vs ", opt$contrastDenominator, ")", sep="")
    } else {
            coef_name <- paste0(opt$contrastFactor, "_", opt$contrastNumerator, "_vs_", opt$contrastDenominator)
            res_for_ma <- results(dds, name=coef_name)
            title_ma <- paste("MA Plot:", analysis_mode, "(", opt$contrastNumerator, " vs ", opt$contrastDenominator, ")", sep="")
        }
        res_df <- as.data.frame(res_for_ma) %>%
            mutate(significant = ifelse(!is.na(padj) & padj < opt$padj, "Yes", "No"))
        ma_plot_gg <- ggplot(res_df, aes(x = baseMean, y = log2FoldChange)) +
            geom_point(aes(color = significant), alpha = 0.4) +
            scale_x_log10() +
            scale_color_manual(name = paste0("Significant (p < ", opt$padj, ")"),
                               values = c("Yes" = "#e44040ff", "No" = "grey80"),
                               labels = c("Yes", "No")) +
            geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
            labs(x = "Mean Expression", y = "Log2 Fold Change", title = title_ma) +
            theme_bw(base_size = if (!is.null(opt$fontSize)) opt$fontSize else 14) +
            theme(legend.position = "bottom")
        save_plot_multi(ma_plot_gg, file.path(qc_dir, paste0(analysis_mode, "_MA_plot")), width=8, height=7, opt=opt, dpi=300)

    }, error = function(e) { warning(paste("Additional QC plotting failed:", e$message)) })
}
