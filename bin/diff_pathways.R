perform_enhanced_pathway_analysis <- function(classified_results, opt, analysis_mode, custom_annotations = NULL, gff_annotations = NULL) {
  tryCatch({
    pathway_dir <- file.path(opt$outdir, "pathway_analysis")
    dir.create(pathway_dir, showWarnings = FALSE, recursive = TRUE)

    # (Gene list preparation and enrichment logic remains unchanged)
    gene_lists <- list()
    if (analysis_mode == "TE") {
      message("TE mode detected. Preparing gene lists based on regulatory categories.")
      pathway_input_data <- classified_results
      if (!is.null(opt$pathwayCategories) && opt$pathwayCategories != "") {
        selected_categories <- trimws(unlist(strsplit(opt$pathwayCategories, ",")))
        pattern <- paste(selected_categories, collapse = "|")
        pathway_input_data <- classified_results %>% filter(grepl(pattern, Regulatory_Category))
      }
      gene_lists <- pathway_input_data %>%
        filter(!grepl("Not Significant", Plot_Category)) %>%
        dplyr::select(gene_id, Plot_Category) %>%
        group_by(Plot_Category) %>%
        summarise(genes = list(gene_id), .groups = 'drop') %>%
        tibble::deframe()
    } else {
      message("DGE mode detected. Preparing separate gene lists for Upregulated and Downregulated genes.")
      gene_lists <- classified_results %>%
        filter(Direction %in% c("Upregulated", "Downregulated")) %>%
        dplyr::select(gene_id, Direction) %>%
        group_by(Direction) %>%
        summarise(genes = list(gene_id), .groups = 'drop') %>%
        tibble::deframe()
    }
    if (length(gene_lists) == 0) {
      warning("No gene categories found for pathway analysis. Skipping.")
      return(NULL)
    }
    go_results <- NULL
    term2gene <- NULL
    term2name <- NULL
    enrichment_function <- ""
    if (!is.null(custom_annotations) && nrow(custom_annotations) > 0) {
        message("Annotation Source: Using provided custom annotation (GAF) file.")
        term2gene <- custom_annotations %>% dplyr::select(GO_term, gene_id)
        term2name <- AnnotationDbi::select(GO.db, keys = unique(term2gene$GO_term), columns = c("GOID", "TERM"), keytype = "GOID")
        enrichment_function <- "enricher"
    } else if (!is.null(gff_annotations) && "GO_string" %in% colnames(gff_annotations) && any(!is.na(gff_annotations$GO_string) & gff_annotations$GO_string != "")) {
        message("Annotation Source: GAF/OrgDb not used. Using GFF file.")
        term2gene <- gff_annotations %>%
            filter(!is.na(GO_string) & GO_string != "") %>%
            dplyr::select(gene_id, GO_string) %>% separate_rows(GO_string, sep = ",") %>%
            filter(GO_string != "") %>%
            dplyr::select(GOID = GO_string, gene_id)
        term2name <- AnnotationDbi::select(GO.db, keys = unique(term2gene$GOID), columns = c("GOID", "TERM"), keytype = "GOID")
        enrichment_function <- "enricher"
    } else if (!is.na(opt$orgDb) && opt$orgDb != "" && opt$orgDb != "NA") {
        message("Annotation Source: Custom file not found or empty. Using OrgDb package: ", opt$orgDb)
        enrichment_function <- "enrichGO"
    }
    # If using OrgDb with keyType SYMBOL, rebuild gene_lists using SYMBOLs to ensure ID compatibility
    if (enrichment_function == "enrichGO" && "SYMBOL" %in% colnames(classified_results) && !is.null(opt$keyType) && opt$keyType == "SYMBOL") {
        gene_lists <- lapply(gene_lists, function(g) {
            cls <- classified_results %>% filter(gene_id %in% g)
            syms <- cls$SYMBOL
            syms <- syms[!is.na(syms) & syms != ""]
            unique(syms)
        })
        # Drop empty clusters if any
        gene_lists <- gene_lists[ vapply(gene_lists, length, integer(1)) > 0 ]
    }

    if (enrichment_function == "enricher" && !is.null(term2gene) && nrow(term2gene) > 0) {
      go_results <- compareCluster(geneCluster = gene_lists, fun = "enricher", TERM2GENE = term2gene, TERM2NAME = term2name, pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.1)
    } else if (enrichment_function == "enrichGO") {
        tryCatch({
          if (!requireNamespace(opt$orgDb, quietly = TRUE)) { BiocManager::install(opt$orgDb, update = FALSE, ask = FALSE) }
          suppressPackageStartupMessages(library(opt$orgDb, character.only = TRUE))
          go_results <- compareCluster(geneCluster = gene_lists, fun = "enrichGO", OrgDb = get(opt$orgDb), keyType = opt$keyType, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.1, readable = TRUE)
        }, error = function(e) { warning("Failed to use OrgDb for pathway analysis: ", e$message) })
    } else {
      warning("No valid annotation source could be found or prepared. Skipping pathway analysis.")
      return(NULL)
    }

    # --- Plotting and Reporting ---
    if (!is.null(go_results) && nrow(as.data.frame(go_results)) > 0) {
      go_df <- as.data.frame(go_results)
      write_csv(go_df, file.path(pathway_dir, "pathway_summary_ORA.csv"))

      # If interest GO IDs are provided, limit plots to those IDs only (CSV remains full)
      interest_go <- if (!is.null(opt$interestGOIDs)) trimws(unlist(strsplit(opt$interestGOIDs, ","))) else c()
      # Define how many pathways to show per cluster when not using explicit interest GO IDs
      num_to_show <- if (!is.null(opt$topNPathways)) as.integer(opt$topNPathways) else 15
      if (length(interest_go) > 0) {
        # Keep only rows matching interest GO IDs; report missing and skip if none found
        present_ids <- unique(go_df$ID)
        missing_ids <- setdiff(interest_go, present_ids)
        if (length(missing_ids) > 0) {
          message(sprintf("Interest GO IDs not found and will be ignored: %s", paste(missing_ids, collapse = ", ")))
        }
        keep_ids <- intersect(interest_go, present_ids)
        plot_df <- go_df %>% dplyr::filter(ID %in% keep_ids)
        if (nrow(plot_df) == 0) {
          warning("No GO terms found matching provided interestGOIDs. Skipping ORA dot plot.")
          return(NULL)
        }
        # Order y-axis (Description) to match the order of interest GO IDs supplied by the user
        id2desc <- plot_df %>% dplyr::select(ID, Description) %>% dplyr::distinct(ID, Description)
        desc_levels <- id2desc %>% dplyr::mutate(order = match(ID, interest_go)) %>%
                        dplyr::arrange(order) %>% dplyr::pull(Description)
        plot_df$Description <- factor(plot_df$Description, levels = unique(desc_levels))
        pathways_to_plot <- unique(as.character(plot_df$Description))
      } else {
        top_pathways_df <- go_df %>% group_by(Cluster) %>% slice_min(order_by = p.adjust, n = num_to_show) %>% ungroup()
        pathways_to_plot <- unique(top_pathways_df$Description)
        plot_df <- go_df %>% filter(Description %in% pathways_to_plot)
      }
      # Determine y-axis order: follow user input order if interest GO IDs provided; otherwise use significance-based order
      if (length(interest_go) > 0) {
        user_desc_order <- go_df %>%
          dplyr::filter(ID %in% interest_go) %>%
          mutate(ID = factor(ID, levels = interest_go)) %>%
          arrange(ID) %>%
          distinct(ID, .keep_all = TRUE) %>%
          pull(Description)
        # Use exact descriptions in the same order as user input (no reversal, no truncation)
        pathway_levels <- user_desc_order
      } else {
        pathway_order <- plot_df %>% group_by(Description) %>% summarise(min_padjust = min(p.adjust), .groups = 'drop') %>% arrange(min_padjust) %>% pull(Description)
        pathway_levels <- rev(stringr::str_trunc(unique(pathway_order), 45, "right"))
      }

      plot_df <- plot_df %>%
        mutate(
          Description = stringr::str_trunc(Description, 45, "right"),
          Description = factor(Description, levels = pathway_levels)
        ) %>%
        tidyr::separate(GeneRatio, into = c("count", "total"), sep = "/", remove = FALSE, convert = TRUE) %>%
        mutate(GeneRatioNumeric = count / total)

      num_pathways <- length(unique(plot_df$Description))
      num_clusters <- length(unique(plot_df$Cluster))
      dynamic_height <- max(8, 4 + (num_pathways * 0.25))
      dynamic_width <- max(10, 5 + (num_clusters * 0.8))
      message(sprintf("Dynamically sizing dot plot to %.1f x %.1f inches.", dynamic_width, dynamic_height))

      th <- get_theme_colors(opt$configFile)
      plot_title <- if (length(interest_go) > 0) {
        "GO Enrichment (ORA) – Selected GO IDs"
      } else {
        paste0("GO Enrichment (ORA) – Top ", num_to_show, " per Cluster")
      }

      # Dynamic plot sizing for ORA outputs
      dynamic_width <- if (!is.null(opt$oraWidth)) as.numeric(opt$oraWidth) else 16
      dynamic_height <- if (!is.null(opt$oraHeight)) as.numeric(opt$oraHeight) else 12

      # Choose y-axis column based on whether interest GO IDs are supplied
      if (length(interest_go) > 0) {
        # Use Description only; factor levels for Description were set above to match interest GO order
        y_axis_lab <- "GO Term"
        p_dot_new <- ggplot(plot_df, aes(x = Cluster, y = Description)) +
          geom_point(aes(size = GeneRatioNumeric, color = p.adjust))
      } else {
        y_axis_lab <- "GO Term"
        p_dot_new <- ggplot(plot_df, aes(x = Cluster, y = Description)) +
          geom_point(aes(size = GeneRatioNumeric, color = p.adjust))
      }

      # Common scales and theme
      p_dot_new <- p_dot_new +
        scale_color_gradient(low = th$accent, high = th$primary, name = "Adjusted P-value") +
        scale_size_continuous(range = c(4, 14), name = "Gene Ratio") +
        theme_bw(base_size = if (!is.null(opt$fontSize)) opt$fontSize else 11) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            panel.background = element_rect(fill = NA, colour = NA),
            plot.background = element_rect(fill = NA, colour = NA)
        ) +
        labs(title = plot_title, x = "Cluster", y = y_axis_lab)
      
      save_plot_multi(p_dot_new, file.path(pathway_dir, "ORA_dotplot"), width = dynamic_width, height = dynamic_height, opt = opt, dpi = 300)
      
      tryCatch({
        p_cnet <- cnetplot(go_results, showCategory = 5, circular = TRUE, colorEdge = TRUE) + labs(title = "GO Enrichment Network")
        save_plot_multi(p_cnet, file.path(pathway_dir, "ORA_cnetplot"), width = dynamic_width, height = dynamic_height, opt = opt, dpi = 300)
      }, error = function(e){ warning("Cnet plot generation failed: ", e$message) })
      
      tryCatch({
        upset_data_to_plot <- go_df %>% filter(Description %in% pathways_to_plot) %>% mutate(Description = stringr::str_trunc(Description, 55, "right"))
        upset_df <- upset_data_to_plot %>% dplyr::select(Description, geneID) %>%
            mutate(geneID = strsplit(geneID, "/")) %>% unnest(geneID) %>%
            group_by(geneID) %>% summarize(pathways = list(Description), .groups = 'drop')
        if (nrow(upset_df) > 0) {
           
                ggupset::scale_x_upset(n_intersections = 25) +
                ggupset::theme_combmatrix(combmatrix.label.text = element_text(size = 11)) +
                labs(title = "Gene Overlap in Top Enriched Pathways (Upset Plot)")
            save_plot_multi(p_upset, file.path(pathway_dir, "ORA_upsetplot"), width = dynamic_width, height = dynamic_height, opt = opt, dpi = 300)
        }
      }, error = function(e){ warning(paste("Upset plot generation failed:", e$message)) })
    } else {
      message("\nNo significant GO enrichment found for any of the supplied categories.")
    }
    return(go_results)
  }, error = function(e) {
    stop(paste("GO enrichment failed with error:", e$message))
  })
}


perform_gsea_analysis <- function(results_df, opt, custom_annotations = NULL, gff_annotations = NULL) {
  tryCatch({
    message("\n--- Running Gene Set Enrichment Analysis (GSEA) ---")
    gsea_dir <- file.path(opt$outdir, "gsea_analysis")
    dir.create(gsea_dir, showWarnings = FALSE)

    ranks <- results_df %>%
      filter(!is.na(stat_TE) & !is.infinite(stat_TE)) %>%
      dplyr::select(gene_id, stat_TE) %>%
      distinct(gene_id, .keep_all = TRUE) %>%
      tibble::deframe()
      
    if (length(ranks) == 0) {
      warning("No genes with valid ranking statistics available for GSEA. Skipping.")
      return(NULL)
    }
    message(sprintf("Ranking %d genes for GSEA.", length(ranks)))

    pathways <- NULL
    
    if (!is.null(custom_annotations) && nrow(custom_annotations) > 0) {
        pathways <- custom_annotations %>%
            group_by(GO_term) %>%
            summarise(genes = list(unique(gene_id)), .groups = 'drop') %>%
            tibble::deframe()
        message("GSEA: Using pathways from custom GAF file.")
    } else if (!is.null(gff_annotations) && "GO_string" %in% names(gff_annotations)) {
        pathways <- gff_annotations %>%
            filter(!is.na(GO_string) & GO_string != "") %>%
            dplyr::select(gene_id, GO_string) %>% separate_rows(GO_string, sep = ",") %>%
            filter(GO_string != "" & GO_string != "NA") %>%
            dplyr::select(GO_term = GO_string, gene_id) %>%
            group_by(GO_term) %>%
            summarise(genes = list(unique(gene_id)), .groups = 'drop') %>%
            tibble::deframe()
        if (length(pathways) > 0) message("GSEA: Successfully prepared GO term pathways from GFF annotations.")
    }

    if (is.null(pathways) || length(pathways) == 0) {
        if (!is.na(opt$orgDb) && opt$orgDb != "" && opt$orgDb != "NA") {
            message("GSEA: Building pathways from OrgDb: ", opt$orgDb)
            tryCatch({
                library(opt$orgDb, character.only = TRUE)
                go_data <- AnnotationDbi::select(get(opt$orgDb), 
                                                 keys = keys(get(opt$orgDb), keytype = opt$keyType), 
                                                 columns = c("GO", "ONTOLOGY"), 
                                                 keytype = opt$keyType)
                pathways <- go_data %>%
                  filter(ONTOLOGY == "BP" & !is.na(GO)) %>%
                  dplyr::select(GO_term = GO, gene_id = !!sym(opt$keyType)) %>%
                  group_by(GO_term) %>%
                  summarise(genes = list(unique(gene_id)), .groups = 'drop') %>%
                  tibble::deframe()
            }, error = function(e) {
                warning("GSEA: Failed to build pathways from OrgDb: ", e$message)
                pathways <- NULL
            })
        }
    }

    if (is.null(pathways) || length(pathways) == 0) {
        warning("GSEA: No valid pathways could be constructed. Skipping.")
        return(NULL)
    }
    message(sprintf("Testing %d pathways against ranked gene list.", length(pathways)))

    fgsea_res <- fgsea::fgsea(pathways = pathways, stats = ranks, minSize=15, maxSize=500, nPermSimple=1000)

    if (nrow(fgsea_res) == 0) {
        message("GSEA analysis did not yield any results.")
        return(NULL)
    }

    fgsea_res_sig <- fgsea_res %>% as_tibble() %>% filter(padj < 0.05)
    
    if(nrow(fgsea_res_sig) > 0) {
        go_descriptions <- AnnotationDbi::select(GO.db,
                                                 keys = fgsea_res_sig$pathway,
                                                 columns = "TERM",
                                                 keytype = "GOID") %>%
                           rename(description = TERM, pathway = GOID)
                           
        fgsea_res_annotated <- fgsea_res_sig %>%
            left_join(go_descriptions, by = "pathway") %>%
            dplyr::select(pathway, description, padj, NES, size, everything()) %>%
            arrange(padj)
        
        write_csv(fgsea_res_annotated, file.path(gsea_dir, "gsea_significant_pathways.csv"))
        message(sprintf("Found %d significantly enriched pathways. Results with descriptions saved.", nrow(fgsea_res_annotated)))

        message("Generating GSEA lollipop plot for top pathways by significance.")
        
        top_pathways_df <- fgsea_res_annotated %>%
            slice_min(order_by = padj, n = 20) %>%
            mutate(
                description = str_trunc(description, width = 50, side = "right"),
                description_wrap = reorder(description, NES)
            )
        
        th <- get_theme_colors(opt$configFile)
        p_lollipop <- ggplot(top_pathways_df, aes(x=description_wrap, y=NES, color=NES > 0)) +
            geom_point(aes(size=size)) +
            geom_segment(aes(xend=description_wrap, yend=0)) +
            scale_color_manual(
                name = "Enrichment Direction",
                labels = c("Down-regulated", "Up-regulated"),
                values = c("TRUE"=th$accent, "FALSE"=th$primary)
            ) +
            scale_size(name = "Pathway Size") +
            coord_flip() +
            labs(
                x = "Pathway", 
                y = "Normalized Enrichment Score (NES)", 
                title = "Top 20 Significant GSEA Pathways"
            ) +
            theme_bw(base_size = if (!is.null(opt$fontSize)) opt$fontSize else 14)

        save_plot_multi(p_lollipop, file.path(gsea_dir, "gsea_NES_lollipop_plot"), width=12, height=10, opt=opt, dpi=300)

        top_path_up_id <- top_pathways_df %>% filter(NES > 0) %>% arrange(padj) %>% head(1) %>% pull(pathway)
        top_path_down_id <- top_pathways_df %>% filter(NES < 0) %>% arrange(padj) %>% head(1) %>% pull(pathway)

        if(length(top_path_up_id) > 0) {
          p_enrich_up <- plotEnrichment(pathways[[top_path_up_id]], ranks) + labs(title=top_pathways_df$description[top_pathways_df$pathway == top_path_up_id])
          save_plot_multi(p_enrich_up, file.path(gsea_dir, "gsea_top_up_pathway"), width=8, height=6, opt=opt, dpi=300)
        }
        
        if(length(top_path_down_id) > 0) {
          p_enrich_down <- plotEnrichment(pathways[[top_path_down_id]], ranks) + labs(title=top_pathways_df$description[top_pathways_df$pathway == top_path_down_id])
          save_plot_multi(p_enrich_down, file.path(gsea_dir, "gsea_top_down_pathway"), width=8, height=6, opt=opt, dpi=300)
        }

        ranks_df <- data.frame(gene_id=names(ranks), rank=ranks)
        pathways_df <- pathways[top_pathways_df$pathway] %>% enframe(name="pathway", value="gene_id") %>% unnest(cols = c(gene_id))
        
        plot_df <- pathways_df %>%
            inner_join(ranks_df, by="gene_id") %>%
            inner_join(top_pathways_df %>% dplyr::select(pathway, description_wrap, NES), by="pathway")

        p_ridge <- ggplot(plot_df, aes(x=rank, y=reorder(description_wrap, NES), fill=after_stat(x))) +
            ggridges::geom_density_ridges_gradient(scale=3, rel_min_height=0.01) +
            scale_fill_viridis_c(name = "Gene Rank", option="C") +
            labs(x="Gene Rank (Wald Statistic)", y="Pathway", title="Distribution of Gene Ranks in Top GSEA Pathways") +
            theme_minimal()
        save_plot_multi(p_ridge, file.path(gsea_dir, "gsea_ridgeplot"), width=12, height=10, opt=opt, dpi=300)

    } else {
        message("GSEA complete, but no pathways were significant at padj < 0.05.")
        write_csv(as_tibble(fgsea_res) %>% arrange(padj), file.path(gsea_dir, "gsea_all_pathways_ranked.csv"))
    }
  }, error = function(e) {
    warning(paste("GSEA analysis failed:", e$message))
  })
}


perform_category_specific_gsea <- function(final_results, opt, custom_annotations = NULL, gff_annotations = NULL) {
  message("\n--- Running Category-Specific Gene Set Enrichment Analysis (csGSEA) ---")
  csgsea_dir <- file.path(opt$outdir, "csgsea_analysis")
  dir.create(csgsea_dir, showWarnings = FALSE)

  pathways <- NULL
  if (!is.null(custom_annotations) && nrow(custom_annotations) > 0) {
      pathways <- custom_annotations %>%
          group_by(GO_term) %>%
          summarise(genes = list(unique(gene_id)), .groups = 'drop') %>%
          tibble::deframe()
      message("csGSEA: Using pathways from custom GAF file.")
  } else if (!is.null(gff_annotations) && "GO_string" %in% names(gff_annotations)) {
    pathways <- gff_annotations %>%
      filter(!is.na(GO_string) & GO_string != "") %>%
      dplyr::select(gene_id, GO_string) %>% separate_rows(GO_string, sep = ",") %>%
      filter(GO_string != "" & GO_string != "NA") %>%
      dplyr::select(GO_term = GO_string, gene_id) %>%
      group_by(GO_term) %>%
      summarise(genes = list(unique(gene_id)), .groups = 'drop') %>%
      tibble::deframe()
  }
  if (is.null(pathways) || length(pathways) == 0) {
    if (!is.na(opt$orgDb) && opt$orgDb != "" && opt$orgDb != "NA") {
      message("csGSEA: Building pathways from OrgDb: ", opt$orgDb)
      go_data <- AnnotationDbi::select(get(opt$orgDb), keys = keys(get(opt$orgDb), keytype = opt$keyType), columns = c("GO", "ONTOLOGY"), keytype = opt$keyType)
      pathways <- go_data %>%
        filter(ONTOLOGY == "BP" & !is.na(GO)) %>%
        dplyr::select(GO_term = GO, gene_id = !!sym(opt$keyType)) %>%
        group_by(GO_term) %>% summarise(genes = list(unique(gene_id)), .groups = 'drop') %>%
        tibble::deframe()
    }
  }
  if (is.null(pathways) || length(pathways) == 0) {
    warning("csGSEA: No valid pathways could be constructed. Skipping.")
    return(NULL)
  }
  message(sprintf("csGSEA: Using %d total pathways for analysis.", length(pathways)))

  categories_to_analyze <- trimws(unlist(strsplit(opt$csgseaCategories, ",")))

  for (category in categories_to_analyze) {
    message(sprintf("\n--- Analyzing category: %s ---", category))
    
    category_dir <- file.path(csgsea_dir, gsub("[^a-zA-Z0-9_ -]", "_", category))
    dir.create(category_dir, showWarnings = FALSE)

    category_data <- final_results %>%
      filter(grepl(category, Plot_Category, fixed = TRUE))

    if(nrow(category_data) < 20) {
        message(sprintf("Skipping '%s' due to insufficient genes (%d). Minimum is 20.", category, nrow(category_data)))
        next
    }

    ranks <- category_data %>%
      filter(!is.na(stat_TE) & !is.infinite(stat_TE)) %>%
      dplyr::select(gene_id, stat_TE) %>%
      distinct(gene_id, .keep_all = TRUE) %>%
      tibble::deframe()

    if(length(ranks) == 0) next
    
    message(sprintf("Ranking %d genes for GSEA in category '%s'.", length(ranks), category))
    
    score_type <- "std"
    if (all(ranks > 0, na.rm=T)) {
        score_type <- "pos"
    } else if (all(ranks < 0, na.rm=T)) {
        score_type <- "neg"
    }
    
    fgsea_res <- fgsea::fgsea(pathways = pathways, stats = ranks, scoreType = score_type, minSize=10, maxSize=500, nPermSimple=5000)

    if (nrow(fgsea_res) == 0) {
      message("No GSEA results for this category.")
      next
    }
    
    fgsea_res_sig <- fgsea_res %>% as_tibble() %>% filter(padj < 0.05)
    
    if (nrow(fgsea_res_sig) > 0) {
      go_descriptions <- AnnotationDbi::select(GO.db, keys = fgsea_res_sig$pathway, columns = "TERM", keytype = "GOID") %>%
                         rename(description = TERM, pathway = GOID)
      
      fgsea_res_annotated <- fgsea_res_sig %>%
        left_join(go_descriptions, by = "pathway") %>%
        dplyr::select(pathway, description, padj, NES, size, everything()) %>%
        arrange(padj)

      write_csv(fgsea_res_annotated, file.path(category_dir, "csgsea_significant_pathways.csv"))
      message(sprintf("Found %d significant pathways for '%s'.", nrow(fgsea_res_annotated), category))

      th <- get_theme_colors(opt$configFile)
      p_lollipop <- ggplot(fgsea_res_annotated %>% head(20), aes(x=reorder(str_wrap(description, 40), NES), y=NES, color=NES > 0)) +
            geom_point(aes(size=size)) +
            geom_segment(aes(xend=reorder(str_wrap(description, 40), NES), yend=0)) +
            scale_color_manual(values = c("TRUE"=th$accent, "FALSE"=th$primary), guide="none") +
            coord_flip() +
            labs(x="Pathway", y="Normalized Enrichment Score (NES)", title=paste("Top GSEA Results for:", category)) +
            theme_bw()
      save_plot_multi(p_lollipop, file.path(category_dir, "csgsea_lollipop_plot"), width=12, height=10, opt=opt, dpi=300)
      
    } else {
      message(sprintf("No significant pathways found for '%s' at padj < 0.05.", category))
    }
  }
}


run_semgraph_analysis <- function(ora_results, dds, final_results, opt) {
    tryCatch({
        if(is.null(ora_results) || nrow(ora_results@result) == 0) {
            message("No ORA results to run SEMgraph on. Skipping.")
            return(NULL)
        }
        
        message("\n--- Running Structural Equation Model (SEM) Graph Analysis ---")
        sem_dir <- file.path(opt$outdir, "semgraph_analysis")
        dir.create(sem_dir, showWarnings = FALSE)
        
        vst_mat <- assay(vst(dds, blind=FALSE))
        
        top_terms <- ora_results@result %>%
            group_by(Cluster) %>%
            slice_min(order_by = p.adjust, n = 3, with_ties = FALSE) %>%
            ungroup()

        for(i in 1:nrow(top_terms)) {
            term_id <- top_terms$ID[i]
            term_desc <- top_terms$Description[i]
            cluster_name <- top_terms$Cluster[i]
            
            gene_ids_in_term <- strsplit(top_terms$geneID[i], "/")[[1]]
            
            gene_symbols_in_term <- final_results %>%
                filter(gene_id %in% gene_ids_in_term) %>%
                pull(SYMBOL)

            if(length(gene_symbols_in_term) < 3 || length(gene_symbols_in_term) > 30) {
                message(sprintf("Skipping SEM for '%s' (size %d is out of range 3-30).", term_desc, length(gene_symbols_in_term)))
                next
            }
            
            message(sprintf("Running SEM for term '%s' in cluster '%s'", term_desc, cluster_name))
            
            term_vst_mat <- vst_mat[gene_ids_in_term, ]
            rownames(term_vst_mat) <- gene_symbols_in_term

            sem_model <- semGraph(t(term_vst_mat), n_obs = ncol(term_vst_mat), measure = "MI", thresh=0.05)
            
            file_name <- paste0(make.names(cluster_name), "_", make.names(term_desc), ".png")
            png(file.path(sem_dir, file_name), width=10, height=10, units="in", res=300, type="cairo")
            plot(sem_model, main=paste("SEM Graph:", str_wrap(term_desc, 60)), layout=layout.fruchterman.reingold, vertex.size=20, vertex.label.cex=0.8)
            dev.off()
        }
        
    }, error = function(e) {
        warning("SEMgraph analysis failed: ", e$message)
    })
}


plot_gene_set_expression <- function(gene_ids, gene_set_data, dds, opt, plot_title, file_path) {
    tryCatch({
        vst_mat <- assay(vst(dds, blind = FALSE))
        vst_subset <- vst_mat[gene_ids, , drop = FALSE]

        coldata_df <- as.data.frame(colData(dds))
        coldata_df$group <- paste(coldata_df[[opt$assayTypeColumn]], coldata_df[[opt$contrastFactor]], sep = "_")

        plot_data <- do.call(rbind, lapply(unique(coldata_df$group), function(g) {
            samples_in_group <- rownames(coldata_df[coldata_df$group == g,])
            group_mat <- vst_subset[, samples_in_group, drop = FALSE]
            gene_means <- rowMeans(group_mat)
            data.frame(
                Group = g,
                MeanExpression = mean(gene_means),
                SEM = sd(gene_means) / sqrt(length(gene_means))
            )
        }))

        up_count <- sum(gene_set_data$log2FoldChange_TE > 0)
        down_count <- sum(gene_set_data$log2FoldChange_TE < 0)
        subtitle <- sprintf("%d genes (Upregulated: %d, Downregulated: %d)", nrow(gene_set_data), up_count, down_count)

        p <- ggplot(plot_data, aes(x = Group, y = MeanExpression, fill = Group)) +
            geom_bar(stat = "identity", color = "black") +
            geom_errorbar(aes(ymin = MeanExpression - SEM, ymax = MeanExpression + SEM), width = 0.2) +
            labs(title = plot_title, subtitle = subtitle, x = "Experimental Group", y = "Mean VST-Normalized Expression") +
            theme_bw(base_size = if (!is.null(opt$fontSize)) opt$fontSize else 14) +
            theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

        ggsave(file_path, plot = p, width = 8, height = 7, dpi = 300, type="cairo", bg = if (!is.null(opt$transparentPNG) && opt$transparentPNG) "transparent" else "white")
    }, error = function(e) {
        warning(paste("Could not generate gene set expression plot for", basename(file_path), ":", e$message))
    })
}


curate_cre_gene_sets <- function(final_results, dds, opt) {
    message("\n--- Curating Gene Sets for CRE Analysis ---")
    cre_dir <- file.path(opt$outdir, "cre_analysis_sets")
    dir.create(cre_dir, showWarnings = FALSE)

    padj_thresholds <- as.numeric(trimws(unlist(strsplit(opt$crePadjThresholds, ","))))
    lfc_thresholds <- as.numeric(trimws(unlist(strsplit(opt$creLfcThresholds, ","))))
    cre_categories <- trimws(unlist(strsplit(opt$creCategories, ",")))

    for (p_thresh in padj_thresholds) {
        for (lfc_thresh in lfc_thresholds) {
            gene_set <- final_results %>%
                filter(
                    grepl(paste(cre_categories, collapse="|"), Plot_Category),
                    !is.na(padj_TE) & padj_TE < p_thresh,
                    abs(log2FoldChange_TE) > lfc_thresh
                ) %>%
                dplyr::select(gene_id, SYMBOL, log2FoldChange_TE, padj_TE, Regulatory_Category, Plot_Category)

            if (nrow(gene_set) > 0) {
                file_name_base <- sprintf("CRE_candidates_p%s_lfc%s", gsub("\\.","",toString(p_thresh)), gsub("\\.","",toString(lfc_thresh)))
                write_csv(gene_set, file.path(cre_dir, paste0(file_name_base, ".csv")))

                plot_title <- sprintf("Mean Expression of CRE Candidates (p<%s, |LFC|>%s)", p_thresh, lfc_thresh)
                plot_file_path <- file.path(cre_dir, paste0(file_name_base, "_expression.png"))
                plot_gene_set_expression(gene_set$gene_id, gene_set, dds, opt, plot_title, plot_file_path)

                message(sprintf("Saved %d genes to %s.csv and generated expression plot.", nrow(gene_set), file_name_base))
            }
        }
    }

    if (opt$creBackgroundSets) {
        message("--- Generating Background Gene Sets for Comparison ---")
        process_background_set <- function(category_name, set_data) {
            if (nrow(set_data) > 0) {
                file_name_base <- paste0("background_set_", category_name)
                write_csv(set_data, file.path(cre_dir, paste0(file_name_base, ".csv")))

                set_data_for_plot <- set_data %>% mutate(log2FoldChange_TE = final_results$log2FoldChange_TE[match(gene_id, final_results$gene_id)])

                plot_title <- paste("Mean Expression of", category_name, "Genes")
                plot_file_path <- file.path(cre_dir, paste0(file_name_base, "_expression.png"))
                plot_gene_set_expression(set_data$gene_id, set_data_for_plot, dds, opt, plot_title, plot_file_path)

                message(sprintf("Saved %d genes to %s.csv and generated expression plot.", nrow(set_data), file_name_base))
            }
        }

        rna_specific_set <- final_results %>% filter(grepl("RNA-specific", Plot_Category))
        process_background_set("RNA_specific", rna_specific_set)

        intensified_set <- final_results %>% filter(grepl("Intensified", Plot_Category))
        process_background_set("Intensified", intensified_set)

        buffered_set <- final_results %>% filter(grepl("Buffered", Plot_Category))
        process_background_set("Buffered", buffered_set)
    }
}
