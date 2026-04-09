validate_inputs <- function(counts_df, metadata_df, opt) {
  message("--- Validating Inputs ---")
  
  required_cols <- c(opt$assayTypeColumn, opt$contrastFactor)
  if (!is.null(opt$batchColumn)) required_cols <- c(required_cols, opt$batchColumn)

  missing_cols <- setdiff(required_cols, colnames(metadata_df))
  if (length(missing_cols) > 0) stop(paste("Metadata is missing required columns:", paste(missing_cols, collapse=", ")))

  if (!all(colnames(counts_df)[-1] %in% rownames(metadata_df))) stop("Mismatch between count matrix headers and metadata sample IDs.")

  if (any(table(metadata_df[[opt$contrastFactor]]) < 2)) warning("Fewer than 2 replicates detected for some experimental groups.")

  if (!is.factor(metadata_df[[opt$contrastFactor]])) {
    message(sprintf("Converting column '%s' to factor.", opt$contrastFactor))
    metadata_df[[opt$contrastFactor]] <- as.factor(metadata_df[[opt$contrastFactor]])
  }
  if (!is.factor(metadata_df[[opt$assayTypeColumn]])) {
      message(sprintf("Converting column '%s' to factor.", opt$assayTypeColumn))
      metadata_df[[opt$assayTypeColumn]] <- as.factor(metadata_df[[opt$assayTypeColumn]])
  }
  if (!is.null(opt$batchColumn) && !is.factor(metadata_df[[opt$batchColumn]])) {
      message(sprintf("Converting column '%s' to factor.", opt$batchColumn))
      metadata_df[[opt$batchColumn]] <- as.factor(metadata_df[[opt$batchColumn]])
  }
  
  message("Input validation successful.")
  return(metadata_df)
}


parse_gff_annotations <- function(gff_file_path) {
    message("Parsing GFF file for custom annotations: ", gff_file_path)
    tryCatch({
        gff_data <- read_tsv(gff_file_path, col_names = FALSE, comment = "#", col_types = cols(.default = "c"))
        gff_mrna <- gff_data %>% filter(X3 == "mRNA")

        if (nrow(gff_mrna) == 0) {
            warning("No 'mRNA' features found in the GFF file. Cannot extract annotations.")
            return(NULL)
        }

        # Helper to extract a specific attribute from the semicolon-delimited attributes column (X9)
        extract_attribute <- function(attributes, key) {
            # Escape special regex characters in the key like parentheses
            safe_key <- gsub("([\\(\\)])", "\\\\\\1", key)
            value <- sub(paste0(".*", safe_key, "=([^;]+).*"), "\\1", attributes)
            return(ifelse(grepl(safe_key, attributes), value, NA_character_))
        }
        
        # --- FIX: Use the correct key for gene symbols and clean them ---
        annotations_raw <- tibble(
            gene_id = extract_attribute(gff_mrna$X9, "Locus_id"),
            SYMBOL_raw = extract_attribute(gff_mrna$X9, "Oryzabase Gene Symbol Synonym(s)"),
            GO_raw = extract_attribute(gff_mrna$X9, "GO")
        ) %>%
        filter(!is.na(gene_id)) %>%
        mutate(
            # Decode URL-encoded characters (like %2C for comma), then take the first synonym
            SYMBOL = sapply(SYMBOL_raw, function(x) {
                if (is.na(x)) return(NA_character_)
                decoded_x <- gsub("%2C", ",", x, fixed = TRUE)
                decoded_x <- gsub("%20", " ", decoded_x, fixed = TRUE)
                # Split by comma and take the first element
                strsplit(decoded_x, ",")[[1]][1]
            }),
            # Extract all GO IDs (e.g., GO:0000000) from the raw string
            GO_string = sapply(stringr::str_extract_all(GO_raw, "GO:[0-9]+"), paste, collapse = ",")
        ) %>%
        dplyr::select(gene_id, SYMBOL, GO_string)

        # --- Handle duplicate gene_ids from different mRNA isoforms ---
        # Group by gene_id, take the first available symbol, and combine all unique GO terms.
        annotations_unique <- annotations_raw %>%
            group_by(gene_id) %>%
            summarise(
                SYMBOL = first(na.omit(SYMBOL)), # Take the first non-NA symbol
                GO_string = {
                    # Combine all GO strings for the group, split by comma, get unique non-empty terms, then re-paste
                    all_gos <- unlist(strsplit(GO_string, ","))
                    all_gos_unique <- unique(all_gos[all_gos != "" & !is.na(all_gos)])
                    paste(all_gos_unique, collapse = ",")
                },
                .groups = 'drop'
            )

        message(sprintf("Successfully parsed and deduplicated %d annotations from GFF.", nrow(annotations_unique)))
        return(annotations_unique)

    }, error = function(e) {
        warning("Failed to parse GFF file. Proceeding without custom annotations. Error: ", e$message)
        return(NULL)
    })
}


parse_gaf_annotations <- function(file_path) {
  message("Parsing custom GAF annotation file: ", file_path)
  tryCatch({
    gaf_data <- read_tsv(
      file_path,
      col_names = FALSE,
      comment = "!",
      col_types = cols(.default = "c")
    )
    
    if (nrow(gaf_data) == 0 || ncol(gaf_data) < 5) {
      warning("Custom annotation file is empty or has incorrect format. Expected at least 5 tab-separated columns.")
      return(NULL)
    }
    
    term2gene <- gaf_data %>%
      dplyr::select(gene_id = X2, GO_term = X5) %>%
      filter(!is.na(gene_id) & !is.na(GO_term)) %>%
      distinct()

    message(sprintf("Successfully parsed %d unique GO annotations from custom file.", nrow(term2gene)))
    return(term2gene)

  }, error = function(e) {
    warning(paste("Failed to parse custom annotation file. Error:", e$message))
    return(NULL)
  })
}


add_gene_symbols <- function(results_df, opt, gff_annotations = NULL) {
    results_df$SYMBOL <- results_df$gene_id
    keytype_to_use <- toupper(opt$keyType)

    if (!is.null(gff_annotations) && keytype_to_use %in% c("RAP", "RAPDB", "MSU")) {
        message("[add_gene_symbols] Using GFF annotation for rice gene symbols (keyType:", keytype_to_use, ")")
        results_df <- results_df %>%
            left_join(gff_annotations %>% dplyr::select(gene_id, SYMBOL_gff = SYMBOL), by = "gene_id") %>%
            mutate(SYMBOL = ifelse(!is.na(SYMBOL_gff), SYMBOL_gff, SYMBOL)) %>%
            dplyr::select(-SYMBOL_gff)
        num_mapped <- sum(!is.na(gff_annotations$SYMBOL[match(results_df$gene_id, gff_annotations$gene_id)]))
        message(sprintf("[add_gene_symbols] Mapped %d gene symbols using the GFF file.", num_mapped))
        return(results_df)
    }

    if (keytype_to_use == "TAIR") {
        message("[add_gene_symbols] Using AnnotationDbi for Arabidopsis gene symbols (keyType: TAIR)")
        tryCatch({
            if (!requireNamespace(opt$orgDb, quietly = TRUE)) {
                message(paste("Installing organism DB:", opt$orgDb))
                BiocManager::install(opt$orgDb, update=FALSE, ask=FALSE)
            }
            suppressPackageStartupMessages(library(opt$orgDb, character.only = TRUE))

            if (!opt$keyType %in% keytypes(get(opt$orgDb))) {
                warning(paste("Invalid keyType:", opt$keyType, ". Using gene_ids as symbols."))
                return(results_df)
            }

            mapped_symbols <- mapIds(get(opt$orgDb), keys=results_df$gene_id, column="SYMBOL", keytype=opt$keyType, multiVals="first")
            results_df$SYMBOL[!is.na(mapped_symbols)] <- mapped_symbols[!is.na(mapped_symbols)]

            is_symbol_to_clean <- !is.na(results_df$SYMBOL) & grepl("^AT[[:alpha:]-]", results_df$SYMBOL)
            if(any(is_symbol_to_clean)) {
                results_df$SYMBOL[is_symbol_to_clean] <- sub("^AT-?", "", results_df$SYMBOL[is_symbol_to_clean])
            }
            return(results_df)
        }, error = function(e) {
            warning("[add_gene_symbols] Could not map gene IDs to symbols. Using gene_ids as labels. Error: ", e$message)
        })
    }
    
    message("[add_gene_symbols] No valid annotation source found. Using gene_ids as symbols.")
    return(results_df)
}
