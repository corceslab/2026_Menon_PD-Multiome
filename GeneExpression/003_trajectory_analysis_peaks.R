# Script to analyze associated changes in chromatin accessibility across disease stages
# Updated Jan 2026

# Function to analyze peak data for validated trajectory genes
## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

analyze_peaks_for_trajectory_genes <- function(peak_matrix, 
                                               peak_to_gene_mapping, 
                                               validated_genes,
                                               metadata, 
                                               cell_type_name,
                                               fdr_threshold = 0.05) {
  
  library(SummarizedExperiment)
  library(edgeR)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  
  cat("Analyzing peaks for", length(validated_genes), "validated genes in", cell_type_name, "\n")
  
  # Step 1: Filter the peak-to-gene mapping to only include validated genes
  filtered_mapping <- peak_to_gene_mapping %>%
    filter(target_gene %in% validated_genes)
  
  n_peaks <- nrow(filtered_mapping)
  n_genes_with_peaks <- length(unique(filtered_mapping$target_gene))
  
  peak_ids <- paste0(filtered_mapping$chr, "_", filtered_mapping$start, "_", filtered_mapping$end)
  filtered_mapping$peak_id <- peak_ids
  
  cat("Found", n_peaks, "peaks associated with", n_genes_with_peaks, "genes\n")
  
  # Check if we have any peaks to analyze
  if (n_peaks == 0) {
    cat("No peaks found for validated genes. Stopping analysis.\n")
    return(NULL)
  }
  
  # Step 2: Extract peaks from the SummarizedExperiment object
  if (is(peak_matrix, "SummarizedExperiment")) {
    # Get the CPM assay
    peak_counts <- assay(peak_matrix)
    
    # Get peak IDs - use rownames or rowData depending on your SE object
    peak_ids <- paste0((rowData(peak_se))$seqnames, "_", rowData(peak_se)$start, "_", rowData(peak_se)$end)
    
    # Get sample IDs
    sample_ids <- colnames(peak_matrix)
    
    # Create a peak count matrix
    peak_data <- peak_counts
    rownames(peak_data) <- peak_ids
    colnames(peak_data) <- sample_ids
  } else {
    # Assuming peak_matrix is already a matrix
    peak_data <- peak_matrix
  }
  
  # Step 3: Filter peak data to include only peaks associated with validated genes
  peak_data <- peak_data[rownames(peak_data) %in% filtered_mapping$peak_id, ]
  
  if (nrow(peak_data) == 0) {
    cat("No matching peaks found in the peak matrix. Check peak IDs.\n")
    return(NULL)
  }
  
  cat("Analyzing", nrow(peak_data), "peaks for trajectory effects\n")
  
  # Step 4: Set up sample metadata for trajectory analysis
  # Create a mapping from sample IDs to BannerIDs
  sample_to_banner <- data.frame(
    sample_id = colnames(peak_data),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      BannerID = gsub("\\:.*", "", sample_id)
    )
  
  # Join with disease stage information
  sample_metadata <- inner_join(sample_to_banner, metadata, by = "BannerID")
  
  # Make sure columns are in the same order
  peak_data <- peak_data[, sample_metadata$sample_id]
  
  # Step 5: Perform trajectory analysis on peaks
  # Create design matrix with simpler variable name
  # Convert to a simple numeric variable first to avoid formula issues
  sample_metadata$stage <- sample_metadata$`Unified LB Stage`
  
  # Print column names in the metadata to help debug
  cat("Columns in metadata:", paste(colnames(sample_metadata), collapse=", "), "\n")
  
  # Create design matrix with simpler name
  design <- model.matrix(~ stage, data = sample_metadata)
  
  # Print column names in design matrix to help debug
  cat("Columns in design matrix:", paste(colnames(design), collapse=", "), "\n")
  
  # Normalize and test using a more robust approach
  
  # First, filter out low-count peaks
  keep <- rowSums(peak_data > 1) >= 3  # At least 3 samples with counts > 1
  peak_data <- peak_data[keep, ]
  
  if (nrow(peak_data) == 0) {
    cat("No peaks remain after filtering low counts. Stopping analysis.\n")
    return(NULL)
  }
  
  # Create DGEList object
  y <- DGEList(counts = peak_data)
  
  # Calculate normalization factors
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design)
  
  # Fit model with robust=TRUE for stability
  fit <- tryCatch({
    glmFit(y, design = design, robust = TRUE)
  }, error = function(e) {
    cat("Error in glmFit:", conditionMessage(e), "\n")
    cat("Trying alternative approach with simplified model...\n")
    
    # Try with limma instead if edgeR GLM fitting fails
    library(limma)
    v <- voom(y, design, plot = FALSE)
    fit_limma <- lmFit(v, design)
    fit_limma <- eBayes(fit_limma)
    
    # Return NULL to signal we're using limma
    return(NULL)
  })
  
  # Process results based on which method worked
  if (!is.null(fit)) {
    # edgeR approach worked
    # Test for trajectory effect - use the actual column name from design matrix
    # should be "stage" based on our formula
    stage_coefs <- grep("stage", colnames(design))
    cat("Testing stage coefficients:", paste(colnames(design)[stage_coefs], collapse=", "), "\n")
    
    # Test the overall effect of stage
    lrt <- glmLRT(fit, coef = stage_coefs)
    
    # Get results
    results <- topTags(lrt, n = Inf)$table %>%
      as.data.frame() %>%
      rownames_to_column('peak_id')
    
    # Add FDR significance indicator
    results$significant <- results$FDR < fdr_threshold
  } else {
    # Use limma-voom results
    library(limma)
    v <- voom(y, design, plot = FALSE)
    fit_limma <- lmFit(v, design)
    fit_limma <- eBayes(fit_limma)
    
    # Get results from limma - use coefficient 2 which should be "stage"
    limma_results <- topTable(fit_limma, coef = 2, number = Inf) %>%
      rownames_to_column('peak_id')
    
    # Format results to match edgeR output structure
    results <- limma_results %>%
      rename(
        logFC = logFC,
        PValue = P.Value,
        FDR = adj.P.Val
      )
    
    # Add significance indicator
    results$significant <- results$FDR < fdr_threshold
    
    cat("Used limma-voom for analysis due to edgeR fitting issues\n")
  }
  
  # Step 6: Join with gene information
  results_with_genes <- inner_join(
    results,
    filtered_mapping,
    by = "peak_id"
  )
  
  # Apply gene-specific FDR correction
  # Get unique genes
  genes <- unique(results_with_genes$target_gene)
  
  # Create a new dataframe to store the results with gene-specific FDR
  results_gene_fdr <- data.frame()
  
  # Process each gene separately
  for (gene in genes) {
    # Get peaks for this gene
    gene_peaks <- results_with_genes %>% 
      filter(target_gene == gene)
    
    # Apply FDR correction to just this gene's peaks
    gene_peaks$gene_fdr <- p.adjust(gene_peaks$PValue, method = "BH")
    
    # Add gene-specific significance indicator
    gene_peaks$gene_significant <- gene_peaks$gene_fdr < fdr_threshold
    
    # Add to results
    results_gene_fdr <- bind_rows(results_gene_fdr, gene_peaks)
  }
  
  # Create summary comparing global vs gene-specific FDR
  summary_comparison <- results_gene_fdr %>%
    dplyr::summarise(
      total_peaks = n(),
      global_significant = sum(significant),
      gene_significant = sum(gene_significant),
      global_pct = round(global_significant / total_peaks * 100, 1),
      gene_pct = round(gene_significant / total_peaks * 100, 1)
    )
  
  cat("\nFDR Correction Comparison:\n")
  print(summary_comparison)
  
  # Summarize number of significant peaks per gene using both FDR methods
  gene_summary <- results_gene_fdr %>%
    group_by(target_gene) %>%
    dplyr::summarise(
      total_peaks = n(),
      global_sig_peaks = sum(significant),
      gene_sig_peaks = sum(gene_significant),
      best_global_fdr = min(FDR),
      best_gene_fdr = min(gene_fdr),
      additional_peaks = gene_sig_peaks - global_sig_peaks,
      .groups = "drop"
    ) %>%
    arrange(best_gene_fdr)
  
  # Step 7: Extract and normalize counts for visualization
  # Use either edgeR or voom normalized values
  if (!is.null(fit)) {
    # Use edgeR cpm
    norm_counts <- cpm(y, log = TRUE)
  } else {
    # Use voom values
    norm_counts <- v$E
  }
  
  # Filter for significant peaks using gene-specific FDR
  sig_peaks_gene <- results_gene_fdr$peak_id[results_gene_fdr$gene_significant]
  
  # Create pattern data for significant peaks using gene-specific FDR
  if (length(sig_peaks_gene) > 0) {
    cat("Found", length(sig_peaks_gene), "significant peaks with gene-specific FDR <", 
        fdr_threshold, "\n")
    
    # Extract normalized counts for significant peaks
    sig_peak_expr <- norm_counts[sig_peaks_gene, ]
    
    # Prepare for pattern analysis
    peak_patterns <- data.frame(
      peak_id = sig_peaks_gene,
      stringsAsFactors = FALSE
    )
    
    # Add gene info
    peak_patterns <- left_join(
      peak_patterns,
      filtered_mapping,
      by = "peak_id"
    )
    
    # Calculate mean expression by stage
    for (stage_val in sort(unique(sample_metadata$stage))) {
      stage_samples <- sample_metadata$sample_id[sample_metadata$stage == stage_val]
      
      # Ensure we have valid samples for this stage
      if (length(stage_samples) > 0) {
        # Calculate mean expression for each peak at this stage
        peak_patterns[[paste0("stage_", stage_val)]] <- rowMeans(sig_peak_expr[, stage_samples, drop = FALSE])
      } else {
        # No samples for this stage
        peak_patterns[[paste0("stage_", stage_val)]] <- NA
      }
    }
    
    # Classify patterns
    stages <- grep("^stage_", colnames(peak_patterns), value = TRUE)
    stage_values <- as.numeric(gsub("stage_", "", stages))
    
    # Function to determine pattern
    classify_pattern <- function(row_data) {
      values <- as.numeric(row_data[stages])
      
      # Check for NA values
      if (any(is.na(values))) {
        return("incomplete_data")
      }
      
      # Need at least 2 values to compute differences
      if (length(values) < 2) {
        return("insufficient_data")
      }
      
      # Check if monotonically increasing
      if (all(diff(values) >= 0) && any(diff(values) > 0)) {
        return("monotonic_increase")
      }
      # Check if monotonically decreasing
      else if (all(diff(values) <= 0) && any(diff(values) < 0)) {
        return("monotonic_decrease")
      }
      # Check for early responder (changes early, then plateaus)
      else if (values[2] != values[1] && length(diff(values)) > 1 && 
               all(abs(diff(values)[-1]) < 0.25 * abs(values[2] - values[1]))) {
        return("early_response")
      }
      # Check for late responder (changes late)
      else if (length(values) > 1 && values[length(values)] != values[length(values)-1] && 
               length(diff(values)) > 1 && 
               all(abs(diff(values)[-(length(diff(values)))]) < 0.25 * abs(values[length(values)] - values[length(values)-1]))) {
        return("late_response")
      }
      # Check for U-shaped pattern
      else if (length(values) >= 3 &&
               all(diff(values[1:ceiling(length(values)/2)]) <= 0) && 
               all(diff(values[ceiling(length(values)/2):length(values)]) >= 0)) {
        return("u_shaped")
      }
      # Check for inverted U-shaped pattern
      else if (length(values) >= 3 &&
               all(diff(values[1:ceiling(length(values)/2)]) >= 0) && 
               all(diff(values[ceiling(length(values)/2):length(values)]) <= 0)) {
        return("inverted_u_shaped")
      }
      # Otherwise, complex pattern
      else {
        return("complex")
      }
    }
    
    # Add pattern classification
    peak_patterns$pattern <- apply(peak_patterns, 1, classify_pattern)
    
    # Calculate direction (using end vs. beginning)
    peak_patterns$direction <- apply(peak_patterns, 1, function(row) {
      values <- as.numeric(row[stages])
      if (any(is.na(values))) return("unknown")
      
      if (values[length(values)] > values[1]) return("up")
      else if (values[length(values)] < values[1]) return("down")
      else return("unchanged")
    })
    
    # Step 8: Visualize patterns for peaks
    
    # Summary of patterns
    pattern_summary <- peak_patterns %>%
      group_by(pattern) %>%
      dplyr::summarise(count = n(), .groups = "drop") %>%
      mutate(percentage = round(count / sum(count) * 100, 1)) %>%
      arrange(desc(count))
    
    cat("\nPeak Pattern Distribution (Gene-Specific FDR):\n")
    print(pattern_summary)
    
    # Convert to long format for plotting
    peak_expr_long <- peak_patterns %>%
      dplyr::select(peak_id, target_gene, pattern, direction, all_of(stages)) %>%
      pivot_longer(
        cols = all_of(stages),
        names_to = "stage",
        values_to = "expression"
      ) %>%
      mutate(stage = as.numeric(gsub("stage_", "", stage)))
    
    # Calculate mean expression by pattern and stage
    pattern_means <- peak_expr_long %>%
      group_by(pattern, stage) %>%
      dplyr::summarise(
        mean_expr = mean(expression, na.rm = TRUE),
        se_expr = sd(expression, na.rm = TRUE) / sqrt(n()),
        n_peaks = n(),
        .groups = "drop"
      )
    
    # Create a nice pattern order
    pattern_order <- c("monotonic_increase", "monotonic_decrease", 
                       "early_response", "late_response",
                       "u_shaped", "inverted_u_shaped", "complex")
    
    # Filter to only patterns that exist in our data
    pattern_order <- pattern_order[pattern_order %in% unique(pattern_means$pattern)]
    
    # Add any patterns in our data that aren't in the predefined order
    missing_patterns <- setdiff(unique(pattern_means$pattern), pattern_order)
    if (length(missing_patterns) > 0) {
      pattern_order <- c(pattern_order, missing_patterns)
    }
    
    # Set pattern as a factor with our desired order
    pattern_means$pattern <- factor(pattern_means$pattern, levels = pattern_order)
    
    # Plot the mean expression by pattern
    p_patterns <- ggplot(pattern_means, aes(x = stage, y = mean_expr, color = pattern, group = pattern)) +
      geom_line(linewidth = 1.2) +
      geom_point(size = 3) +
      geom_ribbon(aes(ymin = mean_expr - se_expr, ymax = mean_expr + se_expr, fill = pattern), 
                  alpha = 0.2, color = NA) +
      theme_minimal() +
      theme(
        legend.position = "right",
        legend.title = element_blank(),
        panel.grid.minor = element_blank()
      ) +
      labs(
        title = paste("Peak Expression Patterns in", cell_type_name),
        subtitle = paste(nrow(peak_patterns), "significant peaks (gene-specific FDR) for", 
                         length(unique(peak_patterns$target_gene)), "genes"),
        x = "Disease Stage",
        y = "Mean Log2 CPM"
      )
    
    # Save pattern plot for gene-specific FDR results
    pattern_plot_file <- paste0("peak_patterns_gene_fdr_", gsub(" ", "_", cell_type_name), ".pdf")
    ggsave(pattern_plot_file, p_patterns, width = 10, height = 7)
    
    # Step 9: Save outputs
    # Save results with both global and gene-specific FDR
    results_file <- paste0("peak_trajectory_results_", gsub(" ", "_", cell_type_name), ".csv")
    write.csv(results_gene_fdr, results_file, row.names = FALSE)
    
    # Save pattern analysis for gene-specific FDR significant peaks
    patterns_file <- paste0("peak_patterns_gene_fdr_", gsub(" ", "_", cell_type_name), ".csv")
    write.csv(peak_patterns, patterns_file, row.names = FALSE)
    
    # Save gene summary
    gene_summary_file <- paste0("peak_gene_summary_", gsub(" ", "_", cell_type_name), ".csv")
    write.csv(gene_summary, gene_summary_file, row.names = FALSE)
    
    cat("\nResults saved to files:\n")
    cat(" -", results_file, "\n")
    cat(" -", patterns_file, "\n")
    cat(" -", gene_summary_file, "\n")
    cat(" -", pattern_plot_file, "\n")
    
    # Return results
    return(list(
      peak_results = results_gene_fdr,
      peak_patterns = peak_patterns,
      gene_summary = gene_summary,
      pattern_summary = pattern_summary,
      pattern_plot = p_patterns
    ))
  } else {
    cat("No significant peaks found with gene-specific FDR <", fdr_threshold, "\n")
    return(list(
      peak_results = results_gene_fdr,
      gene_summary = gene_summary,
      norm_counts = norm_counts
    ))
  }
}

# Function to run peak analysis for multiple cell types
run_peak_analysis_all_celltypes <- function(peak_matrices, 
                                            peak_to_gene_mapping, 
                                            validated_genes_by_celltype,
                                            validated_patterns_by_celltype = NULL,
                                            metadata, 
                                            fdr_threshold = 0.05) {
  
  all_results <- list()
  
  for (cell_type in names(peak_matrices)) {
    cat("\n========================================\n")
    cat("Analyzing peaks for cell type:", cell_type, "\n")
    cat("========================================\n")
    
    # Get validated genes for this cell type
    validated_genes <- validated_genes_by_celltype[[cell_type]]
    
    # Get validated gene patterns for this cell type (if available)
    validated_genes_patterns <- NULL
    if (!is.null(validated_patterns_by_celltype) && 
        !is.null(validated_patterns_by_celltype[[cell_type]])) {
      validated_genes_patterns <- validated_patterns_by_celltype[[cell_type]]
    }
    
    # Skip if no validated genes
    if (is.null(validated_genes) || length(validated_genes) == 0) {
      cat("No validated genes for", cell_type, ". Skipping.\n")
      next
    }
    
    # Run peak analysis
    results <- analyze_peaks_for_trajectory_genes(
      peak_matrix = peak_matrices[[cell_type]],
      peak_to_gene_mapping = peak_to_gene_mapping,
      validated_genes = validated_genes,
      validated_genes_patterns = validated_genes_patterns,
      metadata = metadata,
      cell_type_name = cell_type,
      fdr_threshold = fdr_threshold
    )
    
    all_results[[cell_type]] <- results
  }
  
  # Generate overall summary
  cat("\n========================================\n")
  cat("OVERALL SUMMARY\n")
  cat("========================================\n")
  
  summary_data <- data.frame(
    cell_type = character(),
    validated_genes = integer(),
    genes_with_peaks = integer(),
    total_peaks = integer(),
    significant_peaks = integer(),
    stringsAsFactors = FALSE
  )
  
  for (cell_type in names(all_results)) {
    if (!is.null(all_results[[cell_type]])) {
      # Count validated genes
      n_validated <- length(validated_genes_by_celltype[[cell_type]])
      
      # Count genes with peaks
      if (!is.null(all_results[[cell_type]]$gene_summary)) {
        genes_with_peaks <- nrow(all_results[[cell_type]]$gene_summary)
      } else {
        genes_with_peaks <- 0
      }
      
      # Count significant peaks
      if (!is.null(all_results[[cell_type]]$peak_patterns)) {
        sig_peaks <- nrow(all_results[[cell_type]]$peak_patterns)
        total_peaks <- nrow(all_results[[cell_type]]$peak_results)
      } else {
        sig_peaks <- 0
        if (!is.null(all_results[[cell_type]]$peak_results)) {
          total_peaks <- nrow(all_results[[cell_type]]$peak_results)
        } else {
          total_peaks <- 0
        }
      }
      
      # Add to summary
      summary_data <- rbind(summary_data, data.frame(
        cell_type = cell_type,
        validated_genes = n_validated,
        genes_with_peaks = genes_with_peaks,
        total_peaks = total_peaks,
        significant_peaks = sig_peaks,
        stringsAsFactors = FALSE
      ))
    }
  }
  
  # Calculate percentages
  if (nrow(summary_data) > 0) {
    summary_data <- summary_data %>%
      mutate(
        genes_with_peaks_pct = round(genes_with_peaks / validated_genes * 100, 1),
        significant_peaks_pct = round(significant_peaks / total_peaks * 100, 1)
      )
    
    write.csv(summary_data, "peak_analysis_summary.csv", row.names = FALSE)
    print(summary_data)
  }
  
  return(all_results)
}

peak_se <- readRDS(paste0(PDM_FINAL, "/ChromatinAccessibility/PeakSE/ID/Astrocyte_ID_se.rds"))  # SummarizedExperiment with peak data
peak_gene_map <- read.csv(paste0(PDM_FINAL, "/PeakSets/Mapped_ABC/Astrocyte_peak_to_target_mapping.csv"))  # Mapping file
validated_genes <- read.csv("trajectory_validation_20250313_194114/validated_patterns_Astrocyte.csv")$gene  # List of validated genes

# Run the analysis for one cell type
results_astrocyte <- analyze_peaks_for_trajectory_genes(
  peak_matrix = peak_se,
  peak_to_gene_mapping = peak_gene_map,
  validated_genes = validated_genes,
  metadata = metadata,
  cell_type_name = "Astrocyte",
  fdr_threshold = 0.05
)

peak_se <- readRDS(paste0(PDM_FINAL, "/ChromatinAccessibility/PeakSE/ID/Oligo_ID_se.rds"))  # SummarizedExperiment with peak data
peak_gene_map <- read.csv(paste0(PDM_FINAL, "/PeakSets/Mapped_ABC/Oligo_peak_to_target_mapping.csv"))  # Mapping file
validated_genes <- read.csv("trajectory_validation_20250313_194114/validated_patterns_Oligo.csv")$gene  # List of validated genes

# Run the analysis for one cell type
results_oligo <- analyze_peaks_for_trajectory_genes(
  peak_matrix = peak_se,
  peak_to_gene_mapping = peak_gene_map,
  validated_genes = validated_genes,
  metadata = metadata,
  cell_type_name = "Oligo",
  fdr_threshold = 0.05
)

peak_se <- readRDS(paste0(PDM_FINAL, "/ChromatinAccessibility/PeakSE/ID/Dopaminergic_ID_se.rds"))  # SummarizedExperiment with peak data
peak_gene_map <- read.csv(paste0(PDM_FINAL, "/PeakSets/Mapped_ABC/Dopaminergic_peak_to_target_mapping.csv"))  # Mapping file
validated_genes <- read.csv("trajectory_validation_20250418_132055/validated_patterns_Dopaminergic.csv")$gene  # List of validated genes

# Run the analysis for one cell type
results_dopa<- analyze_peaks_for_trajectory_genes(
  peak_matrix = peak_se,
  peak_to_gene_mapping = peak_gene_map,
  validated_genes = validated_genes,
  metadata = metadata,
  cell_type_name = "Dopaminergic",
  fdr_threshold = 0.05
)

plot_gene_significant_peaks_custom <- function(results_gene_fdr, norm_counts, metadata, gene_name, cell_type_name,
                                               color_palette = c("#4575B4", "#74ADD1", "#FEE090", "#F46D43")) {
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  
  # Get significant peaks for this gene
  gene_peaks <- results_gene_fdr %>%
    filter(target_gene == gene_name & gene_significant == TRUE)
  
  if (nrow(gene_peaks) == 0) {
    message("No significant peaks found for gene: ", gene_name)
    
    # Optionally show how many non-significant peaks exist
    all_peaks <- results_gene_fdr %>% filter(target_gene == gene_name)
    if (nrow(all_peaks) > 0) {
      message("There are ", nrow(all_peaks), " non-significant peaks for this gene.")
    }
    
    return(NULL)
  }
  
  # Extract normalized counts for this gene's significant peaks
  gene_peak_counts <- norm_counts[gene_peaks$peak_id, ]
  
  # Make sure it's a matrix (in case there's only one peak)
  if (is.null(dim(gene_peak_counts))) {
    gene_peak_counts <- matrix(gene_peak_counts, nrow = 1)
    rownames(gene_peak_counts) <- gene_peaks$peak_id
    colnames(gene_peak_counts) <- colnames(norm_counts)
  }
  
  # Convert to a data frame for plotting
  peak_data <- as.data.frame(t(gene_peak_counts))
  
  # Add sample info
  peak_data$sample_id <- rownames(peak_data)
  
  # Join with metadata to get stage information
  sample_to_banner <- data.frame(
    sample_id = rownames(peak_data),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      BannerID = gsub("\\:.*", "", sample_id)
    )
  
  # Join with metadata to get stage information
  sample_metadata <- inner_join(sample_to_banner, metadata, by = "BannerID")
  
  # Convert stage to factor
  sample_metadata$stage <- as.factor(sample_metadata$`Unified LB Stage`)
  
  # Now join the stage information with peak data
  peak_data_with_stage <- peak_data %>%
    left_join(sample_metadata %>% dplyr::select(sample_id, stage), by = "sample_id")
  
  # Convert to long format for plotting
  plot_data <- peak_data_with_stage %>%
    dplyr::select(-sample_id) %>%
    pivot_longer(cols = -stage, 
                 names_to = "peak_id", 
                 values_to = "expression")
  
  # Get FDR information for the peaks
  peak_info <- gene_peaks %>%
    dplyr::select(peak_id, PValue, gene_fdr) %>%
    mutate(
      peak_label = paste0(peak_id, "\n(FDR = ", sprintf("%.3g", gene_fdr), ")")
    )
  
  # Join with plot data
  plot_data <- plot_data %>%
    left_join(peak_info, by = "peak_id")
  
  # Calculate the number of columns for faceting
  num_peaks <- nrow(gene_peaks)
  num_cols <- min(3, num_peaks)  # Max 3 columns
  
  # Create a faceted boxplot with one panel per peak and custom colors
  p <- ggplot(plot_data, aes(x = stage, y = expression, fill = stage)) +
    geom_boxplot() +
    geom_jitter(width = 0.2, alpha = 0.5, size = 1) +
    scale_fill_manual(values = color_palette) +
    facet_wrap(~ peak_label, ncol = num_cols, scales = "free_y") +
    theme_minimal() +
    labs(
      title = paste("Significant Peaks for", gene_name, "in", cell_type_name),
      subtitle = paste(nrow(gene_peaks), "significant peaks (gene-specific FDR < 0.05)"),
      x = "Disease Stage",
      y = "Log2 Expression"
    ) +
    theme(
      plot.title = element_text(size = 14, face = "bold"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      strip.text = element_text(size = 9),
      legend.position = "bottom"
    )
  
  # Print some info
  cat("Plotting", nrow(gene_peaks), "significant peaks for", gene_name, "with custom colors\n")
  
  # Save plot with dimensions based on number of peaks
  width <- min(4 + 3 * num_cols, 14)
  height <- 3 + 2 * ceiling(num_peaks / num_cols)
  
  output_file <- paste0(gsub(" ", "_", gene_name), "_", gsub(" ", "_", cell_type_name), "_significant_peaks_custom.pdf")
  ggsave(output_file, p, width = width, height = height)
  
  # Return the plot
  return(p)
}

plot_gene_expression_custom <- function(pseudobulk, metadata, gene_name, cell_type_name, 
                                        color_palette = c("#4575B4", "#74ADD1", "#FEE090", "#F46D43")) {
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(edgeR)  # For cpm function
  
  # Check if gene exists in pseudobulk data
  if (!gene_name %in% rownames(pseudobulk)) {
    stop("Gene ", gene_name, " not found in pseudobulk data")
  }
  
  # Apply CPM normalization to the entire matrix
  pseudobulk_cpm <- cpm(pseudobulk, log = TRUE)
  
  # Extract expression for the target gene
  gene_expr <- pseudobulk_cpm[gene_name, ]
  
  # Convert to a data frame for plotting
  expr_data <- data.frame(
    sample_id = names(gene_expr),
    expression = as.numeric(gene_expr),
    stringsAsFactors = FALSE
  )
  
  # Join with metadata to get stage information
  sample_to_banner <- expr_data %>%
    mutate(
      BannerID = gsub("\\:.*", "", sample_id)
    )
  
  # Join with metadata to get stage information
  sample_metadata <- inner_join(sample_to_banner, metadata, by = "BannerID")
  
  # Convert stage to factor
  sample_metadata$stage <- as.factor(sample_metadata$`Unified LB Stage`)
  
  # Create a boxplot with stages as columns and custom colors
  p <- ggplot(sample_metadata, aes(x = stage, y = expression, fill = stage)) +
    geom_boxplot() +
    geom_jitter(width = 0.2, alpha = 0.7, size = 2) +
    scale_fill_manual(values = color_palette) +
    theme_minimal() +
    labs(
      title = paste(gene_name, "Expression in", cell_type_name),
      subtitle = "CPM normalized expression across disease stages",
      x = "Disease Stage",
      y = "Log2 CPM"
    ) +
    theme(
      plot.title = element_text(size = 16, face = "bold"),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      legend.position = "none"
    )
  
  # Print some info
  cat("Plotting CPM normalized expression of", gene_name, "in", cell_type_name, "\n")
  cat("Using custom color palette\n")
  
  # Save plot
  output_file <- paste0(gsub(" ", "_", gene_name), "_", gsub(" ", "_", cell_type_name), "_custom_colors.pdf")
  ggsave(output_file, p, width = 7, height = 6)
  
  # Return the plot
  return(p)
}
boxplot <- plot_gene_significant_peaks_custom(
results_gene_fdr = results_astrocyte$peak_results,
norm_counts = norm_counts,
metadata = metadata,
gene_name = "SERPINH1",
cell_type_name = "Astrocyte",
color_palette = c("#4575B4", "#74ADD1", "#FEE090", "#F46D43")
)

boxplot <- plot_gene_expression_custom(
pseudobulk = pseudobulks[["Astrocyte"]],
metadata = metadata,
gene_name = "SERPINH1",
cell_type_name = "Astrocyte")


boxplot <- plot_gene_significant_peaks_custom(
  results_gene_fdr = results_oligo$peak_results,
  norm_counts = norm_counts,
  metadata = metadata,
  gene_name = "PLPP4",
  cell_type_name = "Oligo",
  color_palette = c("#4575B4", "#74ADD1", "#FEE090", "#F46D43")
)
