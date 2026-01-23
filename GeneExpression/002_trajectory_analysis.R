# Script that tests for changes in gene expression that are associated with disease progression by stages
# Updated Jan 2026

library(edgeR)
library(limma)
library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)
library(pheatmap)
library(tibble)
library(future.apply)
library(progressr)

# Function to perform trajectory analysis for one cell type
perform_trajectory_analysis <- function(pseudobulk, metadata, cell_type_name) {
  # Skip if data is invalid
  if (is.null(pseudobulk) || ncol(pseudobulk) == 0 || nrow(pseudobulk) == 0) {
    return(NULL)
  }
  
  # Create and validate targets matrix
  targets <- data.frame(group_sample = colnames(pseudobulk)) %>%
    mutate(
      group = gsub(".*\\:", "", group_sample),
      BannerID = gsub("\\:.*", "", group_sample)
    )
  
  # Join with metadata to get disease stage information
  targets <- inner_join(targets, metadata, by = "BannerID")
  
  # Convert Unified LB Stage to numeric if not already
  if (!is.numeric(targets$`Unified LB Stage`)) {
    targets$`Unified LB Stage` <- as.numeric(as.character(targets$`Unified LB Stage`))
  }
  
  # Create a factor for the disease stage that preserves order
  targets$stage_factor <- factor(targets$`Unified LB Stage`, 
                                 levels = sort(unique(targets$`Unified LB Stage`)))
  
  # Create design matrix for ordered analysis
  # This includes both categorical disease status and continuous progression
  design <- model.matrix(~ group + `Unified LB Stage`, data = targets)
  
  # Filter low-count genes
  pseudobulk <- pseudobulk[rowSums(pseudobulk) > 0, ]
  
  # Normalize and perform DE analysis
  y <- DGEList(counts = pseudobulk, group = targets$group) %>%
    calcNormFactors(method = 'TMM') %>%
    estimateDisp(design)
  
  fit <- glmFit(y, design = design)
  
  # Test for overall disease effect (case vs control)
  lrt_disease <- glmLRT(fit, coef = "groupPD")
  
  # Test for trajectory effect (progression)
  lrt_trajectory <- glmLRT(fit, coef = "`Unified LB Stage`")
  
  # Process results
  results_disease <- topTags(lrt_disease, n = Inf) %>%
    as.data.frame() %>%
    rownames_to_column('gene') %>%
    mutate(
      analysis_type = "disease_effect",
      cell_type = cell_type_name
    )
  
  results_trajectory <- topTags(lrt_trajectory, n = Inf) %>%
    as.data.frame() %>%
    rownames_to_column('gene') %>%
    mutate(
      analysis_type = "trajectory_effect",
      cell_type = cell_type_name
    )
  
  # Combine results
  results <- bind_rows(results_disease, results_trajectory) %>%
    dplyr::rename(
      p_val = PValue,
      p_val_adj = FDR,
      avg_logFC = logFC
    )
  
  # Extract normalized counts for visualization
  norm_counts <- cpm(y, log = TRUE)
  
  # For trajectory genes, create patterns data
  if (nrow(results_trajectory) > 0) {
    significant_trajectory_genes <- results %>%
      filter(analysis_type == "trajectory_effect", p_val_adj < 0.05) %>%
      pull(gene)
    
    if (length(significant_trajectory_genes) > 0) {
      # Extract expression for significant genes
      # Handle the case where we have only one gene
      if (length(significant_trajectory_genes) == 1) {
        sig_gene_expr <- matrix(norm_counts[significant_trajectory_genes, ], nrow = 1)
        rownames(sig_gene_expr) <- significant_trajectory_genes
        colnames(sig_gene_expr) <- colnames(norm_counts)
      } else {
        sig_gene_expr <- norm_counts[significant_trajectory_genes, ]
      }
      
      # Prepare for pattern analysis
      expr_patterns <- data.frame(
        gene = significant_trajectory_genes,
        cell_type = cell_type_name
      )
      
      # Calculate mean expression by stage
      for (stage in sort(unique(targets$`Unified LB Stage`))) {
        stage_samples <- targets$group_sample[targets$`Unified LB Stage` == stage]
        
        # Ensure we have valid samples for this stage
        if (length(stage_samples) > 0) {
          # Check which samples actually exist in our data
          valid_samples <- stage_samples[stage_samples %in% colnames(sig_gene_expr)]
          
          if (length(valid_samples) > 0) {
            # For a single gene, handle specially
            if (is.vector(sig_gene_expr) || length(dim(sig_gene_expr)) == 1 || nrow(sig_gene_expr) == 1) {
              # Extract values safely
              values <- as.numeric(sig_gene_expr[valid_samples])
              expr_patterns[[paste0("stage_", stage)]] <- mean(values, na.rm = TRUE)
            } else {
              # For multiple genes, use rowMeans
              expr_patterns[[paste0("stage_", stage)]] <- rowMeans(sig_gene_expr[, valid_samples, drop = FALSE], na.rm = TRUE)
            }
          } else {
            # No valid samples for this stage
            expr_patterns[[paste0("stage_", stage)]] <- NA
          }
        } else {
          # No samples for this stage
          expr_patterns[[paste0("stage_", stage)]] <- NA
        }
      }
      
      # Calculate trajectory direction and pattern
      expr_patterns <- expr_patterns %>%
        mutate(
          direction = case_when(
            is.na(stage_3) | is.na(stage_0) ~ "unknown",
            stage_3 > stage_0 ~ "up",
            stage_3 < stage_0 ~ "down",
            TRUE ~ "unchanged"
          )
        )
      
      # Add pattern classification
      stages <- grep("^stage_", colnames(expr_patterns), value = TRUE)
      stage_values <- as.numeric(gsub("stage_", "", stages))
      
      # Function to determine pattern
      classify_pattern <- function(gene_row) {
        values <- as.numeric(gene_row[stages])
        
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
        # Otherwise, complex pattern
        else {
          return("complex")
        }
      }
      
      expr_patterns$pattern <- apply(expr_patterns, 1, classify_pattern)
      
      return(list(
        de_results = results,
        trajectory_patterns = expr_patterns
      ))
    }
  }
  
  return(list(
    de_results = results,
    trajectory_patterns = NULL
  ))
}

# Function to run trajectory analysis across all cell types
run_trajectory_analysis <- function(pseudobulks, metadata) {
  # Process each cell type
  results_list <- lapply(names(pseudobulks), function(cell_type) {
    message("Processing cell type: ", cell_type)
    perform_trajectory_analysis(pseudobulks[[cell_type]], metadata, cell_type)
  })
  
  # Filter out NULL results
  results_list <- results_list[!sapply(results_list, is.null)]
  
  # Combine all DE results
  all_de_results <- bind_rows(lapply(results_list, function(x) x$de_results))
  
  # Combine all trajectory patterns
  all_patterns <- bind_rows(lapply(results_list, function(x) {
    if (!is.null(x$trajectory_patterns)) return(x$trajectory_patterns)
    return(NULL)
  }))
  
  # Save results
  saveRDS(all_de_results, "trajectory_de_results.rds")
  if (!is.null(all_patterns)) {
    saveRDS(all_patterns, "trajectory_patterns.rds")
  }
  
  # Generate summary visualizations
  generate_trajectory_visualizations(all_de_results, all_patterns, metadata)
  
  return(list(
    de_results = all_de_results,
    trajectory_patterns = all_patterns
  ))
}

# Function to generate visualizations
generate_trajectory_visualizations <- function(all_de_results, all_patterns, metadata) {
  # 1. Volcano plots for each cell type
  cell_types <- unique(all_de_results$cell_type)
  
  for (ct in cell_types) {
    # Trajectory effect
    trajectory_results <- all_de_results %>%
      filter(cell_type == ct, analysis_type == "trajectory_effect")
    
    if (nrow(trajectory_results) > 0) {
      p <- ggplot(trajectory_results, aes(x = avg_logFC, y = -log10(p_val))) +
        geom_point(aes(color = p_val_adj < 0.05), alpha = 0.7) +
        scale_color_manual(values = c("gray", "red")) +
        theme_minimal() +
        labs(
          title = paste("Trajectory Effect in", ct),
          x = "log2 Fold Change per Stage",
          y = "-log10(p-value)",
          color = "FDR < 0.05"
        )
      ggsave(paste0("volcano_trajectory_", gsub(" ", "_", ct), ".pdf"), p, width = 8, height = 6)
    }
  }
  
  # 2. Pattern heatmaps for top trajectory genes
  if (!is.null(all_patterns) && nrow(all_patterns) > 0) {
    # For each cell type with significant trajectory genes
    for (ct in unique(all_patterns$cell_type)) {
      ct_patterns <- all_patterns %>% filter(cell_type == ct)
      
      if (nrow(ct_patterns) > 0) {
        # Get top 50 genes or all if fewer
        top_genes <- all_de_results %>%
          filter(cell_type == ct, analysis_type == "trajectory_effect", p_val_adj < 0.05) %>%
          arrange(p_val) %>%
          slice_head(n = min(50, nrow(.))) %>%
          pull(gene)
        
        if (length(top_genes) > 0) {
          # Extract expression data for heatmap
          pattern_data <- ct_patterns %>%
            filter(gene %in% top_genes) %>%
            dplyr::select(starts_with("stage_")) %>%
            as.matrix()
          
          rownames(pattern_data) <- ct_patterns %>%
            filter(gene %in% top_genes) %>%
            pull(gene)
          
          # Create heatmap only if we have at least 2 genes (required for clustering)
          if (nrow(pattern_data) >= 2) {
            # Scale rows for better visualization
            pattern_data_scaled <- t(scale(t(pattern_data)))
            
            # Get pattern annotations
            gene_patterns <- ct_patterns %>%
              filter(gene %in% top_genes) %>%
              dplyr::select(gene, pattern, direction) %>%
              column_to_rownames("gene")
            
            # Define annotation colors
            pattern_colors <- list(
              pattern = c(
                monotonic_increase = "darkgreen",
                monotonic_decrease = "darkred",
                early_response = "blue", 
                late_response = "purple",
                complex = "gray",
                incomplete_data = "lightgray",
                insufficient_data = "lightgray"
              ),
              direction = c(
                up = "red",
                down = "blue",
                unchanged = "gray",
                unknown = "lightgray"
              )
            )
            
            # Create heatmap
            heatmap_file <- paste0("trajectory_heatmap_", gsub(" ", "_", ct), ".pdf")
            pdf(heatmap_file, width = 10, height = 12)
            pheatmap(
              pattern_data_scaled,
              annotation_row = gene_patterns,
              annotation_colors = pattern_colors,
              main = paste("Gene Expression Trajectory in", ct),
              cluster_cols = FALSE,
              cluster_rows = TRUE,
              show_rownames = TRUE,
              fontsize_row = 8
            )
            dev.off()
          } else if (nrow(pattern_data) == 1) {
            # For a single gene, create a simplified visualization
            gene_name <- rownames(pattern_data)
            stage_values <- as.numeric(pattern_data[1,])
            stages <- colnames(pattern_data)
            
            # Create a simple line plot for this single gene
            single_gene_data <- data.frame(
              Stage = stages,
              Expression = stage_values
            )
            
            p <- ggplot(single_gene_data, aes(x = Stage, y = Expression, group = 1)) +
              geom_line() +
              geom_point() +
              theme_minimal() +
              labs(
                title = paste("Expression Trajectory for", gene_name, "in", ct),
                x = "Stage",
                y = "Scaled Expression"
              )
            
            single_gene_file <- paste0("trajectory_single_gene_", gsub(" ", "_", ct), "_", gsub(" ", "_", gene_name), ".pdf")
            ggsave(single_gene_file, p, width = 8, height = 6)
          }
        }
      }
    }
    
    # 3. Summary of pattern distribution across cell types
    pattern_summary <- all_patterns %>%
      group_by(cell_type, pattern) %>%
      dplyr::summarise(count = n(), .groups = "drop") %>%
      complete(cell_type, pattern, fill = list(count = 0))
    
    p <- ggplot(pattern_summary, aes(x = cell_type, y = count, fill = pattern)) +
      geom_bar(stat = "identity", position = "stack") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(
        title = "Distribution of Trajectory Patterns Across Cell Types",
        x = "Cell Type",
        y = "Number of Genes",
        fill = "Pattern"
      )
    ggsave("trajectory_pattern_summary.pdf", p, width = 10, height = 6)
  }
}

# Example usage
# Load pseudobulks and metadata from your existing script
pseudobulks <- readRDS("pseudobulks.rds")
metadata <- readRDS("metadata.rds")  # Ensure this has BannerID and "Unified LB Stage" columns

# Run trajectory analysis
results <- run_trajectory_analysis(pseudobulks, metadata)
