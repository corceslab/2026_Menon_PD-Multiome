# Script to calculate DEGs and cell types with significant number of DEGs based on permutation 
# Updated Jan 2026

# Load necessary libraries 
library(data.table)
library(future.apply)
library(pbapply)
library(tidyverse)

# Set up parallel processing
plan(multisession, workers = parallel::detectCores() - 32)

# Use list.dirs with recursive=FALSE if you only need the immediate subdirectories
tasks <- list.dirs("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/covariate_permutation_results/", recursive = FALSE)

# Initialize empty data.table
total <- data.table()

# Process each directory in parallel
results_list <- future_lapply(tasks, function(dir_path) {
  # Get all RDS files in this directory
  perm_files <- list.files(path = dir_path, pattern = "\\.rds$", full.names = TRUE)
  
  # Process each file in the directory
  dir_results <- rbindlist(
    lapply(perm_files, function(file_path) {
      # Extract a unique identifier for this permutation
      perm_id <- basename(file_path)
      
      # Load the RDS file
      res <- readRDS(file_path)
      
      # Extract only the needed columns
      resp <- res$results[, c("p_val_adj", "gene", "cell_type")]
      
      # Rename the p-value column with a unique identifier
      setnames(resp, "p_val_adj", paste0("perm_p_", perm_id))
      
      return(resp)
    }),
    fill = TRUE  # Handle the case where columns might differ
  )
  
  return(dir_results)
})

# Combine all results using a more efficient approach
# First merge by gene and cell_type to ensure they're unique
if (length(results_list) > 0) {
  # Extract the first result to start
  total <- results_list[[1]]
  
  # Merge the rest if there are more
  if (length(results_list) > 1) {
    for (i in 2:length(results_list)) {
      total <- merge(total, results_list[[i]], by = c("gene", "cell_type"), all = TRUE)
    }
  }
}

# Save the result
saveRDS(total, "combined_permutation_results.rds")

analyze_adjusted_pvalues <- function(perm_df, alpha = 0.05, observed_df = NULL) {
  # Get column names (excluding 'gene' and 'cell_type' if they exist)
  all_cols <- colnames(perm_df)
  metadata_cols <- c("gene", "cell_type", "celltype")
  metadata_cols <- metadata_cols[metadata_cols %in% all_cols]
  perm_cols <- setdiff(all_cols, metadata_cols)
  
  # Standardize cell type column name if needed
  if ("celltype" %in% metadata_cols && !("cell_type" %in% metadata_cols)) {
    perm_df <- perm_df %>% rename(cell_type = celltype)
    metadata_cols[metadata_cols == "celltype"] <- "cell_type"
  }
  
  # Function to count significant adjusted p-values
  count_significant <- function(df, cols, by_cell_type = FALSE) {
    if (by_cell_type && "cell_type" %in% colnames(df)) {
      all_cell_types <- df %>% distinct(cell_type)
      
      result <- df %>%
        group_by(cell_type) %>%
        dplyr::summarize(across(all_of(cols), ~sum(. < alpha, na.rm = TRUE)), .groups = "drop") %>%
        right_join(all_cell_types, by = "cell_type") %>%
        replace(is.na(.), 0)  # Fill in NA (i.e., 0 sig genes) with 0
      
    } else {
      result <- df %>%
        dplyr::summarize(across(all_of(cols), ~sum(. < alpha, na.rm = TRUE)))
    }
    
    return(result)
  }
  
  # Count significant p-values across all permutations
  perm_sig_counts <- count_significant(perm_df, perm_cols)
  
  # Reshape to long format for analysis
  perm_sig_long <- perm_sig_counts %>%
    pivot_longer(cols = everything(), 
                 names_to = "permutation", 
                 values_to = "sig_count")
  
  # Overall summary statistics
  overall_summary <- perm_sig_long %>%
    dplyr::summarize(
      mean_sig = mean(sig_count, na.rm = TRUE),
      median_sig = median(sig_count, na.rm = TRUE),
      sd_sig = sd(sig_count, na.rm = TRUE),
      min_sig = min(sig_count, na.rm = TRUE),
      max_sig = max(sig_count, na.rm = TRUE),
      q25 = quantile(sig_count, 0.25, na.rm = TRUE),
      q75 = quantile(sig_count, 0.75, na.rm = TRUE)
    )
  
  results <- list(
    permutation_counts = perm_sig_long,
    overall_summary = overall_summary
  )
  
  # If cell_type exists, do cell-type specific analysis
  if ("cell_type" %in% metadata_cols) {
    cell_counts <- count_significant(perm_df, perm_cols, by_cell_type = TRUE)
    
    # Reshape to long format
    cell_counts_long <- cell_counts %>%
      pivot_longer(cols = -cell_type, 
                   names_to = "permutation", 
                   values_to = "sig_count")
    
    # Summary by cell type
    cell_summary <- cell_counts_long %>%
      group_by(cell_type) %>%
      dplyr::summarize(
        mean_sig = mean(sig_count, na.rm = TRUE),
        median_sig = median(sig_count, na.rm = TRUE),
        sd_sig = sd(sig_count, na.rm = TRUE),
        min_sig = min(sig_count, na.rm = TRUE),
        max_sig = max(sig_count, na.rm = TRUE),
        q25 = quantile(sig_count, 0.25, na.rm = TRUE),
        q75 = quantile(sig_count, 0.75, na.rm = TRUE)
      )
    
    results$cell_type_counts <- cell_counts_long
    results$cell_type_summary <- cell_summary
  }
  
  # If observed results are provided in the specific format you shared
  if (!is.null(observed_df) && "nSigGenes" %in% colnames(observed_df)) {
    # Handle observed data in the format you provided
    # Match celltype/cell_type column names
    if ("celltype" %in% colnames(observed_df) && !"cell_type" %in% colnames(observed_df)) {
      observed_df <- observed_df %>% rename(cell_type = celltype)
    }
    
    # Get total observed count
    observed_total <- sum(observed_df$nSigGenes)
    
    # Calculate ONE-SIDED empirical p-value
    # (proportion of permutations with as many or more significant genes)
    empirical_pval <- mean(perm_sig_long$sig_count >= observed_total, na.rm = TRUE)
    
    results$observed_total <- observed_total
    results$empirical_pval <- empirical_pval
    
    # Cell-type specific empirical p-values if applicable
    if ("cell_type" %in% metadata_cols && "cell_type" %in% colnames(observed_df)) {
      # Calculate ONE-SIDED empirical p-values by cell type
      cell_empirical_pvals <- results$cell_type_counts %>%
        inner_join(observed_df, by = "cell_type") %>%
        group_by(cell_type) %>%
        dplyr::summarize(
          observed = dplyr::first(nSigGenes),
          # ONE-SIDED p-value - only care about excess significance
          empirical_pval = mean(sig_count >= observed, na.rm = TRUE),
          mean_perm = mean(sig_count, na.rm = TRUE),
          sd_perm = sd(sig_count, na.rm = TRUE),
          # Calculate z-score of observed vs permutation distribution
          z_score = (observed - mean_perm) / sd_perm,
          # Add fold enrichment
          fold_enrichment = observed / mean_perm
        )
      
      results$cell_type_observed <- observed_df
      results$cell_type_empirical_pvals <- cell_empirical_pvals
    }
  }
  
  return(results)
}

plot_celltype_significance <- function(cell_empirical_pvals, 
                                       significance_threshold = 0.05,
                                       sort_by = "fold_enrichment",
                                       decreasing = TRUE) {
  # Make a copy of the data to avoid modifying the original
  plot_data <- cell_empirical_pvals
  
  # Convert to data frame if not already
  if (!is.data.frame(plot_data)) {
    plot_data <- as.data.frame(plot_data)
  }
  
  # Handle missing columns
  if (!"empirical_pval" %in% colnames(plot_data)) {
    warning("empirical_pval column missing, cannot highlight significant results")
    plot_data$empirical_pval <- 1  # Default to non-significant
  }
  
  if (!sort_by %in% colnames(plot_data)) {
    warning(paste("Column", sort_by, "not found for sorting. Using cell_type instead."))
    sort_by <- "cell_type"
    decreasing <- FALSE
  }
  
  # Add significance column for coloring
  plot_data$significant <- ifelse(plot_data$empirical_pval <= significance_threshold, 
                                  "Significant", "Not Significant")
  
  # Manual sorting without using desc()
  plot_data <- plot_data[order(plot_data[[sort_by]], decreasing = decreasing), ]
  
  # Convert cell_type to factor to preserve order in plot
  plot_data$cell_type <- factor(plot_data$cell_type, levels = plot_data$cell_type)
  
  # Determine which values to display
  if ("fold_enrichment" %in% colnames(plot_data)) {
    y_col <- "fold_enrichment"
    y_lab <- "Fold Enrichment"
    title <- "Cell Type Significance - Fold Enrichment"
  } else if ("z_score" %in% colnames(plot_data)) {
    y_col <- "z_score"
    y_lab <- "Z-Score"
    title <- "Cell Type Significance - Z-Score"
  } else {
    y_col <- "observed"
    y_lab <- "Observed Significant Genes"
    title <- "Cell Type Significance - Observed Count"
  }
  
  # Format p-values for labels
  plot_data$p_label <- sapply(plot_data$empirical_pval, function(p) {
    if (p < 0.001) return("p<0.001")
    if (p < 0.01) return("p<0.01") 
    if (p < 0.05) return("p<0.05")
    return("")  # Don't show non-significant p-values
  })
  
  # Create the plot
  library(ggplot2)
  
  p <- ggplot(plot_data, aes_string(x = "cell_type", y = y_col, fill = "significant")) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = c("Significant" = "red", "Not Significant" = "darkgray")) +
    labs(title = title,
         y = y_lab,
         x = "Cell Type") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      legend.position = "top"
    )
  
  # Add p-value labels for significant results
  #significant_data <- subset(plot_data, significant == "Significant")
  #if (nrow(significant_data) > 0) {
  #    p <- p + geom_text(
  #        data = significant_data,
  #        aes(label = p_label),
  #        vjust = -0.5,
  #        size = 3
  #    )
  #}
  
  return(p)
}

# Alternative visualization with bubble plot
plot_celltype_bubble <- function(cell_pvals, threshold = 0.05) {
  # Add significance indicators
  plot_data <- cell_pvals %>%
    mutate(
      significant = empirical_pval <= threshold,
      # Add -log10(p-value) for visualization
      neg_log10_p = -log10(empirical_pval)
    ) %>%
    # Replace infinite -log10 values (p=0) with a large value
    mutate(neg_log10_p = ifelse(is.infinite(neg_log10_p), max(30, max(neg_log10_p[is.finite(neg_log10_p)]) * 1.2), neg_log10_p))
  
  # Create the bubble plot
  p <- ggplot(plot_data, aes(x = fold_enrichment, y = neg_log10_p)) +
    geom_point(aes(size = observed, color = significant), alpha = 0.7) +
    geom_text_repel(aes(label = cell_type), size = 3, max.overlaps = 15) +
    geom_hline(yintercept = -log10(threshold), linetype = "dashed", color = "darkgray") +
    geom_vline(xintercept = 1, linetype = "dashed", color = "darkgray") +
    scale_color_manual(values = c("TRUE" = "darkred", "FALSE" = "steelblue"),
                       labels = c("TRUE" = "Significant", "FALSE" = "Not Significant")) +
    scale_size_continuous(range = c(2, 15)) +
    theme_minimal() +
    theme(legend.title = element_blank()) +
    labs(
      title = "Cell Type Enrichment Analysis",
      subtitle = paste("One-sided test, significance threshold:", threshold),
      x = "Fold Enrichment (Observed/Expected)",
      y = "-log10(Empirical p-value)",
      size = "Number of Significant Genes"
    )
  
  return(p)
}



total1 <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/covariate_permutation_results/perm_df.rds")
total1 <- total
colnames(total1) <- gsub("perm_p_permutation_", "", colnames(total1))
colnames(total1) <- gsub(".rds", "", colnames(total1))


total1 <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/covariate_permutation_results/perm_df.rds")
de_results_with_covariates <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/pc_de_results/de_results_with_covariates.rds")
sig <- de_results_with_covariates[de_results_with_covariates$p_val_adj < 0.05,]
observed_df <- data.frame(table(sig$cell_type))
colnames(observed_df) <- c("cell_type", "nSigGenes")
results <- analyze_adjusted_pvalues(total1, observed_df = observed_df)
p2 <- plot_celltype_significance(results$cell_type_empirical_pvals) + themeCorcesPubs()
ggsave(p2, )
p3 <- plot_celltype_bubble(results$cell_type_empirical_pvals) + themeCorcesPubs()


threshold <- 0.05
plot_data <- results$cell_type_empirical_pvals %>%
  mutate(
    significant = empirical_pval <= threshold,
    # Add -log10(p-value) for visualization
    neg_log10_p = -log10(empirical_pval)
  ) %>%
  # Replace infinite -log10 values (p=0) with a large value
  mutate(neg_log10_p = ifelse(is.infinite(neg_log10_p),
                              max(30, max(neg_log10_p[is.finite(neg_log10_p)]) * 1.2),
                              neg_log10_p)) %>%
  # Order by number of observed DEGs
  arrange(dplyr::desc(observed))

# First plot the non-significant points in gray
p <- ggplot(plot_data, aes(x = observed, y = reorder(cell_type, observed))) +
  # Layer 1: Gray points for non-significant results
  geom_point(data = subset(plot_data, !significant), 
             aes(size = fold_enrichment), color = "gray80") +
  # Layer 2: Colored points using horizon palette for significant results
  geom_point(data = subset(plot_data, significant), 
             aes(size = fold_enrichment, color = neg_log10_p)) +
  # Using the horizon palette from your helper functions
  scale_color_gradientn(colors = rev(std_palettes$horizon), name = "-log10(p-value)", ) +
  scale_size_continuous(range = c(2, 12), name = "Fold Enrichment") +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position = "right"
  ) +
  labs(
    title = "Cell Type DEG Analysis",
    subtitle = paste("Size = Fold Enrichment, Color = Significant p-values (p < 0.05)"),
    x = "Number of DEGs",
    y = NULL
  )
p <- p + coord_flip() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) + themeCorcesPubs()

ggsave("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure2/Cell_Type_DEG_permutation.pdf", p, width = 10)


degs <- de_results_with_covariates
significant_genes <- subset(degs, p_val_adj < 0.05)
top_genes_list <- list()
unique_cell_types <- unique(significant_genes$cell_type)

# For each cell type, find the top 2 genes with highest absolute logFC
for (ct in unique_cell_types) {
  # Get genes for this cell type
  ct_genes <- subset(significant_genes, cell_type == ct)
  
  # Sort by absolute logFC
  ct_genes <- ct_genes[order(abs(ct_genes$avg_logFC), decreasing = TRUE), ]
  
  # Take top 2 genes
  if (nrow(ct_genes) >= 2) {
    top_genes_list[[ct]] <- ct_genes[1:2, ]
  } else if (nrow(ct_genes) == 1) {
    top_genes_list[[ct]] <- ct_genes
  }
}
top_genes <- do.call(rbind, top_genes_list)
top_genes <- top_genes[, c("cell_type", "gene", "avg_logFC")]


unique_top_genes <- unique(top_genes$gene)
logfc_matrix_all <- matrix(NA, 
                           nrow = length(unique_top_genes), 
                           ncol = length(unique(degs$cell_type)))
rownames(logfc_matrix_all) <- unique_top_genes
colnames(logfc_matrix_all) <- unique(degs$cell_type)

# Fill the matrix with ALL logFC values
all_values <- subset(degs, gene %in% unique_top_genes, select=c("gene", "cell_type", "avg_logFC"))
for (i in 1:nrow(all_values)) {
  gene <- all_values$gene[i]
  cell <- all_values$cell_type[i]
  logfc <- all_values$avg_logFC[i]
  
  logfc_matrix_all[gene, cell] <- logfc
}

# Create a matrix for significance
sig_matrix <- matrix(FALSE, 
                     nrow = length(unique_top_genes), 
                     ncol = length(unique(degs$cell_type)))
rownames(sig_matrix) <- unique_top_genes
colnames(sig_matrix) <- unique(degs$cell_type)

# Fill with significance values
sig_values <- subset(degs, gene %in% unique_top_genes, select=c("gene", "cell_type", "p_val_adj"))
for (i in 1:nrow(sig_values)) {
  sig_matrix[sig_values$gene[i], sig_values$cell_type[i]] <- sig_values$p_val_adj[i] < 0.05
}

# Create the heatmap
max_abs <- max(abs(logfc_matrix_all), na.rm = TRUE)
col_fun <- colorRamp2(
  c(-max_abs, 0, max_abs),
  c("navy", "white", "firebrick3")
)

# Add cell borders based on significance
ht <- Heatmap(
  logfc_matrix_all,
  name = "logFC",
  col = col_fun,
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (sig_matrix[i, j]) {
      grid.rect(x, y, width, height, gp = gpar(col = "black", lwd = 1, fill = NA))
    }
  },
  cluster_rows = FALSE,
  cluster_columns = FALSE
)
pdf("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure2/Cell_Type_DEG_topGenes_heatmap_LFC_notclustered.pdf", width = 10, height = 10)
draw(ht)
dev.off()


pc_covariate_correlations <- read_csv("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/pc_de_results/pc_covariate_correlations.csv")
pval_threshold <- 0.05

sig_correlations <- pc_covariate_correlations %>%
  filter(p_value <= pval_threshold) %>%
  mutate(
    PC_cell = paste0(cell_type, "_", PC),
    abs_cor = abs(correlation)
  )
summary_plot_file <- file.path("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure2/", "significant_pc_covariate_summary.pdf")
pdf(summary_plot_file, width = 14, height = 10)
p <- ggplot(sig_correlations, 
              aes(x = covariate, y = PC_cell, fill = correlation)) +
    geom_tile() +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      title = "Significant PC-Covariate Correlations Across Cell Types",
      x = "Covariate",
      y = "Cell Type - Principal Component",
      fill = "Correlation"
    ) + themeCorcesPubs()
print(p)
dev.off()




library(ggplot2)
library(dplyr)
library(scales)
library(tidyr)

# Step 1: Create facet labels with p-value and number of significant genes
all_cell_types <- unique(results$cell_type_counts$cell_type)

facet_labels <- tibble(cell_type = all_cell_types) %>%
  left_join(
    results$cell_type_empirical_pvals %>%
      select(cell_type, empirical_pval),
    by = "cell_type"
  ) %>%
  left_join(
    results$cell_type_observed %>%
      select(cell_type, nSigGenes),
    by = "cell_type"
  ) %>%
  mutate(
    label_text = paste0(
      "(p=", ifelse(is.na(empirical_pval), "NA", signif(empirical_pval, 2)),
      ", n=", ifelse(is.na(nSigGenes), 0, nSigGenes), ")"
    ),
    cell_label = paste0(cell_type, "\n", label_text)
  ) %>%
  select(cell_type, cell_label)

# Step 2: Join facet labels and observed counts to permutation results
plot_df <- results$cell_type_counts %>%
  mutate(sig_count = as.numeric(sig_count)) %>%
  left_join(
    results$cell_type_observed %>% rename(observed = nSigGenes),
    by = "cell_type"
  ) %>%
  left_join(facet_labels, by = "cell_type") %>%
  mutate(cell_label = factor(cell_label, levels = unique(facet_labels$cell_label)))

# Step 3: Plot
p1 <- ggplot() +
  geom_density(
    data = plot_df,
    aes(x = sig_count),
    fill = "lightgray",
    alpha = 0.7,
    adjust = 1.2,
    color = "black"
  ) +
  geom_vline(
    data = plot_df,
    aes(xintercept = observed),
    color = "red",
    linetype = "dashed"
  ) +
  scale_x_continuous(
    trans = "log10",
    breaks = trans_breaks("log10", function(x) 10^x),
    labels = trans_format("log10", math_format(10^.x))
  ) +
  facet_wrap(~ cell_label, scales = "free_y") +
  labs(
    title = "Permutation Distributions per Cell Type",
    subtitle = "Red dashed marks observed number of significant DEs",
    x = expression(log[10](sig_count + 1)),
    y = "Density"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    strip.text = element_text(size = 7),
    legend.position = "none"
  )
p1 <- p1 + themeCorcesPubs()
summary_plot_file <- file.path("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure2/", "permutation_de_summary.pdf")
pdf(summary_plot_file, width = 14, height = 10)
print(p1)
dev.off()



## Pathway Enrichment
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(tidyr)
library(enrichplot)

# Clean gene names and keep required columns
de_clean <- de_results_with_covariates %>%
  mutate(gene = gsub("\\.\\.\\..*$", "", gene)) %>%
  dplyr::select(gene, cell_type, avg_logFC, p_val_adj)

# Background gene list (for all tests)
bg_genes <- unique(de_clean$gene)
bg_entrez <- bitr(bg_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# Initialize results list
go_results_list <- list()

# Loop through each cell type
for (ct in unique(de_clean$cell_type)) {
  message("Running GO enrichment for cell type: ", ct)
  
  # Subset to this cell type and filter for significant genes
  ct_genes <- de_clean %>%
    filter(cell_type == ct, p_val_adj < 0.05) %>%
    distinct(gene)
  
  if (nrow(ct_genes) < 10) {
    message(" - Skipping ", ct, " (fewer than 10 significant genes)")
    next
  }
  
  # Convert to Entrez
  gene_df <- bitr(ct_genes$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  
  if (nrow(gene_df) < 10) {
    message(" - Skipping ", ct, " (fewer than 10 mapped Entrez genes)")
    next
  }
  
  # GO enrichment (Biological Process)
  ego <- enrichGO(
    gene = gene_df$ENTREZID,
    universe = bg_entrez$ENTREZID,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = TRUE
  )
  
  # Store result with cell type
  if (!is.null(ego) && nrow(ego) > 0) {
    ego_df <- as.data.frame(ego)
    ego_df$cell_type <- ct
    go_results_list[[ct]] <- ego_df
  } else {
    message(" - No enriched terms found for ", ct)
  }
}

# Combine all results into one dataframe
go_all <- bind_rows(go_results_list)

# Save results
write.csv(go_all, "GO_enrichment_by_cell_type.csv", row.names = FALSE)

# Load required libraries
library(dplyr)
library(ggplot2)
library(forcats)
library(scales)
library(stringr)

# Create output directory
dir.create("go_dotplots_manual_ggplot", showWarnings = FALSE)

# Step 1: Combine all enrichments into a single dataframe
all_go_df <- bind_rows(
  lapply(go_results_list, as.data.frame),
  .id = "cell_type"
)

# Step 2: Convert GeneRatio from "2/12" to numeric (e.g., 0.167)
all_go_df <- all_go_df %>%
  filter(!is.na(p.adjust) & p.adjust > 0) %>%
  mutate(
    GeneRatio = sapply(GeneRatio, function(x) eval(parse(text = x))),
    neg_log10_padj = -log10(p.adjust),
    Description = as.character(Description)
  )

# Step 3: Determine global scales
color_range <- c(0, max(all_go_df$neg_log10_padj, na.rm = TRUE))
size_range <- range(all_go_df$Count, na.rm = TRUE)
size_breaks <- pretty(size_range, n = 5)  # More size levels in the legend

# Step 4: Generate and save dotplots for each cell type
for (ct in unique(all_go_df$cell_type)) {
  df <- all_go_df %>% filter(cell_type == ct)
  
  if (nrow(df) == 0) next
  
  # Select top 20 most significant GO terms
  df_top <- df %>%
    arrange(p.adjust) %>%
    head(20) %>%
    mutate(
      GeneRatio = sapply(GeneRatio, function(x) x),  # ensure numeric
      Description = fct_reorder(Description, GeneRatio)
    )
  
  # Plot using ggplot2
  g <- ggplot(df_top, aes(x = GeneRatio, y = Description)) +
    geom_point(aes(size = Count, color = neg_log10_padj)) +
    scale_color_gradientn(colors = rev(std_palettes$horizon), name = "-log10(p-value)",  limits = c(1.27, 2.7)) + 
    scale_size(
      name = "Gene Count",
      range = c(2, 8),
      limits = size_range,
      breaks = size_breaks  # Show more legend ticks
    ) +
    scale_x_continuous(
      breaks = seq(0, 1, 0.05),
      labels = number_format(accuracy = 0.01),
      limits = c(0, NA),
      expand = expansion(mult = c(0.05, 0.05))
    ) +
    scale_y_discrete(labels = function(x) str_wrap(x, width = 40)) +
    labs(
      title = paste("GO Enrichment:", ct),
      x = "Gene Ratio",
      y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 8)
    )
  
  # Save the plot
  ggsave(
    filename = paste0("go_dotplots_manual_ggplot/", ct, "_dotplot.pdf"),
    plot = g,
    width = 8,
    height = 6
  )
}


library(dplyr)
library(ggplot2)
library(forcats)
library(stringr)

# Step 1: Filter for only Dopaminergic and Excitatory cell types
subset_celltypes <- c("Dopaminergic", "Excitatory")

go_subset <- go_all %>%
  filter(cell_type %in% subset_celltypes)

# Step 2: Keep GO terms that appear in at least 2 of the selected cell types
shared_terms <- go_subset %>%
  group_by(Description) %>%
  filter(n_distinct(cell_type) >= 1) %>%
  ungroup()

# Step 3: Prepare plotting data
plot_df <- shared_terms %>%
  mutate(
    neg_log10_padj = -log10(p.adjust),
    Description = str_wrap(Description, width = 50)  # Wrap long GO terms
  )

# Optional: keep top N most significant shared terms
top_terms <- plot_df %>%
  group_by(Description) %>%
  dplyr::summarize(min_padj = min(p.adjust)) %>%
  arrange(min_padj) %>%
  slice_head(n = 30) %>%
  pull(Description)

plot_df <- plot_df %>%
  filter(Description %in% top_terms)

# Step 4: Plot
p2 <- ggplot(plot_df, aes(x = cell_type, y = fct_reorder(Description, -neg_log10_padj))) +
  geom_point(aes(size = Count, color = neg_log10_padj)) +
  scale_color_gradientn(colors = rev(std_palettes$horizon), name = "-log10(p-value)",  limits = c(1.27, 2.7)) + 
  scale_size(name = "Gene Count", range = c(2, 8)) +
  labs(
    x = "Cell Type",
    y = "GO Term",
    title = "Shared GO Terms in Dopaminergic and Excitatory Neurons"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p2 <- p2 + themeCorcesPubs()

pdf("GO_Enrichment_Dopaminergic_Excitatory.pdf")
p
dev.off()


## Covariate heatmap
library(tidyverse)
library(pheatmap)

binary_df <- de_results_with_covariates %>%
  select(cell_type, covariates_included) %>%
  mutate(covariates_included = strsplit(as.character(covariates_included), ",\\s*")) %>%
  unnest(covariates_included) %>%
  distinct() %>%
  mutate(value = 1)

heatmat <- binary_df %>%
  pivot_wider(names_from = cell_type, values_from = value, values_fill = 0) %>%
  column_to_rownames("covariates_included") %>%
  as.matrix()

desired_order <- c(
  "Capillary", "Fibroblast", "Pericyte", "PV-Macrophage", "T-cell",
  "Golgi", "PVALB", "SMC", "OPC", "Microglia", "VIP", "Purkinje",
  "GABA-Put", "Dopaminergic", "Chandelier", "MLI", "Ependymal", "LAMP5",
  "SST", "Bergmann-Glia", "PV-Fibroblast", "DRD1-DRD2-MSNs", "RORB-Neuron",
  "Granule", "Astrocyte", "Excitatory", "DRD2-MSNs", "DRD1-MSNs", "Oligo"
)

# Check if all desired columns exist and reorder
missing <- setdiff(desired_order, colnames(heatmat))
if (length(missing) > 0) warning("Missing cell types: ", paste(missing, collapse = ", "))
heatmat <- heatmat[, desired_order, drop = FALSE]

p <- pheatmap(heatmat,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         color = c("white", "steelblue"),
         legend = FALSE,
         cellwidth = 15,
         cellheight = 15,
         border_color = "grey90",
         fontsize_col = 8)
pdf("Covariate_Heatmap.pdf")
p
dev.off()



