# Script to plot model performance metrics
# Updated Jan 2026

# Load required libraries
## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

library(jsonlite)  # For JSON processing
library(dplyr)     # For data manipulation
library(tidyr)     # For data reshaping
library(ggplot2)   # For plotting
library(ggrepel)   # For non-overlapping text labels

setwd(PDM_FIG_DIR)
# Define base directory
base_dir <- paste0(PDM_FINAL, "/Models/")

# Cell types from your data
cell_types <- c(
  "Astrocyte", "Bergmann-Glia", "Capillary", "Chandelier", "Dopaminergic", 
  "DRD1-DRD2-MSNs", "DRD1-MSNs", "DRD2-MSNs", "Excitatory", "Fibroblast", 
  "GABA-Put", "GABA-SN", "Golgi", "Granule", "LAMP5", "Microglia", "MLI", 
  "Oligo", "OPC", "Pericyte", "PV-Fibroblast", "PV-Macrophage", "PVALB", 
  "RORB-Neuron","SST", "T-cell", "VIP"
)

# Special case cell types with different file pattern
special_cases <- c("Excitatory", "PVALB")

# Function to check if a file exists
file_exists <- function(path) {
  return(file.exists(path))
}

# Function to get file path based on cell type and fold
get_file_path <- function(cell, fold) {
  if (cell %in% special_cases) {
    return(paste0(base_dir, cell, "/chrombpnet_model_fold", fold, "/evaluation/", cell, "_2_chrombpnet_metrics.json"))
  } else {
    return(paste0(base_dir, cell, "/chrombpnet_model_fold", fold, "/evaluation/", cell, "_chrombpnet_metrics.json"))
  }
}

# Function to extract pearsonr from JSON file
extract_pearsonr <- function(file_path) {
  tryCatch({
    metrics <- fromJSON(file_path)
    return(c(metrics$counts_metrics$peaks$pearsonr, metrics$profile_metrics$peaks$median_norm_jsd))
  }, error = function(e) {
    warning(paste("Error processing", file_path, ":", e$message))
    return(NA)
  })
}

# Initialize result dataframe
results <- data.frame(
  cell_type = character(),
  fold = integer(),
  pearsonr = numeric(),
  stringsAsFactors = FALSE
)

# Collect metrics for each cell type and fold
for (cell in cell_types) {
  for (fold in 0:4) {
    file_path <- get_file_path(cell, fold)
    
    if (file_exists(file_path)) {
      df <- extract_pearsonr(file_path)
      
      if (!is.na(df)) {
        results <- rbind(results, data.frame(
          cell_type = cell,
          fold = fold,
          pearsonr = df[1],
          jsd = df[2],
          stringsAsFactors = FALSE
        ))
      }
    } else {
      cat("File not found:", file_path, "\n")
    }
  }
}

# Print raw results to check data
print("Raw results data (first few rows):")
print(head(results))

# Calculate average pearsonr for each cell type - using a more direct approach
summary_results <- data.frame()
for (cell in unique(results$cell_type)) {
  cell_data <- results[results$cell_type == cell, ]
  avg <- mean(cell_data$pearsonr, na.rm = TRUE)
  avg_j <- mean(cell_data$jsd, na.rm = TRUE)
  count <- nrow(cell_data)
  summary_results <- rbind(summary_results, 
                           data.frame(cell_type = cell, 
                                      avg_pearsonr = avg,
                                      avg_jsd = avg_j,
                                      num_folds = count))
}
# Sort by average pearsonr in descending order
summary_results <- summary_results[order(summary_results$avg_pearsonr, decreasing = TRUE), ]

# Print summary to verify calculations
print("Summary results (all rows):")
print(summary_results)

# Create custom color mapping for cell types
cell_color_map <- c(
  "Astrocyte" = "#C10505",
  "Bergmann-Glia" = "#75F6FC",
  "Capillary" = "#FFE600",
  "Chandelier" = "#E2BF96",
  "Dopaminergic" = "#FF6161",
  "Ependymal" = "#B6E0AA",
  "Excitatory" = "#F7752D",
  "Fibroblast" = "#9A3BFF",
  "GABA-Put" = "#6B0000",
  "GABA-SN" = "#FFBD52",
  "Granule" = "#00858C",
  "LAMP5" = "#8E0496",
  "Microglia" = "#2CA0FF",
  "RORB-Neuron" = "#017C0A",
  "Oligo" = "#620FA3",
  "OPC" = "#E84AA5",
  "Purkinje" = "#A089E8",
  "Pericyte" = "#B2B2B2",
  "PV-Fibroblast" = "#99B9FF",
  "PVALB" = "#0E76CC",
  "PV-Macrophage" = "#262C6B", 
  "SMC" = "#60BA64",
  "SST" = "#BC5122",
  "DRD1-MSNs" = "#20C4AC",
  "DRD2-MSNs" = "#FBD4FF",
  "T-cell" = "#686868",
  "Golgi" = "#FFB0B8",
  "VIP" = "#F288EF",
  "MLI" = "#00D27F",
  "DRD1-DRD2-MSNs" = "#B5179E"
)

# Create horizontal bar plot of average pearsonr values
p1 <- ggplot(summary_results, aes(x = reorder(cell_type, avg_pearsonr), y = avg_pearsonr, fill = cell_type)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = cell_color_map) +
  coord_flip() +
  labs(title = "Average Pearson Correlation by Cell Type",
       x = "Cell Type",
       y = "Average Pearson Correlation",
       fill = "Cell Type") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "none") + themeCorcesPubs()

# Display the plot
pdf("Figure4/Avg_Pearson_Models.pdf")
print(p1)
dev.off()

# Cell count data
count_data <- data.frame(
  cell_type = c("Astrocyte", "Bergmann-Glia", "Capillary", "Chandelier", "Dopaminergic", 
                "DRD1-DRD2-MSNs", "DRD1-MSNs", "DRD2-MSNs", "Excitatory", "Fibroblast", 
                "GABA-Put", "GABA-SN", "Golgi", "Granule", "LAMP5", "Microglia", "MLI", 
                "Oligo", "OPC", "Pericyte", "PV-Fibroblast", "PV-Macrophage", "PVALB", 
                "RORB-Neuron", "SST", "T-cell", "VIP"),
  count = c(79032, 2803, 2188, 826, 4158, 1834, 11966, 14691, 69807, 602, 
            5953, 574, 1674, 184360, 2703, 52328, 1740, 402624, 15672, 628, 
            1257, 2649, 6828, 10311, 7492, 666, 6516)
)

# Join the count data with model performance
combined_data <- merge(summary_results, count_data, by = "cell_type", all.x = TRUE)

# Print combined data to verify the join worked correctly
print("Combined data (first few rows):")
print(head(combined_data))

# Create scatter plot of count vs. performance
p2 <- ggplot(combined_data, aes(x = count, y = avg_pearsonr, color = cell_type, label = cell_type, size = avg_jsd)) +
  geom_point() +
  scale_color_manual(values = cell_color_map) +
  scale_x_log10() +
  labs(title = "Cell Type Count vs. Model Performance",
       x = "Count (log scale)",
       y = "Average Pearson Correlation - counts",
       color = "Cell Type", 
       size = "Average norm. JSD - profile") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_text_repel(size = 3, max.overlaps = 15) + themeCorcesPubs()

# Display the plot
pdf("Figure4/Avg_Pearson_Models_CellCounts.pdf")
print(p2)
dev.off()

# Save results to CSV
write.csv(results, "chrombpnet_model_metrics.csv", row.names = FALSE)
write.csv(summary_results, "chrombpnet_model_summary.csv", row.names = FALSE)


## Cell type specific peak performance plotting
spc_pearsonr <- c()
cell_types <- combined_data$cell_type
for(i in cell_types){
  print(i)
  file <- paste0(PDM_MODEL_TRAINING, "/chrombpnet_specific_eval/", i, "_specific_eval_metrics.json")
  metrics <- fromJSON(file)
  pearsonr_specific <- c(metrics$counts_metrics$peaks$pearsonr)
  spc_pearsonr <- c(spc_pearsonr, pearsonr_specific)
}
combined_data$spc_pearsonr <- spc_pearsonr

p3 <- ggplot(combined_data, aes(x = spc_pearsonr, y = avg_pearsonr, color = cell_type, label = cell_type, size = count)) +
  geom_point() +
  scale_color_manual(values = cell_color_map) +
  labs(title = "Model Performance: All Peaks vs Cell Type-Specific Peaks",
       x = "Average Pearson Correlation - Cell Type-Specific Peaks",
       y = "Average Pearson Correlation - All Peaks",
       color = "Cell Type", 
       size = "Cell Count") +
  theme_minimal() + themeCorcesPubs()

# Display the plot
pdf("Figure4/Avg_Pearson_CellTypeSpecificPeaks_Models_CellCounts.pdf")
print(p3)
dev.off()
