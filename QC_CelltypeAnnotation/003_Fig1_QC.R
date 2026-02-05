# Plots single cell QC statistics
# Updated Jan 2026

library(ArchR)
library(Seurat)

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/")
source("plotting_helper_corces.R")
source("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Colors_Mapping.R")

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure1/QC/")

gex <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/RNA_objects/gex_anno_celltype.rds")
proj <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds")


# Load required libraries 
library(ggplot2)
library(tidyr)
library(patchwork)

# ATAC QC data preparation
proj$Broad <- mapLabels(proj$CellType_Annotation, broad_cells)
ATAC_QC <- data.frame(proj$cellNames, proj$CellType_Annotation, proj$nFrags, 
                      proj$TSSEnrichment, proj$Broad,
                      proj$REGION)
colnames(ATAC_QC) <- c("cellNames", "CellType_Annotation", "nFrags", "TSS", "Broad", "Region")
ATAC_QC$nFrags <- log(ATAC_QC$nFrags)
ATAC_QC_long <- pivot_longer(ATAC_QC, 
                             cols = c("TSS", "nFrags"),
                             names_to = "metric", 
                             values_to = "value")

# ATAC QC plot
p1 <- ggplot(ATAC_QC_long, aes(x = CellType_Annotation, y = value, fill = CellType_Annotation)) +
  geom_violin(trim = FALSE) +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  labs(title = "ATAC Quality Metrics",
       x = NULL,
       y = "Value") +
  scale_fill_manual(values = cell_colors) +
  themeCorcesPubs() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1)) 

# RNA QC data preparation - only the log10GenesPerUMI metric
gex$Broad <- mapLabels(gex$CellType_Annotation, broad_cells)
RNA_QC <- data.frame(colnames(gex), gex$CellType_Annotation, gex$log10GenesPerUMI,
                     gex$Broad, gex$REGION, gex$mitoRatio)
colnames(RNA_QC) <- c("cellNames", "CellType_Annotation", "log10GenesPerUMI",
                      "Broad", "Region", "mitoRatio")

# Create plot just for log10GenesPerUMI
p2 <- ggplot(RNA_QC, aes(x = CellType_Annotation, y = log10GenesPerUMI, fill = CellType_Annotation)) +
  geom_violin(trim = FALSE) +
  labs(title = "RNA Feature Complexity",
       x = "Cell Types",
       y = "log10(Genes per UMI)") +
  scale_fill_manual(values = cell_colors) + themeCorcesPubs() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1)) 

# Combine plots
combined_plot <- p1 / p2

# Save combined plot
pdf("Combined_QC.pdf", width = 6, height = 9)
print(combined_plot)
dev.off()

# Also save individual plots
pdf("ATAC_QC.pdf", width = 4, height = 6)
print(p1)
dev.off()

pdf("RNA_QC.pdf", width = 4, height = 4)  # Smaller height since it's only one plot
print(p2)
dev.off()

# Extract cell names from both datasets
atac_cells <- ATAC_QC$cellNames
rna_cells <- RNA_QC$cellNames

# Create a data frame to track which dataset each cell belongs to
cell_membership <- data.frame(
  cellName = unique(c(atac_cells, rna_cells))
)

# Add logical columns for membership in each dataset
cell_membership$in_ATAC <- cell_membership$cellName %in% atac_cells
cell_membership$in_RNA <- cell_membership$cellName %in% rna_cells

# Create a category column
cell_membership$category <- ifelse(cell_membership$in_ATAC & cell_membership$in_RNA, 
                                   "Both", 
                                   ifelse(cell_membership$in_ATAC, "ATAC only", "RNA only"))

# Create lookup tables for all annotations (Cell Type, Broad, Region)
atac_lookup <- ATAC_QC %>% 
  dplyr::select(cellName = cellNames, 
         CellType_ATAC = CellType_Annotation, 
         Broad_ATAC = Broad, 
         Region_ATAC = Region)

rna_lookup <- RNA_QC %>% 
  dplyr::select(cellName = cellNames, 
         CellType_RNA = CellType_Annotation, 
         Broad_RNA = Broad, 
         Region_RNA = Region)

# Join the annotations to the membership data
cell_membership <- cell_membership %>%
  left_join(atac_lookup, by = "cellName") %>%
  left_join(rna_lookup, by = "cellName") %>%
  # Combine the annotation information
  mutate(
    CellType_Annotation = coalesce(CellType_ATAC, CellType_RNA),
    Broad = coalesce(Broad_ATAC, Broad_RNA),
    Region = coalesce(Region_ATAC, Region_RNA)
  )

library(tidyr)
library(ggplot2)

# Function to create and save stacked barplot for a given annotation
create_stacked_barplot <- function(data, annotation_col, title_suffix, filename_suffix) {
  # Summarize the data for plotting
  summary_data <- data %>%
    group_by(!!sym(annotation_col), category) %>%
    dplyr::summarise(count = n(), .groups = 'drop') %>%
    # Calculate percentages within each annotation group
    group_by(!!sym(annotation_col)) %>%
    mutate(percentage = count / sum(count) * 100) %>%
    ungroup()
  
  # Make sure categories have a consistent order for stacking
  summary_data$category <- factor(summary_data$category, 
                                  levels = c("RNA only", "ATAC only", "Both"))
  
  # Create the stacked barplot
  p_stacked <- ggplot(summary_data, aes(x = !!sym(annotation_col), y = percentage, fill = category)) +
    geom_bar(stat = "identity", position = "stack") +
    labs(title = paste("Cell Representation Across Modalities by", title_suffix),
         x = title_suffix,
         y = "Percentage",
         fill = "Data Modality") +
    scale_fill_manual(values = c("RNA only" = "#4DBBD5", "ATAC only" = "#E64B35", "Both" = "#3C5488")) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1),
          panel.grid.major.x = element_blank()) + themeCorcesPubs()
  
  # Save the plot
  pdf(paste0("Modality_Distribution_by_", filename_suffix, ".pdf"), width = 5, height = 5)
  print(p_stacked)
  dev.off()
  
  # Create and return summary table
  summary_table <- summary_data %>%
    pivot_wider(names_from = category, values_from = count, values_fill = list(count = 0)) %>%
    mutate(total = `RNA only` + `ATAC only` + Both) %>%
    arrange(dplyr::desc(total))
  
  return(list(plot = p_stacked, table = summary_table))
}

# Create plots for each annotation type
celltype_results <- create_stacked_barplot(
  cell_membership, 
  "CellType_Annotation", 
  "Cell Type", 
  "CellType"
)

broad_results <- create_stacked_barplot(
  cell_membership, 
  "Broad", 
  "Broad Cell Type", 
  "Broad"
)

region_results <- create_stacked_barplot(
  cell_membership, 
  "Region", 
  "Region", 
  "Region"
)

# Print summary tables
cat("Cell Type Summary:\n")
print(celltype_results$table)
cat("\nBroad Cell Type Summary:\n")
print(broad_results$table)
cat("\nRegion Summary:\n")
print(region_results$table)

# Combine all three plots into one figure (optional)
library(patchwork)
combined <- celltype_results$plot / broad_results$plot / region_results$plot + 
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

pdf("Combined_Modality_Distribution.pdf", width = 10, height = 15)
print(combined)
dev.off()

# Calculate average metrics by cell type
metrics_by_celltype <- bind_rows(
  ATAC_QC %>% 
    group_by(CellType_Annotation) %>%
    dplyr::summarize(metric_value = mean(TSS), metric = "TSS Enrichment", modality = "ATAC"),
  ATAC_QC %>% 
    group_by(CellType_Annotation) %>%
    dplyr::summarize(metric_value = mean(nFrags), metric = "log(nFrags)", modality = "ATAC"),
  RNA_QC %>% 
    group_by(CellType_Annotation) %>%
    dplyr::summarize(metric_value = mean(log10GenesPerUMI), metric = "log10GenesPerUMI", modality = "RNA")
)




## Pre QC'd
ATAC_Total_QC <- data.frame()
samples <- unique(proj$Sample)
for(samp in samples){
  qc <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/ArrowFiles_NoFilter/QualityControl/",samp,"/",samp, "-Pre-Filter-Metadata.rds")
  qc <- readRDS(qc)
  qc <- data.frame(qc[, c("cellNames", "nFrags", "TSSEnrichment")])
  ATAC_Total_QC <- bind_rows(ATAC_Total_QC, qc)
}
batch <- str_split(ATAC_Total_QC$cellNames, "#", simplify = T)[,1]
batch <- str_split(batch, "_", simplify = T)[,1]
ATAC_Total_QC$batch <- batch

metric_colors <- c(
  "TSSEnrichment" = "#1f77b4",  # Blue
  "log_nFrags" = "#ff7f0e",     # Orange
  "nGene" = "#2ca02c",    # Green
  "nUMI" = "#d62728", # Red
  "MitoPercent" = "#9467bd" 
)
df_long <- ATAC_Total_QC %>%
  # Add log-transformed fragments
  mutate(log_nFrags = log10(nFrags)) %>%
  # Convert to long format
  pivot_longer(
    cols = c(TSSEnrichment, log_nFrags),
    names_to = "metric",
    values_to = "value"
  )
#df_long <- df_long[df_long$nFrags >=1000,]
library(dplyr)

limits <- df_long %>%
  group_by(metric) %>%
  summarise(
    xmin = boxplot.stats(value)$stats[1],
    xmax = boxplot.stats(value)$stats[5]
  )
df_plot <- df_long %>% left_join(limits, by = "metric")

p3 <- ggplot(df_long, aes(x = value, y = batch, fill = metric)) +
#  geom_violin(trim = FALSE, alpha = 0.7, scale = "width") +
  geom_boxplot(outlier.shape = '*', alpha = 1) +
  facet_wrap(~ metric, ncol = 2, scales = "free_x") +  # Two columns for the metrics
  scale_fill_manual(values = metric_colors) +
  labs(
    title = "QC Metrics by Batch",
    x = "Value",
    y = ""  # No y-axis label needed
    ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "lightgrey"),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5),
    # For better readability with many batches
    axis.text.y = element_text(size = 7),
    # If you have too many batches, you might need to adjust the plot height
    panel.spacing = unit(1, "lines")
    )


library(dplyr)

df_no_out <- df_long %>%
  group_by(metric) %>%
  mutate(
    Q1 = quantile(value, 0.25, na.rm = TRUE),
    Q3 = quantile(value, 0.75, na.rm = TRUE),
    IQR = Q3 - Q1,
    lower = Q1 - 1.5 * IQR,
    upper = Q3 + 1.5 * IQR
  ) %>%
  filter(value >= lower, value <= upper) %>%  # REMOVE outliers
  ungroup()

p3 <- ggplot(df_no_out, aes(x = value, y = batch, fill = metric)) +
  geom_boxplot(outlier.shape = NA) +  
  facet_wrap(~ metric, ncol = 2, scales = "free_x") +
  scale_fill_manual(values = metric_colors) +
  labs(
    title = "QC Metrics by Batch",
    x = "Value",
    y = ""
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "lightgrey"),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5),
    axis.text.y = element_text(size = 7),
    panel.spacing = unit(1, "lines")
  ) + themeCorcesPubs()

ggsave("ATAC_QC_prefilter_TSS_nFrags_noOutliers.pdf", p3, height = 24, width = 10)
#saveRDS(ATAC_Total_QC, "ATAC_QC_df.rds")

rna_h5s <- list.files("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/Cellbender_Seurat", full.names = T, pattern = ".h5")
RNA_Total_QC <- data.frame()
for(i in rna_h5s){
  samp <- gsub("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/Cellbender_Seurat/", "", i)
  samp <- gsub("_output_filtered_seurat.h5", "", samp)
  seu_p <- Read10X_h5(i)
  data <- seu_p$`Gene Expression`
  colnames(data) <- paste0(samp, "#", colnames(data))
  seu_p <- CreateSeuratObject(counts = data, project = "seu")
  seu_p[["percent.mt"]] <- PercentageFeatureSet(seu_p, pattern = "^MT-")
  meta <- data.frame(seu_p@meta.data)
  RNA_Total_QC <- bind_rows(RNA_Total_QC, meta)
}
saveRDS(RNA_Total_QC, "RNA_QC_df.rds")


RNA_Total_QC$cellNames <- rownames(RNA_Total_QC)
colnames(RNA_Total_QC) <- c("batch", "nUMI", "nGene", "MitoPercent", "cellNames")
df_long <- RNA_Total_QC %>%
  pivot_longer(
    cols = c(nGene, nUMI, MitoPercent),
    names_to = "metric",
    values_to = "value"
  )

df_no_out <- df_long %>%
  group_by(metric) %>%
  mutate(
    Q1 = quantile(value, 0.25, na.rm = TRUE),
    Q3 = quantile(value, 0.75, na.rm = TRUE),
    IQR = Q3 - Q1,
    lower = Q1 - 1.5 * IQR,
    upper = Q3 + 1.5 * IQR
  ) %>%
  filter(value >= lower, value <= upper) %>%  # REMOVE outliers
  ungroup()

p3 <- ggplot(df_no_out, aes(x = value, y = batch, fill = metric)) +
  geom_boxplot(outlier.shape = NA) +  
  facet_wrap(~ metric, ncol = 2, scales = "free_x") +
  scale_fill_manual(values = metric_colors) +
  labs(
    title = "QC Metrics by Batch",
    x = "Value",
    y = ""
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "lightgrey"),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5),
    axis.text.y = element_text(size = 7),
    panel.spacing = unit(1, "lines")
  ) + themeCorcesPubs()

ggsave("RNA_QC_prefilter_TSS_nFrags_noOutliers.pdf", p3, height = 24, width = 10)


p4 <- ggplot(df_long, aes(x = value, y = batch, fill = metric)) +
#  geom_violin(trim = FALSE, alpha = 0.7, scale = "width") +
  geom_boxplot(outlier.shape = "*", alpha = 1) +
  facet_wrap(~ metric, ncol = 2, scales = "free_x") +  # Two columns for the metrics
  scale_fill_manual(values = metric_colors) +
  labs(
    title = "QC Metrics by Batch",
    x = "Value",
    y = ""  # No y-axis label needed
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "lightgrey"),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5),
    # For better readability with many batches
    axis.text.y = element_text(size = 7),
    # If you have too many batches, you might need to adjust the plot height
    panel.spacing = unit(1, "lines")
  )
ggsave("RNA_QC_prefilter_nUMI_nGene_Mito.pdf", p4, height = 24, width = 15)

df_long <- RNA_Total_QC %>%
  pivot_longer(
    cols = c(nGene, nUMI),
    names_to = "metric",
    values_to = "value"
  )
p5 <- ggplot(df_long, aes(x = value, y = batch, fill = metric)) +
  geom_violin(trim = FALSE, alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.5) +
  facet_wrap(~ metric, ncol = 2, scales = "free_x") +  # Two columns for the metrics
  scale_fill_manual(values = metric_colors) +
  labs(
    title = "QC Metrics by Batch",
    x = "Value",
    y = ""  # No y-axis label needed
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "lightgrey"),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5),
    # For better readability with many batches
    axis.text.y = element_text(size = 7),
    # If you have too many batches, you might need to adjust the plot height
    panel.spacing = unit(1, "lines")
  )
ggsave("RNA_QC_prefilter_nUMI_nGene.pdf", p5, height = 24, width = 10)



RNA_QC <- data.frame(colnames(gex), gex$CellType_Annotation, gex$log10GenesPerUMI,
                     gex$Broad, gex$REGION, gex$mitoRatio*100, gex$nCount_RNA, gex$nFeature_RNA)
colnames(RNA_QC) <- c("cellNames", "CellType_Annotation", "log10GenesPerUMI",
                      "Broad", "Region", "MitoPercent", "nUMI", "nGene")

RNA_QC_long <- pivot_longer(RNA_QC, 
                             cols = c("nUMI", "nGene", "MitoPercent"),
                             names_to = "metric", 
                             values_to = "value")

p1 <- ggplot(RNA_QC_long, aes(x = CellType_Annotation, y = value, fill = CellType_Annotation)) +
  geom_violin(trim = FALSE) +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  labs(title = "RNA Quality Metrics",
       x = NULL,
       y = "Value") +
  scale_fill_manual(values = cell_colors) +
  themeCorcesPubs() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1)) 
pdf("RNA_QC_nGene_nUMI_MitoP.pdf", width = 6, height = 9)
print(p1)
dev.off()



p3 <- ggplot(RNA_QC, aes(x = CellType_Annotation, y = MitoPercent, fill = CellType_Annotation)) +geom_boxplot(outlier.shape = NA) + scale_fill_manual(values = cell_colors) + themeCorcesPubs() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1)) 

pdf("Mito_CellType_Boxplot.pdf", width = 6, height = 9)
print(p3)
dev.off()


RNA_QC$Batch <- str_split(RNA_QC$cellNames, "#", simplify = T)[,1]
RNA_QC$Batch <- str_split(RNA_QC$Batch, "_", simplify = T)[,1]
RNA_QC$Nuclei <- grepl("RP", RNA_QC$Batch)
RNA_QC$Nuclei <- gsub("TRUE", "Frozen", RNA_QC$Nuclei)
RNA_QC$Nuclei <- gsub("FALSE", "Fresh", RNA_QC$Nuclei)
RNA_QC$Region <- mapLabels(RNA_QC$Region, names(region_abbrev), region_abbrev)


p6 <- ggplot(RNA_QC, aes(x = Region, y = MitoPercent, fill = Region, linetype = Nuclei)) +
  # Create the boxplot with region colors
  geom_boxplot(outlier.shape = '*', alpha = 0.7) +
  # Add hatched lines based on nuclei status
  geom_boxplot(outlier.shape = NA, fill = NA, aes(linetype = Nuclei), 
               color = "black", size = 0.5, alpha = 0.7) +
  scale_fill_manual(values = region_colors) +
  scale_linetype_manual(values = c("Fresh" = "solid", "Frozen" = "dotted")) +
  themeCorcesPubs() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1)
  )

pdf("Fresh_Frozen_Mito_Region_boxplot.pdf")
print(p6)
dev.off()


ATAC_QC$Batch <- str_split(ATAC_QC$cellNames, "#", simplify = T)[,1]
ATAC_QC$Batch <- str_split(ATAC_QC$Batch, "_", simplify = T)[,1]
ATAC_QC$Nuclei <- grepl("RP", ATAC_QC$Batch)
ATAC_QC$Nuclei <- gsub("TRUE", "Frozen", ATAC_QC$Nuclei)
ATAC_QC$Nuclei <- gsub("FALSE", "Fresh", ATAC_QC$Nuclei)
ATAC_QC$Region <- mapLabels(ATAC_QC$Region, names(region_abbrev), region_abbrev)


p6 <- ggplot(ATAC_QC, aes(x = Region, y = TSS, fill = Region, linetype = Nuclei)) +
  # Create the boxplot with region colors
  geom_boxplot(outlier.shape = '*', alpha = 0.7) +
  # Add hatched lines based on nuclei status
  geom_boxplot(outlier.shape = NA, fill = NA, aes(linetype = Nuclei), 
               color = "black", size = 0.5, alpha = 0.7) +
  scale_fill_manual(values = region_colors) +
  scale_linetype_manual(values = c("Fresh" = "solid", "Frozen" = "dotted")) +
  themeCorcesPubs() +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1)
  )

pdf("Fresh_Frozen_TSS_Region_boxplot.pdf")
print(p6)
dev.off()


ATAC_RNA_QC <- merge(ATAC_QC, RNA_QC, by = "cellNames")
set.seed(0)
sampled_cell <- sample(ATAC_RNA_QC$cellNames, 10000)
ATAC_RNA_QC_sample <- ATAC_RNA_QC[ATAC_RNA_QC$cellNames %in% sampled_cell,]
ATAC_RNA_QC_sample$nGenesXnUMI <- ATAC_RNA_QC_sample$nUMI*ATAC_RNA_QC_sample$nGene

p_corr <- ggplot(ATAC_RNA_QC_sample, aes(x = TSS, y = log10GenesPerUMI)) +
  geom_point(alpha = 0.3) +
  geom_smooth(method = "lm", color = "red") +
  stat_cor(method = "pearson") +  # Requires ggpubr package
  labs(title = "ATAC-RNA Quality Correlation",
       x = "TSS Enrichment (ATAC)",
       y = "log10(Genes per UMI) (RNA)") +
  theme_minimal() + themeCorcesPubs()

pdf("TSS_GenesUMI_Correlation_Subsampled.pdf")
print(p_corr)
dev.off()

dt <- data.frame(proj$Sample, proj$REGION, proj$TSSEnrichment, proj$ID)
colnames(dt) <- c("Sample", "REGION", 'TSSEnrichment', "ID")

dt$REGION <- mapLabels(dt$REGION, names(region_abbrev), region_abbrev)

p <- ggplot(dt, aes(x = ID, y = TSSEnrichment, color = REGION, fill = REGION)) +
  geom_violin(width = 2,linewidth = 0.1) +  # Make the boxplots skinny
  theme_minimal() + scale_color_manual(values = region_colors) + scale_fill_manual(values = region_colors) + 
  theme(
    axis.text.x = element_blank(),  # Rotate sample names
    panel.grid.major.x = element_blank(),  # Remove vertical grid lines
    plot.margin = margin(10, 30, 10, 10)  # Add margin for the rotated labels
  ) + facet_wrap(~ REGION, scales = "free_x", ncol = 1) + ylim(0,20) + themeCorcesPubs()

pdf("TSS_ID_Region_VlnPlot.pdf")
print(p)
dev.off()


dt <- data.frame(gex$orig.ident, gex$REGION, gex$nFeature_RNA, gex$ID)
colnames(dt) <- c("Batch", "REGION", 'nGenes', "ID")

dt$REGION <- mapLabels(dt$REGION, names(region_abbrev), region_abbrev)

p <- ggplot(dt, aes(x = ID, y = nGenes, color = REGION, fill = REGION)) +
  geom_violin(width = 1.75,linewidth = 0.1) +  # Make the boxplots skinny
  theme_minimal() + scale_color_manual(values = region_colors) + scale_fill_manual(values = region_colors) + 
  theme(
    axis.text.x = element_blank(),  # Rotate sample names
    panel.grid.major.x = element_blank(),  # Remove vertical grid lines
    plot.margin = margin(10, 30, 10, 10)  # Add margin for the rotated labels
  ) + facet_wrap(~ REGION, scales = "free_x", ncol = 1) + themeCorcesPubs()

pdf("nGenes_ID_Region_VlnPlot.pdf")
print(p)
dev.off()


library(dplyr)

# Split data by metric
nGene_data <- df_long %>% filter(metric == "nGene")
nUMI_data <- df_long %>% filter(metric == "nUMI")
MitoPercent_data <- df_long %>% filter(metric == "MitoPercent")

# Create individual plots with specific y-limits
p_nGene <- ggplot(nGene_data, aes(x = value, y = batch, fill = metric)) +
#  geom_violin(trim = FALSE, alpha = 0.7, scale = "width") +
  geom_boxplot(outlier.shape = NA, alpha = 1) +
  scale_fill_manual(values = metric_colors["nGene"]) +
  # Set specific y-limits if needed
  # scale_y_discrete(limits = c("batch1", "batch2", ...)) +
  labs(title = "nGene", x = "Value", y = "") +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.y = element_text(size = 7)
  )
stats <- boxplot.stats(nGene_data$value)$stats
p_nGene <- p_nGene + coord_cartesian(xlim = c(quantile(nGene_data$value, 0.05),
                                                quantile(nGene_data$value, 0.95))) + themeCorcesPubs()


p_nUMI <- ggplot(nUMI_data, aes(x = value, y = batch, fill = metric)) +
#  geom_violin(trim = FALSE, alpha = 0.7, scale = "width") +
  geom_boxplot(outlier.shape = NA, alpha = 1) +
  scale_fill_manual(values = metric_colors["nUMI"]) +
  # Set specific y-limits if needed
  # scale_y_discrete(limits = c("batch3", "batch4", ...)) +
  labs(title = "nUMI", x = "Value", y = "") +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.y = element_text(size = 7)
  )
stats <- boxplot.stats(nUMI_data$value)$stats
p_nUMI <- p_nUMI + coord_cartesian(xlim = c(quantile(nUMI_data$value, 0.05),
                           quantile(nUMI_data$value, 0.95))) + themeCorcesPubs()

MitoPercent_data$value <- replace_na(MitoPercent_data$value, 0)
p_MitoPercent <- ggplot(MitoPercent_data, aes(x = value, y = batch, fill = metric)) +
#  geom_violin(trim = FALSE, alpha = 0.7, scale = "width") +
  geom_boxplot(outlier.shape = NA, alpha = 1) +
  scale_fill_manual(values = metric_colors["MitoPercent"]) +
  # Set specific y-limits if needed
  # scale_y_discrete(limits = c("batch5", "batch6", ...)) +
  labs(title = "MitoPercent", x = "Value", y = "") +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.y = element_text(size = 7)
  )
stats <- boxplot.stats(MitoPercent_data$value)$stats
p_MitoPercent <- p_MitoPercent +   coord_cartesian(xlim = c(quantile(MitoPercent_data$value, 0.05),
                                                            quantile(MitoPercent_data$value, 0.95)))+ themeCorcesPubs()

# Combine plots with patchwork
library(patchwork)
combined_plot <- (p_nGene | p_nUMI) / p_MitoPercent +
  plot_annotation(title = "QC Metrics by Batch") +
  plot_layout(guides = "collect")

# Save the plot
#ggsave("RNA_QC_prefilter_nUMI_nGene_Mito.pdf", combined_plot, height = 24, width = 15)
ggsave("RNA_QC_prefilter_nUMI_nGene_Mito_noOutliers.pdf", combined_plot, height = 24, width = 15)



p2 <- ggplot(RNA_QC, aes(x = CellType_Annotation, y = nUMI, fill = CellType_Annotation)) +
  geom_violin(trim = FALSE) +
  labs(title = "RNA nUMI",
       x = "Cell Types",
       y = "nUMI") +
  scale_fill_manual(values = cell_colors) + themeCorcesPubs() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1)) +ylim(0,4500)
pdf("RNA_QC_celltype_nUMI_4500max.pdf")
print(p2)
dev.off()

p2 <- ggplot(RNA_QC, aes(x = CellType_Annotation, y = nGene, fill = CellType_Annotation)) +
  geom_violin(trim = FALSE) +
  labs(title = "RNA nGenes",
       x = "Cell Types",
       y = "nGenes") +
  scale_fill_manual(values = cell_colors) + themeCorcesPubs() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1)) +ylim(0,4500)
pdf("RNA_QC_celltype_nGenes_4500max.pdf")
print(p2)
dev.off()
