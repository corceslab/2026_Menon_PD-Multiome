# Script to analyze the peaks to gene mapping results (peak types, etc.) and plots findings
# Updated Jan 2026

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

source(file.path(PDM_REPO, "FigurePlotting", "002_plotting_helper_corces.R"))
source(file.path(PDM_REPO, "FigurePlotting", "001_Colors_Mapping.R"))

setwd(paste0(PDM_FINAL, "/PeakSets/Mapped_ABC/"))
celltypes <- list.files(pattern = "_peak_to_target_mapping")


all_mapping <- data.frame()
for(i in celltypes){
  file <- paste0(i)
  celln <- gsub("_peak_to_target_mapping.csv", "", i)
  celln <- gsub("-", ".", celln)
  peak_df <- fread(file)
  peak_df$CellType <- celln
  all_mapping <- rbind(all_mapping, peak_df)
}


setwd(paste0(PDM_FIG_DIR, "/Figure4"))
df <- as.data.frame(table(all_mapping$CellType, all_mapping$mapping_method))
p1 <- ggplot(df, aes(x = Var1, y = Freq, fill = Var2)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_brewer(palette = "Set1") +
  labs(
  title = "Distribution of E-G Mapping Methods by Cell Type",
  x = "Cell Type",
  y = "Count",
  fill = "Mapping Method"
  ) +
  theme_minimal() +
  theme(
  axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
  legend.position = "right",
  plot.title = element_text(hjust = 0.5, face = "bold"),
  panel.grid.major.x = element_blank())

p1 <- p1+themeCorcesPubs()
ggsave("EG_MappingMethodDistribution_Peaks.pdf", p1, width = 5, height = 5)

all_mapping <- all_mapping[all_mapping$mapping_method != "unmapped",]
gene_bounds <- fread(paste0(SOFTWARE_DIR, "/ABC-Enhancer-Gene-Prediction/reference/hg38/CollapsedGeneBounds.hg38.TSS500bp.bed"))
gene_bounds$TSS <- gene_bounds$start + 250
all_mapping$Target_TSS_distance <- all_mapping$distance_to_tss
all_mapping[all_mapping$mapping_method == "ABC"]$Target_TSS_distance <- as.integer(mapLabels(all_mapping[all_mapping$mapping_method == "ABC"]$target_gene, as.character(gene_bounds$TSS),gene_bounds$name))
all_mapping[all_mapping$mapping_method == "ABC"]$Target_TSS_distance <- abs(all_mapping[all_mapping$mapping_method == "ABC"]$start - all_mapping[all_mapping$mapping_method == "ABC"]$Target_TSS_distance)

median_value <- median(log10(all_mapping$Target_TSS_distance), na.rm = TRUE)

pdf("DistanceTSS_TargetGene_Histogram.pdf")
# Create the improved histogram
hist(log10(all_mapping$Target_TSS_distance),
     main = "Distribution of Distance to TSS",
     xlab = "log10(Distance to TSS)",
     ylab = "Frequency",
     col = "lightblue",
     border = "white")

# Add a vertical dashed red line at the median
abline(v = median_value, col = "red", lwd = 2, lty = 2)

# Add a legend to explain the line
legend("topright", 
       legend = paste("Median =", round(median_value, 2)),
       col = "red", 
       lty = 2, 
       lwd = 2)
dev.off()


# Create a density plot with overlapping distributions by mapping_method
p2 <- ggplot(all_mapping, aes(x = log10(Target_TSS_distance), fill = mapping_method)) +
  geom_density(alpha = 0.5) +  # Alpha makes the densities semi-transparent
  labs(
    title = "Distribution of Distance to TSS by Mapping Method",
    x = "log10(Distance to TSS)",
    y = "Density", fill = "Mapping Strategy"
  ) +
  theme_minimal() +
  # Add a vertical line for the overall median
  geom_vline(aes(xintercept = median(log10(Target_TSS_distance), na.rm = TRUE)),
             color = "red", linetype = "dashed", size = 1)
p2 <- p2 + themeCorcesPubs()
ggsave("Density_Distribution_EG.pdf", p2, width = 5, height = 5)


all_mapping$TargetNearest <- all_mapping$nearest_gene == all_mapping$target_gene
mapping_table <- table(all_mapping$TargetNearest, all_mapping$mapping_method)
mapping_data <- as.data.frame(mapping_table)
colnames(mapping_data) <- c("TargetNearest", "mapping_method", "Count")


p4 <- ggplot(mapping_data, aes(x = mapping_method, y = Count, fill = TargetNearest)) +
  geom_bar(stat = "identity", position = "stack", color = "black", width = 0.7) +
  scale_fill_manual(values = c("FALSE" = "#E69F00", "TRUE" = "#56B4E9"),
                    name = "Target gene is nearest?",
                    labels = c("FALSE" = "No", "TRUE" = "Yes")) +
  labs(title = "Distribution of Mapping Methods by Target Proximity",
       x = "Mapping Method",
       y = "Count") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 12),
    axis.title = element_text(size = 14),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 16)
  ) +
  geom_text(aes(label = format(Count, big.mark = ",")),
            position = position_stack(vjust = 0.5),
            size = 3.5)

p4 <- p4 + themeCorcesPubs()
ggsave("NearestGene_Spread.pdf", p4, width = 5, height = 5)



