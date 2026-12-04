# Script for analyzing cell type composition 
# Updated Jan 2026

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

library(ggrastr)
library(BuenColors)
library(ArchR)
library(Seurat)
library(tidyr)
library(forcats)
library(dplyr)
library(data.table)

proj <- readRDS(paste0(PDM_ROOT, "/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds"))
gex <- readRDS(paste0(PDM_ROOT, "/Curated_Final/GeneExpression_Objects/gex_anno3.rds"))
dt <- read.table(paste0(PDM_FINAL, "/Metadata/MAPT_haplotype_status.tsv"), header = T, sep = '\t')
gex_atac_metadata <- readRDS(paste0(PDM_FINAL, "/Metadata/gex_atac_metadata.rds"))
BANNER_PD_CohortMetadata <- fread(paste0(PDM_FINAL, "/Metadata/BANNER_PD_CohortMetadata.csv"))

metadata <- BANNER_PD_CohortMetadata %>% arrange(factor(BannerID, levels = BannerID))
metadata$`Unified LB Stage`[grepl("No", metadata$`Unified LB Stage`)] <- 0
metadata$`Unified LB Stage`[grepl("Brainstem", metadata$`Unified LB Stage`)] <- 1
metadata$`Unified LB Stage`[grepl("Neocortical", metadata$`Unified LB Stage`)] <- 2

source(file.path(PDM_REPO, "FigurePlotting", "002_plotting_helper_corces.R"))
source(file.path(PDM_REPO, "FigurePlotting", "001_Colors_Mapping.R"))

setwd(paste0(PDM_FIG_DIR, "/Figure1/CellType_Composition"))

#Bar chart
cell_counts <- as.data.frame(table(gex_atac_meta$CellType_Annotation))
colnames(cell_counts) <- c("CellType", "Count")

# Bar plot for refined cell type counts
bar_chart <- ggplot(cell_counts, aes(x = fct_rev(CellType), y = Count, fill = CellType)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_minimal() +
  scale_fill_manual(values = cell_colors) +
  xlab("Refined Cell Type") +
  themeCorcesPubs()


pdf("Refined_CellType_HorizontalBarchart.pdf")
print(bar_chart)
dev.off()

#Bar chart
cell_counts <- as.data.frame(table(gex_atac_meta$broad))
colnames(cell_counts) <- c("CellType", "Count")

# Bar plot for refined cell type counts
bar_chart <- ggplot(cell_counts, aes(x = fct_rev(CellType), y = Count, fill = CellType)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_minimal() +
  scale_fill_manual(values = broad_colors) +
  xlab("Refined Cell Type") +
  themeCorcesPubs()


pdf("Broad_CellType_HorizontalBarchart.pdf")
print(bar_chart)
dev.off()

# Number of cells per region
dt <- data.frame(table(gex_atac_meta$ID, gex_atac_meta$REGION))
colnames(dt) <- c("ID", "Region", "Cell_Number")

dt1 <- table(gex_atac_meta$ID)
dt1 <- data.frame(table(gex_atac_meta$ID))
colnames(dt1) <- c("ID", "Cell_Number")
dt1$Region <- "All"
dt2 <- rbind(dt, dt1)
dt2$Region <- mapLabels(as.character(dt2$Region), names(region_abbrev), region_abbrev)

# Add a column for horizontal line position
dt2 <- dt2 %>%
  mutate(hline = ifelse(Region == "All", 20000, 4000))

p <- ggplot(dt2, aes(ID, Cell_Number, fill = Region)) + 
  geom_bar(stat='identity', alpha = 0.9) + 
  facet_wrap(~Region, ncol=1, scales = "free_y", strip.position = "right") + 
  theme_minimal(base_size = 5) + 
  theme(axis.text.x=element_blank(), 
        strip.background = element_blank(), 
        strip.text.y = element_text(angle = 0, size = 5), # Adjust size if needed
        plot.margin = margin(5, 10, 5, 10)) + 
  ylab("Number of Pass-Filter Cells") + 
  geom_hline(data = dt2 %>% distinct(Region, hline), aes(yintercept = hline), linetype='dotted', color = 'black') + 
  scale_fill_manual(values = region_colors) +
  labs(title = "Number of QC Cells by Region") +
  themeCorcesPubs()

pdf("QC_NumberOfCells_byRegion.pdf")
print(p)
dev.off()

library(speckle)
prop <- propeller(clusters = gex_atac_meta$CellType_Annotation, sample = gex_atac_meta$ID, group = gex_atac_meta$DISEASE)
# Plot cell type proportions
#plotCellTypeProps(clusters=gex_atac_meta$CellType_Annotation, sample=gex_atac_meta$ID)
p1 <- plotCellTypeProps(clusters=gex_atac_meta$broad, sample=gex_atac_meta$REGION) +
  scale_fill_manual(values =  broad_colors) +
  themeCorcesPubs()
pdf('Broad_CellType_Prop_Region.pdf')
p1
dev.off()

p2 <- plotCellTypeProps(clusters=gex_atac_meta$CellType_Annotation, sample=gex_atac_meta$REGION) +
  scale_fill_manual(values =  cell_colors) +
  themeCorcesPubs()
pdf('Refined_CellType_Prop_Region.pdf')
p2
dev.off()

props <- getTransformedProps(gex_atac_meta$CellType_Annotation, gex_atac_meta$ID, transform="logit")
plot_data <- melt(props$Proportions, varnames = c("clusters", "sample"), value.name = "proportion")
p3 <- ggplot(plot_data, aes(x = sample, y = proportion, fill = clusters)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(x = "Sample", y = "Proportion") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + scale_fill_manual(values =  cell_colors) + 
  theme(axis.title.x=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank()) +
  themeCorcesPubs()
pdf('Refined_CellType_Prop_ID.pdf')
p3
dev.off()

props <- getTransformedProps(gex_atac_meta$broad, gex_atac_meta$ID, transform="logit")
plot_data <- melt(props$Proportions, varnames = c("clusters", "sample"), value.name = "proportion")
p4 <- ggplot(plot_data, aes(x = sample, y = proportion, fill = clusters)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(x = "Sample", y = "Proportion") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + scale_fill_manual(values =  broad_colors) + 
  theme(axis.title.x=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank()) +
  themeCorcesPubs()
pdf('Broad_CellType_Prop_ID.pdf')
p4
dev.off()

pdf('Broad_CellType_Disease_StripChart.pdf')
par(mfrow=c(2,4))
for(i in seq(1,8,1)){
  stripchart(props$Proportions[i,] ~ dt$disease,
             vertical=TRUE, pch=16, method="jitter",cex=1, ylab="Proportions", col = disease_colors)
  title(rownames(props$Proportions)[i]) + themeCorcesPubs()
}
dev.off()

props <- getTransformedProps(gex_atac_meta$CellType_Annotation, gex_atac_meta$ID, transform="logit")
pdf('Refined_CellType_Disease_StripChart.pdf')
par(mfrow=c(5,6), mar=c(2, 3, 1, 1), oma=c(1, 1, 1, 1), cex=0.5)
for(i in seq(1,30,1)){
  stripchart(props$Proportions[i,] ~ dt$disease,
             vertical=TRUE, pch=16, method="jitter",cex=1, ylab="Proportions", col = disease_colors)
  title(rownames(props$Proportions)[i])
  themeCorcesPubs()
}
dev.off()

# Horizontal bar charts of cell types
summary_df <- gex_atac_meta %>%
  group_by(REGION, broad) %>%
  summarize(Count = n(), .groups = "drop")

summary_df <- summary_df %>%
  group_by(REGION) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()

p5 <- ggplot(summary_df, aes(x = REGION, y = Proportion, fill = broad)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +  # Flip coordinates for horizontal bars
  labs(
    x = "Region",
    y = "Proportion",
    fill = "Cell Type",
    title = "Proportion of Cell Types in Each Region"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, size = 14)
  ) + scale_fill_manual(values =  broad_colors) + themeCorcesPubs()
pdf('Broad_CellType_Prop_Region_Horizontal.pdf')
p5
dev.off()

summary_df <- gex_atac_meta %>%
  group_by(REGION, CellType_Annotation) %>%
  summarize(Count = n(), .groups = "drop")

summary_df <- summary_df %>%
  group_by(REGION) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()

p6 <- ggplot(summary_df, aes(x = REGION, y = Proportion, fill = CellType_Annotation)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +  # Flip coordinates for horizontal bars
  labs(
    x = "Region",
    y = "Proportion",
    fill = "Cell Type",
    title = "Proportion of Cell Types in Each Region"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, size = 14)
  ) + scale_fill_manual(values =  cell_colors) + themeCorcesPubs()
pdf('Refined_CellType_Prop_Region_Horizontal.pdf')
p6
dev.off()

summary_df <- gex_atac_meta %>%
  group_by(REGION, CellType_Annotation) %>%
  summarize(Count = n(), .groups = "drop")

summary_df <- summary_df %>%
  group_by(CellType_Annotation) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()

names(region_colors) <- mapLabels(names(region_colors), region_abbrev)

p7 <- ggplot(summary_df, aes(x = CellType_Annotation, y = Proportion, fill = REGION)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +  # Flip coordinates for horizontal bars
  labs(
    x = "Cell Type",
    y = "Proportion",
    fill = "Region",
    title = "Proportion of Each Region in Each Cell Type"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, size = 14)
  ) + scale_fill_manual(values =  region_colors) + themeCorcesPubs()
pdf('Refined_CellType_Proportion_ColoredByRegion_Horizontal.pdf')
p7
dev.off()

summary_df <- summary_df %>%
  mutate(CellType_Annotation = fct_reorder(CellType_Annotation, Count, .fun = sum,.desc = T))
p10 <- ggplot(summary_df, aes(x = CellType_Annotation, y = Count, fill = REGION)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +  # Flip coordinates for horizontal bars
  labs(
    x = "Cell Type",
    y = "Proportion",
    fill = "Region",
    title = "Number of cells in each population, colored by region"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, size = 14)
  ) + scale_fill_manual(values =  region_colors) + themeCorcesPubs()
pdf('Refined_CellType_ColoredByRegion_Horizontal.pdf')
p10
dev.off()

summary_df <- gex_atac_meta %>%
  group_by(REGION, broad) %>%
  summarize(Count = n(), .groups = "drop")

summary_df <- summary_df %>%
  group_by(broad) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()

p8 <- ggplot(summary_df, aes(x = broad, y = Proportion, fill = REGION)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +  # Flip coordinates for horizontal bars
  labs(
    x = "Cell Type",
    y = "Proportion",
    fill = "Region",
    title = "Proportion of Each Region in Each Cell Type"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, size = 14)
  ) + scale_fill_manual(values =  region_colors) + themeCorcesPubs()
pdf('Broad_CellType_Proportion_ColoredByRegion_Horizontal.pdf')
p8
dev.off()

summary_df <- summary_df %>%
  mutate(broad = fct_reorder(broad, Count, .fun = sum,.desc = T))
p9 <- ggplot(summary_df, aes(x = broad, y = Count, fill = REGION)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +  # Flip coordinates for horizontal bars
  labs(
    x = "Cell Type",
    y = "Proportion",
    fill = "Region",
    title = "Number of cells in each population, colored by region"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, size = 14)
  ) + scale_fill_manual(values =  region_colors) + themeCorcesPubs()
pdf('Broad_CellType_ColoredByRegion_Horizontal.pdf')
p9
dev.off()

# Ensure 'df' has the correct columns: clusters (cell types), log (log-transformed proportions), and disease (disease/control)
props <- getTransformedProps(gex_atac_meta$CellType_Annotation, gex_atac_meta$ID, transform="logit")
df <- props$Proportions
df <- data.frame(df)
df$disease <- mapLabels(as.character(df$sample), dt$disease, dt$ID)
df$clusters <- factor(df$clusters, levels = rev(levels(df$clusters)))
df$Freq <- df$Freq
p1 <- ggplot(df, aes(x = clusters, y = Freq*100, fill = disease)) +
  geom_boxplot(position = position_dodge(width = 0.75)) +  # Dodging to separate disease/control
  theme_minimal() +
  labs(title = "Proportion Boxplots for Disease and Control Samples by Cell Type",
       x = "Cell Type",
       y = "Proportion") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + coord_flip() +
  scale_fill_manual(values = disease_colors) + 
  themeCorcesPubs()

# Save the plot as a PDF
pdf('Refined_CellTypes_BoxPlot.pdf')
p1
dev.off()

props <- getTransformedProps(gex_atac_meta$broad, gex_atac_meta$ID, transform="logit")
df <- props$Proportions
df <- data.frame(df)
df$disease <- mapLabels(as.character(df$sample), dt$disease, dt$ID)
df$clusters <- factor(df$clusters, levels = rev(levels(df$clusters)))
df$Freq <- df$Freq
p1 <- ggplot(df, aes(x = clusters, y = Freq*100, fill = disease)) +
  geom_boxplot(position = position_dodge(width = 0.75)) +  # Dodging to separate disease/control
  theme_minimal() +
  labs(title = "Proportion Boxplots for Disease and Control Samples by Cell Type",
       x = "Cell Type",
       y = "Proportion") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + coord_flip() +
  scale_fill_manual(values = disease_colors) + 
  themeCorcesPubs()

# Save the plot as a PDF
pdf('Broad_CellTypes_BoxPlot.pdf')
p1
dev.off()

regions <- unique(gex_atac_meta$REGION)
sig_colors <- c(
  "n.s." = "grey", 
  "FDR < 0.05" = "salmon"
)
for(i in regions){
  df<- gex_atac_meta[gex_atac_meta$REGION == i,]
  dt1 <- table(df$CellType_Annotation)
  cells_include <- names(dt1)[dt1 > 100]
  df <- df[df$CellType_Annotation %in% cells_include,]
  props <- getTransformedProps(clusters = df$CellType_Annotation, sample = df$ID, transform = "asin")
  df1 <- data.frame(dt$disease, dt$Sex)
  rownames(df1) <- dt$ID
  colnames(df1) <- c("disease", "sex")
  df1 <- df1[colnames(props$Proportions),]
  disease <- factor(df1$disease, levels = c("nd", "PD"))
  sex <- factor(df1$sex)
  design <- model.matrix(~ 0 + disease + sex)
  colnames(design) <- c("nd", "PD", "sex")
  mycontr <- makeContrasts(PD-nd, levels=design)
  prop_res <- propeller.ttest(props, design = design, contrasts = mycontr, robust=TRUE, trend=FALSE, sort=TRUE)
  prop_res$CellType <- rownames(prop_res)
  prop_res <- as.data.table(prop_res)
  prop_res[, significance := ifelse(
    FDR < 0.05,
    paste("FDR <", 0.05),
    "n.s."
  )]
  prop_res[, significance := factor(significance, levels = c(
    paste("FDR <", 0.05),
    "n.s."
  ))]
  
  ## Order the clusters by observed log2FD if requested.
  # Ensure CellType is a factor and ordered by PropRatio
  prop_res$CellType <- factor(prop_res$CellType, levels = prop_res$CellType[order(prop_res$PropRatio)])
  
  # Generate the plot
  p <- ggplot(prop_res, aes(x = CellType, y = PropRatio, color = significance)) +
    geom_point(size = 3) +  # Add size for better visibility
    theme_bw() +
    scale_color_manual(values = sig_colors) +
    coord_flip() +  # Flip axes for horizontal orientation
    theme(
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 14),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12)
    ) +
    labs(
      title = paste0(i, " - Cell Type Proportion Ratios, PD vs nd"),
      x = "Cell Type",
      y = "Ratio of Cell Type Proportion: PD/nd",
      color = "Significance"
    ) + themeCorcesPubs()
  
  filename <- paste0("Refined_CellType_PropTest_SexCovariate_", i, ".pdf")
  pdf(filename)
  print(p)
  dev.off()
}

for(i in regions){
  df<- gex_atac_meta[gex_atac_meta$REGION == i,]
  dt1 <- table(df$broad)
  cells_include <- names(dt1)[dt1 > 100]
  df <- df[df$broad %in% cells_include,]
  props <- getTransformedProps(clusters = df$broad, sample = df$ID, transform = "asin")
  df1 <- data.frame(dt$disease, dt$Sex)
  rownames(df1) <- dt$ID
  colnames(df1) <- c("disease", "sex")
  df1 <- df1[colnames(props$Proportions),]
  disease <- factor(df1$disease, levels = c("nd", "PD"))
  sex <- factor(df1$sex)
  design <- model.matrix(~ 0 + disease + sex)
  colnames(design) <- c("nd", "PD", "sex")
  mycontr <- makeContrasts(PD-nd, levels=design)
  prop_res <- propeller.ttest(props, design = design, contrasts = mycontr, robust=TRUE, trend=FALSE, sort=TRUE)
  prop_res$CellType <- rownames(prop_res)
  prop_res <- as.data.table(prop_res)
  prop_res[, significance := ifelse(
    FDR < 0.05,
    paste("FDR <", 0.05),
    "n.s."
  )]
  prop_res[, significance := factor(significance, levels = c(
    paste("FDR <", 0.05),
    "n.s."
  ))]
  
  ## Order the clusters by observed log2FD if requested.
  # Ensure CellType is a factor and ordered by PropRatio
  prop_res$CellType <- factor(prop_res$CellType, levels = prop_res$CellType[order(prop_res$PropRatio)])
  
  # Generate the plot
  p <- ggplot(prop_res, aes(x = CellType, y = PropRatio, color = significance)) +
    geom_point(size = 3) +  # Add size for better visibility
    theme_bw() +
    scale_color_manual(values = sig_colors) +
    coord_flip() +  # Flip axes for horizontal orientation
    theme(
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 14),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12)
    ) +
    labs(
      title = paste0(i, " - Cell Type Proportion Ratios, PD vs nd"),
      x = "Cell Type",
      y = "Ratio of Cell Type Proportion: PD/nd",
      color = "Significance"
    ) + themeCorcesPubs()
  
  filename <- paste0("Broad_CellType_PropTest_SexCovariate_", i, ".pdf")
  pdf(filename)
  print(p)
  dev.off()
}


for(i in regions){
  df<- gex_atac_meta[gex_atac_meta$REGION == i,]
  dt1 <- table(df$broad)
  cells_include <- names(dt1)[dt1 > 100]
  df <- df[df$broad %in% cells_include,]
  props <- getTransformedProps(clusters = df$broad, sample = df$ID, transform = "asin")
  df1 <- data.frame(dt$disease, dt$Sex)
  rownames(df1) <- dt$ID
  colnames(df1) <- c("disease", "sex")
  df1 <- df1[colnames(props$Proportions),]
  disease <- factor(df1$disease, levels = c("nd", "PD"))
  sex <- factor(df1$sex)
  design <- model.matrix(~ 0 + disease)
  colnames(design) <- c("nd", "PD")
  mycontr <- makeContrasts(PD-nd, levels=design)
  prop_res <- propeller.ttest(props, design = design, contrasts = mycontr, robust=TRUE, trend=FALSE, sort=TRUE)
  prop_res$CellType <- rownames(prop_res)
  prop_res <- as.data.table(prop_res)
  prop_res[, significance := ifelse(
    FDR < 0.05,
    paste("FDR <", 0.05),
    "n.s."
  )]
  prop_res[, significance := factor(significance, levels = c(
    paste("FDR <", 0.05),
    "n.s."
  ))]
  
  ## Order the clusters by observed log2FD if requested.
  # Ensure CellType is a factor and ordered by PropRatio
  prop_res$CellType <- factor(prop_res$CellType, levels = prop_res$CellType[order(prop_res$PropRatio)])
  
  # Generate the plot
  p <- ggplot(prop_res, aes(x = CellType, y = PropRatio, color = significance)) +
    geom_point(size = 3) +  # Add size for better visibility
    theme_bw() +
    scale_color_manual(values = sig_colors) +
    coord_flip() +  # Flip axes for horizontal orientation
    theme(
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 14),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12)
    ) +
    labs(
      title = paste0(i, " - Cell Type Proportion Ratios, PD vs nd"),
      x = "Cell Type",
      y = "Ratio of Cell Type Proportion: PD/nd",
      color = "Significance"
    ) + themeCorcesPubs()
  
  filename <- paste0("Broad_CellType_PropTest_NoCovariates_", i, ".pdf")
  pdf(filename)
  print(p)
  dev.off()
}

for(i in regions){
  df<- gex_atac_meta[gex_atac_meta$REGION == i,]
  dt1 <- table(df$CellType_Annotation)
  cells_include <- names(dt1)[dt1 > 100]
  df <- df[df$CellType_Annotation %in% cells_include,]
  props <- getTransformedProps(clusters = df$CellType_Annotation, sample = df$ID, transform = "asin")
  df1 <- data.frame(dt$disease, dt$Sex)
  rownames(df1) <- dt$ID
  colnames(df1) <- c("disease", "sex")
  df1 <- df1[colnames(props$Proportions),]
  disease <- factor(df1$disease, levels = c("nd", "PD"))
  sex <- factor(df1$sex)
  design <- model.matrix(~ 0 + disease)
  colnames(design) <- c("nd", "PD")
  mycontr <- makeContrasts(PD-nd, levels=design)
  prop_res <- propeller.ttest(props, design = design, contrasts = mycontr, robust=TRUE, trend=FALSE, sort=TRUE)
  prop_res$CellType <- rownames(prop_res)
  prop_res <- as.data.table(prop_res)
  prop_res[, significance := ifelse(
    FDR < 0.05,
    paste("FDR <", 0.05),
    "n.s."
  )]
  prop_res[, significance := factor(significance, levels = c(
    paste("FDR <", 0.05),
    "n.s."
  ))]
  
  ## Order the clusters by observed log2FD if requested.
  # Ensure CellType is a factor and ordered by PropRatio
  prop_res$CellType <- factor(prop_res$CellType, levels = prop_res$CellType[order(prop_res$PropRatio)])
  
  # Generate the plot
  p <- ggplot(prop_res, aes(x = CellType, y = PropRatio, color = significance)) +
    geom_point(size = 3) +  # Add size for better visibility
    theme_bw() +
    scale_color_manual(values = sig_colors) +
    coord_flip() +  # Flip axes for horizontal orientation
    theme(
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 14),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12)
    ) +
    labs(
      title = paste0(i, " - Cell Type Proportion Ratios, PD vs nd"),
      x = "Cell Type",
      y = "Ratio of Cell Type Proportion: PD/nd",
      color = "Significance"
    ) + themeCorcesPubs()
  
  filename <- paste0("Refined_CellType_PropTest_NoCovariate_", i, ".pdf")
  pdf(filename)
  print(p)
  dev.off()
}

df<- gex_atac_meta
dt1 <- table(df$CellType_Annotation)
cells_include <- names(dt1)[dt1 > 100]
df <- df[df$CellType_Annotation %in% cells_include,]
props <- getTransformedProps(clusters = df$CellType_Annotation, sample = df$ID, transform = "asin")
df1 <- data.frame(dt$disease, dt$Sex)
rownames(df1) <- dt$ID
colnames(df1) <- c("disease", "sex")
df1 <- df1[colnames(props$Proportions),]
disease <- factor(df1$disease, levels = c("nd", "PD"))
sex <- factor(df1$sex)
design <- model.matrix(~ 0 + disease + sex)
colnames(design) <- c("nd", "PD", "sex")
mycontr <- makeContrasts(PD-nd, levels=design)
prop_res <- propeller.ttest(props, design = design, contrasts = mycontr, robust=TRUE, trend=FALSE, sort=TRUE)
prop_res$CellType <- rownames(prop_res)
prop_res <- as.data.table(prop_res)
prop_res[, significance := ifelse(
  FDR < 0.05,
  paste("FDR <", 0.05),
  "n.s."
)]
prop_res[, significance := factor(significance, levels = c(
  paste("FDR <", 0.05),
  "n.s."
))]

## Order the clusters by observed log2FD if requested.
# Ensure CellType is a factor and ordered by PropRatio
prop_res$CellType <- factor(prop_res$CellType, levels = prop_res$CellType[order(prop_res$PropRatio)])

# Generate the plot
p <- ggplot(prop_res, aes(x = CellType, y = PropRatio, color = significance)) +
  geom_point(size = 3) +  # Add size for better visibility
  theme_bw() +
  scale_color_manual(values = sig_colors) +
  coord_flip() +  # Flip axes for horizontal orientation
  theme(
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  ) +
  labs(
    title = paste0("Cell Type Proportion Ratios, PD vs nd"),
    x = "Cell Type",
    y = "Ratio of Cell Type Proportion: PD/nd",
    color = "Significance"
  ) + themeCorcesPubs()

filename <- "Refined_CellType_PropTest_SexCovariate.pdf"
pdf(filename)
print(p)
dev.off()

df<- gex_atac_meta
dt1 <- table(df$CellType_Annotation)
cells_include <- names(dt1)[dt1 > 100]
df <- df[df$CellType_Annotation %in% cells_include,]
props <- getTransformedProps(clusters = df$CellType_Annotation, sample = df$ID, transform = "asin")
df1 <- data.frame(dt$disease, dt$Sex)
rownames(df1) <- dt$ID
colnames(df1) <- c("disease", "sex")
df1 <- df1[colnames(props$Proportions),]
disease <- factor(df1$disease, levels = c("nd", "PD"))
sex <- factor(df1$sex)
design <- model.matrix(~ 0 + disease)
colnames(design) <- c("nd", "PD")
mycontr <- makeContrasts(PD-nd, levels=design)
prop_res <- propeller.ttest(props, design = design, contrasts = mycontr, robust=TRUE, trend=FALSE, sort=TRUE)
prop_res$CellType <- rownames(prop_res)
prop_res <- as.data.table(prop_res)
prop_res[, significance := ifelse(
  FDR < 0.05,
  paste("FDR <", 0.05),
  "n.s."
)]
prop_res[, significance := factor(significance, levels = c(
  paste("FDR <", 0.05),
  "n.s."
))]

## Order the clusters by observed log2FD if requested.
# Ensure CellType is a factor and ordered by PropRatio
prop_res$CellType <- factor(prop_res$CellType, levels = prop_res$CellType[order(prop_res$PropRatio)])

# Generate the plot
p <- ggplot(prop_res, aes(x = CellType, y = PropRatio, color = significance)) +
  geom_point(size = 3) +  # Add size for better visibility
  theme_bw() +
  scale_color_manual(values = sig_colors) +
  coord_flip() +  # Flip axes for horizontal orientation
  theme(
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  ) +
  labs(
    title = paste0("Cell Type Proportion Ratios, PD vs nd"),
    x = "Cell Type",
    y = "Ratio of Cell Type Proportion: PD/nd",
    color = "Significance"
  ) + themeCorcesPubs()

filename <- "Refined_CellType_PropTest_NoCovariate.pdf"
pdf(filename)
print(p)
dev.off()

df<- gex_atac_meta
dt1 <- table(df$broad)
cells_include <- names(dt1)[dt1 > 100]
df <- df[df$broad %in% cells_include,]
props <- getTransformedProps(clusters = df$broad, sample = df$ID, transform = "asin")
df1 <- data.frame(dt$disease, dt$Sex)
rownames(df1) <- dt$ID
colnames(df1) <- c("disease", "sex")
df1 <- df1[colnames(props$Proportions),]
disease <- factor(df1$disease, levels = c("nd", "PD"))
sex <- factor(df1$sex)
design <- model.matrix(~ 0 + disease + sex)
colnames(design) <- c("nd", "PD", "sex")
mycontr <- makeContrasts(PD-nd, levels=design)
prop_res <- propeller.ttest(props, design = design, contrasts = mycontr, robust=TRUE, trend=FALSE, sort=TRUE)
prop_res$CellType <- rownames(prop_res)
prop_res <- as.data.table(prop_res)
prop_res[, significance := ifelse(
  FDR < 0.05,
  paste("FDR <", 0.05),
  "n.s."
)]
prop_res[, significance := factor(significance, levels = c(
  paste("FDR <", 0.05),
  "n.s."
))]

## Order the clusters by observed log2FD if requested.
# Ensure CellType is a factor and ordered by PropRatio
prop_res$CellType <- factor(prop_res$CellType, levels = prop_res$CellType[order(prop_res$PropRatio)])

# Generate the plot
p <- ggplot(prop_res, aes(x = CellType, y = PropRatio, color = significance)) +
  geom_point(size = 3) +  # Add size for better visibility
  theme_bw() +
  scale_color_manual(values = sig_colors) +
  coord_flip() +  # Flip axes for horizontal orientation
  theme(
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  ) +
  labs(
    title = paste0("Cell Type Proportion Ratios, PD vs nd"),
    x = "Cell Type",
    y = "Ratio of Cell Type Proportion: PD/nd",
    color = "Significance"
  ) + themeCorcesPubs()

filename <- "Broad_CellType_PropTest_SexCovariate.pdf"
pdf(filename)
print(p)
dev.off()

df<- gex_atac_meta
dt1 <- table(df$broad)
cells_include <- names(dt1)[dt1 > 100]
df <- df[df$broad %in% cells_include,]
props <- getTransformedProps(clusters = df$broad, sample = df$ID, transform = "asin")
df1 <- data.frame(dt$disease, dt$Sex)
rownames(df1) <- dt$ID
colnames(df1) <- c("disease", "sex")
df1 <- df1[colnames(props$Proportions),]
disease <- factor(df1$disease, levels = c("nd", "PD"))
sex <- factor(df1$sex)
design <- model.matrix(~ 0 + disease)
colnames(design) <- c("nd", "PD")
mycontr <- makeContrasts(PD-nd, levels=design)
prop_res <- propeller.ttest(props, design = design, contrasts = mycontr, robust=TRUE, trend=FALSE, sort=TRUE)
prop_res$CellType <- rownames(prop_res)
prop_res <- as.data.table(prop_res)
prop_res[, significance := ifelse(
  FDR < 0.05,
  paste("FDR <", 0.05),
  "n.s."
)]
prop_res[, significance := factor(significance, levels = c(
  paste("FDR <", 0.05),
  "n.s."
))]

## Order the clusters by observed log2FD if requested.
# Ensure CellType is a factor and ordered by PropRatio
prop_res$CellType <- factor(prop_res$CellType, levels = prop_res$CellType[order(prop_res$PropRatio)])

# Generate the plot
p <- ggplot(prop_res, aes(x = CellType, y = PropRatio, color = significance)) +
  geom_point(size = 3) +  # Add size for better visibility
  theme_bw() +
  scale_color_manual(values = sig_colors) +
  coord_flip() +  # Flip axes for horizontal orientation
  theme(
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  ) +
  labs(
    title = paste0("Cell Type Proportion Ratios, PD vs nd"),
    x = "Cell Type",
    y = "Ratio of Cell Type Proportion: PD/nd",
    color = "Significance"
  ) + themeCorcesPubs()

filename <- "Broad_CellType_PropTest_NoCovariate.pdf"
pdf(filename)
print(p)
dev.off()




