# Script for regional subclustering across cell types
# Updated Jan 2026

library(ggrastr)
library(BuenColors)
library(ArchR)
library(Seurat)
library(tidyr)
library(forcats)
library(dplyr)
library(data.table)
library(hdWGCNA)
library(enrichR)
library(scCustomize)
options(future.globals.maxSize = 5e9)

#proj <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds")
#gex <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/GeneExpression_Objects/gex_anno3.rds")
#dt <- read.table("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Metadata/MAPT_haplotype_status.tsv", header = T, sep = '\t')
#gex_atac_metadata <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Metadata/gex_atac_metadata.rds")
#BANNER_PD_CohortMetadata <- fread("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Metadata/BANNER_PD_CohortMetadata.csv")

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/")
source("plotting_helper_corces.R")
source("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Colors_Mapping.R")

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure1/Regional_SubClustering/")

names(region_colors) <- mapLabels(names(region_colors), region_abbrev)

cells <- c("OPC", "Capillary", "Microglia", "Astrocyte")
for(cell in cells){
  seu <- readRDS(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/CellTypes/", cell, "_Harmony_GEX.rds"))
  umap_seu <- as.data.frame(seu@reductions$harmony_umap@cell.embeddings)
  
  colnames(umap_seu) <- c("UMAP1", "UMAP2")
  #seu <- FindClusters(seu, resolution = 0.2, cluster.name = "harmony_clusters_0.2")
  #seu$Clusters <- seu$harmony_clusters_0.2
  
  #cols <- DiscretePalette_scCustomize(num_colors = length(unique(seu$Clusters)), palette = "varibow")
  #names(std_palettes$choir) <- as.numeric(names(std_palettes$choir)) - 1
  p1 <- DimPlot(seu, reduction = "harmony_umap", group.by = "Clusters", cols = std_palettes$choir, alpha = 0.8, label = F) + NoAxes() + ggtitle(NULL) + themeCorcesPubs()
  ggsave(filename = paste0(cell, "_Subclusters.pdf"), p1, width = 5, height = 5)
  
  names(region_colors) <- mapLabels(names(region_colors), region_abbrev)
  p2 <- DimPlot(seu, reduction = "harmony_umap", group.by = "REGION", cols = region_colors, alpha = 0.8) + NoAxes() + ggtitle(NULL) +  themeCorcesPubs()
  ggsave(filename = paste0(cell, "_Regions.pdf"), p2, width = 5, height = 5)
  
  # Get the data
  data <- table(seu$Clusters, seu$REGION)
  data <- as.matrix(data)
  
  # Step 1: Normalize for differences in total cells per sample/region
  # Calculate total cells per region
  region_totals <- colSums(data)
  
  # Create a normalization factor (you can adjust this based on your preference)
  norm_factor <- min(region_totals) / region_totals
  
  # Apply normalization to account for sample size differences
  normalized_data <- t(t(data) * norm_factor)
  
  # Step 2: Calculate the percentage of each cluster composed of cells from each region
  cluster_percentages <- t(apply(normalized_data, 1, function(x) x/sum(x) * 100))
  order_c <- c("CBL","CING","MTG","PUT","SN")
  # Generate the heatmap
  #blue_colors <- colorRampPalette(colors = c("white", "aliceblue", "lightskyblue", "royalblue", "navy"))(100)
  
  # Order your data if needed
  cluster_percentages <- cluster_percentages[,order_c]
  
  # Calculate percentages
  cluster_percentages <- t(apply(normalized_data, 1, function(x) x/sum(x) * 100))
  
  # Define region order
  order_c <- c("CBL","CING","MTG","PUT","SN")
  
  # Ensure all columns exist before reordering
  existing_cols <- intersect(colnames(cluster_percentages), order_c)
  cluster_percentages <- cluster_percentages[, existing_cols]
  
  # Cap any values above 85 to exactly 85
  #cluster_percentages[cluster_percentages > 85] <- 85
  
  # Create a custom version of the comet palette
  custom_comet_colors <- c("#E6E7E8", "#3A97FF", "#8816A7", "black")
  
  # Create a two-part color ramp
  color_func1 <- colorRampPalette(custom_comet_colors[1:3])
  color_func2 <- colorRampPalette(custom_comet_colors[3:4])
  
  # Generate 50 colors for each part
  colors_part1 <- color_func1(50)
  colors_part2 <- color_func2(50)
  
  # Combine to get full palette with purple at position 50 of the color scale
  custom_palette <- c(colors_part1, colors_part2)
  
  # Create breaks from 0 to 85 (100 steps)
  breaks_seq <- seq(0, 90, length.out = 101)
  legend_breaks <- seq(0, 90, by = 30)  
  
  # Generate the heatmap
  p3 <- pheatmap(t(cluster_percentages),
                 cluster_rows = FALSE,
                 cluster_cols = FALSE,
                 display_numbers = FALSE,
                 main = "Cluster Residence by Region (%)",
                 fontsize_number = 8,
                 number_format = "%.1f",
                 number_color = "black", 
                 treeheight_row = 0, 
                 treeheight_col = 0, 
                 angle_col = "0",
                 color = custom_palette,
                 breaks = breaks_seq,
                 legend = TRUE,
                 legend_breaks = legend_breaks,
                 legend_labels = as.character(legend_breaks),
                 heatmap_legend_param = list(
                   title = "% of Cluster",
                   at = legend_breaks,
                   labels = as.character(legend_breaks),
                   legend_height = unit(4, "cm")
                 ))
  
  # Save to PDF
  pdf(paste0(cell, "_ClusterRegionHeatmap.pdf"))
  print(p3)
  dev.off()
  
  #saveRDS(p3, paste0(cell, "_ClusterRegionHeatmap.rds"))
  
  Idents(seu) <- "Clusters"
  seu.markers <- FindAllMarkers(seu, only.pos = TRUE)
  seu.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1)
  seu.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 2) %>%
    ungroup() -> top2
  
  pdf(paste0(cell,"_MarkerGenes.pdf"))
  p1 <- DoHeatmap(seu, features = top2$gene, group.colors = std_palettes$choir, angle = 0, size = 2.5, 
                  cells = Random_Cells_Downsample(seurat_object = seu,num_cells = 150, allow_lower = T)) +  
    scale_fill_gradient(low="white", high="forestgreen") + themeCorcesPubs()
  p1
  dev.off()
  
  avg_exp <- AggregateExpression(seu, group.by = c("Clusters", "ID"), return.seurat = T)
  Idents(avg_exp) <- "Clusters"
  seu.markers <- FindAllMarkers(avg_exp, only.pos = TRUE)
  
  # Filter and store the filtered markers
  filtered.markers <- seu.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1)
  
  # Get top 2 genes per cluster sorted by avg_log2FC
  top2 <- filtered.markers %>%
    group_by(cluster) %>%
    arrange(desc(avg_log2FC), .by_group = TRUE) %>%
    slice_head(n = 2) %>%
    ungroup()
  
  # Get the list of marker genes
  marker_genes <- unique(top2$gene)
  
  # Extract the RNA slot which contains the averaged expression values
  avg_exp <- AggregateExpression(seu, group.by = c("Clusters"), return.seurat = T)
  avg_exp_matrix <- avg_exp$RNA$scale.data
  avg_exp_matrix <- avg_exp_matrix[marker_genes,]
  
  #cols <- DiscretePalette_scCustomize(num_colors = length(unique(seu$Clusters)), palette = "varibow")
  colnames(avg_exp_matrix) <- gsub("g", "", colnames(avg_exp_matrix))
  pdf(paste0(cell,"_AveragedMarkerGenes.pdf"))
  # Create a heatmap of the averaged expression
  max_abs_value <- max(abs(avg_exp_matrix), na.rm = TRUE)
  breaks_range <- seq(-3, 3, length.out = 101)
  
  # Use the same color palette from your example
  original_palette <- colorRampPalette(c("navy", "white", "firebrick3"))(100)
  
  p1 <- pheatmap::pheatmap(
    avg_exp_matrix,
    color = original_palette,
    breaks = breaks_range,  # Use symmetric breaks around zero
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    fontsize_row = 8,
    fontsize_col = 8,
    treeheight_row = 0, 
    treeheight_col = 0, 
    main = paste0(cell, " - Averaged Marker Gene Expression by Cluster")
  )
  p1
  dev.off()
  
  #proj <- readRDS(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/hdWGCNA/hdWGCNA_objects/Pseudobulks/",cell,"pseudobulk_hdWGCNA_object.rds"))
  #proj <- AddMetaData(proj, seu@meta.data)
  #MEs <- GetMEs(proj, harmonized=TRUE)
  #modules <- GetModules(proj)
  #mods <- levels(modules$module); mods <- mods[mods != 'grey']
  # add hMEs to Seurat meta-data:
  #proj@meta.data <- cbind(proj@meta.data, MEs)
  #proj <- ResetModuleNames(
  #  proj,
  #  new_name = paste0(cell,"-M")
  #)
  #MEs <- GetMEs(proj, harmonized=TRUE)
  #modules <- GetModules(proj)
  #mods <- levels(modules$module); mods <- mods[mods != 'grey']
  # add hMEs to Seurat meta-data:
  #proj@meta.data <- cbind(proj@meta.data, MEs)
  
  #p <- DotPlot(proj, features=mods, group.by = 'Clusters')
  # flip the x/y axes, rotate the axis labels, and change color scheme:
  #p <- p +
  #  RotatedAxis() +
  #  scale_color_gradient2(high='red', mid='grey95', low='blue')
  # plot output
  #p
  #p +theme(axis.text.x = element_text(angle = 90))
  
  #p1 <- scCustomize::Clustered_DotPlot(proj, group.by = "Clusters", features = mods, colors_use_idents = cols, x_lab_rotate = 0, plot_km_elbow = F)
  #pdf(file = paste0(cell,"_Modules_DotPlot.pdf"))
  #p1
  #dev.off()
  
  #saveRDS(p1, file = paste0(cell,"_Modules_DotPlot.rds"))
  
  #dbs <- c('GO_Biological_Process_2023')
  # perform enrichment tests
  #proj <- RunEnrichr(
  #  proj,
  #  dbs=dbs,
  #  max_genes = 100 # use max_genes = Inf to choose all genes
  #)
  # retrieve the output table
  # enrich_df <- GetEnrichrTable(proj)
  # # look at the results
  # head(enrich_df)
  # 
  # enrich_df_sig <- enrich_df[enrich_df$Adjusted.P.value <= 0.05,]
  # eb <- enrich_df_sig[enrich_df_sig$db == "GO_Biological_Process_2023",]
  # 
  # processed_data <- eb %>%
  #   group_by(module) %>%
  #   arrange(dplyr::desc(Combined.Score)) %>%
  #   slice_head(n = 1) %>%
  #   ungroup() %>%
  #   # Create a factor for Term that preserves the order we want
  #   mutate(
  #     module = factor(module, levels = unique(module)),
  #     Term = factor(Term, levels = Term[order(module, dplyr::desc(Combined.Score))])
  #   )
  # 
  # # Create the dotplot with modules on x-axis
  # p2 <- ggplot(processed_data, 
  #              aes(x = module, 
  #                  y = Term,
  #                  size = Combined.Score,
  #                  fill = Odds.Ratio)) +
  #   geom_point(shape = 21, color = "black") +
  #   scale_size_continuous(range = c(4, 12), name = "Combined Score") +
  #   scale_fill_gradient(low = "navy", high = "yellow", name = "Odds Ratio") +
  #   labs(x = "Module",
  #        y = "GO Term",
  #        title = "GO Term Enrichment Analysis") +
  #   theme_minimal() +
  #   theme(
  #     axis.text.y = element_text(size = 10),
  #     axis.text.x = element_text(angle = 45, hjust = 1),
  #     plot.margin = margin(1, 1, 1, 1, "cm"),
  #     legend.position = "right",
  #     panel.grid.major = element_line(color = "gray90"),
  #     panel.grid.minor = element_line(color = "gray95")
  #   ) +
  #   # Ensure all labels are visible
  #   scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 30))
  # 
  # 
  # ggsave(paste0(cell, "_Modules_enrichment_dotplot_noformatting.pdf"), p2, width = 12, height = 12)
  # 
  # p2 <- p2 + themeCorcesPubs()
  # # Save the plot
  # ggsave(paste0(cell,"_Modules_enrichment_dotplot.pdf"),p2, width = 12, height = 12)
  
  #saveRDS(seu, paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/CellTypes/", cell, "_Harmony_GEX.rds"))
}



cell <- "Oligo"
seu <- readRDS(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/CellTypes/", cell, "_Harmony_GEX.rds"))
DefaultAssay(seu) <- "sketch"
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:30)
seu <- FindClusters(seu, resolution = 0.2, cluster.name = "harmony_clusters_0.2")
seu$Clusters <- seu$harmony_clusters_0.2

seu <- ProjectData(
  object = seu,
  assay = "RNA",
  full.reduction = "harmony.full",
  sketched.assay = "sketch",
  sketched.reduction = "harmony.full",
  dims = 1:50,
  refdata = list(cluster_full = "Clusters")
)
# now that we have projected the full dataset, switch back to analyzing all cells
DefaultAssay(seu) <- "RNA"

cols <- DiscretePalette_scCustomize(num_colors = length(unique(seu$cluster_full)), palette = "varibow")
p1 <- DimPlot(seu, reduction = "umap.harmony.full", group.by = "cluster_full", cols = cols, alpha = 0.8) + NoAxes() + ggtitle(NULL)
ggsave(filename = paste0(cell, "_Subclusters.pdf"), p1, width = 5, height = 5)

names(region_colors) <- mapLabels(names(region_colors), region_abbrev)
p2 <- DimPlot(seu, reduction = "umap.harmony.full", group.by = "REGION", cols = region_colors, alpha = 0.8) + NoAxes() + ggtitle(NULL)
ggsave(filename = paste0(cell, "_Regions.pdf"), p2, width = 5, height = 5)

# Get the data
data <- table(seu$cluster_full, seu$REGION)
data <- as.matrix(data)

# Step 1: Normalize for differences in total cells per sample/region
# Calculate total cells per region
region_totals <- colSums(data)

# Create a normalization factor (you can adjust this based on your preference)
norm_factor <- min(region_totals) / region_totals

# Apply normalization to account for sample size differences
normalized_data <- t(t(data) * norm_factor)

# Step 2: Calculate the percentage of each cluster composed of cells from each region
cluster_percentages <- t(apply(normalized_data, 1, function(x) x/sum(x) * 100))

# Generate the heatmap
p3 <- pheatmap(t(cluster_percentages),
               cluster_rows = TRUE,
               cluster_cols = FALSE,
               display_numbers = FALSE,
               main = "Cluster Residence by Region (%)",
               fontsize_number = 8,
               number_format = "%.1f",
               number_color = "black", 
               treeheight_row = 0, 
               treeheight_col = 0, 
               angle_col = "0",
               heatmap_legend_param = list(title = "% of Cluster"))
pdf(paste0(cell, "_ClusterRegionHeatmap.pdf"))
p3
dev.off()

DefaultAssay(seu) <- "sketch"
Idents(seu) <- "cluster_full"
seu.markers <- FindAllMarkers(seu, only.pos = TRUE, assay = 'sketch')
seu.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)
seu.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2

pdf(paste0(cell,"_MarkerGenes.pdf"))
p1 <- DoHeatmap(seu, assay = 'sketch', features = top2$gene, group.colors = cols, angle = 0, size = 2.5) +  
  scale_fill_gradient(low="white", high="blue") + themeCorcesPubs()
p1
dev.off()

proj <- readRDS(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/hdWGCNA/hdWGCNA_objects/Pseudobulks/",cell,"pseudobulk_hdWGCNA_object.rds"))
DefaultAssay(seu) <- "RNA"
proj <- AddMetaData(proj, seu@meta.data)
MEs <- GetMEs(proj, harmonized=TRUE)
modules <- GetModules(proj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']
# add hMEs to Seurat meta-data:
proj@meta.data <- cbind(proj@meta.data, MEs)
proj <- ResetModuleNames(
  proj,
  new_name = paste0(cell,"-M")
)
MEs <- GetMEs(proj, harmonized=TRUE)
modules <- GetModules(proj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']
# add hMEs to Seurat meta-data:
proj@meta.data <- cbind(proj@meta.data, MEs)

p <- DotPlot(proj, features=mods, group.by = 'Clusters')
# flip the x/y axes, rotate the axis labels, and change color scheme:
p <- p +
  RotatedAxis() +
  scale_color_gradient2(high='red', mid='grey95', low='blue')
# plot output
p
p +theme(axis.text.x = element_text(angle = 90))

p1 <- scCustomize::Clustered_DotPlot(proj, group.by = "Clusters", features = mods, colors_use_idents = cols, x_lab_rotate = 0, plot_km_elbow = F)
pdf(file = paste0(cell,"_Modules_DotPlot.pdf"))
p1
dev.off()

dbs <- c('GO_Biological_Process_2023')
# perform enrichment tests
proj <- RunEnrichr(
  proj,
  dbs=dbs,
  max_genes = 100 # use max_genes = Inf to choose all genes
)
# retrieve the output table
enrich_df <- GetEnrichrTable(proj)
# look at the results
head(enrich_df)

enrich_df_sig <- enrich_df[enrich_df$Adjusted.P.value <= 0.05,]
eb <- enrich_df_sig[enrich_df_sig$db == "GO_Biological_Process_2023",]

processed_data <- eb %>%
  group_by(module) %>%
  arrange(dplyr::desc(Combined.Score)) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  # Create a factor for Term that preserves the order we want
  mutate(
    module = factor(module, levels = unique(module)),
    Term = factor(Term, levels = Term[order(module, dplyr::desc(Combined.Score))])
  )

# Create the dotplot with modules on x-axis
p2 <- ggplot(processed_data, 
             aes(x = module, 
                 y = Term,
                 size = Combined.Score,
                 fill = Odds.Ratio)) +
  geom_point(shape = 21, color = "black") +
  scale_size_continuous(range = c(4, 12), name = "Combined Score") +
  scale_fill_gradient(low = "navy", high = "yellow", name = "Odds Ratio") +
  labs(x = "Module",
       y = "GO Term",
       title = "GO Term Enrichment Analysis") +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.margin = margin(1, 1, 1, 1, "cm"),
    legend.position = "right",
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_line(color = "gray95")
  ) +
  # Ensure all labels are visible
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 30))


ggsave(paste0(cell, "_Modules_enrichment_dotplot_noformatting.pdf"), p2, width = 12, height = 12)

p2 <- p2 + themeCorcesPubs()
# Save the plot
ggsave(paste0(cell,"_Modules_enrichment_dotplot.pdf"),p2, width = 12, height = 12)

saveRDS(seu, paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/CellTypes/", cell, "_Harmony_GEX.rds"))

for(cell in cells){
  cell_atac <- readRDS(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/CellType_Projects/",cell,"/Save-ArchR-Project.rds"))
  cell_atac <- addTileMatrix(cell_atac, binarize = F, force = T)
  cell_atac <- addIterativeLSI(
    ArchRProj = cell_atac,
    useMatrix = "TileMatrix",
    name = "IterativeLSI",
    iterations = 2,
    clusterParams = list( #See Seurat::FindClusters
      resolution = c(0.2),
      sampleCells = 10000,
      n.start = 10
    ),
    varFeatures = 25000,
    dimsToUse = 1:30
  )
  cell_atac <- addUMAP(cell_atac)
  cell_atac <- addHarmony(cell_atac)
  cell_atac <- addUMAP(cell_atac, name = "UMAP_Harmony_ATAC", reducedDims = "Harmony")
  cell_atac_gex <- cell[cell$cellNames %in% colnames(seu),]
  #cell_atac_gex$RNA_clusters <- mapLabels(cell_atac_gex$cellNames, as.character(seu$Clusters), colnames(cell_atac_gex))
  cell_atac_gex <- addIterativeLSI(
    ArchRProj = cell_atac_gex,
    useMatrix = "TileMatrix",
    name = "IterativeLSI_cell",
    iterations = 2,
    clusterParams = list( #See Seurat::FindClusters
      resolution = c(0.2),
      sampleCells = 10000,
      n.start = 10
    ),
    varFeatures = 25000,
    dimsToUse = 1:30, force = T
  )
  cell_atac_gex <- addHarmony(cell_atac_gex, reducedDims = "IterativeLSI_cell", force = T)
  cell_atac_gex <- addUMAP(cell_atac_gex, name = "UMAP_Harmony_ATAC_GEX", reducedDims = "Harmony", force = T)
  
  # umap_atac_gex <- cell_atac_gex@embeddings$UMAP_Harmony_ATAC_GEX$df 
  # colnames(umap_atac_gex) <- c("UMAP1", "UMAP2")
  # umap_atac_gex$clusters <- cell_atac_gex$RNA_clusters
  # p4 <- ggplot(shuf(umap_atac_gex)) +
  #   theme_void() +
  #   theme(legend.title=element_blank()) + 
  #   geom_point_rast(aes(x = UMAP1,
  #                       y = UMAP2,
  #                       color = clusters), shape = 16,
  #                   size = 0.5) +
  #   coord_fixed(ratio = 1) +
  #   scale_color_manual(values = cols) + 
  #   guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))
  # 
  # p4 <- p4 + guides(color = guide_legend(override.aes = list(shape = 15, size = 5, alpha = 1))) +
  #   theme(aspect.ratio = 1) +  # Makes the plot square
  #   theme(legend.position = "right",  # Moves the legend to the right
  #         legend.box.margin = margin(0, 0, 0, 10)) + themeCorcesPubs()
  # 
  # filename <- paste0(cell,"_ATAC_subclusters.pdf")
  # pdf(filename)
  # print(p4)
  # dev.off()
  
  saveArchRProject(cell_atac_gex, outputDirectory = paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/ChromatinAccessibility/CellType_Projects/", cell,"_GEX_ATAC"))
}



## Redoing cluster heatmaps so that the regions are in the same order
cells <- c("OPC", "Microglia", "Astrocyte", "Capillary")
for(cell in cells){
  seu <- readRDS(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/CellTypes/", cell, "_Harmony_GEX.rds"))
  Idents(seu) <- "Clusters"
  seu.markers <- FindAllMarkers(seu, only.pos = TRUE)
  seu.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1)
  seu.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 2) %>%
    ungroup() -> top2
  cols <- DiscretePalette_scCustomize(num_colors = length(unique(seu$Clusters)), palette = "varibow")
  
  pdf(paste0(cell,"_MarkerGenes.pdf"))
  p1 <- DoHeatmap(seu, features = top2$gene, group.colors = cols, angle = 0, size = 2.5, 
                  cells = Random_Cells_Downsample(seurat_object = seu,num_cells = 150, allow_lower = T)) +  
    scale_fill_gradient(low="white", high="blue") + themeCorcesPubs()
  print(p1)
  dev.off()
  saveRDS(p1, paste0(cell,"_MarkerGenes.rds"))
}


cells <- c("OPC", "Microglia", "Astrocyte", "Capillary")
for(cell in cells) {
  seu <- readRDS(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/CellTypes/", cell, "_Harmony_GEX.rds"))
  Idents(seu) <- "Clusters"
  
  # Calculate average expression per cluster for these marker genes
  # Create a data frame to store the average expression values
  avg_exp <- AggregateExpression(seu, group.by = c("Clusters", "ID"), return.seurat = T)
  Idents(avg_exp) <- "Clusters"
  seu.markers <- FindAllMarkers(avg_exp, only.pos = TRUE)
  
  # Filter and store the filtered markers
  filtered.markers <- seu.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1)
  
  # Get top 2 genes per cluster sorted by avg_log2FC
  top2 <- filtered.markers %>%
    group_by(cluster) %>%
    arrange(desc(avg_log2FC), .by_group = TRUE) %>%
    slice_head(n = 2) %>%
    ungroup()
  
  # Get the list of marker genes
  marker_genes <- unique(top2$gene)
  
  # Extract the RNA slot which contains the averaged expression values
  avg_exp <- AggregateExpression(seu, group.by = c("Clusters"), return.seurat = T)
  avg_exp_matrix <- avg_exp$RNA$scale.data
  avg_exp_matrix <- avg_exp_matrix[marker_genes,]
  
  cols <- DiscretePalette_scCustomize(num_colors = length(unique(seu$Clusters)), palette = "varibow")
  colnames(avg_exp_matrix) <- gsub("g", "", colnames(avg_exp_matrix))
  pdf(paste0(cell,"_AveragedMarkerGenes.pdf"))
  # Create a heatmap of the averaged expression
  max_abs_value <- max(abs(avg_exp_matrix), na.rm = TRUE)
  breaks_range <- seq(-max_abs_value, max_abs_value, length.out = 101)

  # Use the same color palette from your example
  original_palette <- colorRampPalette(c("navy", "white", "firebrick3"))(100)

  p1 <- pheatmap::pheatmap(
    avg_exp_matrix,
    color = original_palette,
    breaks = breaks_range,  # Use symmetric breaks around zero
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    fontsize_row = 8,
    fontsize_col = 8,
    treeheight_row = 0, 
    treeheight_col = 0, 
    main = paste0(cell, " - Averaged Marker Gene Expression by Cluster")
  )
    p1
    dev.off()
  
  # Save the plot - note that pheatmap returns a different type of object
  # so we need to capture it differently
    #saveRDS(p1, paste0(cell,"_AveragedMarkerGenes.rds"))
}




