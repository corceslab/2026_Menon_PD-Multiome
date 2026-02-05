# script for dopaminergic neuron subclustering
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

proj <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds")
gex <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/GeneExpression_Objects/gex_anno3.rds")
dt <- read.table("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Metadata/MAPT_haplotype_status.tsv", header = T, sep = '\t')
gex_atac_metadata <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Metadata/gex_atac_metadata.rds")
BANNER_PD_CohortMetadata <- fread("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Metadata/BANNER_PD_CohortMetadata.csv")

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/")
source("plotting_helper_corces.R")
source("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Colors_Mapping.R")

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure1/Dopaminergic_Subclustering")

dopa <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/CellTypes/Dopaminergic_Harmony_GEX.rds")
umap_dopa <- as.data.frame(dopa@reductions$harmony_umap@cell.embeddings)
#dopa_colors <- c("#FF6666", "#66B2FF", "#FF9966", "#52D452", "#8C00FF", "#FFD700", "#FF4500", "#7B68EE", "#FF69B4", "#40E0D0")

colors_set2_extended <- c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f", "#e5c494", "#b3b3b3", "#80b1d3", "#bebada")
dopa_colors <- colors_set2_extended
colnames(umap_dopa) <- c("UMAP1", "UMAP2")
umap_dopa$clusters <- as.integer(dopa$harmony_clusters_0.05)
p3 <- ggplot(shuf(umap_dopa)) +
  theme_void() +
  theme(legend.title=element_blank()) + 
  geom_point(aes(x = UMAP1,
                      y = UMAP2,
                      color = clusters), shape = 16,
                  size = 1.5) +
  coord_fixed(ratio = 1) +
  scale_color_manual(values = std_palettes$choir) + 
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))

p3 <- p3 + guides(color = guide_legend(override.aes = list(shape = 15, size = 5, alpha = 1))) +
  theme(aspect.ratio = 1) +  # Makes the plot square
  theme(legend.position = "right",  # Moves the legend to the right
        legend.box.margin = margin(0, 0, 0, 10)) + themeCorcesPubs()


filename <- "Dopa_RNA_subclusters.pdf"
pdf(filename)
print(p3)
dev.off()

Dopaminergic_Harmony_GEX <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/CellTypes/Dopaminergic_Harmony_GEX.rds")
dopa <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/CellType_Projects/Dopaminergic/Save-ArchR-Project.rds")
dopa <- addTileMatrix(dopa, binarize = F, force = T)
dopa <- addIterativeLSI(
  ArchRProj = dopa,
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
dopa <- addUMAP(dopa)
dopa <- addHarmony(dopa)
dopa <- addUMAP(dopa, name = "UMAP_Harmony_Dopa", reducedDims = "Harmony")
dopa_atac_gex <- dopa[dopa$cellNames %in% colnames(Dopaminergic_Harmony_GEX),]
dopa_atac_gex$RNA_clusters <- mapLabels(dopa_atac_gex$cellNames, as.character(Dopaminergic_Harmony_GEX$harmony_clusters_0.05), colnames(Dopaminergic_Harmony_GEX))
dopa_atac_gex <- addIterativeLSI(
  ArchRProj = dopa_atac_gex,
  useMatrix = "TileMatrix",
  name = "IterativeLSI_dopa",
  iterations = 2,
  clusterParams = list( #See Seurat::FindClusters
  resolution = c(0.2),
  sampleCells = 10000,
  n.start = 10
  ),
  varFeatures = 25000,
  dimsToUse = 1:30, force = T
  )
dopa_atac_gex <- addHarmony(dopa_atac_gex, reducedDims = "IterativeLSI_dopa", force = T)
dopa_atac_gex <- addUMAP(dopa_atac_gex, name = "UMAP_Harmony_Dopa", reducedDims = "Harmony", force = T)

umap_dopa_atac <- dopa_atac_gex@embeddings$UMAP_Harmony_Dopa$df 
colnames(umap_dopa_atac) <- c("UMAP1", "UMAP2")
umap_dopa_atac$clusters <- dopa_atac_gex$RNA_clusters
p4 <- ggplot(shuf(umap_dopa_atac)) +
  theme_void() +
  theme(legend.title=element_blank()) + 
  geom_point_rast(aes(x = UMAP1,
                      y = UMAP2,
                      color = clusters), shape = 16,
                  size = 1.5) +
  coord_fixed(ratio = 1) +
  scale_color_manual(values = dopa_colors) + 
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))

p4 <- p4 + guides(color = guide_legend(override.aes = list(shape = 15, size = 5, alpha = 1))) +
  theme(aspect.ratio = 1) +  # Makes the plot square
  theme(legend.position = "right",  # Moves the legend to the right
        legend.box.margin = margin(0, 0, 0, 10)) + themeCorcesPubs()

filename <- "Dopa_ATAC_subclusters.pdf"
pdf(filename)
print(p4)
dev.off()

saveArchRProject(dopa_atac_gex, outputDirectory = "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/ChromatinAccessibility/CellType_Projects/Dopaminergic_GEX_ATAC")

proj <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/hdWGCNA/hdWGCNA_objects/Pseudobulks/Dopaminergicpseudobulk_hdWGCNA_object.rds")

MEs <- GetMEs(proj, harmonized=TRUE)
modules <- GetModules(proj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']
# add hMEs to Seurat meta-data:
proj@meta.data <- cbind(proj@meta.data, MEs)
proj <- ResetModuleNames(
  proj,
  new_name = "Dopaminergic-M"
)
MEs <- GetMEs(proj, harmonized=TRUE)
modules <- GetModules(proj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']
# add hMEs to Seurat meta-data:
proj@meta.data <- cbind(proj@meta.data, MEs)

p <- DotPlot(proj, features=mods, group.by = 'harmony_clusters_0.05')
# flip the x/y axes, rotate the axis labels, and change color scheme:
p <- p +
RotatedAxis() +
scale_color_gradient2(high='red', mid='grey95', low='blue')
# plot output
p
p +theme(axis.text.x = element_text(angle = 90))
colors_set2_extended <- c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f", "#e5c494", "#b3b3b3", "#80b1d3", "#bebada")

p1 <- scCustomize::Clustered_DotPlot(proj, features = mods, colors_use_idents = std_palettes$choir, x_lab_rotate = 0, plot_km_elbow = F, 
                                     colors_use_exp = colorRampPalette(c("navy", "white", "firebrick3"))(50))
pdf(file = "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure1/Dopaminergic_Subclustering/Dopa_Modules_DotPlot.pdf", width = 10, height = 5)
p1
dev.off()

dbs <- c('GO_Biological_Process_2025','GO_Cellular_Component_2025','GO_Molecular_Function_2025', "WikiPathways_2024_Human",
         "Reactome_Pathways_2024")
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

enrich_df_sig <- enrich_df[enrich_df$Adjusted.P.value <= 0.1,]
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


ggsave("Figure1/Dopaminergic_Subclustering/Dopa_Modules_enrichment_dotplot_noformatting.pdf", p2, width = 12, height = 12)

p2 <- p2 + themeCorcesPubs()
# Save the plot
ggsave("Figure1/Dopaminergic_Subclustering/Dopa_Modules_enrichment_dotplot.pdf",p2, width = 12, height = 12)


Idents(dopa) <- "harmony_clusters_0.05"
dopa.markers <- FindAllMarkers(dopa, only.pos = TRUE)
dopa.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1)
dopa.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 2) %>%
  ungroup() -> top2

pdf("Figure1/Dopaminergic_Subclustering/Dopa_MarkerGenes.pdf")
p1 <- DoHeatmap(dopa, features = top2$gene, group.colors = std_palettes$choir, angle = 0, size = 2.5, 
                cells = Random_Cells_Downsample(seurat_object = dopa,num_cells = 150, allow_lower = T)) +  
  scale_fill_gradient(low="white", high="blue") + themeCorcesPubs()
p1
dev.off()


cpm_palette <- colorRampPalette(c("#edf8fb", "#b2e2e2", "#66c2a4", "#2ca25f"))
pdf("AGTR1_FeaturePlot.pdf")
FeaturePlot(object = dopa1, features = "AGTR1", cols = cpm_palette(50))
dev.off()

desired_order <- c(
"Dopaminergic-M14", "Dopaminergic-M5", "Dopaminergic-M13", "Dopaminergic-M2",
"Dopaminergic-M1", "Dopaminergic-M8", "Dopaminergic-M15", "Dopaminergic-M7",
"Dopaminergic-M4", "Dopaminergic-M9", "Dopaminergic-M10", "Dopaminergic-M6",
"Dopaminergic-M11", "Dopaminergic-M12", "Dopaminergic-M3"
)
# Check modules exist in the data
print(setdiff(desired_order, unique(enrich_df$module)))  # Should be empty
# Select top term per module
top_terms <- enrich_df %>%
  filter(module %in% desired_order) %>%
  group_by(module) %>%
  slice_max(order_by = Combined.Score, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    module = factor(module, levels = desired_order),
    Term_Label = paste0(module, "\n", Term)
    ) %>%
arrange(module)
# Set Term_Label as ordered factor
top_terms$Term_Label <- factor(top_terms$Term_Label, levels = top_terms$Term_Label)
# Pivot to long format
df_combined <- top_terms %>%
  select(Term_Label, Combined.Score) %>%
  mutate(Metric = "Combined Score", Value = Combined.Score)
df_odds <- top_terms %>%
  select(Term_Label, Odds.Ratio) %>%
  mutate(Metric = "Odds Ratio", Value = Odds.Ratio)
df_padj <- top_terms %>%
  select(Term_Label, Adjusted.P.value) %>%
  mutate(Metric = "Adjusted P-value", Value = -log10(Adjusted.P.value + 1e-10))
long_data <- bind_rows(df_combined, df_odds, df_padj)
# Plot heatmap
p1 <- ggplot() +
  geom_tile(data = filter(long_data, Metric == "Combined Score"),
            aes(x = Metric, y = Term_Label, fill = Value)) +
  scale_fill_gradientn(colors = colorRampPalette(c("white", "blue"))(50),
                       name = "Combined Score") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = filter(long_data, Metric == "Odds Ratio"),
            aes(x = Metric, y = Term_Label, fill = Value)) +
  scale_fill_gradientn(colors = colorRampPalette(c("white", "purple"))(50),
                       name = "Odds Ratio") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = filter(long_data, Metric == "Adjusted P-value"),
            aes(x = Metric, y = Term_Label, fill = Value)) +
  scale_fill_gradientn(colors = colorRampPalette(c("white", "blue", "purple"))(50),
                       name = "-log10(padj)") +
  theme_minimal() +
  labs(x = NULL, y = NULL, title = "Top GO Term per Module") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8), panel.grid = element_blank())
pdf("GOTerms_combinedscore_oddsratio_heatmap.pdf")
p1
dev.off()



