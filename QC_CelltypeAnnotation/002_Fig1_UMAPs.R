# Script to plot UMAPs
# Updated Jan 2026

library(ggrastr)
library(BuenColors)
library(ArchR)
library(Seurat)


proj <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds")
gex <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/GeneExpression_Objects/gex_anno3.rds")
old_gex <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/gex_wCellTypes.rds")

source("plotting_helper_corces.R")
source("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Colors_Mapping.R")


# Fix some metadata inconsistencies
gex$CellType_Annotation <- gsub("DRD1/DRD2-MSNs", "DRD1-DRD2-MSNs", gex$CellType_Annotation)
proj$CellType_Annotation <- gsub("DRD1/DRD2-MSNs", "DRD1-DRD2-MSNs", proj$CellType_Annotation)
proj$broad <- mapLabels(proj$CellType_Annotation, broad_cells)
gex$broad <- mapLabels(gex$CellType_Annotation, broad_cells)
dt <- read.table("Final_Objects/Metadata/MAPT_haplotype_status.tsv", header = T, sep = '\t')
gex$DISEASE <- mapLabels(gex$ID, dt$disease, dt$ID)
proj$DISEASE <- mapLabels(proj$ID, dt$disease, dt$ID)
gex@reductions$umap.full.all <- old_gex@reductions$umap.full.all
metadata <- fread("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Metadata/BANNER_PD_CohortMetadata.csv")
metadata$ID <- gsub("-", "", metadata$CaseID)
metadata$ID <- paste0("BANN", metadata$ID)
proj$Sex <- mapLabels(proj$ID, as.character(metadata$gender), metadata$ID)
proj$Sex <- gsub("1", "Male", proj$Sex)
proj$Sex <- gsub("2", "Female", proj$Sex)
gex$Sex <- mapLabels(gex$ID, as.character(metadata$gender), metadata$ID)
gex$Sex <- gsub("1", "Male", gex$Sex)
gex$Sex <- gsub("2", "Female", gex$Sex)

create_umap_plot <- function(umap_data, 
                             color_column, 
                             color_values = NULL, 
                             filename, 
                             title = NULL, 
                             legend_position = "right",
                             point_size = 0.000000000001, 
                             point_alpha = 0.02) {
  p <- ggplot(shuf(umap_data)) +
    theme_void() +
    theme(legend.title = element_blank()) + 
    geom_point_rast(aes(x = UMAP1,
                        y = UMAP2,
                        color = !!sym(color_column)), 
                    shape = 16,
                    size = point_size, 
                    alpha = point_alpha) +
    coord_fixed(ratio = 1) +
    {if(!is.null(color_values)) scale_color_manual(values = color_values)} +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))
  
  p <- p + 
    guides(color = guide_legend(override.aes = list(shape = 15, size = 5, alpha = 1))) +
    themeCorcesPubs() +
    theme(aspect.ratio = 1,
          legend.position = legend_position)
  
  pdf(filename)
  print(p)
  dev.off()
  
  return(p)
}

#UMAP directory
setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure1/UMAPs")

# Prepare ATAC UMAP datasets
umap_atac <- proj@embeddings$UMAP$df
colnames(umap_atac) <- c("UMAP1", "UMAP2")

# Prepare RNA UMAP datasets
umap_rna <- as.data.frame(gex@reductions$umap.full.all@cell.embeddings)
colnames(umap_rna) <- c("UMAP1", "UMAP2")

# ATAC UMAP plots
create_umap_plot(
  transform(umap_atac, broad = proj$broad), 
  "broad", 
  broad_colors, 
  'ATAC_UMAP_ColoredbyBroad.pdf'
)

create_umap_plot(
  transform(umap_atac, cell = proj$CellType_Annotation), 
  "cell", 
  cell_colors, 
  'ATAC_UMAP_ColoredbyCellRefined.pdf'
)

create_umap_plot(
  transform(umap_atac, ID = proj$ID), 
  "ID", 
  filename = 'ATAC_UMAP_ColoredbyID.pdf',
  legend_position = "none"
)

create_umap_plot(
  transform(umap_atac, disease = proj$DISEASE), 
  "disease", 
  disease_colors, 
  'ATAC_UMAP_ColoredbyDisease.pdf'
)

create_umap_plot(
  transform(umap_atac, 
            region = mapLabels(proj$REGION, names(region_abbrev), region_abbrev)), 
  "region", 
  region_colors, 
  'ATAC_UMAP_ColoredbyRegion.pdf'
)

create_umap_plot(
  transform(umap_atac, Sex = proj$Sex), 
  "Sex", 
  sex_colors, 
  'ATAC_UMAP_ColoredbySex.pdf'
)


# RNA UMAP plots
create_umap_plot(
  transform(umap_rna, celltypes = gex$CellType_Annotation), 
  "celltypes", 
  cell_colors, 
  'RNA_UMAP_ColoredbyCellRefined.pdf'
)

create_umap_plot(
  transform(umap_rna, broad = gex$broad), 
  "broad", 
  broad_colors, 
  'RNA_UMAP_ColoredbyBroad.pdf'
)

create_umap_plot(
  transform(umap_rna, ID = gex$ID), 
  "ID", 
  filename = 'RNA_UMAP_ColoredbyID.pdf',
  legend_position = "none"
)

create_umap_plot(
  transform(umap_rna, disease = gex$DISEASE), 
  "disease", 
  disease_colors, 
  'RNA_UMAP_ColoredbyDisease.pdf'
)

create_umap_plot(
  transform(umap_rna, 
            region = mapLabels(gex$REGION, names(region_abbrev), region_abbrev)), 
  "region", 
  region_colors, 
  'RNA_UMAP_ColoredbyRegion.pdf'
)

create_umap_plot(
  transform(umap_rna, Sex = gex$Sex), 
  "Sex", 
  sex_colors, 
  'RNA_UMAP_ColoredbySex.pdf'
)

create_umap_plot(
  transform(umap_rna, Batch = gex$orig.ident), 
  "Batch", 
  filename = 'RNA_UMAP_ColoredbyID.pdf',
  legend_position = "none"
)

# Multiome UMAP
umap_atac_gex <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Figures/umap_gex_atac.rds")
gex_metadata <- gex@meta.data
gex_atac_meta <- gex_metadata[rownames(umap_atac_gex),]
umap_atac_gex$regions <- mapLabels(rownames(umap_atac_gex), gex_atac_meta$REGION, rownames(gex_atac_meta))
umap_atac_gex$regions <- mapLabels(umap_atac_gex$regions, names(region_abbrev), region_abbrev)

create_umap_plot(
  transform(umap_atac_gex, celltypes = gex_atac_meta$CellType_Annotation), 
  "celltypes", 
  cell_colors, 
  'Multiome_UMAP_ColoredbyCellRefined.pdf',
  point_size = 0.1,
  point_alpha = 0.01
)

create_umap_plot(
  transform(umap_atac_gex, broad = gex_atac_meta$broad), 
  "broad", 
  broad_colors, 
  'Multiome_UMAP_ColoredbyBroad.pdf',
  point_size = 0.1,
  point_alpha = 0.01
)

create_umap_plot(
  transform(umap_atac_gex, ID = gex_atac_meta$ID), 
  "ID", 
  filename = 'Multiome_UMAP_ColoredbyID.pdf',
  legend_position = "none"
)

create_umap_plot(
  transform(umap_atac_gex, disease = gex_atac_meta$DISEASE), 
  "disease", 
  disease_colors, 
  'Multiome_UMAP_ColoredbyDisease.pdf'
)

create_umap_plot(
  transform(umap_atac_gex, 
            region = mapLabels(gex_atac_meta$REGION, names(region_abbrev), region_abbrev)), 
  "region", 
  region_colors, 
  'Multiome_UMAP_ColoredbyRegion.pdf'
)

create_umap_plot(
  transform(umap_atac_gex, Sex = gex_atac_meta$Sex), 
  "Sex", 
  sex_colors, 
  'Multiome_UMAP_ColoredbySex.pdf'
)


# Save objects so that updated metadata is available
#saveRDS(gex, "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/GeneExpression_Objects/gex_anno3.rds")
#saveRDS(gex_atac_meta, "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Metadata/gex_atac_metadata.rds")
#saveArchRProject(proj, outputDirectory = "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/")









