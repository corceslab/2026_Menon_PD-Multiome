# Script for marker gene heatmap for Figure 1
# Updated Jan 2026

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

library(tidyverse)
library(pheatmap)
library(scales)
library(Seurat)
library(ArchR)

# marker genes
marker_genes <- c("CD163", "MBP", "TAGLN", "AQP4", "GAD2", "VCAN", 
                  "SLC17A7", "GAD1", "TH", "PVALB", "SST", "LAMP5", 
                  "VIP", "DRD1", "DRD2", "PROX1", "NRGN", "THEMIS", 
                  "RORB", "CUX2", "SLN", "SMYD1", "FABP7", "SOX2", 
                  "PPP1R17", "P2RY12", "NEUROD1", "NEUROD6")

calculate_celltype_averages <- function(data_matrix) {
  # Handle Seurat object if provided
  if (inherits(data_matrix, "Seurat")) {
    data_matrix <- data_matrix@assays$RNA@data
  }
  
  # Convert sparse matrix to regular matrix if needed
  if (inherits(data_matrix, "dgCMatrix")) {
    data_matrix <- as.matrix(data_matrix)
  }
  
  # Get column names and split into individual and cell type
  col_names <- colnames(data_matrix)
  col_split <- strsplit(col_names, "_")
  
  # Extract celltype from the split (assuming format is individual_celltype)
  celltypes <- sapply(col_split, function(x) {
    if(length(x) >= 2) {
      paste(x[2:length(x)], collapse = "_")
    } else {
      NA
    }
  })
  
  # Create a mapping from column index to celltype
  celltype_map <- data.frame(
    column_idx = 1:length(col_names),
    celltype = celltypes,
    stringsAsFactors = FALSE
  )
  
  # Get unique cell types
  unique_celltypes <- unique(celltypes[!is.na(celltypes)])
  
  # Initialize result matrix
  result <- matrix(0, nrow = nrow(data_matrix), ncol = length(unique_celltypes))
  rownames(result) <- rownames(data_matrix)
  colnames(result) <- unique_celltypes
  
  # Calculate averages for each cell type using base R
  for (ct in unique_celltypes) {
    # Get columns for this cell type
    ct_cols <- celltype_map$column_idx[celltype_map$celltype == ct]
    
    # Calculate mean across these columns
    if (length(ct_cols) > 0) {
      result[, ct] <- rowMeans(data_matrix[, ct_cols, drop = FALSE])
    }
  }
  
  return(result)
}

create_expression_heatmap <- function(avg_expression, 
                                      genes_to_plot = marker_genes,
                                      gene_order = NULL,  # Custom gene order
                                      celltype_order = NULL,  # Custom cell type order
                                      scaling = "row",  # Options: "none", "row", "column"
                                      filename = NA) {
  
  # Subset to specified genes
  available_genes <- intersect(genes_to_plot, rownames(avg_expression))
  missing_genes <- setdiff(genes_to_plot, rownames(avg_expression))
  
  if (length(missing_genes) > 0) {
    warning("The following genes were not found in the data: ", 
            paste(missing_genes, collapse = ", "))
  }
  
  avg_expression <- avg_expression[available_genes, , drop = FALSE]
  
  # Apply scaling if requested
  if (scaling == "row") {
    # Z-score scaling by row (genes)
    scaled_data <- t(scale(t(avg_expression)))
  } else if (scaling == "column") {
    # Z-score scaling by column (cell types)
    scaled_data <- scale(avg_expression)
  } else {
    scaled_data <- avg_expression
  }
  
  # Create annotation for mean expression
  row_means <- rowMeans(avg_expression)
  row_annotation <- data.frame(
    "Mean CPM" = row_means,
    row.names = rownames(scaled_data)
  )
  
  # Create balanced legend breaks and labels
  max_abs_val <- max(abs(scaled_data))
  min_val <- -max_abs_val
  max_val <- max_abs_val
  
  # Create more breaks for a smoother legend
  breaks_seq <- seq(min_val, max_val, length.out = 7)
  breaks_labels <- round(breaks_seq, 1)
  
  # Create annotation colors
  annotation_colors <- list(
    "Mean CPM" = colorRampPalette(c("white", "forestgreen"))(50)
  )
  
  # Handle custom ordering
  if (!is.null(gene_order)) {
    # Verify all genes exist
    missing_ordered_genes <- setdiff(gene_order, rownames(scaled_data))
    if (length(missing_ordered_genes) > 0) {
      warning("The following genes from gene_order were not found in the data: ", 
              paste(missing_ordered_genes, collapse = ", "))
    }
    # Subset and order genes
    available_ordered_genes <- intersect(gene_order, rownames(scaled_data))
    scaled_data <- scaled_data[available_ordered_genes, , drop = FALSE]
    row_annotation <- row_annotation[available_ordered_genes, , drop = FALSE]
    cluster_rows <- FALSE  # Disable clustering when custom order is provided
  } else {
    cluster_rows <- TRUE
  }
  
  if (!is.null(celltype_order)) {
    # Verify all cell types exist
    missing_celltypes <- setdiff(celltype_order, colnames(scaled_data))
    if (length(missing_celltypes) > 0) {
      warning("The following cell types from celltype_order were not found in the data: ", 
              paste(missing_celltypes, collapse = ", "))
    }
    # Subset and order cell types
    available_celltypes <- intersect(celltype_order, colnames(scaled_data))
    scaled_data <- scaled_data[, available_celltypes, drop = FALSE]
    cluster_cols <- FALSE  # Disable clustering when custom order is provided
  } else {
    cluster_cols <- TRUE
  }
  
  # Calculate cell sizes to achieve roughly 5x5 inch heatmap
  n_rows <- nrow(scaled_data)
  n_cols <- ncol(scaled_data)
  cellwidth <- 5 / n_cols * 30  # Convert to points (roughly)
  cellheight <- 5 / n_rows * 30 # Convert to points (roughly)
  
  # Create the heatmap
  p <- pheatmap(
    mat = scaled_data,
    scale = "none",  # We handled scaling above
    cluster_rows = cluster_rows,
    cluster_cols = cluster_cols,
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    breaks = seq(min_val, max_val, length.out = 101),  # Ensure balanced breaks
    annotation_row = row_annotation,
    annotation_colors = annotation_colors,
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize = 5.25,
    fontsize_row = 5.25,
    fontsize_col = 5.25,
    cellwidth = cellwidth,
    cellheight = cellheight,
    legend_breaks = breaks_seq,
    legend_labels = as.character(breaks_labels),
    main = ""
  )
  
  # Save to file if filename provided
  if (!is.na(filename)) {
    pdf(filename, width = 5, height = 5)
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
    dev.off()
  }
  
  return(p)
}

# Gene order
gene_order <- c(
  # Astrocyte
  "AQP4",
  # Bergmann-Glia
  "FABP7",
  # Oligo
  "MBP", 
  # OPC
  "VCAN",
  # Microglia
  "P2RY12",
  # PV-Macrophages
  "CD163",
  # SMC
  "TAGLN",
  # Capillary
  "FLT1",
  # Fibroblast
  "ZSCAN4",
  # PV-Fibroblast
  "FBLN2",
  # T-cell
  "SKAP1",
  # Ependymal
  "CLDN5",
  # Pericyte
  "RGS5",
  # Inhibitory
  "GAD1", "PVALB", "SST", "VIP", "LAMP5",
  # Chandelier
  "COL15A1",
  # GABA-Put
  "GLP1R",
  # GABA-SN
  "SOX14",
  # Excitatory neurons
  "SLC17A7",
  # RORB 
  "RORB",
  # Dopaminergic neurons
  "TH", 
  # DRD1
  "DRD1", 
  # DRD2
  "DRD2",
  # Purkinje
  "PPP1R17",
  # Golgi 
  "CALB2",
  # Granule
  "RBFOX3",
  # MLI
  "NXPH1", "SORCS3"
)

# Cell type order
celltype_order <- c("Astrocyte", "Bergmann-Glia", "Oligo", "OPC", "Microglia", 
                    "PV-Macrophage",
                    "SMC", "Capillary", "Fibroblast", "PV-Fibroblast", "T-cell", 
                    "Ependymal", "Pericyte",
                    "PVALB", "SST", "VIP", "LAMP5", "Chandelier", "GABA-Put", "GABA-SN", "Excitatory", 
                    "RORB-Neuron", "Dopaminergic", "DRD1-MSNs", "DRD2-MSNs", "DRD1-DRD2-MSNs", 
                    "Purkinje", "Golgi", "Granule", "MLI")

# Load data
#seu <- readRDS(paste0(PDM_FINAL, "/GeneExpression/RNA_objects/gex_anno_celltype.rds"))
#pseudo <- AggregateExpression(seu, group.by = c("ID", "CellType_Annotation"), return.seurat = T)
#pseudo <- NormalizeData(pseudo, normalization.method = 'RC', scale.factor = 1e6)
data <- pseudo@assays$RNA$data
avg_exp <- calculate_celltype_averages(data)

# Create and save heatmap
p1 <- create_expression_heatmap(avg_exp,
                                genes_to_plot = gene_order,
                                gene_order = gene_order,
                                celltype_order = celltype_order,
                                scaling = "row")

pdf(file = "Figure1/Heatmap_GeneExpression.pdf")
p1
dev.off()


proj1 <- readRDS(paste0(PDM_ROOT, "/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds"))
peaks <- getPeakSet(proj1)
og_names <- unique(names(peaks))
bgdpeaks <- readRDS(paste0(PDM_ROOT, "/Curated_Final/ArchROutput/Background-Peaks.rds"))

all_enrichment <- data.frame()
for(i in og_names){
  peaks1 <- peaks[names(peaks)==i] 
  enrich <- customEnrichment(ranges = peaks1,matches = getMatches(proj1), bgdPeaks = bgdpeaks)
  enrich <- enrich[,c("Enrichment", "mlog10p", "mlog10Padj")]
  colnames(enrich) <- paste0(i, "_", colnames(enrich))
  enrich$TF <- rownames(enrich)
  if (nrow(all_enrichment) == 0) {
    all_enrichment <- enrich
  } else {
    all_enrichment <- merge(as.data.frame(all_enrichment), as.data.frame(enrich), by='TF', all=TRUE)
  }
}

rownames(all_enrichment) <- all_enrichment$TF
columns_plot <- grep("mlog10Padj", colnames(all_enrichment))
plotting_enrichment <- all_enrichment[,columns_plot]
colnames(plotting_enrichment) <- gsub("_mlog10Padj", "", colnames(plotting_enrichment))
plotting_enrichment <- plotting_enrichment[rowSums(plotting_enrichment) > 0,]

motifs_to_plot <- c()
n <- 1
for(i in og_names){
  print(i)
  vals <- plotting_enrichment[,i]
  names(vals) <- rownames(plotting_enrichment)
  print(vals[order(vals, decreasing = T)][1:n])
  m <- names(vals[order(vals, decreasing = T)][1:n])
  motifs_to_plot <- c(m, motifs_to_plot)
}

colnames(plotting_enrichment)[27] <- "RORB-Neuron"
colnames(plotting_enrichment)[24] <- "Bergmann-Glia"
motifs_to_plot <- unique(motifs_to_plot)
plotting_enrichment <- plotting_enrichment[motifs_to_plot,]
heatmap(as.matrix(plotting_enrichment))

scaled_data <- scale(plotting_enrichment)
scaled_data <- t(scale(t(plotting_enrichment)))

row_annotation <- data.frame(
    row.names = rownames(scaled_data)
  )
  
  # Create simplified legend breaks and labels
max_val <- round(max(scaled_data))
min_val <- round(min(scaled_data))
  
  # Create annotation colors
cluster_rows <- TRUE
available_celltypes <- intersect(celltype_order, colnames(scaled_data))
scaled_data <- scaled_data[, available_celltypes, drop = FALSE]
cluster_cols <- FALSE  # Disable clustering when custom order is provided

  # Calculate cell sizes to achieve roughly 5x5 inch heatmap
n_rows <- nrow(scaled_data)
n_cols <- ncol(scaled_data)
cellwidth <- 5 / n_cols * 30  # Convert to points (roughly)
cellheight <- 5 / n_rows * 30 # Convert to points (roughly)
  
  # Create the heatmap
p <- pheatmap(
    mat = scaled_data,
    scale = "none",  # We handled scaling above
    cluster_rows = cluster_rows,
    cluster_cols = cluster_cols,
    color = colorRampPalette(c("white", "blue", "purple"))(50),
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize = 5.25,
    fontsize_row = 5.25,
    fontsize_col = 5.25,
    cellwidth = cellwidth,
    cellheight = cellheight,
    legend_breaks = c(min_val, 0, max_val),
    legend_labels = c(as.character(min_val), "0", as.character(max_val)),
    main = ""
  )

pdf(file = "Figure1/Heatmap_TFMotif.pdf")
p
dev.off()
