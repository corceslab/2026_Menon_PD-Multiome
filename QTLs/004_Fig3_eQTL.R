# Script for Fig3 QTL plotting statistics
# Updated Jan 2026

library(data.table)
library(qvalue)
library(ArchR)
source("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Colors_Mapping.R")
source("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/plotting_helper_corces.R")

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/eQTLs")
celltypes <- read.table("celltypes_eqtl.txt")
for(i in c(celltypes$V1, "Inhibitory")){
  pcs <- list.files(path = paste0(i), pattern = "tensorQTL.txt.cis_qtl.txt.gz", full.names = T)
  for(j in pcs){
    dt <- data.frame(fread(j))
    cell <- i
    pc <- str_split(j, "_", simplify = T)[,2]
    outfile <- paste0(cell, "_", pc, "_sig_res.txt.gz")
    fdr <- 0.05
    
    if("qval" %ni% colnames(dt)){
      if(sum(is.na(dt$pval_beta)) == length(dt$pval_beta)){
        Q <- qvalue(dt[, 'pval_perm'])
        dt$qval <- signif(Q$qvalues, 6)
      }else{
        Q <- qvalue(dt[, 'pval_beta'])
        dt$qval <- signif(Q$qvalues, 6)
      }
      
      # determine global min(p) significance threshold and calculate nominal p-value threshold for each gene
      
      if(sum(is.na(dt$pval_beta)) != length(dt$pval_beta)){
        ub <- sort(dt[dt$qval > fdr, 'pval_beta'])[1]  # smallest p-value above FDR
        lb <- -sort(-dt[dt$qval <= fdr, 'pval_beta'])[1]  # largest p-value below FDR
        pthreshold <- (lb+ub)/2
        cat("  * min p-value threshold @ FDR ", fdr, ": ", pthreshold, "\n", sep="")
        dt[, 'pval_nominal_threshold'] <- signif(qbeta(pthreshold,
                                                       dt[, 'beta_shape1'], dt[, 'beta_shape2'], ncp=0, lower.tail=TRUE, log.p=FALSE), 6)
      }
    }
    print(cell)
    Q <- dt$qval
    cat("  * eGenes @ FDR ", fdr, ":   ", sum(dt[, 'qval']<fdr), "\n", sep="")
    sig <- dt[dt$qval <= fdr,]
    write.table(sig, paste0("tensorQTL_results/", outfile), quote = F, row.names = F, sep = "\t")
  }
}

setwd("tensorQTL_results/")
sig_res <- list.files(pattern = "_sig_res.txt.gz")
celltype <- c()
pc <- c()
sig <- c()
ns <- c()
nc <- c()
nv <- c()
gex_anno <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/GeneExpression_Objects/gex_anno3.rds")
meta <- gex_anno@meta.data
var <- read.table("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/WGS/Genotype/Ancestry_PCs/BANNER.PASS.ID.bim")
colnames(var) <- c("chr", "variant_id", "pm", "position", "ref", "alt")
all_eqtls <- data.frame()

for(i in sig_res){
  cell <- str_split(i, "_", simplify = T)[,1]
  print(cell)
  pca <- str_split(i, "_", simplify = T)[,2]
  dt <- fread(i)
  dt <- dt[rowSums(is.na(dt)) != ncol(dt), ]
  num_sig <- sum(dt$qval < 0.05)
  num_var <- length(unique(dt$variant_id))
  
  celltype <- c(cell, celltype)
  pc <- c(pca, pc)
  sig <- c(num_sig, sig)
  nv <- c(num_var, nv)
  
  cellt <- cell
  if(cell == 'RORB-Neuron'){
    cellt <- "GABA"
  }
  nsamples <- fread(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/eQTLs/", cellt, "/10_", cellt, "_cov.tsv"))
  samples_inc <- colnames(nsamples)[-1]
  nsamples <- dim(nsamples)[2]-1
  ns <- c(nsamples,ns)
  
  subg <- meta[meta$CellType_Annotation == cell & meta$ID %in% samples_inc,]
  if(cell == "Inhibitory"){
    subg <- meta[meta$CellType_Annotation %in% c("PVALB", "SST", "LAMP5", "VIP") & meta$ID %in% samples_inc,]
  }
  
  ncell <- dim(subg)[1]
  nc <- c(ncell, nc)
  
  
  if(!isEmpty(dt)){
    sm <- merge(dt, var, by = "variant_id")
    sm$CellType <- cell
    sm$PC <- pca
    all_eqtls <- bind_rows(all_eqtls, sm)
  }
}

#saveRDS(all_eqtls, "all_eqtls_FDR05.rds")

cell_colors <- c("Inhibitory"= "#00B26E", cell_colors)

df <- data.frame(celltype, pc, sig, nc, ns, nv)
df$pc <- gsub("pc","", df$pc)

p1 <- ggplot(df, aes(x = pc, y = sig, color = celltype)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_line(aes(group = celltype)) + 
  scale_color_manual(values = cell_colors) +  # Use a colorblind-friendly palette
  labs(
    title = "Significant Results by Principal Component Across Cell Types",
    x = "Principal Component",
    y = "Number of Significant Results",
    color = "Cell Type"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  )

p1 <- p1 + themeCorcesPubs()
pdf("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure3/eQTLs_PCs.pdf")
p1
dev.off()

df30 <- df[df$pc == "PC30",]

min_ns <- min(df30$ns)
max_ns <- max(df30$ns)
size_breaks <- c(min_ns, (min_ns + max_ns)/2, max_ns)

p2 <- ggplot(df30, aes(x = log(nc), y = sig, size = ns, color = celltype)) +
  geom_point(alpha = 0.7) +
  # Use breaks parameter to specify which values get displayed in the legend
  scale_size(range = c(0.5, 10), name = "ns", breaks = size_breaks) +
  labs(
    title = "eQTLs - Number of cells and samples",
    x = "log(Number of cells included)",
    y = "Number of significant eGenes",
    size = "Number of samples used",
    color = "Cell Type"
  ) +
  theme_minimal() + 
  scale_color_manual(values = cell_colors) + 
  themeCorcesPubs()

pdf("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure3/eQTLs_NumberCells.pdf")
p2
dev.off()

colnames(df30) <- c("Cell Type", 'PC', 'Number of eGenes', 'Number of cells', 'Number of samples', 'Number of unique QTLs')
write.table(df30, file = "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure3/eQTL_PC30.tsv", 
            quote = F, col.names = T, row.names = F)



## Collect GTEX
files <- list.files(path = "../GTEx_Analysis_v10_eQTL_updated/", pattern = ".eGenes.txt.gz", full.names = T)
all_gtex <- data.frame()
for(i in files){
  j <- fread(i)
  tissue <- str_split(i, "/", simplify = T)[,4]
  tissue <- gsub(".v10.eGenes.txt.gz", "", tissue)
  j$tissue <- tissue
  j <- j[j$qval <= 0.05,]
  all_gtex <- bind_rows(all_gtex, j)
}
#saveRDS(all_eqtls, "all_eqtls_FDR05.rds")

all_eqtls <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/eQTLs/tensorQTL_results/all_eqtls_FDR05.rds")
all_eqtls$variant_id_38 <- paste0(all_eqtls$variant_id,"_", all_eqtls$alt, "_", all_eqtls$ref, "_", "b38")
eq <- all_eqtls[all_eqtls$variant_id_38 %in% all_gtex$variant_id,]
eq <- eq[eq$PC == "PC30",]
eq <- eq[eq$qval <= 0.05,]
eqg <- merge(eq, all_gtex, by.x = "variant_id_38", by.y = "variant_id")

dt1 <- data.frame(table(eqg$tissue, eqg$CellType))
colnames(dt1) <- c("Tissue", "CellType", "NumberOfVariants")
dt1$CellType <- gsub("GABA", "RORB-Neuron", dt1$CellType)
dt1$CellType <- gsub("RORB-Neuron-Put", "GABA-Put", dt1$CellType)

p<-ggplot(dt1, aes(x=Tissue, y=NumberOfVariants, fill=CellType)) +
geom_bar(stat="identity")+scale_fill_manual(values = cell_colors) +  # Use a colorblind-friendly palette
  theme_minimal() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 10, angle = 90),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  )
p <- p + themeCorcesPubs()
pdf("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure3/eQTLs_GTEx.pdf")
p
dev.off()

neq <- all_eqtls[all_eqtls$variant_id_38 %ni% all_gtex$variant_id,]
neq <- neq[neq$PC == "PC30",]
neq <- neq[neq$qval <= 0.05,]

dt1 <- data.frame(table(neq$CellType))
colnames(dt1) <- c("CellType", "NumberOfVariants")
dt1$CellType <- gsub("GABA", "RORB-Neuron", dt1$CellType)

p3<-ggplot(dt1, aes(x=CellType, y=NumberOfVariants, fill=CellType)) +
  geom_bar(stat="identity")+scale_fill_manual(values = cell_colors) +  # Use a colorblind-friendly palette
  theme_minimal() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 10, angle = 90),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  )
p3 <- p3 + themeCorcesPubs()
pdf("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure3/eQTLs_notInGTEx.pdf")
p3
dev.off()

# Load required libraries
library(ggplot2)
library(dplyr)
library(reshape2) # For data reshaping

# Read in the data
all_eqtls <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/eQTLs/tensorQTL_results/all_eqtls_FDR05.rds")

# Create variant IDs compatible with GTEx format
all_eqtls$variant_id_38 <- paste0(all_eqtls$variant_id, "_", all_eqtls$alt, "_", all_eqtls$ref, "_", "b38")

# Filter for PC30 and significant eQTLs
all_eqtls_filtered <- all_eqtls[all_eqtls$PC == "PC30" & all_eqtls$qval <= 0.05, ]

# Identify overlapping variants
overlapping_variants <- all_eqtls_filtered$variant_id_38 %in% all_gtex$variant_id

# Create a category for each variant
all_eqtls_filtered$overlap_status <- ifelse(overlapping_variants, "GTEx_Overlap", "Unique")

# Count by cell type and overlap status
eqtl_counts <- as.data.frame(table(all_eqtls_filtered$CellType, all_eqtls_filtered$overlap_status))
colnames(eqtl_counts) <- c("CellType", "OverlapStatus", "Count")

# Apply cell type name corrections
eqtl_counts$CellType <- gsub("GABA", "RORB-Neuron", eqtl_counts$CellType)
eqtl_counts$CellType <- gsub("RORB-Neuron-Put", "GABA-Put", eqtl_counts$CellType)

# Order cell types by total number of eQTLs
cell_type_totals <- aggregate(Count ~ CellType, data = eqtl_counts, sum)
cell_type_totals <- cell_type_totals[order(-cell_type_totals$Count), ]
cell_order <- as.character(cell_type_totals$CellType)

# Set factor levels for proper ordering
eqtl_counts$CellType <- factor(eqtl_counts$CellType, levels = cell_order)
eqtl_counts$OverlapStatus <- factor(eqtl_counts$OverlapStatus, levels = c("Unique", "GTEx_Overlap"))

# Create stacked bar plot
p <- ggplot(eqtl_counts, aes(x = CellType, y = Count, fill = CellType, alpha = OverlapStatus)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = cell_colors) +
  scale_alpha_manual(values = c("Unique" = 0.5, "GTEx_Overlap" = 1.0),
                     name = "eQTL Type",
                     labels = c("Unique", "GTEx Overlap")) +
  labs(
    title = "Cell Type eQTLs: GTEx Overlap vs Unique",
    x = "Cell Type",
    y = "Number of eQTLs",
    fill = "Cell Type"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  ) +
  themeCorcesPubs()

# Alternative: If you want to show the actual counts in each category
p_labels <- p + 
  geom_text(aes(label = Count), 
            position = position_stack(vjust = 0.5),
            color = "white", 
            fontface = "bold",
            size = 3.5)

# Save the plots
pdf("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure3/eQTLs_GTEx_stacked.pdf", width = 10, height = 8)
print(p)
print(p_labels)
dev.off()

# Additional plot: Percentage stacked bar chart
eqtl_counts_wide <- reshape2::dcast(eqtl_counts, CellType ~ OverlapStatus, value.var = "Count")
eqtl_counts_wide$Total <- eqtl_counts_wide$Unique + eqtl_counts_wide$GTEx_Overlap
eqtl_counts_wide$Unique_Pct <- eqtl_counts_wide$Unique / eqtl_counts_wide$Total * 100
eqtl_counts_wide$GTEx_Pct <- eqtl_counts_wide$GTEx_Overlap / eqtl_counts_wide$Total * 100

eqtl_pct <- reshape2::melt(eqtl_counts_wide, 
                           id.vars = "CellType", 
                           measure.vars = c("Unique_Pct", "GTEx_Pct"),
                           variable.name = "OverlapStatus", 
                           value.name = "Percentage")

eqtl_pct$OverlapStatus <- gsub("_Pct", "", eqtl_pct$OverlapStatus)
eqtl_pct$CellType <- factor(eqtl_pct$CellType, levels = cell_order)
eqtl_pct$OverlapStatus <- factor(eqtl_pct$OverlapStatus, levels = c("Unique", "GTEx"))

p_pct <- ggplot(eqtl_pct, aes(x = CellType, y = Percentage, fill = CellType, alpha = OverlapStatus)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = cell_colors) +
  scale_alpha_manual(values = c("Unique" = 0.5, "GTEx" = 1.0),
                     name = "eQTL Type",
                     labels = c("Unique", "GTEx Overlap")) +
  labs(
    title = "Percentage of Cell Type eQTLs: GTEx Overlap vs Unique",
    x = "Cell Type",
    y = "Percentage of eQTLs",
    fill = "Cell Type"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  ) +
  themeCorcesPubs()

# Save percentage plot
pdf("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure3/eQTLs_GTEx_percentage.pdf", width = 10, height = 8)
print(p_pct)
dev.off()

cell_types <- unique(all_eqtls_filtered$CellType)
variant_lists <- list()

for (ct in cell_types) {
  variant_lists[[ct]] <- unique(all_eqtls_filtered$variant_id_38[all_eqtls_filtered$CellType == ct])
}

# Get the total number of unique variants for each cell type
variant_counts <- sapply(variant_lists, length)
print(variant_counts)

# Create a binary matrix for UpSet plot
# Each row is a variant, each column is a cell type
all_variants <- unique(all_eqtls_filtered$variant_id_38)
binary_matrix <- matrix(0, nrow = length(all_variants), ncol = length(cell_types))
colnames(binary_matrix) <- cell_types
rownames(binary_matrix) <- all_variants

for (i in 1:length(cell_types)) {
  ct <- cell_types[i]
  binary_matrix[variant_lists[[ct]], i] <- 1
}

# Convert to data frame for UpSetR
upset_data <- as.data.frame(binary_matrix)

# Create and save standard UpSet plot
pdf("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure3/eQTLs_UpSet_plot.pdf", width = 12, height = 8)
upset(upset_data, 
      nsets = length(cell_types),
      nintersects = 30,  # Show top 30 intersections
      order.by = "freq",  # Order by frequency
      mainbar.y.label = "Shared eQTL Variants",
      sets.x.label = "eQTLs per Cell Type",
      point.size = 3,
      line.size = 1)
dev.off()


celltypes <- c("Astrocyte", "Excitatory", "Granule", "Microglia", "Oligo", "OPC", "PVALB")
nc <- c()
proj <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds")
cells <- c()
ns <- c()
all_caqtls <- data.frame()
for(cell in celltypes){
  dt <- read.table(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs/results/", cell,"_RASQUAL_FDR_0.05.txt"), header = T)
  samples <- read.table(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs/", cell,"/samples_include.txt"))
  ncell <- sum((proj$CellType_Annotation == cell & proj$ID %in% samples$V1))
  cells <- c(cells, ncell)
  nc <- c(nc, sum(dt$keep))
  ns <- c(ns, length(samples$V1))
  dt$CellType <- cell
  all_caqtls <- bind_rows(dt, all_caqtls)
}
df <- data.frame(celltypes, nc, ns, cells)


p2 <- ggplot(df, aes(x = log(cells), y = nc, color = celltypes, size = ns)) +
  geom_point(alpha = 0.7) +
  scale_size(range = c(0.5, 10), name = "ns", breaks = size_breaks) +
  labs(
    title = "caQTLs - Number of cells and QTLs",
    x = "log(Number of cells included)",
    y = "Number of significant eGenes",
    color = "Cell Type"
  ) +
  theme_minimal() + 
  scale_color_manual(values = cell_colors) + 
  themeCorcesPubs()

pdf("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure3/caQTLs_nCells_nSig.pdf")
p2
dev.off()



# Combine both datasets' 'ns' values to create a unified scaling
all_ns_values <- c(df30$ns, df$ns)
min_ns <- min(all_ns_values)
max_ns <- max(all_ns_values)
size_breaks <- c(min_ns, (min_ns + max_ns)/2, max_ns)

# Plot 1: eQTLs
p1 <- ggplot(df30, aes(x = log10(nc), y = sig, size = ns, color = celltype)) +
  geom_point(alpha = 0.7) +
  # Use limits to ensure identical mapping of values to sizes
  scale_size_continuous(range = c(2, 10), name = "ns", 
                        breaks = size_breaks,
                        limits = c(min_ns, max_ns)) +
  labs(
    title = "eQTLs - Number of cells and samples",
    x = "log(Number of cells included)",
    y = "Number of significant eGenes",
    size = "Number of samples used",
    color = "Cell Type"
  ) +
  theme_minimal() + 
  scale_color_manual(values = cell_colors) + 
  themeCorcesPubs()

# Plot 2: caQTLs
p2 <- ggplot(df, aes(x = log10(cells), y = nc, color = celltypes, size = ns)) +
  geom_point(alpha = 0.7) +
  # Use the same scale_size with identical limits
  scale_size_continuous(range = c(2, 10), name = "ns", 
                        breaks = size_breaks,
                        limits = c(min_ns, max_ns)) +
  labs(
    title = "caQTLs - Number of cells and QTLs",
    x = "log(Number of cells included)",
    y = "Number of significant eGenes",
    color = "Cell Type"
  ) +
  theme_minimal() + 
  scale_color_manual(values = cell_colors) + 
  themeCorcesPubs()
