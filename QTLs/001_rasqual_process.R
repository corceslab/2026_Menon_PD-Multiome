# Script used to preprocess data for RASQUAL analysis for caQTL calling 
# Updated Jan 2026

options(scipen = 100)
library(data.table)
library(readr)
library(rasqualTools)
library(tidyverse)
library(data.table)

proj1 <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds")
cell_types <- unique(proj1$CellType_Annotation)
# Add the broad cell type, Inhibitory Neurons
cell_types <- c(cell_types, "Inhibitory")

Granges2saf <- function(gr) {
  GeneID <- paste(GenomicRanges::seqnames(gr), GenomicRanges::start(gr), sep = ":")
  GeneID <- paste(GeneID, GenomicRanges::end(gr), sep = "-")
  saf.columns <- list(GeneID = GeneID,
                      Chr = GenomicRanges::seqnames(gr),
                      Start = GenomicRanges::start(gr),
                      End = GenomicRanges::end(gr),
                      Strand = GenomicRanges::strand(gr))
  saf <- do.call(S4Vectors::DataFrame, saf.columns)
  saf.name <- paste0(deparse(substitute(gr)), ".saf")
  write.table(saf, file = saf.name, row.names = FALSE, col.names = TRUE,
              quote = FALSE, sep = "\t")
  return(saf)
}

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs/SAFs")
for(i in cell_types){
  j <- gsub("-", ".", i)
  peak_file <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/GRanges/", j, "-reproduciblePeaks.gr.rds")
  gr <- readRDS(peak_file)
  saf <- Granges2saf(gr)
  write.table(saf, file=paste0(i,"_peak_set.saf"), quote=F, sep="\t", row.names=F, col.names=T)
}


setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs")
dt <- data.frame(table(proj1$ID, proj1$CellType_Annotation))
colnames(dt) <- c("ID", "CellType", "Number")
for(i in cell_types[1:30]){
  dir.create(i)
  dt1 <- dt[dt$CellType == i,]
  IDs_include <- unique(dt1[dt1$Number >= 100,]$ID)
  IDs_exclude <- unique(dt1[dt1$Number < 100,]$ID)
  write.table(IDs_exclude, file = paste0(i, "/samples_exclude.txt"), quote = F, row.names = F, col.names = F)
  write.table(IDs_include, file = paste0(i, "/samples_include.txt"), quote = F, row.names = F, col.names = F)
  
  dir_merged <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/10X_SplitBams/Merged_Split_Bams_ATAC//", i, "/")
  bann_m <- paste0(dir_merged, IDs_include, "_",i,"_merged.sort.bam")
  write.table(bann_m, file = paste0(i, "/bam.list"), quote = F, col.names = F, row.names = F)
}

# Inhibitory
i <- "Inhibitory"
dir.create(i)
inhibitory_celltypes <- c("VIP", "SST", "PVALB", "LAMP5")
proj2 <- proj1[proj1$CellType_Annotation %in% inhibitory_celltypes,]
dt_inhibitory <- table(proj2$ID)
IDs_include <-  names(dt_inhibitory)[dt_inhibitory >= 100]
IDs_exclude <-  names(dt_inhibitory)[dt_inhibitory < 100]
write.table(IDs_exclude, file = paste0(i, "/samples_exclude.txt"), quote = F, row.names = F, col.names = F)
write.table(IDs_include, file = paste0(i, "/samples_include.txt"), quote = F, row.names = F, col.names = F)

dir_merged <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/10X_SplitBams/Merged_Split_Bams_ATAC//", i, "/")
bann_m <- paste0(dir_merged, IDs_include, "_",i,"_merged.sort.bam")
write.table(bann_m, file = paste0(i, "/bam.list"), quote = F, col.names = F, row.names = F)


# Creating covariate tables
bann <- read.table("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/QTLs/samples.txt")
bann <- bann$V1

celltypes_to_include <- c()
for(i in cell_types){
  setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs")
  filename <- paste0(i, "/samples_include.txt")
  if(file.size(filename) != 0L){
    celltypes_to_include <- c(i, celltypes_to_include)
    samples_included <- read.table(filename)$V1
    BANNER_PD_CohortMetadata <- read_csv("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Metadata/BANNER_PD_CohortMetadata.csv")
    metadata <- BANNER_PD_CohortMetadata %>% arrange(factor(BannerID, levels = bann))
    metadata <- metadata[, c("gender", "PMI", "expired_age", "Unified LB Stage")]
    metadata$`Unified LB Stage`[grepl("No", metadata$`Unified LB Stage`)] <- 0
    metadata$`Unified LB Stage`[grepl("Predominant", metadata$`Unified LB Stage`)] <- 1
    metadata$`Unified LB Stage`[grepl("Limbic", metadata$`Unified LB Stage`)] <- 2
    metadata$`Unified LB Stage`[grepl("Neocortical", metadata$`Unified LB Stage`)] <- 3
    rownames(metadata) <- bann
    
    pca_data <- read.table("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/WGS/SHAPEIT5/Ancestry_PC/population_structure.eigenvec", header=FALSE)
    colnames(pca_data)[3:ncol(pca_data)] <- paste0("PC", 1:(ncol(pca_data)-2))
    rownames(pca_data) <- pca_data$V1
    pca_data <- pca_data[, c("PC1", "PC2", "PC3", "PC4", "PC5")]
    metadata_comb <- cbind(metadata, pca_data)
    metadata_comb <- metadata_comb[samples_included,]
    
    write.table(metadata_comb, paste0(i,"/X.txt"), row.names =F, col.names = F, quote = F, sep = '\t')
    
    setwd(i)
    x <- read.table("X.txt", as.is = T)
    xtxt <- "X.txt"
    xbin=gsub("txt", "bin", xtxt)
    fxbin=file(xbin,"wb")
    writeBin(as.double(c(as.matrix(x))), fxbin)
    close(fxbin)
  }
}

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/QTLs")
write.table(celltypes_to_include, "caQTL_celltypes.txt", quote = F, row.names = F, col.names = F)

celltypes <- read.table("caQTL_celltypes.txt")$V1
setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs")

celltypes_with_enough_samples <- c()
for(cell_type in celltypes[14:24]){
  print(paste0("Processing cell type: ", cell_type))
  
  # Read samples to include (this must exist and have samples)
  samples_include_path <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs/",cell_type, "/samples_include.txt")
  if (!file.exists(samples_include_path)) {
    print(paste0("Missing samples_include.txt for ", cell_type))
    next
  }
  samples_to_include <- read.table(samples_include_path)
  if(length(samples_to_include$V1) < 10) {
    print(paste0("Not enough samples for ", cell_type, " (", length(samples_to_include$V1), " samples)"))
    next
  }
  
  # Read samples to exclude (can be empty)
  samples_exclude_path <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs/",cell_type, "/samples_exclude.txt")
  cols_to_exclude <- character(0)  # default empty
  
  # Setup ATAC directory path (needed before the exclude check)
  atac_dir <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/10X_SplitBams/Merged_Split_Bams_ATAC/", cell_type)
  
  if (file.exists(samples_exclude_path) && file.size(samples_exclude_path) > 0) {
    samples_to_exclude <- read.table(samples_exclude_path)
    if(cell_type == "Inhibitory") {
      cols_to_exclude <- paste0(atac_dir, "/", samples_to_exclude$V1, "_", cell_type ,".sort.bam")
    } else {
      cols_to_exclude <- paste0(atac_dir, "/", samples_to_exclude$V1, "_", cell_type ,"_merged.sort.bam")
    }
  }
  
  counts <- fread(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs/", cell_type, "/", cell_type, ".peaks_countMatrix.txt"))
  counts <- as_tibble(counts)
  
  # Generate column names for included samples
  if(cell_type == "Inhibitory") {
    cols_inc <- paste0(atac_dir, "/", samples_to_include$V1, "_", cell_type ,".sort.bam")
  } else {
    cols_inc <- paste0(atac_dir, "/", samples_to_include$V1, "_", cell_type ,"_merged.sort.bam")
  }
  
  # Only exclude columns if there are any to exclude
  if(length(cols_to_exclude) > 0) {
    counts <- counts[,! names(counts) %in% cols_to_exclude, drop = F]
  }
  
  coln <- c("Geneid", "Chr", "Start", "End", "Strand", "Length", cols_inc)
  counts <- counts[,coln]
  
  j <- gsub("-", ".", cell_type)
  gr <- readRDS(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/GRanges/", j, "-reproduciblePeaks.gr.rds"))
  #Important gc content of each peak
  #Add gc content column
  counts <- cbind(counts, 100*gr$GC)
  
  #Filter counts matrix - remove peaks with low read counts
  counts <- counts %>% mutate(mean = rowMeans(counts[,7:(dim(counts)[2]-1)], na.rm=TRUE)) %>% filter(mean >= 5)
  
  #Assign column names to counts matrix
  bann2 <- samples_to_include$V1
  colnames(counts) <- c("Geneid", "Chr", "Start", "End", "Strand", "Length", bann2, "GC", "Mean")
  
  #Prepare gene_data (Geneid is the peak name)
  gene_data = dplyr::select(counts, Geneid, Chr, Strand, Start, End, GC) 
  gene_data_offset <- gene_data %>% dplyr::select(Geneid, GC)
  colnames(gene_data_offset) <- c("gene_id", "percentage_gc_content")
  print(gene_data_offset)
  
  #Format counts matrix
  peaknames <- counts$Geneid
  counts <- counts[, 7:(dim(counts)[2]-2)]
  rownames(counts) <- peaknames
  
  #Save matrix
  output_dir <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/QTLs/caQTLs/", cell_type)
  saveRasqualMatrices(list(cell_type = counts),output_dir, file_suffix = "counts")
  
  #Calculate size factors
  size_factors = rasqualCalculateSampleOffsets(counts, gene_data_offset, gc_correct = TRUE)
  saveRasqualMatrices(list(cell_type = size_factors), output_dir, file_suffix = "size_factors")
  
  #Calculate the number of SNPs overlapping each peak
  snp_coords <- read.table(paste0(output_dir, "/snp_pos.txt"), header = F, sep = " ")
  colnames(snp_coords) <- c("chr", "pos")
  
  gene_metadata <- gene_data[ , 1:5]
  colnames(gene_metadata) <- c("gene_id", "chr", "strand", "start", "end")
  
  snp_counts = countSnpsOverlapingPeaks(gene_metadata, snp_coords, cis_window = 1e4)
  
  #Format columns for RASQUAL input
  snp_counts <- snp_counts %>% unite("z", chromosome_name, range_start, sep = ":", remove = FALSE) %>% unite("region", z, range_end, sep = "-", remove = FALSE)
  snp_counts <- snp_counts %>% mutate(gene_name = gene_id)
  
  #Change order of columns
  #Exon start and ends correspond to peak start and end positions
  snp_counts_2 <- snp_counts %>% dplyr::select(gene_id, gene_name, region, cis_snp_count, feature_snp_count, exon_starts, exon_ends)
  
  #Export table
  write.table(snp_counts_2, file = paste0(cell_type, "/rasqual.", cell_type, ".input.txt"), quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
  celltypes_with_enough_samples <- c(cell_type, celltypes_with_enough_samples)
}

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/QTLs")
write.table(celltypes_with_enough_samples, "caQTLs_celltypes_10samples.txt", quote = F, row.names = F, col.names = F)
