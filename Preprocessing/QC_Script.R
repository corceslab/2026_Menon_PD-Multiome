options(scipen=999)
library(ArchR)
library(Seurat)
library(plyr)
library(dplyr)
library(BPCells)

addArchRGenome("hg38")
addArchRThreads(16)
Sys.setenv(PATH=paste(Sys.getenv("PATH"), "/corces/home/smenon/p3.8.5/bin/", sep=":"))

home_dir <- "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/"
setwd(home_dir)

## Creating merged demuxlet dataframe
GEX_demux <- data.frame()
samples <- list.files("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/Outputs_All/")
pooled_samples <- samples[-(1:16)]
for (sample in pooled_samples){
  print(sample)
  best_dir <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Demuxlet_Final/Demuxlet_Outs_GEX/", sample)
  best_file <- paste0(best_dir, "/demuxlet.best")
  best <- read.table(best_file, header = TRUE)
  rownames(best)<-paste0(sample,"#",best$BARCODE)
  best <- best[,c("SNG.BEST.GUESS", "DROPLET.TYPE", "BARCODE")]
  best$GEM <- sample
  GEX_demux <- rbind.fill(GEX_demux, best)
}

ATAC_demux <- data.frame()
for (sample in pooled_samples){
  print(sample)
  best_dir <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Demuxlet_Final/Demuxlet_Outs_ATAC/", sample)
  best_file <- paste0(best_dir, "/demuxlet.best")
  best <- read.table(best_file, header = TRUE)
  rownames(best)<-paste0(sample,"#",best$BARCODE)
  best <- best[,c("SNG.BEST.GUESS", "DROPLET.TYPE", "BARCODE")]
  best$GEM <- sample
  ATAC_demux <- rbind.fill(ATAC_demux, best)
}

dt_gex <- data.table(GEX_demux)
dt_gex$Uniq_Barcode <- paste0(dt_gex$GEM, "#", dt_gex$BARCODE)
dt_atac <- data.table(ATAC_demux)
dt_atac$Uniq_Barcode <- paste0(dt_atac$GEM, "#", dt_atac$BARCODE)
dt <- merge(dt_atac, dt_gex, by = c("Uniq_Barcode", "GEM"), suffixes = c(".ATAC", ".GEX"), all = T)

# Now, we are going to merge the GEX and ATAC results to get the consesus ID
dt <- dt %>%
  mutate(droplet_type = case_when(
    DROPLET.TYPE.ATAC == "AMB" & DROPLET.TYPE.GEX == "AMB" ~ "AMB",
    DROPLET.TYPE.ATAC == "DBL" | DROPLET.TYPE.GEX == "DBL" ~ "DBL",
    DROPLET.TYPE.ATAC == "SNG" | DROPLET.TYPE.GEX == "SNG" ~ "SNG",
    DROPLET.TYPE.ATAC == "AMB" & is.na(DROPLET.TYPE.GEX) ~ "AMB",
    DROPLET.TYPE.GEX == "AMB" & is.na(DROPLET.TYPE.ATAC) ~ "AMB",
    TRUE ~ NA_character_  # For other cases not specified
  ))

# Remove the non-singlets
dt <- dt[dt$droplet_type == "SNG",]
#dt <- dt %>% mutate(GEM = coalesce(GEM.ATAC,GEM.GEX))
dt$BATCH <- str_split(dt$GEM, "_", simplify = T)[,1]

dt <- dt %>%
  mutate(ID = case_when(
    droplet_type == "SNG" & (SNG.BEST.GUESS.GEX == SNG.BEST.GUESS.ATAC | is.na(SNG.BEST.GUESS.ATAC) | is.na(SNG.BEST.GUESS.GEX)) ~ 
      coalesce(SNG.BEST.GUESS.GEX, SNG.BEST.GUESS.ATAC), 
    droplet_type == "SNG" & DROPLET.TYPE.ATAC == "AMB" & DROPLET.TYPE.GEX == "SNG" ~ SNG.BEST.GUESS.GEX,
    droplet_type == "SNG" & DROPLET.TYPE.ATAC == "SNG" & DROPLET.TYPE.GEX == "AMB" ~ SNG.BEST.GUESS.ATAC,
    droplet_type == "SNG" & DROPLET.TYPE.ATAC == "SNG" & DROPLET.TYPE.GEX == "SNG" & (SNG.BEST.GUESS.GEX != SNG.BEST.GUESS.ATAC) ~ "Not matching",
    droplet_type != "SNG" ~ "not singlet",
    TRUE ~ NA_character_  # For other cases not specified
  ))
dt <- dt[dt$ID != "Not matching"]

## Map the region, disease metadata
batchs <- read.table("Curated_Final/PD_Project_Banner_Experiments_Libraries - AllBatches_forShreya.csv", sep=',', header = T)
batchs$BANN <- paste0("BANN", gsub("-", "", batchs$Banner.ID))
batchs$BANN_BATCH <- paste0(batchs$Batch,"_", batchs$BANN)
dt$BATCH <- str_split(dt$GEM, "_", simplify = T)[,1]
dt$BANN_BATCH <- paste0(dt$BATCH,"_", dt$ID)
dt$REGION <- mapLabels(dt$BANN_BATCH, batchs$Region, batchs$BANN_BATCH)
dt$REGION <- str_trim(dt$REGION)


# Let's get the not pooled barcodes -- can't forget about these! 
# Getting the raw barcodes since we don't know yet which are the relevant cells
not_pooled <- samples[(1:16)]
raw_not_pooled <- data.frame()
for (i in not_pooled){
  file_path <- paste0(home_dir, "Cellranger_Final/Outputs_All/", i, "/outs/raw_feature_bc_matrix/barcodes.tsv.gz")
  barcodes <- read.table(file_path)
  colnames(barcodes) <- "Uniq_Barcode"
  barcodes$Uniq_Barcode <- paste0(i, "#", barcodes$Uniq_Barcode)
  barcodes$GEM <- i
  barcodes$BATCH <- str_split(i, "_", simplify = T)[4]
  barcodes$REGION <- str_split(i, "_", simplify = T)[3]
  barcodes$ID <- paste0("BANN", gsub("-", '', str_split(i, "_", simplify = T)[2]))
  raw_not_pooled <- rbind.fill(raw_not_pooled, barcodes)
}
dt <- rbind.fill(dt, raw_not_pooled)
write.table(dt, "Curated_Final/barcodes_singlets_demuxlet.txt", quote = F, row.names = F)

## Save the CellRanger Stats since this is sometimes useful 
run_stat <- data.frame()
samples_all <- list.files("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/Outputs_All/")
for (i in samples_all){
  file_path <- paste0(home_dir, "Cellranger_Final/Outputs_All/", i, "/outs/summary.csv")
  df_temp <- read.table(file_path, header = T, sep = ',')
  run_stat <- rbind.fill(run_stat, df_temp)
}
write.table(run_stat, file = "Curated_Final/QC/240208_CellRangerStats.csv", 
            quote = F,col.names = T, row.names = F, sep = ',')

## The runs with >20,000 cells -- have to use the raw matrix for these 
samples_over <- run_stat[run_stat$Estimated.number.of.cells == 20000,]$Sample.ID

## Create arrow files with out tile matrix and with 3.5 TSS filter
samples <- list.files("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/Outputs_All/")
fragments <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/Outputs_All/", samples, "/outs/atac_fragments.tsv.gz")
names(fragments) <- samples
#setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/ArrowFiles_NoFilter")
# Do not filter TSS or add any matrices
#ArrowFiles <- createArrowFiles(fragments, minTSS = 0, addGeneScoreMat = F, addTileMat = F)
arrowfiles <- list.files("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/ArrowFiles_NoFilter", 
                         full.names = T, pattern = ".arrow")
proj1 <- ArchRProject(arrowfiles, copyArrows = F)
proj2 <- proj1[proj1$cellNames %in% dt$Uniq_Barcode]
proj2 <- proj2[proj2$TSSEnrichment > 3.5]

## Run SCDS on raw cellranger matrix object with cellbender barcodes and then add annotations 
## Remove SCDS doublets

## Remove the low quality cells from manual inspection of TSSvsFrags
meta_qc <- read.csv("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/QC/231129_PD_Multiome_QC - Multiome QC.tsv", header = T, sep = '\t')
low_quality <- meta_qc[meta_qc$nFrags.cutoff > 1000,]$GEM
#write.table(low_quality, file = "Curated_Final/QC/Low_Quality_Samples.txt", row.names = F, col.names = F, quote = F)
#Edited the file to make sure the sample names match
low_quality <- read.table("Curated_Final/QC/Low_Quality_Samples.txt")

## subset ArchR project to just the non-doublets/QC'd cells
## Add tile matrix and doublet scores for each subset arrow
cells_excluded <- proj2$cellNames[proj2$Sample %in% low_quality$V1 & proj2$nFrags < 3000]
proj2 <- proj2[proj2$cellNames %ni% cells_excluded]
barcodes <- proj2$cellNames
setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Curated_Final/QC/ArrowFiles_DemuxletFiltered")
subProj <- subsetArchRProject(proj1, cells = barcodes, force = T, outputDirectory = "Demuxlet_Filtered")

## Run doublet scoring script
## Adds doublets to each arrow file 



## Create BPCells Matrices
# Write the matrix to a directory

i = 1
data <- open_matrix_10x_hdf5(
  path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
)
data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
colnames(data) <- paste0(samples[i], "#", colnames(data))
write_matrix_dir(
  mat = data,
  dir = 'Combined_Counts_BP', overwrite = T)
data_combined <- data

for(i in 197:length(samples)){
  print(i)
  data <- open_matrix_10x_hdf5(
    path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
  )
  data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
  colnames(data) <- paste0(samples[i], "#", colnames(data))
  data_combined <- cbind(data, data_combined)
  write_matrix_dir(
    mat = data_combined,
    dir = 'Combined_Counts_BP', overwrite = T)
}

i <- 197
data <- open_matrix_10x_hdf5(
path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
)
data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
colnames(data) <- paste0(samples[i], "#", colnames(data))
data_combined_2 <- data

for(i in 345:length(samples)){
  print(i)
  data <- open_matrix_10x_hdf5(
    path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
  )
  data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
  colnames(data) <- paste0(samples[i], "#", colnames(data))
  data_combined_2 <- cbind(data, data_combined_2)
  write_matrix_dir(
    mat = data_combined_2,
    dir = 'Combined_Counts_BP_197', overwrite = T)
}

i <- 346
data <- open_matrix_10x_hdf5(
  path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
)
data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
colnames(data) <- paste0(samples[i], "#", colnames(data))
data_combined_3 <- data

for(i in 347:length(samples)){
  print(i)
  data <- open_matrix_10x_hdf5(
    path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
  )
  data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
  colnames(data) <- paste0(samples[i], "#", colnames(data))
  data_combined_3 <- cbind(data, data_combined_3)
  write_matrix_dir(
    mat = data_combined_3,
    dir = 'Combined_Counts_BP_346', overwrite = T)
}

i <- 437
data <- open_matrix_10x_hdf5(
  path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
)
data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
colnames(data) <- paste0(samples[i], "#", colnames(data))
data_combined_4 <- data

for(i in 438:length(samples)){
  print(i)
  data <- open_matrix_10x_hdf5(
    path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
  )
  data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
  colnames(data) <- paste0(samples[i], "#", colnames(data))
  data_combined_4 <- cbind(data, data_combined_4)
  write_matrix_dir(
    mat = data_combined_4,
    dir = 'Combined_Counts_BP_437', overwrite = T)
}

i <- 524
data <- open_matrix_10x_hdf5(
  path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
)
data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
colnames(data) <- paste0(samples[i], "#", colnames(data))
data_combined_5 <- data

for(i in 525:length(samples)){
  print(i)
  data <- open_matrix_10x_hdf5(
    path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/filtered_feature_bc_matrix.h5")
  )
  data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
  colnames(data) <- paste0(samples[i], "#", colnames(data))
  data_combined_5 <- cbind(data, data_combined_5)
  write_matrix_dir(
    mat = data_combined_5,
    dir = 'Combined_Counts_BP_524', overwrite = T)
}

data_all <- cbind(data_combined, data_combined_2, data_combined_3, data_combined_4, data_combined_5)
write_matrix_dir(
mat = data_all,
dir = 'Combined_Counts_BP_all', overwrite = T)
brain <- CreateSeuratObject(counts = data_all)

barcodes <- read.csv("barcodes_singlets_demuxlet.txt", header = T, sep = ' ')
data_sub <- data_all[, colnames(data_all) %in% barcodes$Uniq_Barcode]
write_matrix_dir(
mat = data_sub,
dir = 'Combined_Counts_Demuxlet_Filtered', overwrite = T)
brain1 <- CreateSeuratObject(counts = data_sub)


# So now we also have to add in cells from the sample with more than 20,000
for(i in 2:length(samples_over)){
  print(i)
  data <- open_matrix_10x_hdf5(
    path = paste0(home_dir, "Cellranger_Final/Outputs_All/", samples[i], "/outs/raw_feature_bc_matrix.h5")
  )
  data <- Azimuth:::ConvertEnsembleToSymbol(mat = data, species = "human")
  colnames(data) <- paste0(samples_over[i], "#", colnames(data))
  data_combined_over <- cbind(data, data_combined_over)
  write_matrix_dir(
    mat = data_combined_over,
    dir = 'Combined_Counts_BP_over', overwrite = T)
}
data_combined_over <- data_combined_over[,colnames(data_combined_over) %in% barcodes$Uniq_Barcode]
data_combined_over <- data_combined_over[,colnames(data_combined_over) %ni% colnames(data_all)]
data_all <- cbind(data_all, data_combined_over)
write_matrix_dir(
mat = data_all,
dir = 'Combined_Counts_BP_all', overwrite = T)

data_combined_over <- open_matrix_dir("Combined_Counts_BP_over/")
data_combined_over <- data_combined_over[,colnames(data_combined_over) %in% barcodes$Uniq_Barcode]
data_combined_over <- data_combined_over[,colnames(data_combined_over) %ni% colnames(data_sub)]
data_sub <- cbind(data_sub, data_combined_over)
write_matrix_dir(
  mat = data_sub,
  dir = 'Combined_Counts_BP_Demuxlet_Filtered', overwrite = T)


brain1 <- CreateSeuratObject(counts = data_sub)
brain1[["percent.mt"]] <- PercentageFeatureSet(brain1, pattern = "^MT-")
brain2 <- subset(brain1, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & percent.mt < 5)

arrows <- list.files("QC/SubsetArchR_DemuxletFiltered/ArrowFiles/", pattern = ".arrow", full.names = T)
proj2 <- ArchRProject(arrows, copyArrows = F)



library(Seurat)
library(BPCells)
library(SeuratData)

brain2[["RNA"]]$counts <- write_matrix_dir(brain2[["RNA"]]$counts, dir = "Combined_AllCounts_RNA")
brain2[["RNA"]]$data <- write_matrix_dir(brain2[["RNA"]]$data, dir = "Combined_AllCounts_RNA_normalized")

identical(as(brain2[["RNA"]]$counts, "dgCMatrix"), as(brain2[["RNA"]]$data, "dgCMatrix"))
# should return FALSE and does

SaveSeuratRds(
  object = brain2,
  file = "brain2.Rds")

cells_loaded <- LoadSeuratRds("my/path/obj.Rds")
identical(as(cells_loaded[["RNA"]]$counts, "dgCMatrix"), as(cells_loaded[["RNA"]]$data, "dgCMatrix"))
# also returns FALSE as expected




## ADD THE BASIC CELL TYPE QC, module score

cell_types <- c("Micro", "Endo", "Astro", "Oligo", "OPC", "Neuron")
cell_types_re <- c("Neuron")

for(i in cell_types_re){
  output_dir <- paste0(i, "_ATAC")
  bar_cells <- paste0(i, "_basicCells.txt")
  cell_names <- read.csv(bar_cells, sep = '\t', header = F)
  proj <- proj1[proj1$cellNames %in% cell_names$V1]
  df <- data.frame(table(proj$Sample))
  exc <- c(as.vector(data.table(df[df$Freq < 20,]$Var1)$V1))
  proj <- proj[proj$Sample %ni% exc]
  proj <- subsetArchRProject(proj1, cells = getCellNames(proj), outputDirectory = output_dir, force = T)
  proj <- addIterativeLSI(proj, name = "LSI_Sub", sampleCellsFinal = 200000, projectCellsPre = T)
  proj <- addClusters(proj, name = "Clusters_Sub", reducedDims = "LSI_Sub", sampleCells = 100000)
  proj <- addUMAP(proj, name = "UMAP_Sub", reducedDims = "LSI_Sub")
  saveArchRProject(proj, outputDirectory = output_dir)
}











