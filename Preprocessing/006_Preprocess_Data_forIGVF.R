## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

library(Matrix)
library(data.table)

# -------------------------------
# CONFIGURATION
# -------------------------------
base_dir <- "Outputs_All"
batch_file <- "batch_map2.txt"       # Each line = batch (space-separated sample names)
output_dir <- "merged_rna"
dir.create(output_dir, showWarnings = FALSE)

# -------------------------------
# Read batch definitions
# -------------------------------
batch_lines <- fread(batch_file, header = FALSE, sep = "\n")$V1
batches <- strsplit(batch_lines, " ")

# -------------------------------
# Process each batch
# -------------------------------
for (i in seq_along(batches)) {
  samples <- batches[[i]]
  
  # Derive batch ID from sample prefix
  first_sample <- samples[1]
  if (grepl("^X00", first_sample)) {
    batch_id <- substr(first_sample, 1, 4)
  } else if (grepl("^RP00", first_sample)) {
    batch_id <- substr(first_sample, 1, 5)
  } else {
    batch_id <- paste0("batch_", i)
  }
  
  cat("\n🔄 Processing batch:", batch_id, "\n")
  
  mtx_list <- list()
  barcode_list <- list()
  feature_list <- list()
  gene_id_list <- list()
  
  # -------------------------------
  # Load each sample
  # -------------------------------
  for (sample in samples) {
    sample_path <- file.path(sample, "outs", "raw_feature_bc_matrix")
    cat("  📦 Reading sample:", sample, "\n")
    
    tryCatch({
      mat <- readMM(file.path(sample_path, "matrix.mtx.gz"))
      if (ncol(mat) == 0 || nrow(mat) == 0) {
        cat("  ⚠️ Empty matrix, skipping:", sample, "\n")
        next
      }
      mat <- as(mat, "dgCMatrix")
      
      barcodes <- fread(file.path(sample_path, "barcodes.tsv.gz"), header = FALSE)$V1
      features <- fread(file.path(sample_path, "features.tsv.gz"), header = FALSE)
      
      gene_ids <- features$V1
      rownames(mat) <- gene_ids
      colnames(mat) <- paste0(sample, "_", barcodes)
      
      mtx_list[[sample]] <- mat
      barcode_list[[sample]] <- colnames(mat)
      feature_list[[sample]] <- features
      gene_id_list[[sample]] <- gene_ids
    }, error = function(e) {
      cat("  ❌ Error reading sample", sample, ":", e$message, "\n")
    })
  }
  
  if (length(mtx_list) == 0) {
    cat("  ❌ No usable matrices in batch", batch_id, "\n")
    next
  }
  
  # -------------------------------
  # Align matrices by intersection of genes
  # -------------------------------
  common_genes <- Reduce(intersect, gene_id_list)
  if (length(common_genes) == 0) {
    cat("  ❌ No shared genes across samples in batch", batch_id, "\n")
    next
  }
  
  cat("  ✅ Found", length(common_genes), "common genes\n")
  
  aligned_list <- list()
  for (s in names(mtx_list)) {
    mat <- mtx_list[[s]]
    row_map <- match(common_genes, rownames(mat))
    
    if (anyNA(row_map)) {
      cat("  ❌ Skipping sample due to missing genes:", s, "\n")
      next
    }
    
    mat_sub <- mat[row_map, , drop = FALSE]
    rownames(mat_sub) <- common_genes
    aligned_list[[s]] <- mat_sub
  }
  
  if (length(aligned_list) == 0) {
    cat("  ❌ All samples failed gene alignment for batch", batch_id, "\n")
    next
  }
  
  cat("🔗 Merging matrices for batch", batch_id, "\n")
  merged_mtx <- do.call(cbind, aligned_list)
  merged_barcodes <- unlist(barcode_list[names(aligned_list)])
  
  # Merge features: take first matching features.tsv.gz per gene
  all_features <- rbindlist(feature_list)
  unique_features <- unique(all_features, by = "V1")[match(common_genes, all_features$V1)]
  
  # -------------------------------
  # Save output
  # -------------------------------
  outdir <- file.path(output_dir, batch_id)
  dir.create(outdir, showWarnings = FALSE)
  
  writeMM(merged_mtx, file.path(outdir, "matrix.mtx"))
  fwrite(unique_features, file.path(outdir, "features.tsv.gz"), sep = "\t", col.names = FALSE)
  fwrite(data.table(merged_barcodes), file.path(outdir, "barcodes.tsv.gz"), col.names = FALSE)
  
  cat("✅ Done with batch:", batch_id, "\n")
}

## Renaming RNA merged files
# CONFIG
batch_map_file <- "batch_map.txt"
merged_dir <- "merged_rna"  # Folder containing the batch_# folders

# Read batches
lines <- readLines(batch_map_file)

for (i in seq_along(lines)) {
  samples <- strsplit(lines[i], "\\s+")[[1]]
  if (length(samples) == 0) next
  
  first_sample <- samples[1]
  
  # Extract batch ID (RP### or X###)
  batch_id_match <- regmatches(first_sample, regexpr("^(RP\\d{3}|X\\d{3})", first_sample))
  
  if (length(batch_id_match) == 0 || is.na(batch_id_match)) {
    message(sprintf("⚠️  Could not extract batch ID from '%s' (line %d)", first_sample, i))
    next
  }
  
  old_dir <- file.path(merged_dir, paste0("batch_", i))
  new_dir <- file.path(merged_dir, batch_id_match)
  
  if (!dir.exists(old_dir)) {
    message(sprintf("❌ Skipping: %s does not exist", old_dir))
    next
  }
  
  if (dir.exists(new_dir)) {
    message(sprintf("⚠️  Skipping: target %s already exists", new_dir))
    next
  }
  
  message(sprintf("🔁 Renaming: %s → %s", old_dir, new_dir))
  file.rename(old_dir, new_dir)
}

## Renaming ATAC merged files

# CONFIG
batch_map_file <- "batch_map.txt"
merged_dir <- "merged_fragments"

# Read batch map
lines <- readLines(batch_map_file)

for (i in seq_along(lines)) {
  samples <- strsplit(lines[i], "\\s+")[[1]]
  if (length(samples) == 0) next
  
  first_sample <- samples[1]
  
  # Extract batch ID like RP### or X###
  batch_id_match <- regmatches(first_sample, regexpr("^(RP\\d{3}|X\\d{3})", first_sample))
  
  if (length(batch_id_match) == 0 || is.na(batch_id_match)) {
    message(sprintf("⚠️ Could not extract batch ID from '%s' (line %d)", first_sample, i))
    next
  }
  
  batch_id <- batch_id_match
  
  # File paths
  old_prefix <- file.path(merged_dir, paste0("batch_", i))
  new_prefix <- file.path(merged_dir, batch_id)
  
  # Rename fragments.tsv.gz
  old_file <- paste0(old_prefix, "_fragments.tsv.gz")
  new_file <- paste0(new_prefix, "_fragments.tsv.gz")
  
  if (file.exists(old_file)) {
    if (!file.exists(new_file)) {
      file.rename(old_file, new_file)
      message(sprintf("✅ Renamed: %s → %s", basename(old_file), basename(new_file)))
    } else {
      message(sprintf("⚠️ Skipped: %s already exists", basename(new_file)))
    }
  } else {
    message(sprintf("❌ Missing: %s", basename(old_file)))
  }
  
  # Also rename .tbi index if it exists
  old_tbi <- paste0(old_file, ".tbi")
  new_tbi <- paste0(new_file, ".tbi")
  
  if (file.exists(old_tbi)) {
    if (!file.exists(new_tbi)) {
      file.rename(old_tbi, new_tbi)
      message(sprintf("  📎 Renamed index: %s → %s", basename(old_tbi), basename(new_tbi)))
    } else {
      message(sprintf("  ⚠️ Skipped index: %s already exists", basename(new_tbi)))
    }
  }
}


## Saving count matrices by donor sample
gex_anno_celltype <- readRDS(paste0(PDM_FINAL, "/GeneExpression/RNA_objects/gex_anno_celltype.rds"))
mat <- gex_anno_celltype@assays$RNA$counts
outdir <- "merged_bySample_RNA"
dir.create(outdir, showWarnings = FALSE)
for(i in unique(gex_anno_celltype$ID)){
  cellb <- colnames(gex_anno_celltype)[gex_anno_celltype$ID == i]
  mat1 <- as(mat[,cellb], "dgCMatrix")
  writeMM(mat1, file.path(outdir, paste0(i,"_counts.mtx")))
}


## Saving count matrices by donor sample x region
gex_anno_celltype <- readRDS(paste0(PDM_FINAL, "/GeneExpression/RNA_objects/gex_anno_celltype.rds"))
mat <- gex_anno_celltype@assays$RNA$counts
outdir <- "RNA_Matrix_Donor_Region"
dir.create(outdir, showWarnings = FALSE)
for(i in unique(gex_anno_celltype$ID)){
  cellall <- colnames(gex_anno_celltype)[gex_anno_celltype$ID == i]
  for(j in unique(gex_anno_celltype$REGION)){
    cellb <- colnames(gex_anno_celltype)[gex_anno_celltype$ID == i & gex_anno_celltype$REGION == j]
    mat1 <- as(mat[,cellb], "dgCMatrix")
    #writeMM(mat1, file.path(outdir, paste0(i,"_", j, "_counts.mtx")))
    write.table(c(colnames(mat1)), file.path(outdir, paste0(i,"_", j, "_barcodes.tsv")), row.names = F, col.names = F, quote = F)
    write.table(c(rownames(mat1)), file.path(outdir, paste0(i,"_", j, "_features.tsv")), row.names = F, col.names = F, quote = F)
  }
}

## Donor Barcode File Creation 
dt <- getCellColData(dt)
dt$Sample[grepl("X004", dt$Sample)] <- "X004"
dt$Sample[grepl("X008", dt$Sample)] <- "X008"
dt$Sample[grepl("X001", dt$Sample)] <- "X001"
dt$Sample[grepl("X006", dt$Sample)] <- "X006"
dt$Sample[grepl("X002", dt$Sample)] <- "X002"
dt$batch <- str_split(dt$Sample, "_", simplify = T)[,1]
unique_donors <- unique(dt$ID)
output_dir <- "donor_barcode_lists"
dir.create(output_dir, showWarnings = FALSE)
for (donor in unique_donors) {
  sub <- dt[ID == donor, .(ID, sample_barcode, batch)]
  out_file <- file.path(output_dir, paste0(donor, ".tsv"))
  fwrite(sub, out_file, sep = "\t", col.names = FALSE)
  message("✅ Wrote ", out_file)
}

dt_gex <- gex_anno_celltype@meta.data
dt_gex$cell_barcode <- rownames(dt_gex)
dt <- getCellColData(proj)
dt$cell_barcode <- rownames(dt)
dt$in_ATAC <- TRUE
dt_gex$in_GEX <- TRUE
dt_all <- full_join(as.data.frame(dt), as.data.frame(dt_gex))
dt_all$in_GEX <- replace_na(dt_all$in_GEX, FALSE)
dt_all$in_ATAC <- replace_na(dt_all$in_ATAC, FALSE)

cols_keep <- c("cell_barcode", "ID","CellType_Annotation", 
               "in_GEX", "in_ATAC", "TSSEnrichment", "ReadsInTSS",
               "nFrags", "mitoRatio", "nCount_RNA", "nFeature_RNA", "REGION")

dt_all <- dt_all[,cols_keep]
dt_all$Sample <- str_split(dt_all$cell_barcode, "#", simplify = T)[,1]
dt_all$Sample[grepl("X004", dt_all$Sample)] <- "X004"
dt_all$Sample[grepl("X008", dt_all$Sample)] <- "X008"
dt_all$Sample[grepl("X001", dt_all$Sample)] <- "X001"
dt_all$Sample[grepl("X006", dt_all$Sample)] <- "X006"
dt_all$Sample[grepl("X002", dt_all$Sample)] <- "X002"
dt_all$batch <- str_split(dt_all$Sample, "_", simplify = T)[,1]
dt_all$Sample <- str_split(dt_all$cell_barcode, "#", simplify = T)[,1]

output_dir <- "donor_metadata"
dir.create(output_dir, showWarnings = FALSE)
for (donor in unique_donors) {
  sub <- dt_all[dt_all$ID == donor,]
  out_file <- file.path(output_dir, paste0(donor, "_metadata.tsv"))
  fwrite(sub, out_file, sep = "\t", col.names = TRUE)
  message("✅ Wrote ", out_file)
}


for(i in unique(proj1$ID)){
  pm <- readRDS(paste0("PeakMatrix_Donors/", i, "_PeakMatrix.rds"))
  for(j in unique(proj1$REGION)){
    cellr <- proj1$cellNames[proj1$ID == i & proj1$REGION == j]
  }
}

donor_metadata <- fread("AllCells_metadata.tsv")
for(i in unique(donor_metadata$ID)){
  for(j in unique(donor_metadata$REGION)){
    dt <- donor_metadata[donor_metadata$ID == i & donor_metadata$REGION ==j,]
    write.table(dt, file = paste0("Cell_Metadata_Donor_Region/", i, "_", j, "_metadata.tsv"), row.names = F, col.names = T, quote = F, sep = '\t')
  }
}
proj1 <- readRDS(paste0(PDM_ROOT, "/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds"))

for(i in unique(proj1$ID)){
  for(j in unique(proj1$REGION)){
    cellr <- proj1$cellNames[proj1$ID == i & proj1$REGION == j]
    write.table(cellr, file = paste0("ATAC_Barcodes_Donor_Region/", i, "_", j, "_barcodes.tsv"), row.names = F, col.names = F, quote = F, sep = '\t')
  }
}

## Saving peak matrices
proj <- readRDS(paste0(PDM_ROOT, "/Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS/Save-ArchR-Project.rds"))
donors <- unique(proj$ID)

for(i in donors){
  if(!file.exists(i))
    proj1 <- proj[proj$ID == i]
  pm <- getMatrixFromProject(proj1, useMatrix = "PeakMatrix")
  saveRDS(pm, file = paste0(i, "_PeakMatrix.rds"))
  mat <- assay(pm)
  peak_ids <- paste0("peak", seq_len(nrow(mat)))
  rownames(mat) <- peak_ids
  writeMM(mat, file = paste0(i, "_PeakMatrix.mtx"))
}


outdir <- "PeakMatrix_Donor_Region"
for(i in unique(proj1$ID)){
  pm <- readRDS(paste0("PeakMatrix_Donors/", i, "_PeakMatrix.rds"))
  for(j in unique(proj$REGION)){
    filen <- paste0(i, "_", j)
    cellr <- proj$cellNames[proj$ID == i & proj$REGION == j]
    pm1 <- pm[,cellr]
    #saveRDS(pm1, file = paste0("PeakMatrix_Donor_Region/", filen, "_PeakMatrix.rds"))
    mat <- assay(pm1)
    peak_ids <- paste0("peak", seq_len(nrow(mat)))
    rownames(mat) <- peak_ids
    #writeMM(mat, file = paste0("PeakMatrix_Donor_Region/",filen, "_PeakMatrix.mtx"))
    write.table(c(colnames(mat)), file.path(outdir, paste0(i,"_", j, "_barcodes.tsv")), row.names = F, col.names = F, quote = F)
    write.table(c(rownames(mat)), file.path(outdir, paste0(i,"_", j, "_features.tsv")), row.names = F, col.names = F, quote = F)
  }
}


#Clean up peak matrices
cols_to_remove <- c("Cell_Types",
                           "cell2",
                           "Cell_Types_Refined",
                           "anno4", 
                           "anno5",
                           "rna_anno")

outdir <- "PeakMatrix_Donor_Region"
for(i in unique(proj$ID)){
  for(j in unique(proj$REGION)){
    filen <- paste0(i, "_", j)
    pm <- readRDS(file = paste0("PeakMatrix_Donor_Region/", filen, "_PeakMatrix.rds"))
    colData(pm)[,cols_to_remove] <- NULL
    saveRDS(pm, paste0("PeakMatrix_Donor_Region/", filen, "_PeakMatrix.rds"))
  }
}


