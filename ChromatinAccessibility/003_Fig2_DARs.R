# Script used to calculate differentially accessible peaks, only tests peaks that map to DEGs
# Updated Jan 2026

library(SummarizedExperiment)
library(dplyr)

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure2/DARs")


pairwiseTest_helper <- function(se, method = "DESeq2", design = ~Group, fitType = "parametric", threads = NULL, BPPARAM = NULL, housekeeping = NULL) {
  if (toupper(method) == "DESEQ2") {
    mainMethod <- "DESeq2"
    
    if (!is.null(threads)) {
      if (is.null(BPPARAM)) {
        if (.Platform$OS.type != "windows") {
          BiocParallel::register(BiocParallel::MulticoreParam(threads))
        } else {
          BiocParallel::register(BiocParallel::SnowParam(threads, type = "SOCK"))
        }
      }
    }
    
    message("Fitting DESeq2 model with poscounts size factor estimation...")
    suppressPackageStartupMessages(require(DESeq2))
    
    # 🔧 Fix GRanges mcols issue (safe for GRangesList or GRanges)
    rr <- rowRanges(se)
    if (inherits(rr, "GRangesList")) {
      rr <- unlist(rr)
    }
    rowRanges(se) <- GenomicRanges::GRanges(
      seqnames = as.character(GenomicRanges::seqnames(rr)),
      ranges = IRanges::IRanges(start = GenomicRanges::start(rr), end = GenomicRanges::end(rr))
    )
    
    dds <- DESeqDataSet(se, design = design)
    dds <- estimateSizeFactors(dds, type = "poscounts")
    dds <- DESeq(dds, parallel = TRUE, modelMatrixType = "expanded", betaPrior = TRUE, fitType = fitType)
    
    return(list(design = design, diffTestMethod = mainMethod, diffTestResults = dds))
  } else {
    stop("Only DESeq2 currently supported in this helper.")
  }
}

pairwiseTest <- function(se, compareCol = "Group", topGroup, bottomGroup, method = "DESeq2", compareTop = NULL,
                         comparisonName = "Differential Test", fitType = "parametric", threads = 1, BPPARAM = NULL, round = FALSE,
                         housekeeping = NULL, lfcThreshold = 0, cooksCutoff = Inf, min_counts = 1, min_samples = 5) {
  
  stopifnot("counts" %in% assayNames(se))
  assays(se) <- assays(se)[c(which(assayNames(se) %in% "counts"))]
  
  # Identify group indices
  stopifnot(!any(topGroup %in% bottomGroup))
  topGroupIdx <- which(paste0(colData(se)[, compareCol]) %in% topGroup)
  bottomGroupIdx <- which(paste0(colData(se)[, compareCol]) %in% bottomGroup)
  stopifnot(length(topGroupIdx) > 1)
  stopifnot(length(bottomGroupIdx) > 1)
  
  message(sprintf("Comparing\nTop Samples: %s\nvs\nBottom Samples: %s",
                  paste(colnames(se)[topGroupIdx], collapse = " "),
                  paste(colnames(se)[bottomGroupIdx], collapse = " ")))
  
  # Optional top feature filtering
  if (!is.null(compareTop)) {
    message("Subsetting top expressed features from both groups...")
    topFeaturesIdx <- head(order(rowMeans(edgeR::cpm(assay(se[, topGroupIdx]))), decreasing = TRUE), compareTop)
    bottomFeaturesIdx <- head(order(rowMeans(edgeR::cpm(assay(se[, bottomGroupIdx]))), decreasing = TRUE), compareTop)
    keepIdx <- unique(c(topFeaturesIdx, bottomFeaturesIdx))
    se <- se[keepIdx, ]
  }
  
  # Subset to relevant columns
  se <- se[, c(topGroupIdx, bottomGroupIdx)]
  colData(se)[, compareCol] <- paste0(colData(se)[, compareCol])
  
  # Round to integer if needed
  if (round) {
    message("Rounding counts to integers...")
    assay(se) <- round(assay(se))
  }
  
  # Filter sparse peaks
  message("Filtering sparse peaks...")
  keep_peaks <- rowSums(assay(se) >= min_counts) >= min_samples
  se <- se[keep_peaks, ]
  
  # Design formula
  design <- as.formula(paste0("~", compareCol))
  
  # Run differential testing
  message("Running model fitting...")
  diffObj <- pairwiseTest_helper(se = se, method = method, design = design, fitType = fitType,
                                 threads = threads, housekeeping = housekeeping, BPPARAM = BPPARAM)
  
  diffTest <- diffObj$diffTestResults
  method <- diffObj$diffTestMethod
  rm(diffObj)
  gc()
  
  # Extract DESeq2 results
  if (method == "DESeq2") {
    t <- paste0(compareCol, topGroup)
    b <- paste0(compareCol, bottomGroup)
    
    if (lfcThreshold != 0) {
      d <- results(diffTest, contrast = list(t, b), listValues = c(1/length(t), -1/length(b)),
                   cooksCutoff = cooksCutoff, lfcThreshold = lfcThreshold,
                   altHypothesis = "greaterAbs", parallel = TRUE) %>% data.frame()
    } else {
      d <- results(diffTest, contrast = list(t, b), listValues = c(1/length(t), -1/length(b)),
                   cooksCutoff = cooksCutoff, parallel = TRUE) %>% data.frame()
    }
    
    out <- data.frame(row.names = row.names(d),
                      log2Mean = log2(d$baseMean + 1),
                      log2FoldChange = d$log2FoldChange,
                      lfcSE = d$lfcSE,
                      pval = d$pvalue,
                      padj = d$padj)
    
  } else {
    stop("Only DESeq2 is currently supported in this version.")
  }
  
  # Padj cleanup
  out$padj[is.na(out$padj)] <- 1
  out$padj[out$padj == 0] <- min(out$padj[out$padj > 0])
  
  seDiff <- SummarizedExperiment(assays = SimpleList(differential = as.matrix(out)),
                                 rowRanges = rowRanges(se))
  seDiff@metadata$compName <- comparisonName
  seDiff@metadata$compGroups <- list(topGroup = topGroup, bottomGroup = bottomGroup)
  
  return(seDiff)
}


peak_se_dir <- "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/PeakSE/"
peak_gr_dir <- "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/GRanges/"
celltypes <- unique(proj$CellType_Annotation)

se_diff_list <- list()
for(cell in celltypes){
  metadata <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_permutations/metadata.rds")
  se <- readRDS(paste0(peak_se_dir, cell, "_ID.rds"))
  cellt <- gsub("-", ".", cell)
  peak_gr <- readRDS(paste0(peak_gr_dir, cellt, "-reproduciblePeaks.gr.rds"))
  assays(se)$counts <- assays(se)$PeakMatrix
  rowRanges(se) <- peak_gr
  
  metadata <- metadata %>%
    mutate(PD_Status = ifelse(`Unified LB Stage` == "0", "nd", "PD"))
  
  # Match metadata to se columns
  metadata <- metadata %>% filter(BannerID %in% colnames(se)) %>%
    arrange(match(BannerID, colnames(se)))
  
  stopifnot(all(metadata$BannerID == colnames(se)))  # sanity check
  
  # Add group to colData
  colData(se)$Group <- metadata$PD_Status
  se_diff <- pairwiseTest(
    se = se,
    compareCol = "Group",
    topGroup = "PD",
    bottomGroup = "nd",
    method = "DESeq2",
    comparisonName = "PD_vs_nd",
    lfcThreshold = 0.25,
    cooksCutoff = Inf,
    threads = 1,
    round = TRUE,
    min_counts = 20,
    min_samples = 10
  )
  
  se_diff_list[[cell]] <- se_diff
  
  # Optional: write out CSV summary
  res <- as.data.frame(assay(se_diff))
  res$chr <- as.character(seqnames(rowRanges(se_diff)))
  res$start <- start(rowRanges(se_diff))
  res$end <- end(rowRanges(se_diff))
  res$peak <- paste0(res$chr, ":", res$start, "-", res$end)
  
  write.csv(res, paste0("differential_peaks_", cell, ".csv"), row.names = FALSE)
}


for(cell in celltypes){
  print(cell)
  se_diff <- se_diff_list[[cell]]
  res <- as.data.frame(assay(se_diff))
  print(res[res$pval < 0.05,])
}


library(SummarizedExperiment)
library(dplyr)

# Input:
# - se_list: named list of SummarizedExperiment objects (1 per cell type)
# - metadata: sample metadata containing 'Group' column (PD vs nd)

se_diff_list <- list()

for (cell_type in names(se_list)) {
  cat("\n===== Processing:", cell_type, "=====\n")
  
  se <- se_list[[cell_type]]
  
  # Filter peaks before testing
  keep <- rowSums(assay(se) >= 1) >= 5  # min_counts = 1, min_samples = 5
  se_filtered <- se[keep, ]
  
  cat("Original peaks:", nrow(se), "→ After filtering:", nrow(se_filtered), "\n")
  
  # Run pairwise test
  se_diff <- pairwiseTest(
    se = se_filtered,
    compareCol = "Group",
    topGroup = "PD",
    bottomGroup = "nd",
    method = "DESeq2",
    comparisonName = paste0(cell_type, "_PD_vs_nd"),
    lfcThreshold = 0.25,
    cooksCutoff = Inf,
    threads = 4,
    round = TRUE
  )
  
  # Store result
  se_diff_list[[cell_type]] <- se_diff
  
  # Optional: write out CSV summary
  res <- as.data.frame(assay(se_diff))
  res$chr <- as.character(seqnames(rowRanges(se_diff)))
  res$start <- start(rowRanges(se_diff))
  res$end <- end(rowRanges(se_diff))
  res$peak <- paste0(res$chr, ":", res$start, "-", res$end)
  
  write.csv(res, paste0("differential_peaks_", cell_type, ".csv"), row.names = FALSE)
}


library(SummarizedExperiment)
library(dplyr)
library(readr)
library(ggplot2)

mapping_dir <- "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/Mapped_ABC/"
peak_se_dir <- "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/PeakSE/"
peak_gr_dir <- "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/GRanges/"

se_diff_list <- list()

for (cell in celltypes) {
  cat("\n===== Processing:", cell, "=====\n")
  
  metadata <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_permutations/metadata.rds")
  se <- readRDS(paste0(peak_se_dir, cell, "_ID.rds"))
  cellt <- gsub("-", ".", cell)
  peak_gr <- readRDS(paste0(peak_gr_dir, cellt, "-reproduciblePeaks.gr.rds"))
  
  assays(se)$counts <- assays(se)$PeakMatrix
  rowRanges(se) <- peak_gr
  
  metadata <- metadata %>%
    mutate(PD_Status = ifelse(`Unified LB Stage` == "0", "nd", "PD")) %>%
    filter(BannerID %in% colnames(se)) %>%
    arrange(match(BannerID, colnames(se)))
  
  stopifnot(all(metadata$BannerID == colnames(se)))
  colData(se)$Group <- metadata$PD_Status
  
  # Load and process mapping file
  mapping_file <- paste0(mapping_dir, cell, "_peak_to_target_mapping.csv")
  peak_map <- read_csv(mapping_file, show_col_types = FALSE) %>%
    mutate(peak_coord = paste0(chr, ":", start, "-", end))
  
  # Filter to DEGs and their peaks
  cell_degs <- de_results_with_covariates %>% filter(cell_type == cell) %>% pull(gene) %>% unique()
  deg_linked_peaks <- peak_map %>% filter(target_gene %in% cell_degs) %>% pull(peak_coord) %>% unique()
  
  # Match peaks in SE
  peak_coords_se <- paste0(seqnames(rowRanges(se)), ":", start(rowRanges(se)), "-", end(rowRanges(se)))
  keep_idx <- which(peak_coords_se %in% deg_linked_peaks)
  
  cat("Keeping", length(keep_idx), "peaks linked to DEGs\n")
  if (length(keep_idx) < 5) {
    message("⚠️ Too few DEG-linked peaks. Skipping...")
    next
  }
  
  se <- se[keep_idx, ]
  
  # Filter zero-count samples and peaks
  se <- se[, colSums(assay(se)) > 0]
  se <- se[rowSums(assay(se)) > 0, ]
  
  # Check if both groups have >1 sample
  group_counts <- table(colData(se)$Group)
  if (!all(c("PD", "nd") %in% names(group_counts)) || any(group_counts < 2)) {
    message("⚠️ Not enough samples in both groups. Skipping...")
    next
  }
  
  # Run pairwiseTest
  tryCatch({
    if (nrow(se) <= 10) {
      fit_type <- "mean"
    } else {
      fit_type <- "parametric"
    }
    
    se_diff <- pairwiseTest(
      se = se,
      compareCol = "Group",
      topGroup = "PD",
      bottomGroup = "nd",
      method = "DESeq2",
      comparisonName = paste0("PD_vs_nd_", cell),
      lfcThreshold = 0,
      cooksCutoff = Inf,
      threads = 1,
      round = TRUE,
      min_counts = 0,
      min_samples = 0,
      fitType = fit_type
    )
    
    se_diff_list[[cell]] <- se_diff
    
    # Save results
    res <- as.data.frame(assay(se_diff))
    res$chr <- as.character(seqnames(rowRanges(se_diff)))
    res$start <- start(rowRanges(se_diff))
    res$end <- end(rowRanges(se_diff))
    res$peak <- paste0(res$chr, ":", res$start, "-", res$end)
    
    write.csv(res, paste0("differential_peaks_DEGlinked_", cell, ".csv"), row.names = FALSE)
    
    # Volcano plot (optional)
    if ("log2fc" %in% colnames(res) && "pval" %in% colnames(res)) {
      res$log10_pval <- -log10(res$pval)
      g <- ggplot(res, aes(x = log2fc, y = log10_pval)) +
        geom_point(alpha = 0.7) +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
        geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "blue") +
        labs(title = paste("Volcano:", cell), x = "log2FC", y = "-log10(p)") +
        theme_minimal()
      
      ggsave(paste0("volcano_DEGlinked_", cell, ".pdf"), g, width = 5, height = 4)
    }
    
  }, error = function(e) {
    message("❌ Error in cell type ", cell, ": ", e$message)
  })
}


for(cell in names(se_diff_list)){
  se_diff <- se_diff_list[[cell]]
  res <- as.data.frame(assay(se_diff))
  res$padj <- p.adjust(res$pval, method = 'fdr')
  print(cell)
  print(dim(res))
  print(res[res$padj < 0.1,])
}

library(dplyr)

for (cell in names(se_diff_list)) {
  cat("\n===== Cell type:", cell, "=====\n")
  
  se_diff <- se_diff_list[[cell]]
  res <- as.data.frame(assay(se_diff))
  gr  <- rowRanges(se_diff)
  
  # Add coordinates
  res$chr   <- as.character(seqnames(gr))
  res$start <- start(gr)
  res$end   <- end(gr)
  res$peak  <- paste0(res$chr, ":", res$start, "-", res$end)
  
  # Read mapping file for this cell type
  mapping_file <- paste0(mapping_dir, cell, "_peak_to_target_mapping.csv")
  peak_map <- read_csv(mapping_file, show_col_types = FALSE) %>%
    mutate(peak_coord = paste0(chr, ":", start, "-", end))
  
  # Merge in target gene
  res <- res %>%
    left_join(peak_map %>% select(peak_coord, target_gene),
              by = c("peak" = "peak_coord"))
  
  # Gene-level p-value adjustment
  gene_hits <- res %>%
    group_by(target_gene) %>%
    summarise(
      min_pval = min(pval, na.rm = TRUE),  # best p-value across peaks for the gene
      .groups = "drop"
    ) %>%
    mutate(padj_gene = p.adjust(min_pval, method = "fdr")) %>%
    arrange(padj_gene)
  
  # Print only significant genes
  sig_genes <- gene_hits %>% filter(!is.na(padj_gene) & padj_gene < 0.05)
  
  if (nrow(sig_genes) == 0) {
    cat("No gene-level hits at FDR < 0.05\n")
  } else {
    print(sig_genes)
  }
}

