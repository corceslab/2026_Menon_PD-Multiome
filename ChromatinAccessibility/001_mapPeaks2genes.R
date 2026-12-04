# Script to map peaks to genes 
# Updated Jan 2026

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

library(GenomicRanges)
library(dplyr)
library(data.table)

map_peaks_to_targets <- function(peaks_granges, abc_df, archr_p2g = NULL, max_distance = 25000, 
                                 correlation_cutoff = 0.4, fdr_cutoff = 0.01, verbose = TRUE) {
  # Print function start
  if(verbose) cat("Starting peak-to-gene mapping process...\n")
  # Ensure peaks_granges is a GRanges object with the required annotations
  if(!inherits(peaks_granges, "GRanges")) {
    stop("peaks_granges must be a GRanges object")
  }
  
  required_mcols <- c("distToTSS", "nearestGene", "nearestTSS")
  if(!all(required_mcols %in% names(mcols(peaks_granges)))) {
    stop("peaks_granges must contain metadata columns: ", paste(required_mcols, collapse = ", "))
  }
  
  # Ensure abc_df has necessary columns
  abc_required_cols <- c("chr", "start", "end", "TargetGene", "ABC.Score")
  if(!all(abc_required_cols %in% colnames(abc_df))) {
    stop("abc_df must contain columns: ", paste(abc_required_cols, collapse = ", "))
  }
  
  # Convert ABC dataframe to GRanges
  abc_granges <- GRanges(
    seqnames = abc_df$chr,
    ranges = IRanges(start = abc_df$start, end = abc_df$end),
    gene_name = abc_df$TargetGene,
    ABC_score = abc_df$ABC.Score
  )
  
  # Create results dataframe
  results <- data.frame(
    peak_id = 1:length(peaks_granges),
    chr = as.character(seqnames(peaks_granges)),
    start = start(peaks_granges),
    end = end(peaks_granges),
    target_gene = NA_character_,
    ABC_score = as.numeric(NA),
    correlation = as.numeric(NA),
    fdr = as.numeric(NA),
    nearest_gene = as.character(mcols(peaks_granges)$nearestGene),
    distance_to_tss = abs(mcols(peaks_granges)$distToTSS),  # Ensure distance is positive
    mapping_method = NA_character_,
    stringsAsFactors = FALSE
  )
  
  # Step 1: Find overlaps between peaks and ABC regions
  if(verbose) cat("Step 1: Mapping peaks using ABC model...\n")
  overlaps <- findOverlaps(peaks_granges, abc_granges)
  
  if(length(overlaps) > 0) {
    if(verbose) cat("  Found", length(unique(queryHits(overlaps))), "peaks with ABC overlaps\n")
    # Create a dataframe of all overlaps
    overlap_df <- data.frame(
      peak_id = queryHits(overlaps),
      abc_idx = subjectHits(overlaps),
      gene_name = abc_granges$gene_name[subjectHits(overlaps)],
      ABC_score = abc_granges$ABC_score[subjectHits(overlaps)],
      stringsAsFactors = FALSE
    )
    
    # For each peak, select the ABC region with the highest score
    # Use data.table for faster group operations
    library(data.table)
    overlap_dt <- as.data.table(overlap_df)
    best_matches <- overlap_dt[, .SD[which.max(ABC_score)], by = peak_id]
    
    # Vectorized update of results for peaks with ABC matches
    results$target_gene[best_matches$peak_id] <- best_matches$gene_name
    results$ABC_score[best_matches$peak_id] <- best_matches$ABC_score
    results$mapping_method[best_matches$peak_id] <- "ABC"
  }
  
  # Step 2: For peaks without ABC matches, try using ArchR peak2gene links if provided
  if(verbose) {
    unmapped_count <- sum(is.na(results$target_gene))
    mapped_count <- nrow(results) - unmapped_count
    cat("  Successfully mapped", mapped_count, "peaks using ABC (", 
        round(mapped_count/nrow(results)*100, 1), "%)\n")
    cat("Step 2: Mapping remaining", unmapped_count, "peaks using ArchR peak2gene links...\n")
  }
  
  if(!is.null(archr_p2g)) {
    # Extract metadata from ArchR p2g object to get peak and gene information
    p2g_peak_granges <- archr_p2g@metadata$peakSet
    p2g_geneset <- archr_p2g@metadata$geneSet
    
    # Convert peak2gene relationships to a dataframe
    p2g_df <- as.data.frame(archr_p2g)
    
    # Filter based on correlation and FDR thresholds
    p2g_df <- p2g_df[p2g_df$Correlation >= correlation_cutoff & p2g_df$FDR <= fdr_cutoff, ]
    
    if(verbose) cat("  Found", nrow(p2g_df), "peak2gene links passing correlation >=", 
                    correlation_cutoff, "and FDR <=", fdr_cutoff, "\n")
    
    # Process only if we have filtered p2g links
    if(nrow(p2g_df) > 0) {
      # Get unmapped peaks from previous step
      unmapped_peaks <- which(is.na(results$target_gene))
      total_unmapped <- length(unmapped_peaks)
      
      if(verbose) {
        archr_mapped_count <- 0
        cat("  Starting ArchR peak2gene mapping for", total_unmapped, "unmapped peaks\n")
        progress_interval <- max(1, round(total_unmapped/10))
      }
      
      # Convert unmapped peaks to GRanges object for batch processing
      unmapped_granges <- GRanges(
        seqnames = results$chr[unmapped_peaks],
        ranges = IRanges(start = results$start[unmapped_peaks], end = results$end[unmapped_peaks])
      )
      
      # Find all overlaps at once - ensure we're using the correct variable name
      all_overlaps <- findOverlaps(unmapped_granges, p2g_peak_granges)
      
      if(length(all_overlaps) > 0) {
        # Calculate all overlaps efficiently
        query_starts <- start(unmapped_granges[queryHits(all_overlaps)])
        query_ends <- end(unmapped_granges[queryHits(all_overlaps)])
        subject_starts <- start(p2g_peak_granges[subjectHits(all_overlaps)])
        subject_ends <- end(p2g_peak_granges[subjectHits(all_overlaps)])
        
        overlap_starts <- pmax(query_starts, subject_starts)
        overlap_ends <- pmin(query_ends, subject_ends)
        overlap_widths <- pmax(0, overlap_ends - overlap_starts + 1)
        
        # Create a dataframe with all overlaps
        overlap_df <- data.frame(
          unmapped_idx = queryHits(all_overlaps),
          peak_idx = unmapped_peaks[queryHits(all_overlaps)],
          archr_peak_idx = subjectHits(all_overlaps),
          overlap_width = overlap_widths,
          stringsAsFactors = FALSE
        )
        
        # Find the best overlaps for each unmapped peak
        overlap_dt <- as.data.table(overlap_df)
        best_overlaps <- overlap_dt[, .SD[which.max(overlap_width)], by = unmapped_idx]
        
        # Process the best overlaps
        for(i in 1:nrow(best_overlaps)) {
          peak_idx <- best_overlaps$peak_idx[i]
          best_overlap_peak_idx <- best_overlaps$archr_peak_idx[i]
          
          # Find p2g links for this peak
          peak_links <- p2g_df[p2g_df$idxATAC == best_overlap_peak_idx, ]
          
          if(nrow(peak_links) > 0) {
            # Get the link with highest correlation
            best_link_idx <- which.max(peak_links$Correlation)
            best_link <- peak_links[best_link_idx, ]
            
            # Get gene name from gene index
            gene_idx <- best_link$idxRNA
            gene_name <- p2g_geneset$name[gene_idx]
            
            # Update results
            results$target_gene[peak_idx] <- gene_name
            results$correlation[peak_idx] <- best_link$Correlation
            results$fdr[peak_idx] <- best_link$FDR
            results$mapping_method[peak_idx] <- "ArchR_p2g"
            
            if(verbose) archr_mapped_count <- archr_mapped_count + 1
          }
          
          # Show progress periodically
          if(verbose && i %% progress_interval == 0) {
            cat("    Processed", i, "of", nrow(best_overlaps), "peaks (", 
                round(i/nrow(best_overlaps)*100), "%) - Mapped so far:", archr_mapped_count, "\n")
          }
        }
      }
      
      if(verbose) {
        cat("  Successfully mapped", archr_mapped_count, "additional peaks using ArchR peak2gene links\n")
      }
    }
  }
  
  # Step 3: For remaining unmapped peaks, use nearest gene if within max_distance
  unmapped_peaks <- which(is.na(results$target_gene))
  if(verbose) {
    cat("Step 3: Using nearest TSS for remaining", length(unmapped_peaks), "unmapped peaks (if within", 
        max_distance, "bp)...\n")
  }
  
  if(length(unmapped_peaks) > 0) {
    # Vectorized approach for assigning nearest genes
    within_distance <- results$distance_to_tss[unmapped_peaks] <= max_distance
    results$target_gene[unmapped_peaks[within_distance]] <- results$nearest_gene[unmapped_peaks[within_distance]]
    results$mapping_method[unmapped_peaks[within_distance]] <- "nearest_TSS"
    results$mapping_method[unmapped_peaks[!within_distance]] <- "unmapped"
    
    if(verbose) nearest_tss_mapped <- sum(within_distance)
  }
  
  # Set mapping method to "unmapped" for any remaining NA target genes
  results$mapping_method[is.na(results$target_gene) & results$mapping_method != "unmapped"] <- "unmapped"
  
  # Final summary
  if(verbose) {
    remaining_unmapped <- sum(results$mapping_method == "unmapped", na.rm = TRUE)
    abc_mapped <- sum(results$mapping_method == "ABC", na.rm = TRUE)
    archr_mapped <- sum(results$mapping_method == "ArchR_p2g", na.rm = TRUE)
    nearest_mapped <- sum(results$mapping_method == "nearest_TSS", na.rm = TRUE)
    total_peaks <- nrow(results)
    
    cat("\nMapping summary for", total_peaks, "peaks:\n")
    cat("  ABC mapped:", abc_mapped, "(", round(abc_mapped/total_peaks*100, 1), "%)\n")
    cat("  ArchR p2g mapped:", archr_mapped, "(", round(archr_mapped/total_peaks*100, 1), "%)\n")
    cat("  Nearest TSS mapped:", nearest_mapped, "(", round(nearest_mapped/total_peaks*100, 1), "%)\n")
    cat("  Unmapped:", remaining_unmapped, "(", round(remaining_unmapped/total_peaks*100, 1), "%)\n")
    cat("  Total mapped:", total_peaks - remaining_unmapped, "(", 
        round((total_peaks - remaining_unmapped)/total_peaks*100, 1), "%)\n")
  }
  
  return(results)
}



setwd(paste0(PDM_FINAL, "/PeakSets/Mapped_ABC/"))
celltypes <- list.files(paste0(PDM_FINAL, "/PeakSets/GRanges/"), pattern = ".rds")
peak_base <- paste0(PDM_FINAL, "/PeakSets/GRanges/")
abc_base <- paste0(SOFTWARE_DIR, "/ABC-Enhancer-Gene-Prediction/results/")
p2g1 <- readRDS(paste0(PDM_FINAL, "/PeakSets/Mapped_ABC/peak2genes_nd.rds"))

for(cell in celltypes){
  celln <- gsub("-reproduciblePeaks.gr.rds", "", cell)
  celln <- gsub("\\.", "-", celln)
  peakfile <- paste0(peak_base, cell)
  peaks <- readRDS(peakfile)
  
  abcfile <- paste0(abc_base, celln, "/Predictions")
  abcfile <- list.files(abcfile, pattern = "EnhancerPredictions_", full.names = T)[1]
  abc_df <- fread(abcfile)
  
  results <- map_peaks_to_targets(peaks, abc_df, archr_p2g = p2g1)
  write.csv(results, paste0(celln, "_peak_to_target_mapping.csv"), row.names = FALSE)
}

