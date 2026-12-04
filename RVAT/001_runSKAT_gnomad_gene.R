#!/usr/bin/env Rscript

# SKATO Analysis R Script
# Converted from SGE batch script
# Updated Jan 2026

# Load required libraries
## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

library(data.table)
library(SKAT)
library(GenomicRanges)
library(dplyr)
library(stringr)
library(ggplot2)

# Create logs and results directories if they don't exist
dir.create("logs", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Function to read cell types from a file
# If the file doesn't exist, you can set default cell types here
read_cell_types <- function(file_path = "cell_types.txt") {
  if (file.exists(file_path)) {
    cell_types <- readLines(file_path)
  } else {
    # Default cell types if file doesn't exist - modify this as needed
    cell_types <- c("cell_type_1", "cell_type_2", "cell_type_3")
    cat("Cell types file not found. Using default cell types.\n")
    cat("To specify your own cell types, create a file named 'cell_types.txt' with one cell type per line.\n")
  }
  return(cell_types)
}

# Load peak-to-target gene mapping
load_peak_to_target <- function(file_path) {
  tryCatch({
    # Load the CSV file containing peak-to-target gene mapping
    cat("Loading peak-to-target mapping file:", file_path, "\n")
    peak_target_map <- fread(file_path)
    
    # Process columns based on actual file structure
    # Based on the columns: peak_id, chr, start, end, target_gene, ABC_score, correlation
    if(!"gene" %in% colnames(peak_target_map) && "target_gene" %in% colnames(peak_target_map)) {
      # Rename target_gene to gene for consistency with rest of the code
      setnames(peak_target_map, "target_gene", "gene")
    }
    
    # Ensure we have the necessary columns
    required_cols <- c("chr", "start", "end", "gene")
    if(!all(required_cols %in% colnames(peak_target_map))) {
      stop("Missing required columns in peak-to-target mapping file. Required columns: chr, start, end, gene(or target_gene)")
    }
    
    # Process chromosome names (if needed)
    peak_target_map[, chr := gsub("chr", "", chr)]
    peak_target_map <- peak_target_map[peak_target_map$chr != "X",]
    peak_target_map[, chr := as.integer(chr)]
    
    # Remove peaks with NA target genes
    initial_count <- nrow(peak_target_map)
    peak_target_map <- peak_target_map[!is.na(gene) & gene != "NA" & gene != ""]
    na_count <- initial_count - nrow(peak_target_map)
    if(na_count > 0) {
      cat(sprintf("Removed %d peaks with missing target gene information\n", na_count))
    }
    
    # Optional: we could filter by ABC_score if desired
    # For example: peak_target_map <- peak_target_map[ABC_score >= 0.1]
    
    setkey(peak_target_map, chr, start, end)
    return(peak_target_map)
  }, error = function(e) {
    cat("Error in load_peak_to_target:", e$message, "\n")
    stop(e)
  })
}

# Updated function to load and filter SNP data with log-normalized weights
load_snp_data <- function(bim_path, weights_path, weight_percentile) {
  tryCatch({
    # Load SNP data
    cat("Loading SNP data from:", bim_path, "\n")
    snp_data <- fread(bim_path)
    setnames(snp_data, c("#CHROM", "POS", "ID", "REF", "ALT"))
    
    # Load and process weights
    cat("Loading weights data from:", weights_path, "\n")
    weights <- fread(weights_path, header = TRUE)
    weights$snp_ID <- paste0(weights$CHR,"_",weights$POS0+1,"_", weights$REF, "_", weights$ALT)
    weights <- weights[,c('snp_ID', 'probs_jsd_diff')]
    setnames(weights, c("snp_ID", "weights"))
    weights[, weights := abs(weights)]
    
    # Store original weights
    weights[, weights_original := weights]
    
    # Apply log transformation (adding a small constant to avoid log(0))
    min_non_zero <- min(weights$weights[weights$weights > 0], na.rm = TRUE)
    epsilon <- min_non_zero / 10  # Small constant to avoid log(0)
    
    weights[, weights_log := log1p(weights + epsilon)]  # log1p = log(x + 1) to handle small values better
    
    # Then normalize to [0,1] range
    min_log <- min(weights$weights_log, na.rm = TRUE)
    max_log <- max(weights$weights_log, na.rm = TRUE)
    weights[, weights_normalized := (weights_log - min_log) / (max_log - min_log)]
    
    # Get the original weight threshold for comparison
    orig_weight_threshold <- quantile(weights$weights, weight_percentile)
    log_weight_threshold <- quantile(weights$weights_log, weight_percentile)
    norm_weight_threshold <- quantile(weights$weights_normalized, weight_percentile)
    
    cat(sprintf("Original weight threshold: %f\n", orig_weight_threshold))
    cat(sprintf("Log-transformed threshold: %f\n", log_weight_threshold))
    cat(sprintf("Log-normalized threshold: %f\n", norm_weight_threshold))
    
    # Filter weights for top SNPs using the ORIGINAL weights
    # This is the key change - we threshold based on original weights as requested
    top_weights <- weights[weights >= orig_weight_threshold]
    
    # Set the log-normalized weights as the primary weights
    setnames(top_weights, "weights", "weights_raw")
    setnames(top_weights, "weights_normalized", "weights")
    
    # Filter SNP data based on weights
    filtered_snp_data <- snp_data[ID %in% top_weights$snp_ID]
    colnames(filtered_snp_data) <- c("chr", "pos", "snp_ID", "ref", "alt")
    
    # Generate diagnostic plots
    tryCatch({
      # Create weight distribution comparison plot - protecting against log(0)
      weights_for_plot <- weights
      
      # Create a temporary data.frame for plotting to avoid modifying original data
      plot_data <- data.frame(
        original = weights_for_plot$weights_original,
        log_transform = weights_for_plot$weights_log,
        normalized = weights_for_plot$weights_normalized
      )
      
      # Remove zeros for log scale plotting
      plot_data <- plot_data[plot_data$original > 0, ]
      
      p1 <- ggplot(plot_data) +
        geom_density(aes(original), fill = "blue", alpha = 0.3) +
        geom_density(aes(log_transform), fill = "red", alpha = 0.3) +
        geom_density(aes(normalized), fill = "green", alpha = 0.3) +
        labs(title = "Weight Distributions", 
             x = "Weight Value", 
             y = "Density") +
        theme_minimal()
      
      # Save the plot
      ggsave("weight_distributions.pdf", p1, width = 8, height = 6)
      
      cat("Generated diagnostic plots for weight distributions\n")
    }, error = function(e) {
      cat("Warning: Error generating plots:", e$message, "\n")
    })
    
    return(list(snp_data = filtered_snp_data, weights = top_weights))
  }, error = function(e) {
    cat("Error in load_snp_data:", e$message, "\n")
    stop(e)
  })
}

# Function to calculate MAF and filter rare variants
calculate_and_filter_maf <- function(snp_data, freq_path, bim_path, fam_path, maf_threshold) {
  tryCatch({
    cat("Loading frequency data from:", freq_path, "\n")
    freq_data <- fread(freq_path)
    
    # Check if MAF column exists and is numeric
    if(!"MAF" %in% colnames(freq_data)) {
      stop("MAF column not found in frequency data")
    }
    
    # Convert MAF to numeric if needed
    if(!is.numeric(freq_data$MAF)) {
      cat("Converting MAF to numeric in frequency data\n")
      freq_data[, MAF := as.numeric(as.character(MAF))]
      
      # Check for NAs after conversion
      na_count <- sum(is.na(freq_data$MAF))
      if(na_count > 0) {
        cat(sprintf("Warning: %d NA values in MAF after conversion. Removing these rows.\n", na_count))
        freq_data <- freq_data[!is.na(MAF)]
      }
    }
    
    # Filter for rare variants
    rare_variants <- freq_data[MAF <= maf_threshold]
    
    # Filter SNP data
    filtered_snp_data <- snp_data[snp_ID %in% rare_variants$SNP]
    
    # Return both the filtered SNP data and the frequency data for MAF-based weights
    return(list(
      filtered_snp_data = filtered_snp_data,
      freq_data = freq_data
    ))
  }, error = function(e) {
    cat("Error in calculate_and_filter_maf:", e$message, "\n")
    stop(e)
  })
}

# Function to create MAF-based weights using a logistic function
create_maf_weights <- function(snp_gene_sets, freq_data, midpoint = 0.005, steepness = 1000) {
  tryCatch({
    # Extract the SNPs in our gene sets
    snps_to_weight <- unique(snp_gene_sets$snp_ID)
    
    # Filter frequency data for these SNPs - ensure it's a data.table
    snp_freq <- as.data.table(freq_data[freq_data$SNP %in% snps_to_weight, ])
    
    # Check and convert MAF column to numeric if needed
    if(!is.numeric(snp_freq$MAF)) {
      cat("Converting MAF column to numeric\n")
      snp_freq[, MAF := as.numeric(as.character(MAF))]
      
      # Check for any NA values after conversion
      na_count <- sum(is.na(snp_freq$MAF))
      if(na_count > 0) {
        cat(sprintf("Warning: %d NA values found in MAF after conversion. Removing these rows.\n", na_count))
        snp_freq <- snp_freq[!is.na(snp_freq$MAF), ]
      }
    }
    
    # Apply logistic weighting function with proper data.table syntax
    snp_freq[, maf_weight := 1 / (1 + exp(steepness * (MAF - midpoint)))]
    
    # Handle potential NA values or Inf values in maf_weight
    na_inf_count <- sum(is.na(snp_freq$maf_weight) | is.infinite(snp_freq$maf_weight))
    if(na_inf_count > 0) {
      cat(sprintf("Warning: %d NA or Inf values found in maf_weight. Setting these to 0.\n", na_inf_count))
      snp_freq[is.na(maf_weight) | is.infinite(maf_weight), maf_weight := 0]
    }
    
    # Normalize weights to [0,1] range - carefully handling potential issues
    if(all(snp_freq$maf_weight == 0)) {
      cat("Warning: All maf_weight values are 0. Setting all normalized weights to 0.5.\n")
      snp_freq[, maf_weight_norm := 0.5]
    } else {
      # Find min and max manually to avoid issues with data.frame summary functions
      min_weight <- min(snp_freq$maf_weight, na.rm = TRUE)
      max_weight <- max(snp_freq$maf_weight, na.rm = TRUE)
      
      # Check if min equals max (to avoid division by zero)
      if(min_weight == max_weight) {
        cat(sprintf("Warning: All non-zero maf_weight values are identical (%f). Setting all normalized weights to 1.\n", 
                    min_weight))
        snp_freq[, maf_weight_norm := 1]
      } else {
        snp_freq[, maf_weight_norm := (maf_weight - min_weight) / (max_weight - min_weight)]
      }
    }
    
    # Create the weights data.table in the format needed for SKAT
    maf_weights <- data.table(
      snp_ID = snp_freq$SNP,
      weights = snp_freq$maf_weight_norm
    )
    
    # Plot the relationship between MAF and weights
    tryCatch({
      # Add a small constant to MAF for log scale plotting (to avoid log(0))
      plot_data <- as.data.frame(snp_freq)
      plot_data$MAF_plot <- pmax(plot_data$MAF, 1e-5)  # Ensure minimum value for log scale
      
      p <- ggplot(plot_data, aes(x = MAF_plot, y = maf_weight_norm)) +
        geom_point(alpha = 0.3) +
        scale_x_log10() +
        labs(title = "MAF-based Weights", 
             x = "Minor Allele Frequency (log scale)", 
             y = "Weight") +
        theme_minimal()
      
      ggsave("maf_weights.pdf", p, width = 8, height = 6)
    }, error = function(e) {
      cat("Warning: Could not create or save plot due to error:", e$message, "\n")
    })
    
    return(maf_weights)
  }, error = function(e) {
    cat("Error in create_maf_weights:", e$message, "\n")
    stop(e)
  })
}

# Function to find overlaps and group by target gene
find_snp_gene_sets <- function(peak_target_map, snp_data) {
  tryCatch({
    # Prepare SNP data for overlap
    snp_data$chr <- as.numeric(gsub("chr", "", snp_data$chr))
    snp_data[, start := pos]
    snp_data[, end := pos]
    setkey(snp_data, chr, start, end)
    
    # Find overlaps between SNPs and peaks
    snp_regions <- foverlaps(snp_data, peak_target_map, nomatch = 0)
    
    # Create a unique SetID for each target gene
    # This groups SNPs by their target genes rather than by peak regions
    snp_gene_sets <- snp_regions[, .(gene, snp_ID)]
    
    return(snp_gene_sets)
  }, error = function(e) {
    cat("Error in find_snp_gene_sets:", e$message, "\n")
    stop(e)
  })
}

# Function to process covariates
process_covariates <- function(clinical_data, pca_path, fam_ids) {
  tryCatch({
    # Load PCA data with the format shown in the example
    cat("Loading PCA data from:", pca_path, "\n")
    pca_data <- data.frame(fread(pca_path))
    
    # Check if X.IID column exists
    if(!"X.IID" %in% colnames(pca_data)) {
      # Try to find IID column
      if("IID" %in% colnames(pca_data)) {
        cat("Using existing IID column\n")
      } else {
        stop("Neither X.IID nor IID column found in PCA data")
      }
    } else {
      pca_data$IID <- pca_data$X.IID
    }
    
    # Extract subject IDs and first 5 PCs
    pc_cols <- paste0("PC", 1:5)
    if(!all(pc_cols %in% colnames(pca_data))) {
      stop("Missing PC columns in PCA data")
    }
    
    pcs <- pca_data[, c("IID", pc_cols)]
    
    # Convert to data.frame to ensure proper handling
    pcs <- as.data.frame(pcs)
    rownames(pcs) <- pcs$IID
    pcs$IID <- NULL
    
    # Get sex information from clinical data
    if(!"biological_sex_for_qc" %in% colnames(clinical_data)) {
      stop("biological_sex_for_qc column not found in clinical data")
    }
    
    sex_data <- data.frame(
      IID = clinical_data$GP2ID,
      Sex = ifelse(clinical_data$biological_sex_for_qc == "Male", 1, 0)
    )
    rownames(sex_data) <- sex_data$IID
    sex_data$IID <- NULL
    
    # Merge PC and sex data
    # First, identify the samples that have both PC and sex data
    common_samples <- intersect(rownames(pcs), rownames(sex_data))
    
    if(length(common_samples) == 0) {
      stop("No common samples between PC and sex data")
    }
    
    # Create covariate matrix with both PCs and sex
    covariates <- data.frame(
      PC1 = pcs[common_samples, "PC1"],
      PC2 = pcs[common_samples, "PC2"],
      PC3 = pcs[common_samples, "PC3"], 
      PC4 = pcs[common_samples, "PC4"],
      PC5 = pcs[common_samples, "PC5"],
      Sex = sex_data[common_samples, "Sex"]
    )
    rownames(covariates) <- common_samples
    
    # Ensure covariates are ordered according to FAM IDs
    # First check if all FAM IDs are in our covariates
    missing_ids <- setdiff(fam_ids, rownames(covariates))
    if(length(missing_ids) > 0) {
      warning(paste("Missing covariate data for", length(missing_ids), "samples in FAM file"))
    }
    
    # Get the intersection of FAM IDs and covariate IDs
    valid_ids <- intersect(fam_ids, rownames(covariates))
    
    if(length(valid_ids) == 0) {
      stop("No valid IDs found in common between FAM and covariates")
    }
    
    # Reorder covariates to match FAM order (for valid IDs)
    covariates_ordered <- covariates[match(valid_ids, rownames(covariates)),]
    
    # Convert to data.table for consistent return format
    covariates_dt <- as.data.table(covariates_ordered, keep.rownames = TRUE)
    setnames(covariates_dt, "rn", "IID")
    
    return(covariates_dt)
  }, error = function(e) {
    cat("Error in process_covariates:", e$message, "\n")
    stop(e)
  })
}

# Function to load and process phenotype data
process_phenotype_data <- function(fam_path, phenotype_path) {
  tryCatch({
    # Load FAM data
    cat("Loading FAM data from:", fam_path, "\n")
    fam_data <- fread(fam_path, header = FALSE)
    setnames(fam_data, c("Family_ID", "Individual_ID", "Paternal_ID", "Maternal_ID", "Sex", "Phenotype"))
    
    # Load phenotype data
    cat("Loading phenotype data from:", phenotype_path, "\n")
    df <- fread(phenotype_path)
    
    if(!"GP2ID" %in% colnames(df)) {
      stop("GP2ID column not found in phenotype data")
    }
    
    if(!"baseline_GP2_phenotype_for_qc" %in% colnames(df)) {
      stop("baseline_GP2_phenotype_for_qc column not found in phenotype data")
    }
    
    # Filter to match FAM IDs
    df <- df[GP2ID %in% fam_data$Individual_ID]
    
    if(nrow(df) == 0) {
      stop("No matching IDs found between phenotype data and FAM file")
    }
    
    phenotype <- data.frame(
      ID = df$GP2ID,
      trait = ifelse(df$baseline_GP2_phenotype_for_qc == "PD", 1, 0)
    )
    
    return(list(phenotype = phenotype, clinical_data = df))
  }, error = function(e) {
    cat("Error in process_phenotype_data:", e$message, "\n")
    stop(e)
  })
}

# Modified main workflow function to run both original and MAF-based SKATO tests
run_skato_analysis_by_gene <- function(peak_to_target_path, bim_path, pvar_path, fam_path, bed_path, freq_path,
                                       weights_path, phenotype_path, pca_path, 
                                       maf_threshold, weight_percentile) {
  tryCatch({
    # Load peak-to-target gene mapping
    peak_target_map <- load_peak_to_target(file_path = peak_to_target_path)
    cat(sprintf("Loaded %d peaks mapped to %d target genes\n", 
                nrow(peak_target_map), 
                length(unique(peak_target_map$gene))))
    
    # Load SNP data with log-normalized weights
    snp_data_list <- load_snp_data(bim_path = pvar_path, weights_path = weights_path,
                                   weight_percentile = weight_percentile)
    cat(sprintf("Loaded %d SNPs with weights in the top %.1f%%\n", 
                nrow(snp_data_list$snp_data), 
                weight_percentile * 100))
    
    # Filter for rare variants and get MAF data
    filtered_data <- calculate_and_filter_maf(
      snp_data = snp_data_list$snp_data, 
      bim_path = pvar_path, 
      fam_path = fam_path, 
      maf_threshold = maf_threshold,
      freq_path = freq_path
    )
    
    snp_data_list$snp_data <- filtered_data$filtered_snp_data
    
    cat(sprintf("Filtered to %d rare variants (MAF < %f)\n", 
                nrow(snp_data_list$snp_data), 
                maf_threshold))
    
    # Find overlaps between SNPs and peaks, then group by target genes
    snp_gene_sets <- find_snp_gene_sets(peak_target_map = peak_target_map, 
                                        snp_data = snp_data_list$snp_data)
    
    # Check if we have any SNPs after filtering
    if (nrow(snp_gene_sets) == 0) {
      stop("No SNPs remain after filtering. Consider adjusting thresholds.")
    }
    
    # Print summary statistics
    cat(sprintf("Final analysis will include %d SNPs in %d unique gene-based sets\n", 
                length(unique(snp_gene_sets$snp_ID)), 
                length(unique(snp_gene_sets$gene))))
    
    # Optional: Summary of SNPs per gene
    gene_snp_counts <- snp_gene_sets[, .N, by = gene]
    setorder(gene_snp_counts, -N)
    cat("\nTop 10 genes by number of SNPs:\n")
    print(head(gene_snp_counts, 10))
    
    # Write SetID file - now organized by target gene
    snp_gene_sets <- snp_gene_sets[!duplicated(snp_gene_sets),]
    fwrite(snp_gene_sets, "gene_based_sets.SetID", sep = "\t", col.names = FALSE)
    
    # Create MAF-based weights
    maf_weights <- create_maf_weights(snp_gene_sets, filtered_data$freq_data)
    
    # Process original weights
    original_weights <- snp_data_list$weights
    setorder(original_weights, snp_ID)
    
    # Create combined weights (original × MAF)
    combined_weights <- merge(
      original_weights[, .(snp_ID, orig_weight = weights)],
      maf_weights[, .(snp_ID, maf_weight = weights)],
      by = "snp_ID"
    )
    
    # Calculate product of weights
    combined_weights[, product_weight := orig_weight * maf_weight]
    
    # Normalize the product weights to [0,1]
    min_prod <- min(combined_weights$product_weight)
    max_prod <- max(combined_weights$product_weight)
    
    if(min_prod == max_prod) {
      cat("Warning: All combined weights are identical. Setting normalized weights to 1.\n")
      combined_weights[, product_weight_norm := 1]
    } else {
      combined_weights[, product_weight_norm := (product_weight - min_prod) / (max_prod - min_prod)]
    }
    
    # Create final combined weights data.table for SKAT
    combined_weights_dt <- data.table(
      snp_ID = combined_weights$snp_ID,
      weights = combined_weights$product_weight_norm
    )
    
    # Write detailed weights for reference
    if("weights_raw" %in% colnames(original_weights) && 
       "weights_log" %in% colnames(original_weights)) {
      fwrite(original_weights[, .(snp_ID, weights_raw, weights_log, weights)], 
             "original_weights_comparison.txt", sep = "\t")
    }
    
    # Write all three weight sets
    fwrite(original_weights[, .(snp_ID, weights)], "original_weights.txt", sep = "\t", col.names = FALSE)
    fwrite(maf_weights, "maf_weights.txt", sep = "\t", col.names = FALSE)
    fwrite(combined_weights_dt, "combined_weights.txt", sep = "\t", col.names = FALSE)
    
    # Compare all three weight sets
    weights_comparison <- merge(
      original_weights[, .(snp_ID, original_weight = weights)],
      maf_weights[, .(snp_ID, maf_weight = weights)],
      by = "snp_ID"
    )
    weights_comparison <- merge(
      weights_comparison,
      combined_weights_dt[, .(snp_ID, combined_weight = weights)],
      by = "snp_ID"
    )
    fwrite(weights_comparison, "weights_comparison_all.txt", sep = "\t")
    
    # Create a visualization of all three weight schemes
    tryCatch({
      # Create a long-format data table for plotting
      plot_data <- melt(
        weights_comparison, 
        id.vars = "snp_ID",
        measure.vars = c("original_weight", "maf_weight", "combined_weight"),
        variable.name = "weight_type",
        value.name = "weight_value"
      )
      
      # Add MAF information for x-axis
      snp_maf <- filtered_data$freq_data[SNP %in% plot_data$snp_ID, .(SNP, MAF)]
      setnames(snp_maf, "SNP", "snp_ID")
      plot_data <- merge(plot_data, snp_maf, by = "snp_ID")
      
      # Ensure MAF is positive for log scale
      plot_data$MAF_plot <- pmax(plot_data$MAF, 1e-5)
      
      # Plot weight distributions by MAF
      p <- ggplot(plot_data, aes(x = MAF_plot, y = weight_value, color = weight_type)) +
        geom_point(alpha = 0.3, size = 0.8) +
        scale_x_log10() +
        labs(title = "Weight Distributions by MAF", 
             x = "Minor Allele Frequency (log scale)", 
             y = "Weight Value",
             color = "Weight Type") +
        scale_color_manual(values = c("red", "blue", "purple"),
                           labels = c("Combined", "MAF-based", "Original")) +
        theme_minimal()
      
      ggsave("weight_comparison_by_maf.pdf", p, width = 8, height = 6)
      
      # Density plot to compare distributions
      p2 <- ggplot(plot_data) +
        geom_density(aes(x = weight_value, fill = weight_type), alpha = 0.3) +
        labs(title = "Weight Value Distributions", 
             x = "Weight Value", 
             y = "Density",
             fill = "Weight Type") +
        scale_fill_manual(values = c("red", "blue", "purple"),
                          labels = c("Combined", "MAF-based", "Original")) +
        theme_minimal()
      
      ggsave("weight_distribution_comparison.pdf", p2, width = 8, height = 6)
    }, error = function(e) {
      cat("Warning: Error generating weight comparison plots:", e$message, "\n")
    })
    
    # Generate SSD file
    cat("Generating SSD file...\n")
    Generate_SSD_SetID(
      File.Bed = bed_path,
      File.Bim = bim_path,
      File.Fam = fam_path,
      File.SetID = "gene_based_sets.SetID",
      File.SSD = "gene_based_output.SSD",
      File.Info = "gene_based_output.Info"
    )
    
    # Process phenotype data
    cat("Processing phenotype data...\n")
    phenotype_data <- process_phenotype_data(fam_path = fam_path, phenotype_path = phenotype_path)
    FAM <- Read_Plink_FAM(fam_path, Is.binary = TRUE)
    
    # Process covariates (now with 5 PCs)
    cat("Processing covariates...\n")
    covariates <- process_covariates(clinical_data = phenotype_data$clinical_data, 
                                     pca_path = pca_path, 
                                     fam_ids = FAM$IID)
    
    # Ensure phenotype order matches FAM
    setDT(phenotype_data$phenotype, key = "ID")
    phenotype <- phenotype_data$phenotype[FAM$IID]
    
    # Create a data frame for the SKAT model with phenotype and covariates
    model_data <- data.frame(
      IID = FAM$IID,
      Phenotype = as.integer(phenotype$trait)
    )
    
    # Merge with covariates
    model_data <- merge(model_data, covariates, by = "IID", all.x = TRUE)
    
    # Replace any missing values with means
    for(col in c("PC1", "PC2", "PC3", "PC4", "PC5", "Sex")) {
      if(any(is.na(model_data[[col]]))) {
        warning(paste("Replacing missing values in", col, "with mean"))
        model_data[[col]][is.na(model_data[[col]])] <- mean(model_data[[col]], na.rm = TRUE)
      }
    }
    
    # Create formula with 5 PCs and Sex as covariates
    formula <- Phenotype ~ PC1 + PC2 + PC3 + PC4 + PC5 + Sex
    
    # Run SKAT-O analysis with original weights
    cat("Opening SSD file and running SKAT-O analysis...\n")
    
    # Use tryCatch to prevent crashes during SKAT analysis
    results_list <- list()
    
    # Create a function to safely run SKAT tests
    safe_skat_test <- function(ssd_info, obj, weights, test_name, robust = FALSE) {
      tryCatch({
        cat(paste("Running", test_name, "test...\n"))
        if(robust) {
          result <- SKATBinary_Robust.SSD.All(
            ssd_info, obj, 
            kernel = "linear.weighted", 
            weights.beta = c(0.5,0.5), 
            obj.SNPWeight = weights, 
            max_maf = 1
          )
        } else {
          result <- SKATBinary.SSD.All(
            ssd_info, obj, 
            kernel = "linear.weighted", 
            weights.beta = c(0.5,0.5), 
            obj.SNPWeight = weights, 
            max_maf = 1
          )
        }
        return(result)
      }, error = function(e) {
        cat(paste("Error in", test_name, "test:", e$message, "\n"))
        # Return empty result with same structure
        return(list(results = data.frame()))
      })
    }
    
    # Open SSD file
    SSD.INFO <- Open_SSD("gene_based_output.SSD", "gene_based_output.Info")
    
    # Create SKAT null model with the model data and formula
    obj <- SKAT_Null_Model(formula, out_type = "D", data = model_data)
    
    # Read weight files
    cat("Reading weight files...\n")
    original_weights_re <- Read_SNP_WeightFile("original_weights.txt")
    maf_weights_re <- Read_SNP_WeightFile("maf_weights.txt")
    combined_weights_re <- Read_SNP_WeightFile("combined_weights.txt")
    
    # Run all tests with error handling
    results_list$original <- safe_skat_test(SSD.INFO, obj, original_weights_re, "original weights standard")
    results_list$original_robust <- safe_skat_test(SSD.INFO, obj, original_weights_re, "original weights robust", robust = TRUE)
    results_list$maf <- safe_skat_test(SSD.INFO, obj, maf_weights_re, "MAF weights standard")
    results_list$maf_robust <- safe_skat_test(SSD.INFO, obj, maf_weights_re, "MAF weights robust", robust = TRUE)
    results_list$combined <- safe_skat_test(SSD.INFO, obj, combined_weights_re, "combined weights standard")
    results_list$combined_robust <- safe_skat_test(SSD.INFO, obj, combined_weights_re, "combined weights robust", robust = TRUE)
    
    # Close SSD file
    Close_SSD()
    
    return(results_list)
  }, error = function(e) {
    cat("Error in run_skato_analysis_by_gene:", e$message, "\n")
    return(list(error = e$message))
  })
}

# Function to safely write CSV files
safe_write_csv <- function(data, filename, default_message = "No results") {
  tryCatch({
    if(!is.null(data) && !is.null(data$results) && nrow(data$results) > 0) {
      write.csv(data$results, filename, row.names = FALSE)
      cat("Saved results to", filename, "\n")
    } else {
      # Create an empty file with a message
      cat(default_message, file = filename)
      cat("Created empty file", filename, "with message\n")
    }
  }, error = function(e) {
    cat("Error writing to", filename, ":", e$message, "\n")
    # Create an error file
    cat(paste("Error:", e$message), file = paste0(filename, ".error"))
  })
}

# Main function to process a single cell type
process_cell_type <- function(cell, 
                              phenotype_path = paste0(PDM_ROOT, "/GP2/release8_13092024_clinical_data_master_key_release8_final_terra.csv"),
                              pca_path = paste0(PDM_ROOT, "/GP2/plink2/ancestry_pcs.eigenvec"),
                              base_dir = paste0(PDM_ROOT, "/")) {
  
  cat("\n\n=============================================\n")
  cat("Processing cell type:", cell, "\n")
  cat("=============================================\n\n")
  
  # Create working directory for this cell type
  work_dir <- paste0("celltype_gnomad_", cell)
  dir.create(work_dir, showWarnings = FALSE)
  
  # Save current directory to return to it later
  original_dir <- getwd()
  
  # Change to cell type directory
  setwd(work_dir)
  cat("Working in directory:", getwd(), "\n")
  
  # Replace hyphens with dots in the cell name for file path
  cellt <- gsub("\\.", "-", cell)
  
  # Define file paths for this cell type
  peak_target_path <- file.path(base_dir, "Final_Objects/PeakSets/Mapped_ABC", paste0(cellt, "_peak_to_target_mapping.csv"))
  bed_path <- file.path(base_dir, "GP2/plink2/region_filtered_snps", paste0(cell, "_peak_set"), "merged.bed")
  pvar_path <- file.path(base_dir, "GP2/plink2/region_filtered_snps", paste0(cell, "_peak_set"), "merged_pgen.pvar")
  bim_path <- file.path(base_dir, "GP2/plink2/region_filtered_snps", paste0(cell, "_peak_set"), "merged.bim")
  fam_path <- file.path(base_dir, "GP2/plink2/region_filtered_snps", paste0(cell, "_peak_set"), "merged.fam")
  weights_path <- file.path(base_dir, "GP2/plink2/reformatted_snps", paste0(cell, "_scored.tsv"))
  freq_path <- file.path(base_dir, "GP2/plink2/annovar/gnomad_frequency.tsv")
  
  # Check if files exist
  files_to_check <- c(peak_target_path, bed_path, pvar_path, bim_path, fam_path, weights_path, freq_path)
  missing_files <- files_to_check[!file.exists(files_to_check)]
  
  if(length(missing_files) > 0) {
    cat("ERROR: The following required files are missing:\n")
    cat(paste(" -", missing_files), sep = "\n")
    cat("Skipping analysis for this cell type.\n")
    
    # Return to original directory
    setwd(original_dir)
    return(FALSE)
  }
  
  # Run SKATO analysis
  tryCatch({
    cat("Starting SKATO analysis...\n")
    
    results <- run_skato_analysis_by_gene(
      peak_to_target_path = peak_target_path,
      bed_path = bed_path,
      bim_path = bim_path,
      pvar_path = pvar_path,
      fam_path = fam_path,
      weights_path = weights_path,
      phenotype_path = phenotype_path,
      pca_path = pca_path,
      maf_threshold = 0.01,
      weight_percentile = 0.975,
      freq_path = freq_path
    )
    
    # Save both result sets
    saveRDS(results, paste0(cell, "_gene_based_skato_results_combined.rds"))
    
    # Save individual results files
    safe_write_csv(results$original, paste0(cell, "_gnomad_gene_based_skato_results_original.csv"))
    safe_write_csv(results$original_robust, paste0(cell, "_gnomad_gene_based_skato_results_original_robust.csv"))
    safe_write_csv(results$maf, paste0(cell, "_gnomad_gene_based_skato_results_maf.csv"))
    safe_write_csv(results$maf_robust, paste0(cell, "_gnomad_gene_based_skato_results_maf_robust.csv"))
    safe_write_csv(results$combined, paste0(cell, "_gnomad_gene_based_skato_results_combined_weights.csv"))
    safe_write_csv(results$combined_robust, paste0(cell, "_gnomad_gene_based_skato_results_combined_weights_robust.csv"))
    
    # Save the weight comparison data
    weights_file <- paste0(cell, "_gnomad_weights_comparison.csv")
    if(file.exists("weights_comparison_all.txt")) {
      weight_data <- fread("weights_comparison_all.txt")
      write.csv(weight_data, weights_file, row.names = FALSE)
      cat("Saved weight comparison data to", weights_file, "\n")
    }
    
    # Generate a combined results file with all six tests
    all_results_available <- all(sapply(list(
      results$original$results,
      results$original_robust$results,
      results$maf$results,
      results$maf_robust$results,
      results$combined$results,
      results$combined_robust$results
    ), function(x) !is.null(x) && nrow(x) > 0))
    
    if(all_results_available) {
      # Add test type identifier to each result set
      results$original$results$test_type <- "original_weights_standard"
      results$original_robust$results$test_type <- "original_weights_robust"
      results$maf$results$test_type <- "maf_weights_standard"
      results$maf_robust$results$test_type <- "maf_weights_robust"
      results$combined$results$test_type <- "combined_weights_standard"
      results$combined_robust$results$test_type <- "combined_weights_robust"
      
      # Combine the results
      combined_results <- rbindlist(list(
        results$original$results,
        results$original_robust$results,
        results$maf$results,
        results$maf_robust$results,
        results$combined$results,
        results$combined_robust$results
      ), fill = TRUE)
      
      # Write the combined results
      write.csv(combined_results, paste0(cell, "_gnomad_gene_based_skato_results_combined.csv"), row.names = FALSE)
      cat("Saved combined results to", paste0(cell, "_gnomad_gene_based_skato_results_combined.csv"), "\n")
    } else {
      cat("Not all result sets are available, skipping combined results file\n")
    }
    
    # Copy plot files to results directory if they exist
    results_dir <- file.path(original_dir, "results")
    dir.create(results_dir, showWarnings = FALSE)
    
    plot_files <- c(
      "weight_comparison_by_maf.pdf" = paste0(cell, "_gnomad_weight_comparison_by_maf.pdf"),
      "weight_distribution_comparison.pdf" = paste0(cell, "_gnomad_weight_distribution_comparison.pdf")
    )
    
    for(src_file in names(plot_files)) {
      if(file.exists(src_file)) {
        dest_file <- file.path(results_dir, plot_files[src_file])
        file.copy(src_file, dest_file, overwrite = TRUE)
        cat("Copied", src_file, "to", dest_file, "\n")
      }
    }
    
    # Copy result files to the main results directory
    result_files <- list.files(pattern = paste0(cell, "_gnomad_.*\\.(csv|rds)$"))
    if(length(result_files) > 0) {
      for(file in result_files) {
        dest_file <- file.path(results_dir, file)
        file.copy(file, dest_file, overwrite = TRUE)
        cat("Copied", file, "to", dest_file, "\n")
      }
    }
    
    cat("Analysis completed successfully for cell type", cell, "\n")
    success <- TRUE
    
  }, error = function(e) {
    cat("Error in analysis for cell type", cell, ":", e$message, "\n")
    # Create an error file
    err_file <- paste0(cell, "_gnomad_analysis_error.txt")
    cat(paste("Error:", e$message), file = err_file)
    
    # Copy error file to results directory
    file.copy(err_file, file.path(original_dir, "results", err_file), overwrite = TRUE)
    
    success <- FALSE
  })
  
  # Return to original directory
  setwd(original_dir)
  
  cat("Finished processing cell type:", cell, "\n\n")
  return(success)
}

# Main script execution
main <- function() {
  # Set up directories
  dir.create("results", showWarnings = FALSE)
  dir.create("logs", showWarnings = FALSE)
  
  # Get cell types
  cell_types <- read_cell_types()
  
  if(length(cell_types) == 0) {
    stop("No cell types found. Please create a cell_types.txt file with one cell type per line.")
  }
  
  cat("Found", length(cell_types), "cell types to process\n")
  cat("Cell types:", paste(cell_types, collapse = ", "), "\n\n")
  
  # Process each cell type
  results <- list()
  
  for(i in seq_along(cell_types)) {
    cell <- cell_types[i]
    cat(sprintf("\nProcessing cell type %d of %d: %s\n", i, length(cell_types), cell))
    
    # Create log file for this cell type
    log_file <- paste0("logs/skato_gnomad_", cell, ".log")
    err_file <- paste0("logs/skato_gnomad_", cell, ".err")
    
    # Process cell type and capture console output
    sink(log_file, split = TRUE)
    tryCatch({
      success <- process_cell_type(cell)
      results[[cell]] <- success
    }, error = function(e) {
      cat("Error processing cell type", cell, ":", e$message, "\n", file = err_file)
      results[[cell]] <- FALSE
    })
    sink()
  }
  
  # Print summary of results
  cat("\n\n=============================================\n")
  cat("SUMMARY OF RESULTS\n")
  cat("=============================================\n\n")
  
  successful <- names(results)[unlist(results)]
  failed <- names(results)[!unlist(results)]
  
  cat("Successfully processed", length(successful), "of", length(cell_types), "cell types\n")
  
  if(length(successful) > 0) {
    cat("\nSuccessful cell types:\n")
    cat(paste(" -", successful), sep = "\n")
  }
  
  if(length(failed) > 0) {
    cat("\nFailed cell types:\n")
    cat(paste(" -", failed), sep = "\n")
    cat("\nPlease check the error logs in the logs directory for more information.\n")
  }
  
  cat("\nResults saved in the results directory.\n")
}

# Execute the main function if this script is run directly
if (!interactive()) {
  main()
} else {
  cat("Script loaded in interactive mode. Run main() to execute the analysis.\n")
}