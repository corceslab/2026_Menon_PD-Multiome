# Script used to run SKATO analysis for peak based variant grouping 
# Updated Jan 2026 

#!/bin/bash
#$ -N skato_peak_analysis
#$ -cwd
#$ -j y
#$ -o logs/skato_peak_gnomad_$TASK_ID.log
#$ -e logs/skato_peak_gnomad_$TASK_ID.err
#$ -t 1-25
#$ -S /bin/bash
#$ -l h_rt=240:00:00
#$ -l mem_free=20G

# Create logs directory if it doesn't exist
mkdir -p logs
mkdir -p results

# Get the cell type for this task
CELL_TYPES=($(cat cell_types.txt))
CELL=${CELL_TYPES[$SGE_TASK_ID-1]}

echo "Processing cell type: $CELL"

# Create a separate working directory for this cell type
WORK_DIR="celltype_peak_gnomad_${CELL}"
mkdir -p $WORK_DIR
cd $WORK_DIR

echo "Working in directory: $(pwd)"

# Replace hyphens with dots in the cell name for the file path
CELLT=${CELL//./-}

# First, create a template with placeholders
cat > skato_peak_template.R << 'EOF'
library(data.table)
library(SKAT)
library(GenomicRanges)
library(dplyr)
library(stringr)

# Function to load peak data from BED file
load_peaks <- function(bed_path) {
  tryCatch({
    # Load the BED file containing peak regions
    cat("Loading peak data from:", bed_path, "\n")
    peaks <- fread(bed_path, header = FALSE)
    
    # Set column names based on BED format
    if(ncol(peaks) >= 3) {
      # At minimum, BED files have chrom, start, end
      min_columns <- c("chr", "start", "end")
      setnames(peaks, 1:3, min_columns)
      
      # Create custom peak IDs in the format chr:start-end
      peaks[, peak_id := paste0(chr, ":", start, "-", end)]
      
      # No need to rename the fourth column since we're creating our own peak_id
    } else {
      stop("BED file must have at least 3 columns (chr, start, end)")
    }
    
    # Process chromosome names (if needed)
    peaks[, chr := gsub("chr", "", chr)]
    peaks <- peaks[peaks$chr != "X",]  # Remove X chromosome peaks
    peaks[, chr := as.integer(chr)]
    
    # Ensure we have the necessary columns
    required_cols <- c("chr", "start", "end", "peak_id")
    if(!all(required_cols %in% colnames(peaks))) {
      stop("Missing required columns after processing BED file")
    }
    
    setkey(peaks, chr, start, end)
    return(peaks)
  }, error = function(e) {
    cat("Error in load_peaks:", e$message, "\n")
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
    #weights[, snp_ID := gsub(":", "_", snp_ID)]
    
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
    # Generate diagnostic plots if requested
    if(requireNamespace("ggplot2", quietly = TRUE)) {
      tryCatch({
        library(ggplot2)
        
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
    }
    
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
create_maf_weights <- function(snp_peak_sets, freq_data, midpoint = 0.005, steepness = 1000) {
  tryCatch({
    # Extract the SNPs in our peak sets
    snps_to_weight <- unique(snp_peak_sets$snp_ID)
    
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
    
    # Plot the relationship between MAF and weights if ggplot2 is available
    if(requireNamespace("ggplot2", quietly = TRUE)) {
      tryCatch({
        library(ggplot2)
        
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
    }
    
    return(maf_weights)
  }, error = function(e) {
    cat("Error in create_maf_weights:", e$message, "\n")
    stop(e)
  })
}

# Modified function to find overlaps and group by peaks
find_snp_peak_sets <- function(peaks, snp_data) {
  tryCatch({
    # Prepare SNP data for overlap
    snp_data$chr <- as.numeric(gsub("chr", "", snp_data$chr))
    snp_data[, start := pos]
    snp_data[, end := pos]
    setkey(snp_data, chr, start, end)
    
    # Find overlaps between SNPs and peaks
    snp_regions <- foverlaps(snp_data, peaks, nomatch = 0)
    
    # Create peak-based SNP sets
    snp_peak_sets <- snp_regions[, .(peak_id, snp_ID)]
    
    return(snp_peak_sets)
  }, error = function(e) {
    cat("Error in find_snp_peak_sets:", e$message, "\n")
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

# Main workflow function for peak-based SKATO analysis
run_skato_peak_analysis <- function(peak_bed_path, bim_path, pvar_path, fam_path, bed_path, freq_path,
                                    weights_path, phenotype_path, pca_path, 
                                    maf_threshold, weight_percentile) {
  tryCatch({
    # Load peak regions from BED file
    peaks <- load_peaks(bed_path = peak_bed_path)
    cat(sprintf("Loaded %d peaks from BED file\n", nrow(peaks)))
    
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
    
    # Find overlaps between SNPs and peaks
    snp_peak_sets <- find_snp_peak_sets(peaks = peaks, 
                                        snp_data = snp_data_list$snp_data)
    
    # Check if we have any SNPs after filtering
    if (nrow(snp_peak_sets) == 0) {
      stop("No SNPs remain after filtering. Consider adjusting thresholds.")
    }
    
    # Print summary statistics
    cat(sprintf("Final analysis will include %d SNPs in %d unique peak-based sets\n", 
                length(unique(snp_peak_sets$snp_ID)), 
                length(unique(snp_peak_sets$peak_id))))
    
    # Optional: Summary of SNPs per peak
    peak_snp_counts <- snp_peak_sets[, .N, by = peak_id]
    setorder(peak_snp_counts, -N)
    cat("\nTop 10 peaks by number of SNPs:\n")
    print(head(peak_snp_counts, 10))
    
    # Write SetID file - now organized by peak
    snp_peak_sets <- snp_peak_sets[!duplicated(snp_peak_sets),]
    fwrite(snp_peak_sets, "peak_based_sets.SetID", sep = "\t", col.names = FALSE)
    
    # Create MAF-based weights
    maf_weights <- create_maf_weights(snp_peak_sets, filtered_data$freq_data)
    
    # Process original weights
    original_weights <- snp_data_list$weights
    setorder(original_weights, snp_ID)
    
    # Write detailed weights for reference
    fwrite(original_weights[, .(snp_ID, weights_raw, weights_log, weights)], 
           "original_weights_comparison.txt", sep = "\t")
    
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
    
    # Create a visualization of all three weight schemes if ggplot2 is available
    if(requireNamespace("ggplot2", quietly = TRUE)) {
      tryCatch({
        library(ggplot2)
        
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
    }
    
    # Generate SSD file
    cat("Generating SSD file...\n")
    Generate_SSD_SetID(
      File.Bed = bed_path,
      File.Bim = bim_path,
      File.Fam = fam_path,
      File.SetID = "peak_based_sets.SetID",
      File.SSD = "peak_based_output.SSD",
      File.Info = "peak_based_output.Info"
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
    
    # Run SKAT-O analysis
    cat("Opening SSD file and running SKAT-O analysis...\n")
    SSD.INFO <- Open_SSD("peak_based_output.SSD", "peak_based_output.Info")
    
    # Create SKAT null model with the model data and formula
    obj <- SKAT_Null_Model(formula, out_type = "D", data = model_data)
    
    # Read weight files
    cat("Reading weight files...\n")
    original_weights_re <- Read_SNP_WeightFile("original_weights.txt")
    maf_weights_re <- Read_SNP_WeightFile("maf_weights.txt")
    combined_weights_re <- Read_SNP_WeightFile("combined_weights.txt")

    # Run all tests with error handling
    results_list <- list()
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
    cat("Error in run_skato_peak_analysis:", e$message, "\n")
    return(list(error = e$message))
  })
}

# Process the specific cell type
cat("Starting analysis for cell type: __CELL__\n")
cell <- "__CELL__"
cellt <- "__CELLT__"

# Run the SKATO peak-based analysis with all weighting schemes
tryCatch({
  results <- run_skato_peak_analysis(
    peak_bed_path = "__PATH_TO_PEAK_BED__",
    bed_path = "__PATH_TO_BED__",
    bim_path = "__PATH_TO_BIM__",
    pvar_path = "__PATH_TO_PVAR__",
    fam_path = "__PATH_TO_FAM__",
    weights_path = "__PATH_TO_WEIGHTS__",
    phenotype_path = "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/release8_13092024_clinical_data_master_key_release8_final_terra.csv",
    pca_path = "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/ancestry_pcs.eigenvec",
    maf_threshold = 0.01,
    weight_percentile = 0.975,
    freq_path = "__PATH_TO_FREQ__"
  )

  # Save individual results files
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
  
  # Save individual results files
  safe_write_csv(results$original, paste0(cell, "_gnomad_peak_based_skato_results_original.csv"))
  safe_write_csv(results$original_robust, paste0(cell, "_gnomad_peak_based_skato_results_original_robust.csv"))
  safe_write_csv(results$maf, paste0(cell, "_gnomad_peak_based_skato_results_maf.csv"))
  safe_write_csv(results$maf_robust, paste0(cell, "_gnomad_peak_based_skato_results_maf_robust.csv"))
  safe_write_csv(results$combined, paste0(cell, "_gnomad_peak_based_skato_results_combined_weights.csv"))
  safe_write_csv(results$combined_robust, paste0(cell, "_gnomad_peak_based_skato_results_combined_weights_robust.csv"))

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
    write.csv(combined_results, paste0(cell, "_gnomad_peak_based_skato_results_all.csv"), row.names = FALSE)
    cat("Saved combined results to", paste0(cell, "_gnomad_peak_based_skato_results_all.csv"), "\n")
  } else {
    cat("Not all result sets are available, skipping combined results file\n")
  }

  # Save the results as an RDS file
  saveRDS(results, paste0(cell, "_gnomad_peak_based_skato_results_combined.rds"))
  
}, error = function(e) {
  cat("Error in main analysis:", e$message, "\n")
  # Create an error file
  cat(paste("Error:", e$message), file = paste0(cell, "_gnomad_analysis_error.txt"))
})

cat("Analysis for cell type __CELL__ completed successfully.\n")
EOF

# Now replace the placeholders with the actual values
PEAK_BED_PATH="/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/Bed/${CELLT}_peak_set.bed"
BED_PATH="/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/region_filtered_snps/${CELL}_peak_set/merged.bed"
PVAR_PATH="/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/region_filtered_snps/${CELL}_peak_set/merged_pgen.pvar"
BIM_PATH="/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/region_filtered_snps/${CELL}_peak_set/merged.bim"
FAM_PATH="/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/region_filtered_snps/${CELL}_peak_set/merged.fam"
WEIGHTS_PATH="/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/reformatted_snps/${CELL}_scored.tsv"
FREQ_PATH="/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/annovar/gnomad_frequency.tsv"

sed -e "s|__CELL__|${CELL}|g" \
    -e "s|__CELLT__|${CELLT}|g" \
    -e "s|__PATH_TO_PEAK_BED__|${PEAK_BED_PATH}|g" \
    -e "s|__PATH_TO_BED__|${BED_PATH}|g" \
    -e "s|__PATH_TO_BIM__|${BIM_PATH}|g" \
    -e "s|__PATH_TO_PVAR__|${PVAR_PATH}|g" \
    -e "s|__PATH_TO_FAM__|${FAM_PATH}|g" \
    -e "s|__PATH_TO_WEIGHTS__|${WEIGHTS_PATH}|g" \
    -e "s|__PATH_TO_FREQ__|${FREQ_PATH}|g" \
    skato_peak_template.R > skato_peak_${CELL}.R

# Run the R script
Rscript skato_peak_${CELL}.R

# Use more robust cp commands that won't fail if files don't exist
copy_file() {
  if [ -f "$1" ]; then
    cp "$1" "$2"
    echo "Copied $1 to $2"
  else
    echo "File $1 does not exist, skipping copy"
  fi
}

# Create results directory if it doesn't exist
mkdir -p ../results/

# Copy the results files to the main results directory
copy_file ${CELL}_gnomad_peak_based_skato_results_original.csv ../results/
copy_file ${CELL}_gnomad_peak_based_skato_results_original_robust.csv ../results/
copy_file ${CELL}_gnomad_peak_based_skato_results_maf.csv ../results/
copy_file ${CELL}_gnomad_peak_based_skato_results_maf_robust.csv ../results/
copy_file ${CELL}_gnomad_peak_based_skato_results_combined_weights.csv ../results/
copy_file ${CELL}_gnomad_peak_based_skato_results_combined_weights_robust.csv ../results/
copy_file ${CELL}_gnomad_peak_based_skato_results_all.csv ../results/
copy_file ${CELL}_gnomad_weights_comparison.csv ../results/
copy_file weight_comparison_by_maf.pdf ../results/${CELL}_gnomad_peak_weight_comparison_by_maf.pdf
copy_file weight_distribution_comparison.pdf ../results/${CELL}_gnomad_peak_weight_distribution_comparison.pdf
copy_file ${CELL}_gnomad_analysis_error.txt ../results/

# Return to the main directory
cd ..

echo "Peak-based task for cell type $CELL completed"
