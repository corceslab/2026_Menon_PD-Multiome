## Script for calculating and analyzing effect variants based on ML predictions 
# Updated Jan 2026

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/RareVariants")
samples <- read.table("sampleList.txt")

# Function to find knee/elbow points
find_knee_elbow <- function(values, find_knee = TRUE) {
  # Sort appropriately (decreasing for knee, increasing for elbow)
  sorted_values <- sort(values, decreasing = find_knee)
  indices <- 1:length(sorted_values)
  
  # Normalize data
  x_norm <- (indices - min(indices)) / (max(indices) - min(indices))
  y_norm <- (sorted_values - min(sorted_values)) / (max(sorted_values) - min(sorted_values))
  
  # Calculate distances from line connecting first and last points
  distances <- numeric(length(indices))
  for (i in 1:length(indices)) {
    numerator <- abs((y_norm[length(y_norm)] - y_norm[1]) * x_norm[i] - 
                       (x_norm[length(x_norm)] - x_norm[1]) * y_norm[i] + 
                       x_norm[length(x_norm)] * y_norm[1] - 
                       y_norm[length(y_norm)] * x_norm[1])
    
    denominator <- sqrt((y_norm[length(y_norm)] - y_norm[1])^2 + 
                          (x_norm[length(x_norm)] - x_norm[1])^2)
    
    distances[i] <- numerator / denominator
  }
  
  # Find point with maximum distance
  point_index <- which.max(distances)
  
  return(list(index = point_index,
              original_index = indices[point_index],
              value = sorted_values[point_index]))
}


# Initialize vectors to store results
celltype <- c()
posv <- c()
negv <- c()
pos_percent <- c()  # New: percentage above elbow
neg_percent <- c()  # New: percentage below knee

for(cell in samples$V1){
  cellt <- gsub("-", ".", cell)
  
  # Read data files
  gp2_scores <- fread(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/reformatted_snps/", cellt, "_scored.tsv"))
  banner_scores <- fread(paste0(cell, "/", cell, "_snp_scores.tsv"))
  
  # Combine data
  all_vars <- rbind(gp2_scores, banner_scores)
  
  # Create unique SNP identifier
  all_vars$snpID <- paste0(all_vars$CHR, "_", all_vars$POS0, "_", all_vars$REF, "_", all_vars$ALT)
  
  # Remove duplicates
  all_vars <- all_vars[!duplicated(all_vars$snpID), ]
  
  # Extract scores
  scores <- all_vars$probs_jsd_diff
  
  # Separate positive and negative values
  positive_scores <- scores[scores > 0]
  negative_scores <- scores[scores < 0]
  
  # Find elbow of positive values
  elbow_pos <- find_knee_elbow(positive_scores, find_knee = FALSE)
  
  # Find knee of negative values
  knee_neg <- find_knee_elbow(abs(negative_scores), find_knee = TRUE)
  knee_neg$value <- -knee_neg$value  # Convert back to negative
  
  # Calculate percentages
  # Percentage of positive variants above the elbow
  pos_above_elbow <- sum(positive_scores > elbow_pos$value) / length(positive_scores) * 100
  
  # Percentage of negative variants below the knee
  neg_below_knee <- sum(negative_scores < knee_neg$value) / length(negative_scores) * 100
  
  # Store results
  celltype <- c(cell, celltype)
  posv <- c(elbow_pos$value, posv)
  negv <- c(knee_neg$value, negv)
  pos_percent <- c(pos_above_elbow, pos_percent)
  neg_percent <- c(neg_below_knee, neg_percent)
}
results <- data.frame(
  cell_type = celltype,
  positive_elbow = posv,
  pct_above_elbow = pos_percent,
  negative_knee = negv,
  pct_below_knee = neg_percent
)


# Plot for thresholds
p1 <- ggplot(results, aes(x = cell_type)) +
  geom_bar(aes(y = positive_elbow, fill = "Positive Elbow"), stat = "identity", position = "dodge", alpha = 0.7) +
  geom_bar(aes(y = negative_knee, fill = "Negative Knee"), stat = "identity", position = "dodge", alpha = 0.7) +
  theme_minimal() + scale_fill_manual(values = c("red", "blue"))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Threshold Values by Cell Type",
       x = "Cell Type", 
       y = "Threshold Value",
       fill = "Type") + themeCorcesPubs()

ggsave("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/Model_Thresholds.pdf", p1)

# Plot for percentages
p2 <- ggplot(results, aes(x = cell_type)) +
  geom_bar(aes(y = pct_above_elbow, fill = "% Above Elbow"), stat = "identity", position = "dodge2", alpha = 0.7) +
  geom_bar(aes(y = pct_below_knee, fill = "% Below Knee"), stat = "identity", position = "dodge2", alpha = 0.7) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Percentage of Variants Beyond Thresholds",
       x = "Cell Type", 
       y = "Percentage (%)",
       fill = "Type")



library(data.table)

# Initialize results data.table
results_dt <- data.table(
  cell_type = character(),
  positive_elbow = numeric(),
  negative_knee = numeric(),
  count_above_elbow = integer(),
  count_below_knee = integer(),
  pos_abc_overlap = integer(),
  neg_abc_overlap = integer()
)

# Initialize a complete variant mapping table
all_variant_mappings <- data.table()

# Simplified overlap checking function
check_variant_overlaps <- function(variants_dt, peaks_dt) {
  # If either input is empty, return empty result
  if(nrow(variants_dt) == 0 || nrow(peaks_dt) == 0) {
    return(data.table())
  }
  
  # Make a copy to avoid modifying the original
  variants_copy <- copy(variants_dt)
  peaks_copy <- copy(peaks_dt)
  
  # Clean chromosome formats
  variants_copy[, chr_clean := gsub("^chr", "", CHR)]
  peaks_copy[, chr_clean := gsub("^chr", "", chr)]
  
  # Convert 0-based to 1-based for variants
  variants_copy[, start := POS0 + 1]
  variants_copy[, end := POS0 + 1]
  
  # Extend peak boundaries by 1 on each side
  peaks_copy[, start := start - 1]
  peaks_copy[, end := end + 1]
  
  # Prepare for interval join
  setkey(peaks_copy, chr_clean, start, end)
  
  # Perform the overlap join
  overlap_results <- foverlaps(variants_copy, peaks_copy, 
                               by.x = c("chr_clean", "start", "end"),
                               nomatch = 0)
  
  return(overlap_results)
}

for(cell in samples$V1) {
  cellt <- gsub("-", ".", cell)
  
  # Read data files
  gp2_scores <- fread(paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/reformatted_snps/", cellt, "_scored.tsv"))
  banner_scores <- fread(paste0(cell, "/", cell, "_snp_scores.tsv"))
  
  # Combine and deduplicate variant data
  all_vars <- rbindlist(list(gp2_scores, banner_scores), use.names=TRUE, fill=TRUE)
  all_vars[, snpID := paste0(CHR, "_", POS0, "_", REF, "_", ALT)]
  all_vars <- unique(all_vars, by="snpID")
  
  # Read peak file
  peak_file <- paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/Mapped_ABC/", cell, "_peak_to_target_mapping.csv")
  peaks <- tryCatch({
    peaks_dt <- fread(peak_file)
    # Handle column names if needed
    if("chromosome" %in% colnames(peaks_dt) && !("chr" %in% colnames(peaks_dt))) {
      setnames(peaks_dt, "chromosome", "chr")
    }
    if(!("mapping_method" %in% colnames(peaks_dt))) {
      peaks_dt[, mapping_method := "ABC"]
    }
    peaks_dt
  }, error = function(e) {
    warning(paste("Error reading peak file for", cell, ":", e$message))
    data.table(chr=character(), start=numeric(), end=numeric(), 
               mapping_method="ABC")
  })
  
  # Find elbow and knee points
  scores <- all_vars$probs_jsd_diff
  positive_scores <- scores[scores > 0]
  negative_scores <- scores[scores < 0]
  
  elbow_pos <- find_knee_elbow(positive_scores, find_knee = FALSE)
  knee_neg <- find_knee_elbow(abs(negative_scores), find_knee = TRUE)
  knee_neg$value <- -knee_neg$value
  
  # Identify effect variants
  all_vars[, effect_type := ifelse(probs_jsd_diff > 0, 
                                   ifelse(probs_jsd_diff > elbow_pos$value, "positive_effect", "positive_non_effect"),
                                   ifelse(probs_jsd_diff < knee_neg$value, "negative_effect", "negative_non_effect"))]
  
  # Check overlaps for ALL variants
  overlaps <- check_variant_overlaps(all_vars, peaks)
  
  # Process results - add cell type
  if(nrow(overlaps) > 0) {
    overlaps[, cell_type := cell]
    
    # Prepare complete mapping data
    mapping_data <- overlaps[, .(
      cell_type = cell,
      variant_id = snpID, 
      chr = CHR,
      pos = POS0,
      ref = REF,
      alt = ALT,
      effect_type = effect_type,
      is_effect = effect_type %in% c("positive_effect", "negative_effect"),
      score = probs_jsd_diff,
      peak_id = peak_id,
      target_gene = target_gene,
      nearest_gene = nearest_gene,
      distance_to_tss = distance_to_tss,
      mapping_method = mapping_method
    )]
    
    # Add to collection
    all_variant_mappings <- rbindlist(list(all_variant_mappings, mapping_data), use.names=TRUE, fill=TRUE)
  }
  
  # For non-overlapping variants, add them to mappings with NA for peak info
  non_overlap_vars <- all_vars[!snpID %in% overlaps$snpID]
  if(nrow(non_overlap_vars) > 0) {
    non_overlap_data <- non_overlap_vars[, .(
      cell_type = cell,
      variant_id = snpID,
      chr = CHR,
      pos = POS0,
      ref = REF,
      alt = ALT,
      effect_type = effect_type,
      is_effect = effect_type %in% c("positive_effect", "negative_effect"),
      score = probs_jsd_diff,
      peak_id = NA,
      target_gene = NA,
      nearest_gene = NA,
      distance_to_tss = NA,
      mapping_method = NA
    )]
    
    # Add to collection
    all_variant_mappings <- rbindlist(list(all_variant_mappings, non_overlap_data), use.names=TRUE, fill=TRUE)
  }
  
  # Count results
  pos_count <- sum(all_vars$effect_type == "positive_effect")
  neg_count <- sum(all_vars$effect_type == "negative_effect")
  
  # Count overlaps by method
  if(nrow(overlaps) > 0) {
    pos_abc <- sum(overlaps$effect_type == "positive_effect" & overlaps$mapping_method == "ABC")
    neg_abc <- sum(overlaps$effect_type == "negative_effect" & overlaps$mapping_method == "ABC")
  } else {
    pos_abc <- 0
    neg_abc <- 0
  }
  
  # Add to results
  results_dt <- rbindlist(list(results_dt, data.table(
    cell_type = cell,
    positive_elbow = elbow_pos$value,
    negative_knee = knee_neg$value,
    count_above_elbow = pos_count,
    count_below_knee = neg_count,
    pos_abc_overlap = pos_abc,
    neg_abc_overlap = neg_abc
  )))
}


# Calculate additional stats
results_dt[, total_abc_overlap := pos_abc_overlap + neg_abc_overlap]
results_dt[, total_effect_count := count_above_elbow + count_below_knee]
results_dt[, pct_pos_overlapping := ifelse(count_above_elbow > 0, 
                                           pos_abc_overlap / count_above_elbow * 100, 0)]
results_dt[, pct_neg_overlapping := ifelse(count_below_knee > 0, 
                                           neg_abc_overlap / count_below_knee * 100, 0)]
results_dt[, pct_total_overlapping := ifelse(total_effect_count > 0, 
                                             total_abc_overlap / total_effect_count * 100, 0)]

all_variant_mappings <- all_variant_mappings[!is.na(all_variant_mappings$mapping_method),]

# Write results
fwrite(results_dt, "results_summary.csv")
fwrite(all_variant_mappings, "all_variant_mappings.csv")

# Generate summary statistics
all_overlaps <- all_variant_mappings[!is.na(mapping_method)]
cat("Total variants analyzed:", nrow(all_variant_mappings), "\n")
cat("Total overlapping variants:", nrow(all_overlaps), "\n")
cat("Percentage of variants overlapping peaks:", 
    round(nrow(all_overlaps) / nrow(all_variant_mappings) * 100, 2), "%\n")


mapping_summary <- all_variant_mappings %>%
  group_by(cell_type, mapping_method) %>%
  dplyr::summarise(count = n(), .groups = 'drop') %>%
  ungroup()

p1 <- ggplot(mapping_summary, aes(x = cell_type, y = count, fill = mapping_method)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title = "Distribution of E-G Mapping Methods by Cell Type: All Variants",
    x = "Cell Type",
    y = "Count",
    fill = "Mapping Method"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank())

p1 <- p1+themeCorcesPubs()
ggsave("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/EG_MappingMethodDistribution_AllVariants.pdf", p1, width = 5, height = 5)


freq <- fread("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/GP2/plink2/annovar/allVariants.hg38_multianno.txt")
all_variant_mappings$pos <- all_variant_mappings$pos + 1

freq[, CHR := gsub("chr", "", Chr)]
# Standardize column names
setnames(freq, c("Start", "End", "Ref", "Alt"), c("POS", "END", "REF", "ALT"))

# Define rare variant threshold (adjust as needed)
RARE_AF_THRESHOLD <- 0.01  # 1% MAF threshold

# Create a key for joining
all_variant_mappings[, join_key := paste(chr, pos, ref, alt, sep="_")]
freq[, join_key := paste(Chr, POS, REF, ALT, sep="_")]

# Merge with frequency data
all_variant_mappings_with_freq <- merge(
  all_variant_mappings,
  freq[, .(join_key, gnomad41_genome_AF_grpmax)],
  by="join_key",
  all.x=TRUE
)

# Handle missing frequency data
all_variant_mappings_with_freq[is.na(gnomad41_genome_AF_grpmax), gnomad41_genome_AF_grpmax := ""]

# Convert frequency to numeric (empty strings become NA)
all_variant_mappings_with_freq[, AF_numeric := as.numeric(gnomad41_genome_AF_grpmax)]


# Filter for rare variants
# Variants with no frequency data are kept for analysis
rare_variant_mappings <- all_variant_mappings_with_freq[is.na(AF_numeric) | AF_numeric < RARE_AF_THRESHOLD]

# Write rare variant mappings to file
fwrite(rare_variant_mappings, "rare_variant_mappings.csv")

# Generate summary statistics
cat("Total variants in original mapping:", nrow(all_variant_mappings), "\n")
cat("Total rare variants (MAF < ", RARE_AF_THRESHOLD, "):", nrow(rare_variant_mappings), "\n")
cat("Total rare variants with AF < 0.001:", sum(rare_variant_mappings$AF_numeric < 0.001, na.rm=TRUE), "\n")
cat("Total rare variants with unknown AF:", sum(is.na(rare_variant_mappings$AF_numeric)), "\n")

# Create summary for stacked barplot - only for variants with mapping method
rare_mapping_summary <- rare_variant_mappings %>%
  filter(!is.na(mapping_method)) %>%
  group_by(cell_type, mapping_method) %>%
  dplyr::summarise(count = n(), .groups = 'drop') %>%
  ungroup()

# Save summary
fwrite(rare_mapping_summary, "rare_mapping_summary.csv")

# Create stacked barplot for rare variants
p_rare <- ggplot(rare_mapping_summary, aes(x = cell_type, y = count, fill = mapping_method)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title = "Distribution of E-G Mapping Methods by Cell Type: Rare Variants",
    subtitle = paste0("Rare variants: MAF < ", RARE_AF_THRESHOLD),
    x = "Cell Type",
    y = "Count",
    fill = "Mapping Method"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank()
  )
p_rare <- p_rare + themeCorcesPubs()

# Save the plot
ggsave(
  "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/EG_MappingMethodDistribution_RareVariants.pdf", 
  p_rare, 
  width = 5, 
  height = 5
)


rare_mapping_summary_effect <- rare_variant_mappings %>%
  filter(is_effect == TRUE) %>%
  filter(!is.na(mapping_method)) %>%
  group_by(cell_type, mapping_method) %>%
  dplyr::summarise(count = n(), .groups = 'drop') %>%
  ungroup()

p_rare <- ggplot(rare_mapping_summary_effect, aes(x = cell_type, y = count, fill = mapping_method)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title = "Distribution of E-G Mapping Methods by Cell Type: Rare Variants",
    subtitle = paste0("Rare variants: MAF < ", RARE_AF_THRESHOLD, " Hit Variants"),
    x = "Cell Type",
    y = "Count",
    fill = "Mapping Method"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank()
  )
p_rare <- p_rare + themeCorcesPubs()
ggsave(
  "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/EG_MappingMethodDistribution_RareVariantsEffectOnly.pdf", 
  p_rare, 
  width = 5, 
  height = 5
)


rare_variant_mappings <- all_variant_mappings_with_freq[is.na(AF_numeric) | AF_numeric < RARE_AF_THRESHOLD]
# Create a simplified effect type column for clearer visualization
rare_variant_mappings[, simple_effect := case_when(
  effect_type == "positive_effect" ~ "Positive Effect",
  effect_type == "negative_effect" ~ "Negative Effect",
  TRUE ~ "No Effect"
)]

# Create summary for stacked barplot including all three effect categories
rare_effects_summary <- rare_variant_mappings %>%
  # Group by cell type and effect type
  group_by(cell_type, simple_effect) %>%
  # Count variants
  dplyr::summarise(count = n(), .groups = 'drop') %>%
  ungroup()

rare_effects_summary$simple_effect <- factor(
  rare_effects_summary$simple_effect,
  levels = c("Positive Effect", "Negative Effect","No Effect")
)

p_effects <- ggplot(rare_effects_summary, aes(x = cell_type, y = count, fill = simple_effect)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(
    values = c("No Effect" = "gray", "Positive Effect" = "red", "Negative Effect" = "blue"),
    name = "Effect Type"
  ) +
  labs(
    title = "Distribution of Rare Variant Effects by Cell Type",
    subtitle = paste0("Rare variants: MAF < ", RARE_AF_THRESHOLD),
    x = "Cell Type",
    y = "Count"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank()
  )

p_effects <- p_effects + themeCorcesPubs()
ggsave(
  "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/HitVariants_StackedBarplot.pdf", 
  p_effects, 
  width = 5, 
  height = 5
)



# Create summary for all variants (for comparison)
all_mapping_summary <- all_variant_mappings %>%
  filter(!is.na(mapping_method)) %>%
  group_by(cell_type, mapping_method) %>%
  dplyr::summarise(count = n(), .groups = 'drop') %>%
  ungroup()

# Combine summaries for comparison
combined_summary <- rbind(
  cbind(all_mapping_summary, variant_type = "All Variants"),
  cbind(rare_mapping_summary, variant_type = "Rare Variants")
)

# Create comparison plot
p_compare <- ggplot(combined_summary, aes(x = cell_type, y = count, fill = mapping_method)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~variant_type, scales = "free_y") +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title = "Comparison of E-G Mapping Methods: All vs. Rare Variants",
    x = "Cell Type",
    y = "Count",
    fill = "Mapping Method"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank()
  )
p_compare <- p_compare + themeCorcesPubs()

# Save the comparison plot
ggsave(
  "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/EG_MappingMethodDistribution_Comparison.pdf", 
  p_compare, 
  width = 10, 
  height = 5
)

write.table(results, file = "ML_Thresholds.tsv", quote = F, col.names = T, row.names = F)

setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/RareVariants")
# Make sure it's a data.table
setDT(rare_variant_mappings)

# Check which gene columns are available
gene_columns <- c("target_gene", "nearest_gene")
available_columns <- gene_columns[gene_columns %in% colnames(rare_variant_mappings)]

if(length(available_columns) == 0) {
  stop("No gene columns found in the data. Please check column names.")
}

# Select the primary gene column to use
gene_column <- available_columns[1]  # Default to first available
cat("Using", gene_column, "as the primary gene column for analysis\n")

# Function to calculate gene effect enrichment correctly
calculate_gene_effect_enrichment <- function(data, gene_col) {
  # Make sure input is a data.table
  setDT(data)
  
  # First, create a simplified effect classification
  data[, effect_type_simple := case_when(
    effect_type == "positive_effect" ~ "positive",
    effect_type == "negative_effect" ~ "negative",
    TRUE ~ "no_effect"
  )]
  
  # Explode the gene entries if they contain multiple genes (separated by semicolons)
  # First, create a list of genes for each variant
  data_expanded <- data[!is.na(get(gene_col)), ]
  
  # Handle the case where the gene column might have NA values
  if(nrow(data_expanded) == 0) {
    return(data.table(
      gene = character(),
      total_variants = integer(),
      effect_variants = integer(),
      positive_effect = integer(),
      negative_effect = integer(),
      effect_proportion = numeric(),
      positive_proportion = numeric(),
      negative_proportion = numeric()
    ))
  }
  
  # Split genes and create a longer format dataset
  genes_data <- data_expanded[, .(
    gene = unlist(strsplit(as.character(get(gene_col)), "[;,]")),  # Split by semicolon or comma
    variant_id = variant_id,
    effect_type = effect_type_simple
  )]
  
  # Ensure it's a data.table
  setDT(genes_data)
  
  # Trim whitespace and filter out empty gene names
  genes_data[, gene := trimws(gene)]
  genes_data <- genes_data[gene != "" & !is.na(gene)]
  
  # For each gene, count unique variants in each effect category
  gene_counts <- genes_data[, .(
    variants = length(unique(variant_id))
  ), by = .(gene, effect_type)]
  
  # Reshape to wide format
  gene_counts_wide <- dcast(gene_counts, gene ~ effect_type, value.var = "variants", fill = 0)
  
  # Ensure all effect types are present, fill with 0 if missing
  if(!"positive" %in% colnames(gene_counts_wide)) gene_counts_wide[, positive := 0]
  if(!"negative" %in% colnames(gene_counts_wide)) gene_counts_wide[, negative := 0]
  if(!"no_effect" %in% colnames(gene_counts_wide)) gene_counts_wide[, no_effect := 0]
  
  # Calculate totals and proportions
  # Make sure we're working with a data.table
  setDT(gene_counts_wide)
  
  # Calculate total variants and effect variants
  gene_counts_wide[, total_variants := positive + negative + no_effect]
  gene_counts_wide[, effect_variants := positive + negative]
  
  # Calculate proportions
  gene_counts_wide[, effect_proportion := effect_variants / total_variants]
  gene_counts_wide[, positive_proportion := positive / total_variants]
  gene_counts_wide[, negative_proportion := negative / total_variants]
  
  # Sort by effect proportion (descending) and total variants (descending)
  setorder(gene_counts_wide, -effect_proportion, -total_variants)
  
  return(gene_counts_wide)
}

# Calculate enrichment using the selected gene column
gene_enrichment <- calculate_gene_effect_enrichment(rare_variant_mappings, gene_column)

# Add a minimum variant threshold to filter out genes with too few observations
min_variants <- 5  # Adjust this threshold as needed
gene_enrichment_filtered <- gene_enrichment[total_variants >= min_variants]

# Print summary info
cat("Total unique genes analyzed:", nrow(gene_enrichment), "\n")
cat("Genes with at least", min_variants, "variants:", nrow(gene_enrichment_filtered), "\n")
cat("\nTop 20 genes with highest proportion of effect variants:\n")
print(head(gene_enrichment_filtered, 20))

# Save the full results
fwrite(gene_enrichment, "gene_effect_enrichment_all.csv")
fwrite(gene_enrichment_filtered, "gene_effect_enrichment_filtered.csv")

# Create a plot of the top 20 genes
top_genes <- head(gene_enrichment_filtered, 20)

# Prepare data for stacked barplot
# Ensure top_genes is a data.table
setDT(top_genes)

# Create a new data.table for plotting
plot_data_dt <- top_genes[, .(
  gene = gene, 
  positive = positive_proportion,
  negative = negative_proportion,
  no_effect = 1 - (positive_proportion + negative_proportion)
)]

# Use melt from data.table
plot_data <- melt(plot_data_dt, 
                  id.vars = "gene", 
                  measure.vars = c("no_effect", "positive", "negative"),
                  variable.name = "effect_type", 
                  value.name = "proportion")

# Convert effect_type to factor with proper order
plot_data$effect_type <- factor(plot_data$effect_type, 
                                levels = c("no_effect", "positive", "negative"))

# Rename levels for better labeling
levels(plot_data$effect_type) <- c("No Effect", "Positive Effect", "Negative Effect")

# Create the stacked barplot
p_genes <- ggplot(plot_data, aes(x = reorder(gene, -proportion), y = proportion, fill = effect_type)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(
    values = c("No Effect" = "gray", "Positive Effect" = "red", "Negative Effect" = "blue"),
    name = "Effect Type"
  ) +
  labs(
    title = "Top 20 Genes with Highest Proportion of Effect Variants",
    subtitle = paste0("Genes with at least ", min_variants, " rare variants"),
    x = "Gene",
    y = "Proportion of Variants"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank()
  ) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1))

p_genes <- p_genes + themeCorcesPubs()

# Save the plot
ggsave(
  "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/Top_Genes_Effect_Proportion.pdf", 
  p_genes
)

# Create a scatter plot showing relationship between total variants and effect proportion
p_scatter <- ggplot(gene_enrichment_filtered, 
                    aes(x = total_variants, y = effect_proportion, 
                        label = gene, color = effect_proportion)) +
  geom_point(alpha = 0.7) +
  scale_color_gradient(low = "blue", high = "red", name = "Effect\nProportion") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    title = "Relationship Between Number of Variants and Effect Proportion",
    x = "Total Number of Variants",
    y = "Proportion of Effect Variants"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

# Label top genes in scatter plot
top_n_label <- 10
top_genes_label <- head(gene_enrichment_filtered, top_n_label)
p_scatter <- p_scatter + 
  ggrepel::geom_text_repel(
    data = top_genes_label,
    aes(label = gene),
    size = 3,
    max.overlaps = 20
  )


p_scatter <- p_scatter + themeCorcesPubs()


# Save the scatter plot
ggsave(
  "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/Gene_Effect_Proportion_Scatter.pdf", 
  p_scatter, 
  width = 8, 
  height = 6
)

setDT(gene_enrichment_filtered)
top_50_genes <- head(gene_enrichment_filtered, 50)

# Create a formatted table
top_50_gene_table <- top_50_genes[, .(
  Gene = gene,
  `Total Variants` = total_variants,
  `Effect Variants` = effect_variants,
  `Positive Effect` = positive,
  `Negative Effect` = negative,
  `No Effect` = no_effect,
  `Effect %` = paste0(round(effect_proportion * 100, 1), "%"),
  `Positive %` = paste0(round(positive_proportion * 100, 1), "%"),
  `Negative %` = paste0(round(negative_proportion * 100, 1), "%")
)]
fwrite(top_50_gene_table, "top_50_effect_enriched_genes.csv")

# Optional: Cell-type specific analysis
if("cell_type" %in% colnames(rare_variant_mappings)) {
  # Calculate gene enrichment by cell type
  cell_types <- unique(rare_variant_mappings$cell_type)
  
  # Initialize list to store results
  cell_type_enrichment <- list()
  
  for(ct in cell_types) {
    # Subset data for this cell type
    ct_data <- rare_variant_mappings[cell_type == ct]
    
    # Check if we have enough data
    if(nrow(ct_data) < 10) {
      cat("Skipping cell type", ct, "due to insufficient data\n")
      next
    }
    
    # Calculate enrichment
    ct_enrichment <- calculate_gene_effect_enrichment(ct_data, gene_column)
    ct_enrichment[, cell_type := ct]
    
    # Filter by minimum variants
    ct_enrichment_filtered <- ct_enrichment[total_variants >= min_variants]
    
    # Store results
    cell_type_enrichment[[ct]] <- ct_enrichment_filtered
    
    # Save individual cell type results
    fwrite(ct_enrichment_filtered, paste0("gene_effect_enrichment_", gsub("[^a-zA-Z0-9]", "_", ct), ".csv"))
  }
  
  # Combine all cell type results
  if(length(cell_type_enrichment) > 0) {
    all_cell_types <- rbindlist(cell_type_enrichment)
    
    # Save combined results
    fwrite(all_cell_types, "gene_effect_enrichment_by_cell_type.csv")
    
    # Create a heatmap of top genes across cell types
    # First, get the top genes overall
    top_genes_overall <- head(gene_enrichment_filtered, 20)$gene
    
    # Filter the cell type data for just these genes
    top_genes_heatmap <- all_cell_types[gene %in% top_genes_overall]
    
    # Create heatmap if we have enough data
    if(nrow(top_genes_heatmap) > 0) {
      # Ensure all gene-cell type combinations exist
      all_combinations <- expand.grid(
        gene = top_genes_overall,
        cell_type = unique(all_cell_types$cell_type),
        stringsAsFactors = FALSE
      )
      # Convert to data.table
      all_combinations <- as.data.table(all_combinations)
      
      # Merge with actual data
      heatmap_data <- merge(all_combinations, top_genes_heatmap, 
                            by = c("gene", "cell_type"), all.x = TRUE)
      
      # Fill NA values with 0
      heatmap_data[is.na(effect_proportion), effect_proportion := 0]
      
      # Create the heatmap
      p_heatmap <- ggplot(heatmap_data, aes(x = cell_type, y = gene, fill = effect_proportion)) +
        geom_tile(color = "white") +
        scale_fill_gradient(low = "white", high = "red", 
                            name = "Effect\nProportion",
                            labels = scales::percent) +
        labs(
          title = "Effect Variant Proportion Across Cell Types",
          x = "Cell Type",
          y = "Gene"
        ) +
        theme_minimal() +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          plot.title = element_text(hjust = 0.5, face = "bold")
        )
      
      # Apply custom theme if available
      if(exists("themeCorcesPubs")) {
        p_heatmap <- p_heatmap + themeCorcesPubs()
      }
      
      # Save the heatmap
      ggsave(
        "/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/Gene_Effect_Proportion_Heatmap.pdf", 
        p_heatmap, 
        width = 12, 
        height = 8
      )
    }
  }
}

library(data.table)
library(ggplot2)
library(dplyr)
library(RColorBrewer)

# Set working directory
setwd("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/RareVariants")

# Read the rare variant mappings file
rare_variant_mappings <- fread("rare_variant_mappings.csv")
setDT(rare_variant_mappings)

# Read the overall gene enrichment file to get the top 25 genes
gene_enrichment_filtered <- fread("gene_effect_enrichment_filtered.csv")
setDT(gene_enrichment_filtered)

# Define the mapping from detailed cell types to broad categories
broad_cells <- c(
  "Astrocyte" = "Astrocyte", 
  "Bergmann-Glia" = "Vascular/Endothelial", 
  "Chandelier" = "Inhibitory Neuron", 
  "Dopaminergic" = "Neuron", 
  "Endothelial" = "Vascular/Endothelial", 
  "Ependymal" = "Vascular/Endothelial", 
  "Excitatory" = "Excitatory Neuron", 
  "Fibroblast" = "Vascular/Endothelial", 
  "GABA-Put" = "Inhibitory Neuron", 
  "GABA-SN" = "Inhibitory Neuron", 
  "Granule" = "Excitatory Neuron", 
  "LAMP5" = "Inhibitory Neuron", 
  "Microglia" = "Microglia/Immune", 
  "RORB-Neuron" = "Neuron", 
  "Oligo" = "Oligo", 
  "OPC" = "OPC", 
  "Purkinje" = "Inhibitory Neuron", 
  "Pericyte" = "Vascular/Endothelial", 
  "PVALB" = "Inhibitory Neuron", 
  "PV-Macrophage" = "Microglia/Immune", 
  "SMC" = "Vascular/Endothelial", 
  "SST" = "Inhibitory Neuron", 
  "DRD1-MSNs" = "Inhibitory Neuron", 
  "DRD2-MSNs" = "Inhibitory Neuron",
  "DRD1-DRD2-MSNs" = "Inhibitory Neuron",
  "T-cell" = "Microglia/Immune", 
  "UBC" = "Excitatory Neuron", 
  "VIP" = "Inhibitory Neuron", 
  "Golgi" = "Inhibitory Neuron",
  "MLI" = "Inhibitory Neuron",
  "PV-Fibroblast" = "Vascular/Endothelial",
  "Capillary" = "Vascular/Endothelial"
)

# Apply broad cell type mapping to the variant data
rare_variant_mappings[, broad_cell_type := broad_cells[cell_type]]
# Handle any cell types not in the mapping
rare_variant_mappings[is.na(broad_cell_type), broad_cell_type := "Other"]

# Get the top 25 genes by effect proportion
top_25_genes <- head(gene_enrichment_filtered[order(-effect_proportion, -total_variants)], 25)$gene

# Create a column to identify effect variants
rare_variant_mappings[, is_effect := effect_type %in% c("positive_effect", "negative_effect")]

# Check which gene columns are available
gene_columns <- c("target_gene", "nearest_gene")
available_columns <- gene_columns[gene_columns %in% colnames(rare_variant_mappings)]
gene_column <- available_columns[1]
cat("Using", gene_column, "as the primary gene column for analysis\n")

# Function to process the data for the top genes with detailed cell types
prepare_detailed_celltype_data <- function(variant_data, gene_col, top_genes) {
  # Filter for effect variants
  effect_variants <- variant_data[is_effect == TRUE]
  
  # Split multi-gene entries
  gene_data <- effect_variants[!is.na(get(gene_col)), ]
  
  # Create expanded gene list
  genes_split <- gene_data[, .(
    gene = unlist(strsplit(as.character(get(gene_col)), "[;,]")),  # Split by semicolon or comma
    cell_type = cell_type,  # Use detailed cell type
    variant_id = variant_id,
    effect_type = effect_type
  )]
  
  # Trim whitespace and filter out empty gene names
  genes_split[, gene := trimws(gene)]
  genes_split <- genes_split[gene != "" & !is.na(gene)]
  
  # Filter for only the top genes
  top_gene_data <- genes_split[gene %in% top_genes]
  
  # Count total variants per gene and cell type
  gene_celltype_counts <- top_gene_data[, .(
    effect_variants = .N  # Count all occurrences
  ), by = .(gene, cell_type, effect_type)]
  
  # Create simplified effect type
  gene_celltype_counts[, effect_type_simple := ifelse(effect_type == "positive_effect", "Positive Effect", "Negative Effect")]
  
  # Get total effect variants per gene (for sorting)
  gene_totals <- top_gene_data[, .(
    total_effect_variants = .N  # Count all occurrences
  ), by = gene]
  
  # Add total to counts table
  gene_celltype_counts <- merge(gene_celltype_counts, gene_totals, by = "gene")
  
  return(gene_celltype_counts)
}

# Function to process the data for the top genes with broad cell types
prepare_broad_celltype_data <- function(variant_data, gene_col, top_genes) {
  # Filter for effect variants
  effect_variants <- variant_data[is_effect == TRUE]
  
  # Split multi-gene entries
  gene_data <- effect_variants[!is.na(get(gene_col)), ]
  
  # Create expanded gene list
  genes_split <- gene_data[, .(
    gene = unlist(strsplit(as.character(get(gene_col)), "[;,]")),  # Split by semicolon or comma
    broad_cell_type = broad_cell_type,  # Use broad cell type
    variant_id = variant_id,
    effect_type = effect_type
  )]
  
  # Trim whitespace and filter out empty gene names
  genes_split[, gene := trimws(gene)]
  genes_split <- genes_split[gene != "" & !is.na(gene)]
  
  # Filter for only the top genes
  top_gene_data <- genes_split[gene %in% top_genes]
  
  # Count total variants per gene and broad cell type
  gene_celltype_counts <- top_gene_data[, .(
    effect_variants = .N  # Count all occurrences
  ), by = .(gene, broad_cell_type, effect_type)]
  
  # Create simplified effect type
  gene_celltype_counts[, effect_type_simple := ifelse(effect_type == "positive_effect", "Positive Effect", "Negative Effect")]
  
  # Get total effect variants per gene (for sorting)
  gene_totals <- top_gene_data[, .(
    total_effect_variants = .N  # Count all occurrences
  ), by = gene]
  
  # Add total to counts table
  gene_celltype_counts <- merge(gene_celltype_counts, gene_totals, by = "gene")
  
  return(gene_celltype_counts)
}

# Prepare both datasets
detailed_celltype_data <- prepare_detailed_celltype_data(rare_variant_mappings, gene_column, top_25_genes)
broad_celltype_data <- prepare_broad_celltype_data(rare_variant_mappings, gene_column, top_25_genes)

# Save this data for reference
fwrite(detailed_celltype_data, "top_25_genes_by_detailed_celltype.csv")
fwrite(broad_celltype_data, "top_25_genes_by_broad_celltype.csv")

# Get gene order by total effect variants - should be the same in both datasets
gene_order <- detailed_celltype_data[, .(total = sum(effect_variants)), by = gene]
setorder(gene_order, -total)
ordered_genes <- gene_order$gene


# Function to create and save plots for a given effect type and cell type level
create_effect_plots <- function(celltype_data, ordered_genes, effect_type, cell_colors, 
                                cell_type_col, cell_type_level) {
  # Filter for this effect type
  celltype_data <- as.data.frame(celltype_data)
  plot_data <- celltype_data[celltype_data$effect_type_simple == effect_type,]
  
  # If no data for this effect type, skip
  if(nrow(plot_data) == 0) {
    cat("No", effect_type, "variants found in the data for", cell_type_level, "level.\n")
    return(NULL)
  }
  
  # Ensure genes are ordered by total effect variants
  plot_data$gene <- factor(plot_data$gene, levels = ordered_genes)
  
  # Create the stacked barplot
  p <- ggplot(plot_data, aes_string(x = "gene", y = "effect_variants", fill = cell_type_col)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_manual(values = cell_colors) +
    labs(
      title = paste("Top 25 Genes with", effect_type, "Variants"),
      subtitle = paste("Grouped by", cell_type_level, "Cell Types"),
      x = "Gene",
      y = "Number of Effect Variants",
      fill = "Cell Type"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      panel.grid.major.x = element_blank()
    )
  
  # Apply custom theme if available
  if(exists("themeCorcesPubs")) {
    p <- p + themeCorcesPubs()
  }
  
  # Save the plot
  filename <- gsub(" ", "_", tolower(effect_type))
  level_name <- gsub(" ", "", cell_type_level)
  ggsave(
    paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/Top25_Genes_", 
           filename, "_by_", level_name, "CellType.pdf"), 
    p, 
    width = 12, 
    height = 8
  )
  
  return(p)
}

# Function to create and save combined plots for a cell type level
create_combined_plot <- function(celltype_data, ordered_genes, cell_colors, 
                                 cell_type_col, cell_type_level) {
  # Combine the data by gene and cell type
  combined_data <- celltype_data[, .(
    effect_variants = sum(effect_variants)
  ), by = c("gene", cell_type_col)]
  
  # Ensure genes are ordered by total effect variants
  combined_data$gene <- factor(combined_data$gene, levels = ordered_genes)
  
  # Create the combined stacked barplot
  p_combined <- ggplot(combined_data, aes_string(x = "gene", y = "effect_variants", fill = cell_type_col)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_manual(values = cell_colors) +
    labs(
      title = "Top 25 Genes with Effect Variants (Positive + Negative)",
      subtitle = paste("Grouped by", cell_type_level, "Cell Types"),
      x = "Gene",
      y = "Number of Effect Variants",
      fill = "Cell Type"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      panel.grid.major.x = element_blank()
    )
  
  # Apply custom theme if available
  if(exists("themeCorcesPubs")) {
    p_combined <- p_combined + themeCorcesPubs()
  }
  
  # Save the combined plot
  level_name <- gsub(" ", "", cell_type_level)
  ggsave(
    paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/Top25_Genes_AllEffects_by_", 
           level_name, "CellType.pdf"), 
    p_combined, 
    width = 12, 
    height = 8
  )
  
  return(p_combined)
}

# Function to create and save signed effect plots for a cell type level
create_signed_plot <- function(celltype_data, ordered_genes, cell_colors, 
                               cell_type_col, cell_type_level) {
  # Create signed effect values
  celltype_data[, effect_variants_signed := ifelse(
    effect_type == "positive_effect", 
    effect_variants,
    -effect_variants
  )]
  
  # Aggregate by gene and cell type
  signed_data <- celltype_data[, .(
    effect_variants = sum(effect_variants_signed)
  ), by = c("gene", cell_type_col)]
  
  # Ensure genes are ordered by total effect variants
  signed_data$gene <- factor(signed_data$gene, levels = ordered_genes)
  
  # Create the stacked barplot with positive and negative direction
  p_signed <- ggplot(signed_data, aes_string(x = "gene", y = "effect_variants", fill = cell_type_col)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_manual(values = cell_colors) +
    geom_hline(yintercept = 0, color = "black", size = 0.5) +
    labs(
      title = "Top 25 Genes with Effect Variants",
      subtitle = paste("Positive effects above zero, negative effects below zero (", 
                       cell_type_level, "Cell Types)"),
      x = "Gene",
      y = "Number of Effect Variants (Positive/Negative)",
      fill = "Cell Type"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      panel.grid.major.x = element_blank()
    )
  
  # Apply custom theme if available
  if(exists("themeCorcesPubs")) {
    p_signed <- p_signed + themeCorcesPubs()
  }
  
  # Save the signed plot
  level_name <- gsub(" ", "", cell_type_level)
  ggsave(
    paste0("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/Figure_Plotting/Figure4/Top25_Genes_SignedEffects_by_", 
           level_name, "CellType.pdf"), 
    p_signed, 
    width = 12, 
    height = 8
  )
  
  return(p_signed)
}

# Create all plots for detailed cell types
for(effect_type in c("Positive Effect", "Negative Effect")) {
  create_effect_plots(
    detailed_celltype_data, 
    ordered_genes, 
    effect_type, 
    cell_colors, 
    "cell_type", 
    "Detailed"
  )
}
create_combined_plot(detailed_celltype_data, ordered_genes, cell_colors, "cell_type", "Detailed")
create_signed_plot(detailed_celltype_data, ordered_genes, cell_colors, "cell_type", "Detailed")

# Create all plots for broad cell types
for(effect_type in c("Positive Effect", "Negative Effect")) {
  create_effect_plots(
    broad_celltype_data, 
    ordered_genes, 
    effect_type, 
    broad_colors, 
    "broad_cell_type", 
    "Broad"
  )
}
create_combined_plot(broad_celltype_data, ordered_genes, broad_colors, "broad_cell_type", "Broad")
create_signed_plot(broad_celltype_data, ordered_genes, broad_colors, "broad_cell_type", "Broad")

# Create a comparison table showing the distribution of effect variants 
# across broad and detailed cell types for the top genes
comparison_table <- rbind(
  # Detailed cell type data with identifier
  detailed_celltype_data[, .(
    gene = gene,
    cell_type_level = "Detailed",
    cell_type = cell_type,
    effect_type = effect_type_simple,
    effect_variants = effect_variants,
    total_effect_variants = total_effect_variants
  )],
  # Broad cell type data with identifier
  broad_celltype_data[, .(
    gene = gene,
    cell_type_level = "Broad",
    cell_type = broad_colors,
    effect_type = effect_type_simple,
    effect_variants = effect_variants,
    total_effect_variants = total_effect_variants
  )]
)

# Save the comparison table
fwrite(comparison_table, "top_25_genes_celltype_comparison.csv")
