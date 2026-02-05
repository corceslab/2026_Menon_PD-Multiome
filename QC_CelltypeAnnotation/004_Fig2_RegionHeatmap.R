# Script to plot region based subclustering results
# Updated Jan 2026

library(data.table)

# list all directories that start with "task_"
task_dirs <- list.dirs(".", full.names = TRUE, recursive = FALSE)
task_dirs <- grep("task_", task_dirs, value = TRUE)

# function that processes one task dir
process_task_dir <- function(task_dir) {
  rds <- list.files(task_dir, pattern = "\\.rds$", full.names = TRUE)
  
  dt_list <- lapply(rds, function(i) {
    r <- readRDS(i)$results
    r <- as.data.table(r[, c("gene", "cell_type", "p_val")])
    setnames(r, "p_val", tools::file_path_sans_ext(basename(i)))
    r
  })
  
  out <- Reduce(function(x, y) merge(x, y, by = c("gene", "cell_type"), all = TRUE), dt_list)
  
  message("Finished processing: ", basename(task_dir))
  return(out)
}

# apply to all task dirs
all_results <- lapply(task_dirs, process_task_dir)


library(data.table)
library(dplyr)
library(tidyr)

analyze_across_tasks <- function(all_results, alpha = 0.05, observed_df = NULL) {
  
  # --- overall permutation counts ---
  perm_counts_overall <- unlist(lapply(all_results, function(df) {
    perm_cols <- setdiff(colnames(df), c("gene", "cell_type", "celltype"))
    # For overall: adjust p-values across all genes (ignore cell type)
    sapply(df[, ..perm_cols], function(col) {
      padj <- p.adjust(col, method = "BH")
      sum(padj < alpha, na.rm = TRUE)
    })
  }))
  
  overall_summary <- data.table(
    mean_sig   = mean(perm_counts_overall),
    median_sig = median(perm_counts_overall),
    sd_sig     = sd(perm_counts_overall),
    min_sig    = min(perm_counts_overall),
    max_sig    = max(perm_counts_overall),
    q25        = quantile(perm_counts_overall, 0.25),
    q75        = quantile(perm_counts_overall, 0.75)
  )
  
  results <- list(
    overall_counts = perm_counts_overall,
    overall_summary = overall_summary
  )
  
  # --- cell-type specific permutation counts ---
  cell_type_counts <- rbindlist(lapply(all_results, function(df) {
    if ("celltype" %in% colnames(df) && !"cell_type" %in% colnames(df)) {
      setnames(df, "celltype", "cell_type")
    }
    if (!"cell_type" %in% colnames(df)) return(NULL)
    
    perm_cols <- setdiff(colnames(df), c("gene", "cell_type"))
    
    # For each permutation replicate, adjust within cell type
    lapply(perm_cols, function(colname) {
      df %>%
        group_by(cell_type) %>%
        summarize(sig_count = sum(p.adjust(.data[[colname]], method = "BH") < alpha, na.rm = TRUE),
                  .groups = "drop") %>%
        mutate(permutation = colname)
    }) %>%
      bind_rows()
    
  }), fill = TRUE)
  
  # summary by cell type
  cell_summary <- cell_type_counts %>%
    group_by(cell_type) %>%
    summarize(
      mean_sig   = mean(sig_count, na.rm = TRUE),
      median_sig = median(sig_count, na.rm = TRUE),
      sd_sig     = sd(sig_count, na.rm = TRUE),
      min_sig    = min(sig_count, na.rm = TRUE),
      max_sig    = max(sig_count, na.rm = TRUE),
      q25        = quantile(sig_count, 0.25, na.rm = TRUE),
      q75        = quantile(sig_count, 0.75, na.rm = TRUE),
      .groups = "drop"
    )
  
  results$cell_type_counts <- cell_type_counts
  results$cell_type_summary <- cell_summary
  
  # --- observed comparison ---
  if (!is.null(observed_df) && "nSigGenes" %in% colnames(observed_df)) {
    if ("celltype" %in% colnames(observed_df) && !"cell_type" %in% colnames(observed_df)) {
      observed_df <- observed_df %>% rename(cell_type = celltype)
    }
    
    observed_total <- sum(observed_df$nSigGenes)
    empirical_pval <- mean(perm_counts_overall >= observed_total, na.rm = TRUE)
    
    results$observed_total <- observed_total
    results$empirical_pval <- empirical_pval
    
    if ("cell_type" %in% colnames(observed_df)) {
      cell_empirical_pvals <- results$cell_type_counts %>%
        inner_join(observed_df, by = "cell_type") %>%
        group_by(cell_type) %>%
        summarize(
          observed = first(nSigGenes),
          empirical_pval = mean(sig_count >= observed, na.rm = TRUE),
          mean_perm = mean(sig_count, na.rm = TRUE),
          sd_perm = sd(sig_count, na.rm = TRUE),
          z_score = (observed - mean_perm) / sd_perm,
          fold_enrichment = observed / mean_perm,
          .groups = "drop"
        )
      
      results$cell_type_empirical_pvals <- cell_empirical_pvals
    }
  }
  
  return(results)
}



MTG_allpermutations <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_permutations/MTG_allpermutations.rds")
all_results <- MTG_allpermutations
de_results_with_covariates <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_pc_de/MTG/de_results_with_covariates.rds")
sig <- de_results_with_covariates[de_results_with_covariates$p_val_adj < 0.05,]
observed_df <- data.frame(table(sig$cell_type))
colnames(observed_df) <- c("cell_type", "nSigGenes")
mtg_results <- analyze_across_tasks(all_results = all_results, observed_df = observed_df)


SN_allpermutations <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_permutations/SN_allpermutations.rds")
all_results <- SN_allpermutations
de_results_with_covariates <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_pc_de/SN/de_results_with_covariates.rds")
sig <- de_results_with_covariates[de_results_with_covariates$p_val_adj < 0.05,]
observed_df <- data.frame(table(sig$cell_type))
colnames(observed_df) <- c("cell_type", "nSigGenes")
SN_results <- analyze_across_tasks(all_results = all_results, observed_df = observed_df)

CBL_allpermutations <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_permutations/CBL_allpermutations.rds")
all_results <- CBL_allpermutations
de_results_with_covariates <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_pc_de/CBL/de_results_with_covariates.rds")
sig <- de_results_with_covariates[de_results_with_covariates$p_val_adj < 0.05,]
observed_df <- data.frame(table(sig$cell_type))
colnames(observed_df) <- c("cell_type", "nSigGenes")
CBL_results <- analyze_across_tasks(all_results = all_results, observed_df = observed_df)

CING_allpermutations <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_permutations/CING_allpermutations.rds")
all_results <- CING_allpermutations
de_results_with_covariates <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_pc_de/CING/de_results_with_covariates.rds")
sig <- de_results_with_covariates[de_results_with_covariates$p_val_adj < 0.05,]
observed_df <- data.frame(table(sig$cell_type))
colnames(observed_df) <- c("cell_type", "nSigGenes")
CING_results <- analyze_across_tasks(all_results = all_results, observed_df = observed_df)

PUT_allpermutations <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_permutations/PUT_allpermutations.rds")
all_results <- PUT_allpermutations
de_results_with_covariates <- readRDS("/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/GeneExpression/Pseudobulks_DE/region_pc_de/PUT/de_results_with_covariates.rds")
sig <- de_results_with_covariates[de_results_with_covariates$p_val_adj < 0.05,]
observed_df <- data.frame(table(sig$cell_type))
colnames(observed_df) <- c("cell_type", "nSigGenes")
PUT_results <- analyze_across_tasks(all_results = all_results, observed_df = observed_df)



# --- Load packages ---
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(scales)
library(ggnewscale)

# ---- STEP 1: Combine region results ----
region_list <- list(
  SN = SN_results,
  PUT = PUT_results,
  MTG = MTG_results,
  CING = CING_results,
  CBL = CBL_results
)

df <- imap_dfr(region_list, function(region_obj, region_name) {
  region_obj$cell_type_empirical_pvals %>%
    mutate(Region = region_name)
})

# ---- STEP 2: Complete full grid with all combinations ----
all_cell_types <- sort(unique(df$cell_type))
all_regions <- c("CBL", "MTG", "CING", "PUT", "SN")  # desired custom order

df_complete <- expand_grid(Region = all_regions, cell_type = all_cell_types) %>%
  left_join(df, by = c("Region", "cell_type"))

# ---- STEP 3: Define fill category and convert to factors ----
df_complete <- df_complete %>%
  mutate(
    Region = factor(Region, levels = all_regions),
    cell_type = factor(cell_type, levels = rev(sort(all_cell_types))),  # reverse alpha: Astrocyte on top
    status = case_when(
      is.na(observed) ~ "missing",
      empirical_pval > 0.05 ~ "nonsig",
      TRUE ~ "sig"
    ),
    fill_color = case_when(
      status == "missing" ~ "white",
      status == "nonsig" ~ "grey80",
      TRUE ~ NA_character_
    )
  )

# ---- STEP 4: Final heatmap plot ----
ggplot() +
  # 1. Base layer for grey/white tiles
  geom_tile(
    data = df_complete,
    aes(x = Region, y = cell_type, fill = fill_color),
    color = "black", size = 0.3
  ) +
  scale_fill_manual(
    values = c("white" = "white", "grey80" = "grey80"),
    na.translate = FALSE,
    guide = "none"
  ) +
  
  # 2. Enable second fill scale
  new_scale_fill() +
  
  # 3. Overlay colored tiles for significant observed values
  geom_tile(
    data = df_complete %>% filter(status == "sig"),
    aes(x = Region, y = cell_type, fill = observed),
    color = "black", size = 0.3
  ) +
  scale_fill_gradientn(
    colors = c("#FFFFCC", "#C2E699", "#78C3A1", "#2B8CBE", "#08306B"),
    values = rescale(c(0, 300, 700, 1100, 1600)),
    limits = c(0, 1600),
    name = "Observed"
  ) +
  
  # 4. Add text labels
  geom_text(
    data = df_complete,
    aes(x = Region, y = cell_type, label = ifelse(is.na(observed), "", observed)),
    size = 2.5
  ) +
  
  # 5. Aesthetic and theme
  labs(
    title = "Observed DEGs by Cell Type and Region",
    subtitle = "Grey = p > 0.05 | White = not tested",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 8),
    panel.grid = element_blank()
  )



