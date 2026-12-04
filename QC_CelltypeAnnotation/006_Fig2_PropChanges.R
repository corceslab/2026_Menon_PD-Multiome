# Cell Type Proportion Analysis by Disease Stage -- analysis of different cell type proportions between PD vs nd
# Updated Jan 2026


## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

gex_anno_celltype <- readRDS(paste0(PDM_FINAL, "/GeneExpression/RNA_objects/gex_anno_celltype.rds"))

gex_anno_celltype$stage <- mapLabels(gex_anno_celltype$ID, metadata$LB, metadata$BannerID)
gex_anno_celltype$pmi <- mapLabels(gex_anno_celltype$ID, as.character(metadata$PMI), metadata$BannerID)

df <- data.frame(gex_anno_celltype$ID, gex_anno_celltype$REGION, gex_anno_celltype$Sex, gex_anno_celltype$stage, gex_anno_celltype$pmi)

global_combined<-propeller(clusters = gex_anno_celltype$CellType_Annotation, sample = gex_anno_celltype$ID, group = gex_anno_celltype$DISEASE)
donor_totals <- df %>%
  dplyr::count(donor, name = "total_cells")

# Count cells of each type per donor
global_cell_counts <- df %>%
  dplyr::count(donor, cell_type, name = "cell_count")

# Join counts, totals, and metadata, then calculate proportion
global_proportions <- global_cell_counts %>%
  left_join(donor_totals, by = "donor") %>%
  left_join(donor_metadata, by = "donor") %>% # Join the unique donor metadata
  # Ensure necessary columns exist before calculating proportion
  filter(!is.na(total_cells), !is.na(cell_count), !is.na(disease_stage)) %>%
  mutate(global_proportion = ifelse(total_cells > 0, cell_count / total_cells, 0)) %>%
  # Select relevant columns
  select(donor, any_of(c("disease_stage", "sex", "pmi")), cell_type, global_proportion, total_cells, cell_count)


ordered_global <- global_combined %>%
  arrange(desc(PropRatio)) %>%
  mutate(cell_type = factor(BaselineProp.clusters, levels = BaselineProp.clusters))
ordered_global$significant <- ordered_global$FDR < 0.1

left_panel <- ggplot(ordered_global, aes(x = PropRatio, y = cell_type, color = significant)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_color_manual(values = c("TRUE" = "#990000", "FALSE" = "#CCCCCC"),
                     labels = c("TRUE" = "FDR < 0.1", "FALSE" = "Not Significant")) +
  labs(x = "Ratio of Proportions (nd/PD)", y = "Cell Type", color = "") +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

right_panel_data <- global_proportions %>%
  # Use the log transformation just for visualization purposes
  # This doesn't affect the statistical analysis which used raw proportions
  mutate(
    log_proportion = log10(global_proportion + 1e-8),
    disease_status = ifelse(disease_stage == "0", "Control", "Disease"),
    # Make sure the cell type order matches the left panel
    cell_type = factor(cell_type, levels = levels(ordered_global$cell_type))
  )

# 4. Create the right panel (boxplots with outliers only)
right_panel <- ggplot(right_panel_data, aes(x = log_proportion, y = cell_type, fill = disease_status)) +
  geom_boxplot(
    alpha = 0.7, 
    outlier.size = 0.8,
    outlier.shape = 19,
    outlier.alpha = 0.7,
    width = 0.7
  ) +
  scale_fill_manual(values = c("Control" = "#6A3D9A", "Disease" = "#FDBF6F")) +
  labs(x = "log(proportion)", y = NULL, fill = "") +
  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

# 5. Combine the plots
combined_plot <- plot_grid(
  left_panel + theme(legend.position = "none"), 
  right_panel + theme(legend.position = "none"),
  align = "h", rel_widths = c(1.5, 2), nrow = 1
)

# 6. Create a common legend
legend_left <- get_legend(left_panel + theme(legend.position = "top"))
legend_right <- get_legend(right_panel + theme(legend.position = "top"))
legend_combined <- plot_grid(legend_left, legend_right, nrow = 1)

# 7. Add the legend to the combined plot
final_plot <- plot_grid(
  legend_combined,
  combined_plot,
  ncol = 1,
  rel_heights = c(0.1, 1)
)

# Display the plot
print(final_plot)

final_plot <- final_plot + themeCorcesPubs()

# 8. Save to file
ggsave(paste0(PDM_FIG_DIR, "/Figure2/nd_PD_CellTypeComposition.pdf"), final_plot, width = 8, height = 5, dpi = 300)

all_region_results <- data.frame()
for(region in unique(gex_anno_celltype$REGION)){
  df1 <- subset(gex_anno_celltype, subset = REGION == region)
  reg <-propeller(clusters = df1$CellType_Annotation, sample = df1$ID, 
                  group = df1$DISEASE)
  reg$Region <- region
  all_region_results <- bind_rows(all_region_results, reg)
}


# Load required libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(car)       # For Levene's test and Anova
library(rstatix)   # For statistical tests (potentially useful, though less used here now)
library(PMCMRplus) # For post-hoc tests (if needed after ANOVA/lmer)
library(patchwork) # For combining plots
library(lme4)      # For mixed effects models (lmer)
library(lmerTest)  # For p-values in mixed models (loads lme4)
library(emmeans)   # For estimated marginal means and post-hoc tests
library(ggsci)     # For color palettes
library(GGally)    # For pair plots
library(corrplot)  # For correlation plots
library(lmtest)    # For Breusch-Pagan test (homoscedasticity)
library(RColorBrewer) # For specific color palettes

# --- Main Analysis Function ---
#' Analyze cell type proportions across disease stages, accounting for covariates and region
#'
#' @param df Data frame where each row is a cell with metadata
#' @param cell_type_col Column name for cell type information
#' @param donor_col Column name for donor ID
#' @param stage_col Column name for disease stage
#' @param sex_col Column name for sex information
#' @param region_col Column name for region information
#' @param pmi_col Column name for post-mortem interval (hours)
#'
#' @return List containing analysis results
analyze_cell_proportions <- function(df, cell_type_col = "cell_type",
                                     donor_col = "donor_id",
                                     stage_col = "disease_stage",
                                     sex_col = "sex",
                                     region_col = "region",
                                     pmi_col = "PMI") {
  
  # --- Data Preparation ---
  # Ensure necessary columns are factors or numeric
  df[[donor_col]] <- factor(df[[donor_col]])
  df[[stage_col]] <- factor(df[[stage_col]]) # Consider ordering levels if meaningful
  df[[sex_col]] <- factor(df[[sex_col]])
  df[[region_col]] <- factor(df[[region_col]])
  df[[cell_type_col]] <- factor(df[[cell_type_col]])
  df[[pmi_col]] <- as.numeric(df[[pmi_col]])
  
  # Check for missing essential data
  required_cols <- c(cell_type_col, donor_col, stage_col, sex_col, region_col, pmi_col)
  missing_cols <- setdiff(required_cols, names(df))
  if(length(missing_cols) > 0) {
    stop("Missing required columns in input data frame: ", paste(missing_cols, collapse=", "))
  }
  # Optional: Check for NAs in key grouping/covariate columns and handle if necessary
  # e.g., filter(!is.na(!!sym(stage_col)), !is.na(!!sym(sex_col)), ...)
  
  # --- Calculate Proportions ---
  message("Calculating donor-region proportions...")
  donor_region_proportions <- calculate_donor_region_proportions(df, cell_type_col, donor_col,
                                                                 stage_col, sex_col, region_col, pmi_col)
  
  message("Calculating aggregated donor proportions...")
  donor_proportions <- calculate_donor_proportions(df, cell_type_col, donor_col,
                                                   stage_col, sex_col, pmi_col)
  
  message("Reshaping data to long format...")
  # Reshape donor-level data to long format
  long_df <- donor_proportions_to_long(donor_proportions, cell_type_col, donor_col,
                                       stage_col, sex_col, pmi_col)
  
  # Reshape donor-region data to long format
  long_region_df <- donor_region_proportions_to_long(donor_region_proportions, cell_type_col,
                                                     donor_col, stage_col, sex_col, region_col, pmi_col)
  
  # --- Analyze Covariate Relationships ---
  message("Analyzing covariate relationships...")
  covariate_relationships <- analyze_covariate_relationships(long_df, stage_col, sex_col, pmi_col, donor_col)
  
  # --- Statistical Testing (Donor Level Aggregated) ---
  message("Running statistical tests (donor level)...")
  stats_results <- run_statistical_tests_with_covariates(long_df, cell_type_col,
                                                         stage_col, sex_col, pmi_col)
  
  # --- Statistical Testing (Region Level with Mixed Models) ---
  message("Running statistical tests (region level with mixed models)...")
  region_stats_results <- run_region_statistical_tests(long_region_df, cell_type_col,
                                                       stage_col, sex_col, region_col, pmi_col, donor_col)
  
  # --- Generate Visualizations ---
  message("Generating donor-level visualizations...")
  plot_list <- generate_visualizations_with_covariates(long_df, cell_type_col,
                                                       stage_col, sex_col, pmi_col, donor_col) # Pass donor_col for potential coloring
  
  message("Generating region-level visualizations...")
  region_plot_list <- generate_region_visualizations(long_region_df, cell_type_col,
                                                     stage_col, sex_col, region_col, donor_col) # Pass donor_col
  
  message("Analysis complete.")
  return(list(
    donor_proportions = donor_proportions,
    donor_region_proportions = donor_region_proportions,
    long_format = long_df,
    long_region_format = long_region_df,
    covariate_relationships = covariate_relationships,
    donor_level_statistics = stats_results,          # Renamed for clarity
    region_level_statistics = region_stats_results, # Renamed for clarity
    donor_level_plots = plot_list,                 # Renamed for clarity
    region_level_plots = region_plot_list          # Renamed for clarity
  ))
}


# --- Helper Functions (Data Calculation and Reshaping - unchanged from previous) ---

#' Calculate cell type proportions for each donor
#' @inheritParams analyze_cell_proportions
#' @return Data frame with donors as rows and cell types as columns
calculate_donor_proportions <- function(df, cell_type_col, donor_col, stage_col, sex_col, pmi_col) {
  # Get total cells per donor
  donor_totals <- df %>%
    group_by(!!sym(donor_col)) %>%
    dplyr::summarize(total_cells = n(), .groups = "drop") # Added .groups = "drop"
  
  # Get cell counts by donor and cell type
  donor_cell_counts <- df %>%
    group_by(!!sym(donor_col), !!sym(cell_type_col)) %>%
    dplyr::summarize(count = n(), .groups = "drop") %>%
    pivot_wider(
      id_cols = !!sym(donor_col),
      names_from = !!sym(cell_type_col),
      values_from = count,
      values_fill = list(count = 0) # Explicitly fill with 0
    )
  
  # Join with donor totals
  donor_counts <- donor_cell_counts %>%
    left_join(donor_totals, by = donor_col)
  
  # Add disease stage, sex, and PMI information (ensure only one value per donor)
  donor_metadata <- df %>%
    select(!!sym(donor_col), !!sym(stage_col), !!sym(sex_col), !!sym(pmi_col)) %>%
    distinct(!!sym(donor_col), .keep_all = TRUE) # Get unique metadata per donor
  
  donor_data <- donor_counts %>%
    left_join(donor_metadata, by = donor_col)
  
  # Calculate proportions for each cell type
  # Identify cell type count columns (avoid metadata and total_cells)
  id_vars <- c(donor_col, stage_col, sex_col, pmi_col, "total_cells")
  cell_type_count_cols <- setdiff(colnames(donor_data), id_vars)
  
  # Calculate proportions
  donor_props <- donor_data
  for (ct_count_col in cell_type_count_cols) {
    # Ensure the column exists before trying to calculate proportion
    if(ct_count_col %in% names(donor_props)) {
      prop_col <- paste0(ct_count_col, "_prop")
      donor_props <- donor_props %>%
        mutate(!!prop_col := ifelse(total_cells > 0, !!sym(ct_count_col) / total_cells, 0))
    }
  }
  
  # Select only relevant columns (ID, metadata, proportions)
  prop_cols <- paste0(cell_type_count_cols, "_prop")
  final_cols <- c(donor_col, stage_col, sex_col, pmi_col, "total_cells", prop_cols)
  # Ensure all expected final columns exist before selecting
  final_cols_exist <- final_cols[final_cols %in% names(donor_props)]
  donor_props <- donor_props %>% select(all_of(final_cols_exist))
  
  return(donor_props)
}

#' Calculate cell type proportions for each donor and region
#' @inheritParams analyze_cell_proportions
#' @return Data frame with donor-region combinations as rows and cell types as columns
calculate_donor_region_proportions <- function(df, cell_type_col, donor_col,
                                               stage_col, sex_col, region_col, pmi_col) {
  # Get total cells per donor and region
  donor_region_totals <- df %>%
    group_by(!!sym(donor_col), !!sym(region_col)) %>%
    dplyr::summarize(total_cells = n(), .groups = "drop")
  
  # Get cell counts by donor, region, and cell type
  donor_region_cell_counts <- df %>%
    group_by(!!sym(donor_col), !!sym(region_col), !!sym(cell_type_col)) %>%
    dplyr::summarize(count = n(), .groups = "drop") %>%
    pivot_wider(
      id_cols = c(!!sym(donor_col), !!sym(region_col)),
      names_from = !!sym(cell_type_col),
      values_from = count,
      values_fill = list(count = 0) # Explicitly fill with 0
    )
  
  # Join with donor-region totals
  donor_region_counts <- donor_region_cell_counts %>%
    left_join(donor_region_totals, by = c(donor_col, region_col))
  
  # Add disease stage, sex, and PMI information (unique per donor)
  donor_metadata <- df %>%
    select(!!sym(donor_col), !!sym(stage_col), !!sym(sex_col), !!sym(pmi_col)) %>%
    distinct(!!sym(donor_col), .keep_all = TRUE) # Get unique metadata per donor
  
  donor_region_data <- donor_region_counts %>%
    left_join(donor_metadata, by = donor_col)
  
  # Calculate proportions for each cell type
  # Identify cell type count columns
  id_vars <- c(donor_col, region_col, stage_col, sex_col, pmi_col, "total_cells")
  cell_type_count_cols <- setdiff(colnames(donor_region_data), id_vars)
  
  # Calculate proportions
  donor_region_props <- donor_region_data
  for (ct_count_col in cell_type_count_cols) {
    if(ct_count_col %in% names(donor_region_props)) {
      prop_col <- paste0(ct_count_col, "_prop")
      donor_region_props <- donor_region_props %>%
        mutate(!!prop_col := ifelse(total_cells > 0, !!sym(ct_count_col) / total_cells, 0))
    }
  }
  
  # Select only relevant columns (ID, metadata, proportions)
  prop_cols <- paste0(cell_type_count_cols, "_prop")
  final_cols <- c(donor_col, region_col, stage_col, sex_col, pmi_col, "total_cells", prop_cols)
  final_cols_exist <- final_cols[final_cols %in% names(donor_region_props)]
  donor_region_props <- donor_region_props %>% select(all_of(final_cols_exist))
  
  
  return(donor_region_props)
}


#' Convert donor proportions from wide to long format
#' @inheritParams analyze_cell_proportions
#' @param donor_props Donor proportions data frame (wide format)
#' @return Long format data frame
donor_proportions_to_long <- function(donor_props, cell_type_col, donor_col, stage_col, sex_col, pmi_col) {
  # Get cell type proportion columns (ending with "_prop")
  cell_type_prop_cols <- grep("_prop$", colnames(donor_props), value = TRUE)
  
  # Check if any proportion columns were found
  if(length(cell_type_prop_cols) == 0) {
    warning("No columns ending in '_prop' found in donor_props data frame.")
    # Return a minimal long data frame or handle as appropriate
    return(donor_props %>% select(!!sym(donor_col), !!sym(stage_col), !!sym(sex_col), !!sym(pmi_col)) %>% mutate(!!sym(cell_type_col) := NA, proportion = NA))
  }
  
  # Define ID variables
  id_vars <- c(donor_col, stage_col, sex_col, pmi_col)
  # Ensure ID variables exist in the dataframe
  id_vars_present <- id_vars[id_vars %in% names(donor_props)]
  
  # Select columns for long format
  long_df <- donor_props %>%
    select(all_of(id_vars_present), all_of(cell_type_prop_cols)) %>%
    pivot_longer(
      cols = all_of(cell_type_prop_cols),
      names_to = "prop_col_temp", # Temporary name
      values_to = "proportion"
    ) %>%
    mutate(!!sym(cell_type_col) := sub("_prop$", "", prop_col_temp)) %>% # Extract original cell type name
    select(-prop_col_temp) # Remove the temporary column
  
  return(long_df)
}


#' Convert donor-region proportions from wide to long format
#' @inheritParams analyze_cell_proportions
#' @param donor_region_props Donor-region proportions data frame (wide format)
#' @return Long format data frame
donor_region_proportions_to_long <- function(donor_region_props, cell_type_col,
                                             donor_col, stage_col, sex_col, region_col, pmi_col) {
  # Get cell type proportion columns (ending with "_prop")
  cell_type_prop_cols <- grep("_prop$", colnames(donor_region_props), value = TRUE)
  
  if(length(cell_type_prop_cols) == 0) {
    warning("No columns ending in '_prop' found in donor_region_props data frame.")
    return(donor_region_props %>% select(!!sym(donor_col), !!sym(region_col), !!sym(stage_col), !!sym(sex_col), !!sym(pmi_col)) %>% mutate(!!sym(cell_type_col) := NA, proportion = NA))
  }
  
  # Define ID variables
  id_vars <- c(donor_col, region_col, stage_col, sex_col, pmi_col)
  id_vars_present <- id_vars[id_vars %in% names(donor_region_props)]
  
  
  # Select columns for long format
  long_df <- donor_region_props %>%
    select(all_of(id_vars_present), all_of(cell_type_prop_cols)) %>%
    pivot_longer(
      cols = all_of(cell_type_prop_cols),
      names_to = "prop_col_temp",
      values_to = "proportion"
    ) %>%
    mutate(!!sym(cell_type_col) := sub("_prop$", "", prop_col_temp)) %>%
    select(-prop_col_temp)
  
  return(long_df)
}

# --- Covariate Analysis Function (unchanged from previous completed version) ---
#' Analyze relationships between covariates
#' @inheritParams analyze_cell_proportions
#' @param long_df Long format data frame (donor level aggregated)
#' @return List of analysis results including plots and stats
analyze_covariate_relationships <- function(long_df, stage_col, sex_col, pmi_col, donor_col) {
  # Get donor-level data (one row per donor)
  donor_data <- long_df %>%
    select(!!sym(donor_col), !!sym(stage_col), !!sym(sex_col), !!sym(pmi_col)) %>%
    distinct()
  
  # Check relationship between PMI and disease stage
  pmi_by_stage <- donor_data %>%
    group_by(!!sym(stage_col)) %>%
    dplyr::summarize(
      mean_pmi = mean(!!sym(pmi_col), na.rm = TRUE),
      sd_pmi = sd(!!sym(pmi_col), na.rm = TRUE),
      median_pmi = median(!!sym(pmi_col), na.rm = TRUE),
      min_pmi = min(!!sym(pmi_col), na.rm = TRUE),
      max_pmi = max(!!sym(pmi_col), na.rm = TRUE),
      n = n(),
      .groups = "drop"
    )
  
  # Test for differences in PMI between disease stages
  pmi_stage_result <- list(test = "NA", note = "Not applicable")
  if (length(unique(na.omit(donor_data[[stage_col]]))) > 1) {
    # Ensure stage is a factor
    if (!is.factor(donor_data[[stage_col]])) donor_data[[stage_col]] <- factor(donor_data[[stage_col]])
    
    pmi_stage_formula <- as.formula(paste(pmi_col, "~", stage_col))
    
    # Check normality of PMI within each stage
    shapiro_results <- donor_data %>%
      group_by(!!sym(stage_col)) %>%
      dplyr::summarize(
        n_non_na = sum(!is.na(!!sym(pmi_col))),
        shapiro_p = if(n_non_na >= 3) {
          tryCatch(shapiro.test(!!sym(pmi_col))$p.value, error = function(e) NA)
        } else {NA},
        .groups = "drop"
      )
    
    all_normal <- all(!is.na(shapiro_results$shapiro_p) & shapiro_results$shapiro_p > 0.05)
    
    if (all_normal) {
      # Check equal variance using Levene's test
      levene_result_stage <- tryCatch(car::leveneTest(pmi_stage_formula, data = donor_data), error = function(e) NA)
      equal_var_stage <- if(inherits(levene_result_stage, "anova")) levene_result_stage$`Pr(>F)`[1] > 0.05 else FALSE # Assume FALSE if test failed
      
      # Use ANOVA if normally distributed & equal variance (or Welch's ANOVA if not)
      if(isTRUE(equal_var_stage)) {
        pmi_stage_test <- aov(pmi_stage_formula, data = donor_data)
        pmi_stage_summary <- summary(pmi_stage_test)
        pmi_stage_result <- list(
          test = "ANOVA",
          levene_test = levene_result_stage,
          result = pmi_stage_summary[[1]], # Extract the table
          p_value = pmi_stage_summary[[1]]$`Pr(>F)`[1],
          significant = pmi_stage_summary[[1]]$`Pr(>F)`[1] < 0.05
        )
      } else {
        # Use Welch's ANOVA for unequal variances
        pmi_stage_test_welch <- oneway.test(pmi_stage_formula, data = donor_data, var.equal = FALSE)
        pmi_stage_result <- list(
          test = "Welch's ANOVA",
          levene_test = levene_result_stage,
          result = pmi_stage_test_welch,
          p_value = pmi_stage_test_welch$p.value,
          significant = pmi_stage_test_welch$p.value < 0.05
        )
      }
      
    } else {
      # Use Kruskal-Wallis if not normally distributed
      pmi_stage_test <- tryCatch(kruskal.test(pmi_stage_formula, data = donor_data), error=function(e) NA)
      if(is.list(pmi_stage_test)){
        pmi_stage_result <- list(
          test = "Kruskal-Wallis",
          result = pmi_stage_test,
          p_value = pmi_stage_test$p.value,
          significant = pmi_stage_test$p.value < 0.05
        )
      } else {
        pmi_stage_result <- list(test = "Kruskal-Wallis", note = "Test failed, likely insufficient data per group.")
      }
    }
  } else {
    pmi_stage_result <- list(
      test = "NA",
      note = "Only one disease stage found or stage has only NAs"
    )
  }
  
  # Check relationship between PMI and sex
  pmi_by_sex <- donor_data %>%
    group_by(!!sym(sex_col)) %>%
    dplyr::summarize(
      mean_pmi = mean(!!sym(pmi_col), na.rm = TRUE),
      sd_pmi = sd(!!sym(pmi_col), na.rm = TRUE),
      median_pmi = median(!!sym(pmi_col), na.rm = TRUE),
      min_pmi = min(!!sym(pmi_col), na.rm = TRUE),
      max_pmi = max(!!sym(pmi_col), na.rm = TRUE),
      n = n(),
      .groups = "drop"
    )
  
  # Test for differences in PMI between sexes
  pmi_sex_result <- list(test = "NA", note = "Not applicable")
  # Ensure exactly 2 levels for t-test/Mann-Whitney
  valid_sexes <- unique(na.omit(donor_data[[sex_col]]))
  if (length(valid_sexes) == 2) {
    # Ensure sex is a factor
    if (!is.factor(donor_data[[sex_col]])) donor_data[[sex_col]] <- factor(donor_data[[sex_col]])
    
    pmi_sex_formula <- as.formula(paste(pmi_col, "~", sex_col))
    
    # Check normality within each sex
    sex_shapiro_results <- donor_data %>%
      filter(!is.na(!!sym(sex_col))) %>% # Filter out NA sexes for test
      group_by(!!sym(sex_col)) %>%
      dplyr::summarize(
        n_non_na = sum(!is.na(!!sym(pmi_col))),
        shapiro_p = if(n_non_na >= 3) {
          tryCatch(shapiro.test(!!sym(pmi_col))$p.value, error = function(e) NA)
        } else {NA},
        .groups = "drop"
      )
    
    sex_all_normal <- all(!is.na(sex_shapiro_results$shapiro_p) & sex_shapiro_results$shapiro_p > 0.05)
    
    if (sex_all_normal) {
      # Check equal variance using Levene's test
      levene_result_sex <- tryCatch(car::leveneTest(pmi_sex_formula, data = donor_data), error=function(e) NA)
      equal_var_sex <- if(inherits(levene_result_sex, "anova")) levene_result_sex$`Pr(>F)`[1] > 0.05 else FALSE
      
      # Use t-test if normally distributed
      if (isTRUE(equal_var_sex)) {
        pmi_sex_test <- tryCatch(t.test(pmi_sex_formula, data = donor_data, var.equal = TRUE), error=function(e) NA)
        test_name <- "Student's t-test"
      } else {
        pmi_sex_test <- tryCatch(t.test(pmi_sex_formula, data = donor_data, var.equal = FALSE), error=function(e) NA)
        test_name <- "Welch's t-test"
      }
      
      if(is.list(pmi_sex_test)){
        pmi_sex_result <- list(
          test = test_name,
          levene_test = levene_result_sex,
          result = pmi_sex_test,
          p_value = pmi_sex_test$p.value,
          significant = pmi_sex_test$p.value < 0.05
        )
      } else {
        pmi_sex_result <- list(test = test_name, note = "T-test failed.")
      }
      
    } else {
      # Use Mann-Whitney (Wilcoxon rank sum) if not normally distributed
      pmi_sex_test <- tryCatch(wilcox.test(pmi_sex_formula, data = donor_data), error=function(e) NA)
      if(is.list(pmi_sex_test)){
        pmi_sex_result <- list(
          test = "Mann-Whitney U test",
          result = pmi_sex_test,
          p_value = pmi_sex_test$p.value,
          significant = pmi_sex_test$p.value < 0.05
        )
      } else {
        pmi_sex_result <- list(test = "Mann-Whitney U test", note="Test failed.")
      }
    }
  } else {
    pmi_sex_result <- list(
      test = "NA",
      note = paste0("Need exactly 2 sex levels for test (found ", length(valid_sexes), ")")
    )
  }
  
  # Check relationship between sex and disease stage (contingency table)
  sex_stage_result <- list(test = "NA", note = "Not applicable")
  # Filter out NA values for table creation
  donor_data_filtered <- donor_data %>% filter(!is.na(!!sym(sex_col)), !is.na(!!sym(stage_col)))
  if (length(unique(donor_data_filtered[[sex_col]])) > 1 && length(unique(donor_data_filtered[[stage_col]])) > 1) {
    sex_stage_table <- table(donor_data_filtered[[sex_col]], donor_data_filtered[[stage_col]])
    
    # Check expected frequencies for Chi-square test appropriateness
    chisq_attempt <- tryCatch(chisq.test(sex_stage_table), warning = function(w) w, error = function(e) e)
    
    # Decide between Chi-square and Fisher's exact test
    if (inherits(chisq_attempt, "warning") && grepl("Chi-squared approximation may be incorrect", chisq_attempt$message) || inherits(chisq_attempt, "error")) {
      # Use Fisher's exact test if Chi-square assumptions are violated or failed
      sex_stage_test <- tryCatch(fisher.test(sex_stage_table, simulate.p.value = TRUE), error=function(e) NA) # simulate p-value for larger tables if needed
      test_name <- "Fisher's exact test"
    } else {
      # Use Chi-square test
      sex_stage_test <- chisq_attempt # It contains the result if no warning/error occurred
      test_name <- "Chi-square test"
    }
    
    if(is.list(sex_stage_test)){
      sex_stage_result <- list(
        test = test_name,
        result = sex_stage_test,
        p_value = sex_stage_test$p.value,
        significant = sex_stage_test$p.value < 0.05
      )
    } else {
      sex_stage_result <- list(test = test_name, note="Contingency test failed.")
    }
    
  } else {
    sex_stage_table <- table(donor_data[[sex_col]], donor_data[[stage_col]]) # Still useful to return the full table
    sex_stage_result <- list(
      test = "NA",
      note = "Not enough categories with non-NA data for contingency test (need >1 for both sex and stage)"
    )
  }
  
  # Create a pair plot of covariates
  # Convert categorical vars to numeric for correlation matrix calculation
  donor_data_for_corr <- donor_data %>%
    mutate(
      stage_numeric = as.numeric(factor(!!sym(stage_col))),
      sex_numeric = as.numeric(factor(!!sym(sex_col)))
    ) %>%
    select(stage_numeric, sex_numeric, !!sym(pmi_col)) # Select only relevant columns
  
  # Calculate correlations only if there are numeric columns and enough data
  correlation_matrix <- NULL
  corr_plot_path <- NULL
  # Check for sufficient variance and non-NA pairs
  valid_corr_data <- na.omit(donor_data_for_corr)
  if (ncol(valid_corr_data) >= 2 && nrow(valid_corr_data) >= 2 &&
      all(apply(valid_corr_data, 2, function(x) length(unique(x))) > 1)) { # Check variance
    
    correlation_matrix <- cor(valid_corr_data, use = "pairwise.complete.obs")
    
    # Visualize correlations
    corr_plot_path <- "covariate_correlation.png"
    png(corr_plot_path, width = 6, height = 6, units = "in", res = 300) # Use inches for better control
    tryCatch({ # Add error handling for plotting
      corrplot::corrplot(
        correlation_matrix,
        method = "circle",
        type = "upper",
        order = "hclust", # Reorder for better visualization
        tl.col = "black",
        tl.srt = 45,
        addCoef.col = "black",
        na.label = "NA", # Show NAs if correlation couldn't be calculated
        diag = FALSE, # Don't show diagonal
        number.cex = 0.7 # Adjust coefficient text size
      )
      title("Covariate Correlation Matrix", line = 3) # Add title manually if needed
    }, error = function(e) {
      warning("Could not generate correlation plot: ", e$message)
      plot.new(); text(0.5, 0.5, "Correlation plot failed") # Placeholder plot
      corr_plot_path <<- NULL # Reset path if plot failed
    })
    dev.off()
  } else {
    warning("Not enough data or variance in covariates to calculate/plot correlation matrix.")
  }
  
  
  # Create a pair plot (using GGally)
  pair_plot <- NULL
  pair_plot_path <- NULL
  if (nrow(donor_data) > 1) {
    pair_plot_data <- donor_data %>%
      select(!!sym(stage_col), !!sym(sex_col), !!sym(pmi_col))
    
    # Ensure categorical variables are factors for plotting
    if (!is.factor(pair_plot_data[[stage_col]])) {
      pair_plot_data[[stage_col]] <- factor(pair_plot_data[[stage_col]])
    }
    if (!is.factor(pair_plot_data[[sex_col]])) {
      pair_plot_data[[sex_col]] <- factor(pair_plot_data[[sex_col]])
    }
    
    # Select only columns present in the data for ggpairs
    cols_to_plot <- intersect(c(stage_col, sex_col, pmi_col), names(pair_plot_data))
    cols_to_plot <- cols_to_plot[sapply(pair_plot_data[,cols_to_plot, drop=FALSE], function(x) length(unique(na.omit(x)))) > 0] # Keep only cols with data
    
    if (length(cols_to_plot) > 1) { # Need at least two columns for ggpairs
      pair_plot <- tryCatch({
        GGally::ggpairs(
          pair_plot_data,
          columns = cols_to_plot, # Use only available & varying columns
          # Map aesthetics more carefully
          mapping = aes(color = !!sym(stage_col), alpha = 0.7), # Color by stage consistently
          upper = list(continuous = wrap("cor", size = 3)), # Show correlations in upper panels
          lower = list(continuous = wrap("points", size=1.5), combo = wrap("box_no_facet")), # Points and boxplots
          diag = list(continuous = wrap("densityDiag", alpha=0.5)) # Density on diagonal
        ) +
          theme_minimal(base_size=9) + # Adjust base font size
          ggtitle("Relationships Between Covariates") +
          theme(plot.title = element_text(hjust = 0.5)) # Center title
      }, error=function(e){ warning("ggpairs plot failed: ", e$message); NULL})
      
      if(!is.null(pair_plot)){
        pair_plot_path <- "covariate_pair_plot.png"
        ggsave(pair_plot_path, pair_plot, width = 8, height = 7, dpi = 300)
      }
    } else {
      warning("Not enough columns with data available to generate a pair plot.")
    }
  } else {
    warning("Not enough data (rows) to generate a pair plot.")
  }
  
  # Return results
  return(list(
    pmi_by_stage_summary = pmi_by_stage,
    pmi_stage_test = pmi_stage_result,
    pmi_by_sex_summary = pmi_by_sex,
    pmi_sex_test = pmi_sex_result,
    sex_stage_contingency = list(
      table = sex_stage_table,
      test = sex_stage_result
    ),
    correlation_matrix = correlation_matrix,
    correlation_plot_path = corr_plot_path,
    # pair_plot_object = pair_plot, # Returning the plot object might be large
    pair_plot_path = pair_plot_path
  ))
}


# --- Statistical Test Function (Donor Level - unchanged from previous completed version) ---
#' Run statistical tests (LM) to assess differences between disease stages with sex and PMI as covariates
#' @inheritParams analyze_cell_proportions
#' @param long_df Long format data frame (donor level aggregated)
#' @return List of statistical test results by cell type
run_statistical_tests_with_covariates <- function(long_df, cell_type_col, stage_col, sex_col, pmi_col) {
  results <- list()
  
  # Get unique cell types
  cell_types <- unique(long_df[[cell_type_col]])
  
  # Ensure stage and sex are factors for modeling
  long_df[[stage_col]] <- factor(long_df[[stage_col]])
  long_df[[sex_col]]   <- factor(long_df[[sex_col]])
  
  for (cell_type in cell_types) {
    cell_type_label <- make.names(cell_type) # Ensure syntactically valid name for list element
    # Filter data for this cell type
    cell_data <- long_df %>%
      filter(!!sym(cell_type_col) == cell_type) %>%
      filter(!is.na(proportion)) # Remove rows with NA proportions
    
    # Check if enough data remains (e.g., need > #parameters)
    # Simplistic check: need at least 3 data points minimum
    if(nrow(cell_data) < 3 || length(unique(cell_data[[stage_col]])) < 1) {
      warning("Skipping cell type '", cell_type, "' in donor-level LM due to insufficient data points or stages.")
      results[[cell_type_label]] <- list( error = "Insufficient data")
      next # Skip to the next cell type
    }
    
    # Check number of groups (stages)
    stages <- levels(droplevels(cell_data[[stage_col]])) # Use levels after filtering
    n_stages <- length(stages)
    
    # Initialize results for this cell type
    cell_results <- list()
    
    
    # --- Main Analysis: Linear Model ---
    # Check if all covariates exist and have variability
    model_possible <- TRUE
    covariates <- c(stage_col, sex_col, pmi_col)
    valid_terms <- c()
    
    # Check Stage
    stage_levels <- levels(droplevels(cell_data[[stage_col]]))
    if(length(stage_levels) > 1) {
      valid_terms <- c(valid_terms, stage_col)
    } else if(length(stage_levels) == 1) {
      warning("Only one stage level ('", stage_levels, "') for cell type '", cell_type, "' in LM. Stage effect cannot be estimated.")
    } else {
      warning("No stage levels found for cell type '", cell_type, "' in LM. Skipping stage.")
    }
    
    # Check Sex
    sex_levels <- levels(droplevels(cell_data[[sex_col]]))
    if(length(sex_levels) > 1) {
      valid_terms <- c(valid_terms, sex_col)
    } else if(length(sex_levels) == 1) {
      warning("Only one sex level ('", sex_levels, "') for cell type '", cell_type, "' in LM. Sex effect cannot be estimated.")
    }
    
    # Check PMI
    pmi_variance <- var(cell_data[[pmi_col]], na.rm=TRUE)
    if(!is.na(pmi_variance) && pmi_variance > 1e-9) { # Check for non-zero variance
      valid_terms <- c(valid_terms, pmi_col)
    } else {
      warning("PMI has no variance or is all NA for cell type '", cell_type, "' in LM. Skipping PMI effect.")
    }
    
    
    # Build formula string
    if (length(valid_terms) > 0) {
      lm_formula_str <- paste("proportion ~", paste(valid_terms, collapse = " + "))
    } else {
      # If no terms added, run intercept-only
      lm_formula_str <- "proportion ~ 1"
      warning("No covariates with sufficient variance found for cell type '", cell_type, "' in LM. Running intercept-only model.")
    }
    
    lm_formula <- as.formula(lm_formula_str)
    
    # --- Run the Linear Model ---
    lm_result <- NULL
    lm_summary <- NULL
    anova_result <- NULL
    model_diagnostics <- list()
    
    tryCatch({
      lm_result <- lm(lm_formula, data = cell_data)
      lm_summary <- summary(lm_result)
      
      # --- Model Diagnostics ---
      residuals_lm <- residuals(lm_result)
      # 1. Normality of Residuals (Shapiro-Wilk)
      if(length(residuals_lm) >= 3) {
        shapiro_test_resid <- shapiro.test(residuals_lm)
        model_diagnostics$residuals_normality <- list(
          test = "Shapiro-Wilk on Residuals",
          statistic = shapiro_test_resid$statistic,
          p_value = shapiro_test_resid$p.value,
          normal = shapiro_test_resid$p.value > 0.05
        )
      } else {
        model_diagnostics$residuals_normality <- list(test="Shapiro-Wilk on Residuals", note="<3 residuals")
      }
      
      # 2. Homogeneity of Variance (Breusch-Pagan test from lmtest package)
      if (requireNamespace("lmtest", quietly = TRUE) && length(residuals_lm) > length(coef(lm_result))) {
        bp_test <- tryCatch(lmtest::bptest(lm_result), error=function(e) NA)
        if (is.list(bp_test)) {
          model_diagnostics$residuals_homoscedasticity <- list(
            test = "Breusch-Pagan Test",
            statistic = bp_test$statistic,
            p_value = bp_test$p.value,
            homogeneous = bp_test$p.value > 0.05
          )
        } else {
          model_diagnostics$residuals_homoscedasticity <- list(test="Breusch-Pagan", note="Test failed")
        }
      } else {
        model_diagnostics$residuals_homoscedasticity <- list(test="Breusch-Pagan", note="lmtest package not installed or insufficient data")
      }
      
      # --- ANOVA for Overall Effects ---
      # Use Type II or III ANOVA (from car::Anova)
      if (length(valid_terms) > 0) { # Only run ANOVA if there are terms
        anova_result <- car::Anova(lm_result, type = "II") # Type II usually appropriate without interactions
      } else {
        anova_result <- NULL # No ANOVA for intercept-only model
      }
      
    }, error = function(e) {
      warning("Linear model failed for cell type '", cell_type, "': ", e$message)
      lm_result <<- NA # Assign to outer scope variable
      lm_summary <<- NA
      anova_result <<- NA
      model_diagnostics <<- list(error = paste("LM failed:", e$message))
    })
    
    # Initialize effects data frames/lists
    stage_effects <- data.frame()
    sex_effect <- data.frame()
    pmi_effect <- data.frame()
    stage_overall_effect <- list()
    sex_overall_effect <- list()
    pmi_overall_effect <- list()
    
    # --- Extract Effects from Model Summary and ANOVA ---
    if (inherits(lm_summary, "summary.lm") && "coefficients" %in% names(lm_summary)) {
      lm_coefs <- lm_summary$coefficients
      
      # Extract stage effects (relative to the reference level)
      if(stage_col %in% valid_terms){
        stage_coef_indices <- grep(paste0("^", stage_col), rownames(lm_coefs)) # Match start of row name
        if (length(stage_coef_indices) > 0) {
          stage_effects <- data.frame(
            comparison = rownames(lm_coefs)[stage_coef_indices],
            estimate = lm_coefs[stage_coef_indices, "Estimate"],
            std_error = lm_coefs[stage_coef_indices, "Std. Error"],
            t_value = lm_coefs[stage_coef_indices, "t value"],
            p_value = lm_coefs[stage_coef_indices, "Pr(>|t|)"],
            significant = lm_coefs[stage_coef_indices, "Pr(>|t|)"] < 0.05,
            row.names = NULL # Avoid issues with duplicate rownames if multiple comparisons
          )
        }
      }
      
      
      # Extract sex effect (relative to the reference level)
      if(sex_col %in% valid_terms){
        sex_coef_indices <- grep(paste0("^", sex_col), rownames(lm_coefs))
        if (length(sex_coef_indices) > 0) {
          sex_effect <- data.frame(
            variable = rownames(lm_coefs)[sex_coef_indices],
            estimate = lm_coefs[sex_coef_indices, "Estimate"],
            std_error = lm_coefs[sex_coef_indices, "Std. Error"],
            t_value = lm_coefs[sex_coef_indices, "t value"],
            p_value = lm_coefs[sex_coef_indices, "Pr(>|t|)"],
            significant = lm_coefs[sex_coef_indices, "Pr(>|t|)"] < 0.05,
            row.names = NULL
          )
        }
      }
      
      
      # Extract PMI effect
      if(pmi_col %in% valid_terms){
        pmi_coef_index <- grep(paste0("^", pmi_col, "$"), rownames(lm_coefs)) # Exact match for numeric covariate
        if (length(pmi_coef_index) > 0) {
          pmi_effect <- data.frame(
            variable = rownames(lm_coefs)[pmi_coef_index],
            estimate = lm_coefs[pmi_coef_index, "Estimate"],
            std_error = lm_coefs[pmi_coef_index, "Std. Error"],
            t_value = lm_coefs[pmi_coef_index, "t value"],
            p_value = lm_coefs[pmi_coef_index, "Pr(>|t|)"],
            significant = lm_coefs[pmi_coef_index, "Pr(>|t|)"] < 0.05,
            row.names = NULL
          )
        }
      }
      
    } else if(!is.na(lm_result)) {
      warning("Model summary unavailable for cell type '", cell_type, "'")
    }
    
    
    # Extract overall effects from ANOVA table
    if (!is.null(anova_result) && inherits(anova_result, "data.frame")) {
      # Extract overall stage effect from ANOVA
      if(stage_col %in% valid_terms){
        stage_anova_row <- which(rownames(anova_result) == stage_col)
        if (length(stage_anova_row) > 0) {
          stage_overall_effect <- list(
            Sum_Sq = anova_result$`Sum Sq`[stage_anova_row], # Use correct column names from car::Anova
            Df = anova_result$`Df`[stage_anova_row],
            F_value = anova_result$`F value`[stage_anova_row],
            p_value = anova_result$`Pr(>F)`[stage_anova_row],
            significant = anova_result$`Pr(>F)`[stage_anova_row] < 0.05
          )
        } else { stage_overall_effect <- list(note = "Stage effect not found in ANOVA table") }
      } else { stage_overall_effect <- list(note = "Stage not included in model") }
      
      # Extract overall sex effect from ANOVA
      if(sex_col %in% valid_terms){
        sex_anova_row <- which(rownames(anova_result) == sex_col)
        if (length(sex_anova_row) > 0) {
          sex_overall_effect <- list(
            Sum_Sq = anova_result$`Sum Sq`[sex_anova_row],
            Df = anova_result$`Df`[sex_anova_row],
            F_value = anova_result$`F value`[sex_anova_row],
            p_value = anova_result$`Pr(>F)`[sex_anova_row],
            significant = anova_result$`Pr(>F)`[sex_anova_row] < 0.05
          )
        } else { sex_overall_effect <- list(note = "Sex effect not found in ANOVA table") }
      } else { sex_overall_effect <- list(note = "Sex not included in model") }
      
      
      # Extract overall PMI effect from ANOVA
      if(pmi_col %in% valid_terms){
        pmi_anova_row <- which(rownames(anova_result) == pmi_col)
        if (length(pmi_anova_row) > 0) {
          pmi_overall_effect <- list(
            Sum_Sq = anova_result$`Sum Sq`[pmi_anova_row],
            Df = anova_result$`Df`[pmi_anova_row],
            F_value = anova_result$`F value`[pmi_anova_row],
            p_value = anova_result$`Pr(>F)`[pmi_anova_row],
            significant = anova_result$`Pr(>F)`[pmi_anova_row] < 0.05
          )
        } else { pmi_overall_effect <- list(note = "PMI effect not found in ANOVA table") }
      } else { pmi_overall_effect <- list(note = "PMI not included in model") }
      
    } else if (is.null(anova_result) && length(valid_terms) == 0){
      # Intercept-only model
      stage_overall_effect <- list(note = "ANOVA not applicable (intercept-only)")
      sex_overall_effect   <- list(note = "ANOVA not applicable (intercept-only)")
      pmi_overall_effect   <- list(note = "ANOVA not applicable (intercept-only)")
    } else {
      # Model failed or other issue
      stage_overall_effect <- list(note = "ANOVA failed or not applicable")
      sex_overall_effect   <- list(note = "ANOVA failed or not applicable")
      pmi_overall_effect   <- list(note = "ANOVA failed or not applicable")
    }
    
    
    # --- Store Results ---
    results[[cell_type_label]] <- list(
      model_formula = lm_formula_str,
      n_observations = nrow(cell_data),
      model_diagnostics = model_diagnostics,
      model_summary = lm_summary, # Contains coefficients, R^2 etc.
      model_object = lm_result, # Store model object for potential further analysis (e.g., emmeans)
      model_anova = anova_result, # Contains overall F-tests for factors
      stage_effects_pairwise = stage_effects, # From model summary (vs reference)
      sex_effect_pairwise = sex_effect,       # From model summary (vs reference)
      pmi_effect = pmi_effect,           # From model summary
      stage_overall_effect = stage_overall_effect, # From ANOVA
      sex_overall_effect = sex_overall_effect,   # From ANOVA
      pmi_overall_effect = pmi_overall_effect     # From ANOVA
    )
    
    # Optional: Add post-hoc tests using emmeans if stage effect is significant
    # if (isTRUE(stage_overall_effect$significant) && !is.na(lm_result) && requireNamespace("emmeans", quietly = TRUE)) {
    #     emm_stage <- tryCatch(emmeans::emmeans(lm_result, specs = paste("pairwise ~", stage_col)),
    #                           error = function(e) { warning("emmeans failed for ", cell_type, ": ", e$message); NA })
    #     results[[cell_type_label]]$emmeans_stage_pairwise <- summary(emm_stage$contrasts) # Extract pairwise comparisons
    # }
    
    
  } # End loop over cell types
  
  return(results)
}


# --- Region Level Statistical Test Function (Mixed Model - FILLED IN) ---
#' Run mixed-effects models (LMM) for regional differences, accounting for covariates and donor effect.
#'
#' @inheritParams analyze_cell_proportions
#' @param long_region_df Long format data frame (donor-region level)
#' @return List of LMM results (model summaries or objects) by cell type
run_region_statistical_tests <- function(long_region_df, cell_type_col,
                                         stage_col, sex_col, region_col, pmi_col, donor_col) {
  results <- list()
  cell_types <- unique(long_region_df[[cell_type_col]])
  
  # Ensure factors are factors
  long_region_df[[stage_col]] <- factor(long_region_df[[stage_col]])
  long_region_df[[sex_col]] <- factor(long_region_df[[sex_col]])
  long_region_df[[region_col]] <- factor(long_region_df[[region_col]])
  long_region_df[[donor_col]] <- factor(long_region_df[[donor_col]])
  
  
  for (cell_type in cell_types) {
    cell_type_label <- make.names(cell_type) # Ensure valid name
    ct_data <- long_region_df %>%
      filter(!!sym(cell_type_col) == cell_type) %>%
      filter(!is.na(proportion)) %>% # Remove NA proportions
      filter(!is.na(!!sym(stage_col)), !is.na(!!sym(sex_col)),
             !is.na(!!sym(pmi_col)), !is.na(!!sym(region_col)),
             !is.na(!!sym(donor_col))) # Remove rows with NA in predictors/grouping
    
    # Check for sufficient data diversity for LMM
    n_obs <- nrow(ct_data)
    n_donors <- length(unique(ct_data[[donor_col]]))
    n_stages <- length(unique(ct_data[[stage_col]]))
    n_regions <- length(unique(ct_data[[region_col]]))
    
    # Basic checks: Need enough data points, multiple donors, stages, regions
    if (n_obs < 10 || n_donors < 3 || n_stages < 2 || n_regions < 2) {
      warning("Skipping LMM for cell type '", cell_type, "' due to insufficient observations (", n_obs,
              "), donors (", n_donors, "), stages (", n_stages, "), or regions (", n_regions, ").")
      results[[cell_type_label]] <- list(error = "Insufficient data diversity for LMM")
      next
    }
    
    # Check variance of PMI
    pmi_variance_lmm <- var(ct_data[[pmi_col]], na.rm = TRUE)
    include_pmi <- !is.na(pmi_variance_lmm) && pmi_variance_lmm > 1e-9
    
    # Build formula: proportion ~ fixed effects + (1 | donor)
    fixed_effects <- c()
    if(n_stages > 1) fixed_effects <- c(fixed_effects, stage_col)
    if(length(unique(ct_data[[sex_col]])) > 1) fixed_effects <- c(fixed_effects, sex_col)
    if(include_pmi) fixed_effects <- c(fixed_effects, pmi_col)
    if(n_regions > 1) fixed_effects <- c(fixed_effects, region_col)
    # Add interaction term if desired, e.g., stage*region
    # fixed_effects <- c(fixed_effects, paste(stage_col, "*", region_col))
    
    if (length(fixed_effects) == 0) {
      warning("Skipping LMM for cell type '", cell_type, "' as no fixed effects have sufficient variance.")
      results[[cell_type_label]] <- list(error = "No valid fixed effects for LMM")
      next
    }
    
    formula_lmer_str <- paste("proportion ~", paste(fixed_effects, collapse = " + "),
                              "+ (1 |", donor_col, ")")
    formula_lmer <- as.formula(formula_lmer_str)
    
    # Run lmer model with error handling
    model_lmer <- NULL
    model_summary <- NULL
    model_anova <- NULL
    
    tryCatch({
      # Using lmerTest to get p-values
      model_lmer <- lmerTest::lmer(formula_lmer, data = ct_data)
      model_summary <- summary(model_lmer) # Includes t-tests for fixed effects
      # Use Type III ANOVA for fixed effects from lmerTest object
      model_anova <- anova(model_lmer, type = 3, ddf="Kenward-Roger") # KR is robust for small samples
      
      # Check for convergence issues
      if(length(model_lmer@optinfo$conv$lme4$messages) > 0) {
        warning("Convergence issue detected for LMM on cell type '", cell_type, "': ",
                model_lmer@optinfo$conv$lme4$messages)
      }
      
    }, error = function(e) {
      warning("LMM failed for cell type '", cell_type, "': ", e$message)
      model_lmer <<- NA # Assign to outer scope
      model_summary <<- NA
      model_anova <<- NA
    })
    
    # Store results
    results[[cell_type_label]] <- list(
      model_formula = formula_lmer_str,
      n_observations = n_obs,
      n_donors = n_donors,
      model_object = model_lmer,
      model_summary = model_summary, # Coefs, SEs, t-stats, p-values for fixed effects
      model_anova = model_anova      # F-tests, p-values for overall fixed effects
      # Consider adding emmeans post-hoc tests here as well if needed
      # e.g., emm_region_stage <- tryCatch(emmeans(model_lmer, specs=paste("pairwise ~", region_col, "|", stage_col)), ...)
    )
  } # End cell type loop
  
  return(results)
}


# --- Visualization Function (Donor Level - FILLED IN) ---
#' Generate visualizations for donor-level aggregated proportions.
#'
#' @inheritParams analyze_cell_proportions
#' @param long_df Long format data frame (donor level aggregated)
#' @return List containing plot objects or paths.
generate_visualizations_with_covariates <- function(long_df, cell_type_col,
                                                    stage_col, sex_col, pmi_col, donor_col) {
  plot_list <- list()
  plot_paths <- list() # Store paths to saved plots
  
  # Ensure factors have levels for plotting
  long_df[[stage_col]] <- factor(long_df[[stage_col]])
  long_df[[sex_col]] <- factor(long_df[[sex_col]])
  long_df[[cell_type_col]] <- factor(long_df[[cell_type_col]])
  long_df[[donor_col]] <- factor(long_df[[donor_col]])
  
  
  # Plot 1: Boxplot by stage, faceted by cell type, points showing covariates
  if(nrow(long_df) > 0 && length(unique(long_df[[cell_type_col]])) > 0){
    message("Generating donor-level boxplot by stage...")
    n_cell_types <- length(unique(long_df[[cell_type_col]]))
    plot_height <- max(6, n_cell_types * 1.5) # Adjust height based on facets
    
    p_box_stage <- ggplot(long_df, aes(x = !!sym(stage_col), y = proportion)) +
      geom_boxplot(aes(fill = !!sym(stage_col)), outlier.shape = NA, alpha = 0.6) +
      # Jitter points, map sex to color, PMI to size (optional: donor shape)
      geom_jitter(aes(color = !!sym(sex_col), size = !!sym(pmi_col)), # shape = !!sym(donor_col)),
                  width = 0.25, height = 0, alpha = 0.8, stroke=0) + # stroke=0 for solid points
      facet_wrap(vars(!!sym(cell_type_col)), scales = "free_y", ncol=min(4, n_cell_types)) + # Control columns
      scale_fill_npg(name = "Disease Stage") + # Use ggsci palettes
      scale_color_npg(name = "Sex") +
      scale_size_continuous(name = "PMI (hours)") +
      # scale_shape_manual(values=1:length(unique(long_df[[donor_col]]))) + # If using shape for donor
      guides(fill = guide_legend(override.aes = list(alpha = 1)), # Ensure legend fills are opaque
             # shape = FALSE # Don't show donor shape legend if too many
      ) +
      theme_bw(base_size = 10) + # Adjust base font size
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            strip.background = element_rect(fill = "grey90"),
            legend.position = "bottom", # Move legend
            plot.title = element_text(hjust = 0.5)) +
      labs(title = "Donor-Level Cell Type Proportions by Disease Stage",
           x = "Disease Stage",
           y = "Proportion")
    
    plot_path <- "donor_cell_proportions_by_stage.png"
    tryCatch({
      ggsave(plot_path, p_box_stage, width = 10, height = plot_height, dpi = 300, limitsize=FALSE)
      plot_paths[["boxplot_by_stage"]] <- plot_path
      plot_list[["boxplot_by_stage"]] <- p_box_stage # Optionally return object
    }, error = function(e) {
      warning("Failed to save donor-level boxplot: ", e$message)
    })
    
  } else {
    warning("Insufficient data to generate donor-level boxplot by stage.")
  }
  
  
  # Add more plots as needed, e.g., proportion vs PMI
  # Plot 2: Scatter plot of proportion vs PMI, colored by stage
  if(nrow(long_df) > 0 && pmi_col %in% names(long_df) && length(unique(long_df[[cell_type_col]])) > 0){
    message("Generating donor-level scatter plot vs PMI...")
    n_cell_types <- length(unique(long_df[[cell_type_col]]))
    plot_height_scatter <- max(6, n_cell_types * 1.5)
    
    p_scatter_pmi <- ggplot(long_df, aes(x = !!sym(pmi_col), y = proportion)) +
      geom_point(aes(color = !!sym(stage_col), shape = !!sym(sex_col)), size=2.5, alpha=0.8) +
      geom_smooth(aes(color=!!sym(stage_col)), method="lm", se=FALSE, linetype="dashed", linewidth=0.5) + # Optional trend line
      facet_wrap(vars(!!sym(cell_type_col)), scales = "free_y", ncol=min(4, n_cell_types)) +
      scale_color_npg(name = "Disease Stage") +
      scale_shape_discrete(name = "Sex") +
      theme_bw(base_size = 10) +
      theme(strip.background = element_rect(fill = "grey90"),
            legend.position = "bottom",
            plot.title = element_text(hjust = 0.5)) +
      labs(title = "Donor-Level Cell Type Proportions vs PMI",
           x = "PMI (hours)",
           y = "Proportion")
    
    plot_path_scatter <- "donor_cell_proportions_vs_pmi.png"
    tryCatch({
      ggsave(plot_path_scatter, p_scatter_pmi, width = 10, height = plot_height_scatter, dpi = 300, limitsize=FALSE)
      plot_paths[["scatter_vs_pmi"]] <- plot_path_scatter
      plot_list[["scatter_vs_pmi"]] <- p_scatter_pmi
    }, error = function(e) {
      warning("Failed to save donor-level scatter plot vs PMI: ", e$message)
    })
  } else {
    warning("Insufficient data or missing PMI column for scatter plot.")
  }
  
  # Return list of plot objects and/or paths
  return(list(plot_objects = plot_list, plot_paths = plot_paths))
}


# --- Visualization Function (Region Level - FILLED IN) ---
#' Generate region-specific visualizations for donor-region proportions.
#'
#' @inheritParams analyze_cell_proportions
#' @param long_region_df Long format data frame (donor-region level)
#' @return List containing plot objects or paths.
generate_region_visualizations <- function(long_region_df, cell_type_col,
                                           stage_col, sex_col, region_col, donor_col) {
  plot_list <- list()
  plot_paths <- list()
  
  # Ensure factors for plotting
  long_region_df[[stage_col]] <- factor(long_region_df[[stage_col]])
  long_region_df[[sex_col]] <- factor(long_region_df[[sex_col]])
  long_region_df[[region_col]] <- factor(long_region_df[[region_col]])
  long_region_df[[cell_type_col]] <- factor(long_region_df[[cell_type_col]])
  long_region_df[[donor_col]] <- factor(long_region_df[[donor_col]])
  
  
  # Plot 1: Dodged boxplot by stage and region, faceted by cell type
  if(nrow(long_region_df) > 0 && length(unique(long_region_df[[cell_type_col]])) > 0 &&
     length(unique(long_region_df[[region_col]])) > 0) {
    message("Generating region-level boxplot by stage and region...")
    n_cell_types <- length(unique(long_region_df[[cell_type_col]]))
    plot_height_region <- max(7, n_cell_types * 2) # May need more height
    
    p_box_region <- ggplot(long_region_df, aes(x = !!sym(stage_col), y = proportion)) +
      # Dodged boxplot for stage x region comparison
      geom_boxplot(aes(fill = !!sym(region_col)),
                   position = position_dodge(width = 0.85), # Dodge boxes
                   outlier.shape = NA, alpha = 0.7) +
      # Jittered points, dodged similarly, showing sex and potentially donor
      geom_point(aes(color = !!sym(sex_col)), # shape=!!sym(donor_col)), # Add shape for donor if desired
                 position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.85, seed = 123), # Dodge points consistently
                 size = 1.5, alpha = 0.7) +
      facet_wrap(vars(!!sym(cell_type_col)), scales = "free_y", ncol=min(3, n_cell_types)) + # Fewer columns might be better
      scale_fill_brewer(palette = "Set2", name = "Region") + # Use RColorBrewer palettes
      scale_color_brewer(palette = "Dark2", name = "Sex") +
      # scale_shape_manual(values=...) # If using shape for donor
      guides(
        # shape = FALSE # Consider hiding donor legend if too many
      ) +
      theme_bw(base_size = 10) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            strip.background = element_rect(fill = "grey90"),
            legend.position = "bottom",
            plot.title = element_text(hjust = 0.5)) +
      labs(title = "Donor-Region Cell Type Proportions by Disease Stage and Region",
           x = "Disease Stage",
           y = "Proportion")
    
    plot_path <- "region_cell_proportions_by_stage_region.png"
    tryCatch({
      ggsave(plot_path, p_box_region, width = 11, height = plot_height_region, dpi = 300, limitsize=FALSE)
      plot_paths[["boxplot_by_stage_region"]] <- plot_path
      plot_list[["boxplot_by_stage_region"]] <- p_box_region
    }, error = function(e) {
      warning("Failed to save region-level boxplot: ", e$message)
    })
    
  } else {
    warning("Insufficient data or missing regions to generate region-level boxplot.")
  }
  
  # Add more region-specific plots if needed
  
  return(list(plot_objects = plot_list, plot_paths = plot_paths))
}

