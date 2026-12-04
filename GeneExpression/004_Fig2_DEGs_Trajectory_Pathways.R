# Script for pathway analysis for DEGs
# Updated Jan 2026x

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

suppressPackageStartupMessages({
  library(enrichR)
  library(dplyr)
  library(purrr)
  library(tidyr)
})

de_results_with_covariates <- readRDS(paste0(PDM_FINAL, "/GeneExpression/Pseudobulks_DE/pc_de_results/de_results_with_covariates.rds"))
resp <- de_results_with_covariates[de_results_with_covariates$p_val_adj < 0.05,]


dbs <- c(
  "GO_Biological_Process_2025",
  "GO_Cellular_Component_2025",
  "GO_Molecular_Function_2025",
  "WikiPathways_2024_Human",
  "Reactome_Pathways_2024"
)

avail <- tryCatch(listEnrichrDbs(), error = function(e) NULL)
if (!is.null(avail)) {
  valid_dbs <- intersect(dbs, avail$libraryName)
  if (length(valid_dbs) == 0L) stop("None of the requested databases are available.")
  if (length(valid_dbs) < length(dbs)) {
    message("Skipping unavailable DBs: ", paste(setdiff(dbs, valid_dbs), collapse = ", "))
  }
  dbs <- valid_dbs
}

# Helper: safe enrichr WITH background; DO NOT add `cell_type` here
safe_enrichr_bg <- function(genes, dbs, background_df = NULL, celltype = NULL) {
  genes <- unique(genes)
  if (length(genes) == 0L) return(tibble())
  
  bg_genes <- character(0)
  if (!is.null(background_df) && !is.null(celltype)) {
    bg_genes <- tryCatch(
      unique(background_df$gene[background_df$cell_type == celltype]),
      error = function(e) character(0)
    )
    bg_genes <- bg_genes[!is.na(bg_genes)]
  }
  
  out <- tryCatch({
    if (length(bg_genes) > 0L) enrichr(genes, dbs, background = bg_genes)
    else enrichr(genes, dbs)
  }, error = function(e) e)
  
  if (inherits(out, "error") || is.null(out) || length(out) == 0L) return(tibble())
  
  map_dfr(names(out), function(db_name) {
    df <- out[[db_name]]
    if (is.null(df) || nrow(df) == 0L) return(tibble())
    df %>% mutate(db = db_name,
                  n_genes = length(genes),
                  n_background = length(bg_genes))
  })
}

# Build results per cell type, add `cell_type` only once
enrichr_results <- resp %>%
  filter(!is.na(gene), !is.na(cell_type)) %>%
  group_nest(cell_type, .key = "df") %>%
  mutate(
    result = map2(
      df, cell_type,
      ~ safe_enrichr_bg(
        genes = unique(.x$gene),
        dbs = dbs,
        background_df = de_results_with_covariates,
        celltype = .y
      ) %>%
        dplyr::select(-any_of("cell_type"))
    )
  ) %>%
  dplyr::select(-df) %>%
  unnest(result)

write.csv(enrichr_results, "SupTable3_Pathway_Enrichment_All_CellTypes.csv", row.names = FALSE)

# Quick summary
enrichr_results %>%
  count(cell_type, db, name = "n_terms") %>%
  arrange(cell_type, db) %>%
  print(n = 50)


## Pathway Enrichment
trajectory_patterns <- readRDS(paste0(PDM_FINAL, "/GeneExpression/Pseudobulks_DE/trajectory_patterns.rds"))
trajectory_de_results <- readRDS(paste0(PDM_FINAL, "/GeneExpression/Pseudobulks_DE/trajectory_de_results.rds"))
merged_df <- inner_join(
trajectory_de_results,
trajectory_patterns,
by = c("gene", "cell_type")
)



# Helper: safe Enrichr with per-celltype background
safe_enrichr_bg <- function(genes, dbs, celltype, background_df = NULL) {
  genes <- unique(genes)
  if (length(genes) == 0L) return(tibble())
  
  # Background = all genes for this cell type (from merged_df)
  bg <- character(0)
  if (!is.null(background_df)) {
    bg <- tryCatch(
      unique(background_df$gene[background_df$cell_type == celltype]),
      error = function(e) character(0)
    )
    bg <- bg[!is.na(bg)]
  }
  
  out <- tryCatch({
    suppressWarnings(suppressMessages({
      if (length(bg) > 0L) enrichr(genes, dbs, background = bg) else enrichr(genes, dbs)
    }))
  }, error = function(e) NULL)
  
  if (is.null(out) || length(out) == 0L) return(tibble())
  
  # Bind per-DB, DO NOT return key columns (to avoid duplicate-name clash)
  map_dfr(names(out), function(db_name) {
    df <- out[[db_name]]
    if (is.null(df) || nrow(df) == 0L) return(tibble())
    df %>%
      mutate(
        db = db_name,
        n_genes = length(genes),
        n_background = length(bg)
      )
  })
}

keys <- c("cell_type", "pattern", "direction")

grouped <- merged_df %>%
  filter(!is.na(gene), !is.na(cell_type), !is.na(pattern), !is.na(direction)) %>%
  group_by(across(all_of(keys))) %>%
  dplyr::summarise(genes = list(unique(gene)), .groups = "drop") %>%
  dplyr::mutate(n_genes = lengths(genes)) %>%
  filter(n_genes >= min_genes)

# Run enrichment per group; strip any key cols from inner result BEFORE unnest
enrichr_results <- grouped %>%
  mutate(result = pmap(
    list(genes, cell_type, pattern, direction),
    function(genes_i, celltype_i, pattern_i, direction_i) {
      safe_enrichr_bg(
        genes = genes_i,
        dbs = dbs,
        celltype = celltype_i,
        background_df = de_results_with_covariates[, c("gene","cell_type")]
      ) %>%
        # Safety: drop any accidental key columns that Enrichr might return/retain
        dplyr::select(-any_of(keys))
    }
  )) %>%
  dplyr::select(all_of(keys), result) %>%
  unnest(result) %>%
  relocate(all_of(keys))


write.csv(enrichr_results, "Pathway_Enrichment_By_CellType_Pattern_Direction.csv", row.names = FALSE)
er <- enrichr_results[enrichr_results$P.value < 0.05,]
write.csv(er, "SupTable5_Pathway_Enrichment_By_CellType_Pattern_Direction.csv", row.names = FALSE)


enrichr_results %>%
  count(cell_type, pattern, direction, db, name = "n_terms") %>%
  arrange(cell_type, pattern, direction, db) %>%
  print(n = 50)



