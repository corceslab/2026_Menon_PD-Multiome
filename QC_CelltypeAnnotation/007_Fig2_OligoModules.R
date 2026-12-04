# Script for oligodendrocyte modules
# Updated Jan 2026
## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

library(hdWGCNA)
library(enrichR)

source(file.path(PDM_REPO, "FigurePlotting", "001_Colors_Mapping.R"))
source(file.path(PDM_REPO, "FigurePlotting", "002_plotting_helper_corces.R"))


DMEs_pseudobulkOligo <- readRDS(paste0(PDM_ROOT, "/hdWGCNA/hdWGCNA_objects/Pseudobulks/DMEs_pseudobulkOligo.rds"))
Oligopseudobulk_hdWGCNA_object <- readRDS(paste0(PDM_ROOT, "/hdWGCNA/hdWGCNA_objects/Pseudobulks/Oligopseudobulk_hdWGCNA_object.rds"))

proj <- Oligopseudobulk_hdWGCNA_object

dbs <- c('GO_Biological_Process_2025','GO_Cellular_Component_2025','GO_Molecular_Function_2025', "WikiPathways_2024_Human",
         "Reactome_Pathways_2024")
# perform enrichment tests
proj <- RunEnrichr(
  proj,
  dbs=dbs,
  max_genes = Inf # use max_genes = Inf to choose all genes
)
# retrieve the output table
enrich_df <- GetEnrichrTable(proj)
# look at the results
head(enrich_df)

enrich_df <- enrich_df[enrich_df$Adjusted.P.value < 0.1,]



library(dplyr)
library(stringr)
library(ggplot2)

plot_top2_enrichment_across_dbs <- function(enrich_df,
                                            module_stats_df,
                                            select_by = c("combined","padj"),
                                            y_layout = c("blocked_diagonal","module_blocks","diagonal"),
                                            wrap_width = 48,
                                            keep_go_id = TRUE,
                                            size_range = c(2, 10),
                                            cap_color_at = 50,
                                            diag_direction = c("descending","ascending")) {
  select_by      <- match.arg(select_by)
  y_layout       <- match.arg(y_layout)
  diag_direction <- match.arg(diag_direction)
  
  stopifnot(all(c("Term","Combined.Score","module") %in% names(enrich_df)))
  if (select_by == "padj") stopifnot("Adjusted.P.value" %in% names(enrich_df))
  stopifnot(all(c("module","p_val_adj") %in% names(module_stats_df)))
  
  # Module-level PD vs ND padj (for color)
  mod_stats <- module_stats_df %>%
    mutate(module_padj_mlog10 = -log10(pmax(p_val_adj, .Machine$double.xmin)),
           module_padj_mlog10 = if (!is.null(cap_color_at)) pmin(module_padj_mlog10, cap_color_at) else module_padj_mlog10) %>%
    dplyr::select(module, p_val_adj, module_padj_mlog10)
  
  # Collapse duplicate Term within a module across DBs (keep best row)
  collapsed <- enrich_df %>%
    { if (select_by == "combined")
      arrange(., module, Term, desc(Combined.Score), Adjusted.P.value)
      else
        arrange(., module, Term, Adjusted.P.value, desc(Combined.Score)) } %>%
    group_by(module, Term) %>% slice(1) %>% ungroup()
  
  # Order modules (x-axis) by best metric
  mod_levels <- collapsed %>%
    group_by(module) %>%
    summarize(best_metric = if (select_by == "combined") max(Combined.Score, na.rm = TRUE)
              else min(Adjusted.P.value, na.rm = TRUE),
              .groups = "drop") %>%
    arrange(if (select_by == "combined") desc(best_metric) else best_metric) %>%
    pull(module)
  
  # Pick top-2 per module
  top2 <- collapsed %>%
    group_by(module) %>%
    { if (select_by == "combined")
      arrange(., desc(Combined.Score), Adjusted.P.value, .by_group = TRUE)
      else
        arrange(., Adjusted.P.value, desc(Combined.Score), .by_group = TRUE) } %>%
    slice_head(n = 2) %>%
    ungroup() %>%
    mutate(
      module     = factor(module, levels = mod_levels),
      Term_clean = if (keep_go_id) Term else str_remove(Term, " \\(GO:\\d+\\)$"),
      Term_wrap  = str_wrap(Term_clean, width = wrap_width)
    ) %>%
    left_join(mod_stats, by = "module") %>%
    mutate(module = factor(module, levels = mod_levels)) %>%
    group_by(module) %>% mutate(within_rank = row_number()) %>% ungroup() %>%
    mutate(module_ix = as.integer(factor(module, levels = mod_levels)))
  
  n_mod <- length(mod_levels)
  
  # ---------- Y layout ----------
  if (y_layout == "blocked_diagonal") {
    # Keep pairs adjacent, but stack module blocks top->bottom in the SAME order as x
    # so rank-1 terms trace a descending diagonal left->right.
    # y is numeric with two rows per module: r1 above r2.
    if (diag_direction == "descending") {
      y_val <- 2*(n_mod - top2$module_ix) + (3 - top2$within_rank)  # top-left -> bottom-right
    } else {
      y_val <- 2*(top2$module_ix - 1) + top2$within_rank            # bottom-left -> top-right
    }
    top2$y_num <- y_val
    
    lab_df <- top2 %>%
      distinct(y_num, Term_wrap) %>%
      arrange(y_num)
    y_breaks <- lab_df$y_num
    y_labels <- lab_df$Term_wrap
    
    y_scale <- scale_y_continuous(breaks = y_breaks, labels = y_labels)
    
  } else if (y_layout == "module_blocks") {
    # Same as before: blocks by module (top = leftmost module), using discrete keys
    y_key <- sprintf("M%02dR%02d", top2$module_ix, top2$within_rank)
    levs  <- rev(unique(y_key[order(top2$module_ix, top2$within_rank)]))
    top2$Term_plot <- factor(y_key, levels = levs)
    y_scale <- scale_y_discrete(limits = levs,
                                labels = top2 %>% distinct(Term_plot, Term_wrap) %>%
                                  mutate(Term_plot = factor(Term_plot, levels = levs)) %>%
                                  arrange(Term_plot) %>% pull(Term_wrap))
  } else { # pure diagonal (splits pairs)
    y_ix  <- (top2$within_rank - 1L)*n_mod + top2$module_ix
    y_key <- sprintf("Y%04d", y_ix)
    levs  <- rev(sort(unique(y_key)))
    top2$Term_plot <- factor(y_key, levels = levs)
    y_scale <- scale_y_discrete(limits = levs,
                                labels = top2 %>% distinct(Term_plot, Term_wrap) %>%
                                  mutate(Term_plot = factor(Term_plot, levels = levs)) %>%
                                  arrange(Term_plot) %>% pull(Term_wrap))
  }
  
  # ---------- Plot ----------
  ggplot(top2, aes(x = module, y = if (y_layout == "blocked_diagonal") y_num else Term_plot)) +
    geom_point(aes(size = Combined.Score, color = module_padj_mlog10), alpha = 0.9) +
    y_scale +
    scale_size_continuous(name = "Combined score", range = size_range) +
    scale_color_viridis_c(name = expression(-log[10]*"(adj P)  PD vs ND  (module-level)")) +
    labs(x = "Module", y = NULL,
         title = "Top 2 enriched pathways per module (pooled across databases)",
         subtitle = paste(
           "Selection =", if (select_by == "combined") "highest Combined.Score" else "lowest enrichment padj",
           "; Y layout =", y_layout,
           if (y_layout != "blocked_diagonal") paste0(" (", diag_direction, ")") else ""
         )) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1))
}


 p <- plot_top2_enrichment_across_dbs(enrich_df, DMEs_pseudobulkOligo,
                                      select_by = "combined",
                                      y_layout = "blocked_diagonal",   # <-- new
                                      diag_direction = "descending")
 print(p)
 
 
pdf("../Figure_Plotting/Figure2/Oligo_Modules_Pathways.pdf")
p + scale_color_gradientn(colors = rev(std_palettes$horizon), name = "-log10(FDR)") + 
  ggtitle("Top 2 enriched pathways per module, color scaled by PD vs nd differential expression for that mdoule") + 
  themeCorcesPubs()
dev.off()


library(dplyr)

regions <- c("CBL", "SN", "PUT", "MTG", "CING")

oligo_gene_lists <- lapply(regions, function(region) {
  df <- readRDS(paste0(PDM_FINAL, "/GeneExpression/Pseudobulks_DE/region_pc_de/", region, "/de_results_with_covariates.rds"))
  df %>%
    filter(cell_type == "Oligo",
           p_val_adj < 0.05) %>%
    pull(gene) %>%
    unique()
})
names(oligo_gene_lists) <- regions

# all combinations of regions (pairwise)
region_pairs <- combn(regions, 2, simplify = FALSE)

pairwise_overlaps <- lapply(region_pairs, function(pair) {
  overlap <- intersect(oligo_gene_lists[[pair[1]]], oligo_gene_lists[[pair[2]]])
  data.frame(region1 = pair[1], region2 = pair[2], genes = I(list(overlap)))
})

pairwise_overlaps <- do.call(rbind, pairwise_overlaps)


# ---------------------------
# Packages
# ---------------------------
library(dplyr)
library(purrr)
library(tidyr)
library(tibble)
library(stringr)
library(ggplot2)
library(tidytext)     # reorder_within / scale_y_reordered
library(org.Hs.eg.db)
library(AnnotationDbi)

# Enrichr (API client)
# install.packages("enrichR")  # if not installed
library(enrichR)

# ---------------------------
# Parameters
# ---------------------------
min_overlap_n  <- 20
q_cutoff_plot  <- 0.1
cap_log10      <- 10
out_pdf        <- "pairwise_intersections_enrichr_dotheatmap.pdf"

# Your requested Enrichr databases
dbs <- c(
  "GO_Biological_Process_2025",
  "GO_Cellular_Component_2025",
  "GO_Molecular_Function_2025",
  "WikiPathways_2024_Human",
  "Reactome_Pathways_2024"
)

# Optional: check that these DBs exist on the server (warn if any missing)
avail <- tryCatch(enrichR::listEnrichrDbs(), error = function(e) NULL)
if (!is.null(avail)) {
  missing <- setdiff(dbs, avail$libraryName)
  if (length(missing) > 0) {
    warning("These Enrichr libraries were not found on the server: ",
            paste(missing, collapse = ", "),
            "\nConsider calling listEnrichrDbs() to see valid names, or adjust the year suffixes.")
  }
}

# ---------------------------
# Robust mapper → HGNC SYMBOL
# (Enrichr expects human gene symbols)
# ---------------------------
map_to_symbol <- function(genes) {
  if (length(genes) == 0) return(character())
  genes <- unique(genes)
  genes_stripped <- sub("\\.\\d+$", "", genes)  # strip Ensembl version suffixes
  
  # Try multiple keytypes to recover SYMBOL
  lookup <- function(keys, kt) {
    suppressWarnings(
      tryCatch(
        AnnotationDbi::select(org.Hs.eg.db, keys = keys, keytype = kt, columns = c("SYMBOL")),
        error = function(e) NULL
      )
    )
  }
  
  res_list <- list()
  # Already symbols
  res_list[["SYMBOL"]]   <- lookup(genes, "SYMBOL")
  # Entrez IDs
  res_list[["ENTREZID"]] <- lookup(genes, "ENTREZID")
  # Aliases
  res_list[["ALIAS"]]    <- lookup(genes, "ALIAS")
  # Ensembl (with and without version)
  res_list[["ENSEMBL1"]] <- lookup(genes, "ENSEMBL")
  res_list[["ENSEMBL2"]] <- lookup(genes_stripped, "ENSEMBL")
  
  comb <- bind_rows(res_list) %>%
    filter(!is.na(SYMBOL) & SYMBOL != "") %>%
    distinct(SYMBOL)
  
  unique(comb$SYMBOL)
}

# ---------------------------
# Enrichr for a single pair across your DBs
# Returns tidy tibble with one row per (term, db)
# ---------------------------
enrichr_for_pair <- function(pair_label, genes_symbol) {
  if (length(genes_symbol) <= min_overlap_n) return(tibble())
  
  res_list <- tryCatch({
    enrichR::enrichr(genes_symbol, dbs)
  }, error = function(e) {
    message("Enrichr error for ", pair_label, ": ", e$message)
    return(NULL)
  })
  if (is.null(res_list) || length(res_list) == 0) return(tibble())
  
  # Each element is a data.frame for one DB
  bind_rows(lapply(names(res_list), function(db) {
    df <- as_tibble(res_list[[db]])
    if (nrow(df) == 0) return(tibble())
    # Enrichr columns: Term, Overlap "k/K", Adjusted.P.value, P.value, Combined.Score, Genes, etc.
    # Parse Overlap -> Count
    count_num <- suppressWarnings(as.numeric(sub("/.*", "", df$Overlap)))
    df %>%
      mutate(
        Database      = db,
        pair          = pair_label,
        Count         = count_num,
        neglog10FDR   = -log10(pmax(Adjusted.P.value, .Machine$double.xmin))
      ) %>%
      transmute(
        pair, Database,
        ID = Term,                       # use Term as ID label here (Enrichr doesn’t give a stable ID)
        Description = Term,
        q = Adjusted.P.value,
        Count,
        neglog10FDR
      )
  }))
}

# ---------------------------
# Build pair labels and run Enrichr per pair
# Assumes pairwise_overlaps has: region1, region2, genes (list-column)
# ---------------------------
stopifnot(all(c("region1","region2","genes") %in% colnames(pairwise_overlaps)))
pair_labels <- paste(pairwise_overlaps$region1, pairwise_overlaps$region2, sep = "_")

# Map each genes list → SYMBOL, then Enrichr
pair_results <- map2_dfr(
  pair_labels,
  pairwise_overlaps$genes,
  function(lbl, g) {
    syms <- map_to_symbol(g)
    enrichr_for_pair(lbl, syms)
  }
)

if (nrow(pair_results) == 0) {
  stop("No Enrichr results returned. Check DB names, mapping to SYMBOL, or lower min_overlap_n.")
}

# ---------------------------
# Keep only pathways significant in ≥1 pair
# ---------------------------
sig_any <- pair_results %>%
  group_by(Database, Description) %>%
  summarize(min_q = min(q, na.rm = TRUE), .groups = "drop") %>%
  filter(is.finite(min_q) & min_q < q_cutoff_plot)

df_plot <- pair_results %>%
  inner_join(sig_any %>% dplyr::select(Database, Description),
             by = c("Database","Description")) %>%
  mutate(
    neglog10FDR = pmin(neglog10FDR, cap_log10),
    pathway_label = Description,
    pair = factor(pair, levels = sort(unique(pair)))
  ) %>%
  group_by(Database, pathway_label) %>%
  mutate(max_neglog10 = max(neglog10FDR, na.rm = TRUE)) %>%
  ungroup()

# ---------------------------
# Plot: x = pair, y = pathway, facets = DBs
# ---------------------------
p <- ggplot(df_plot,
            aes(x = pair, y = reorder_within(pathway_label, max_neglog10, Database))) +
  geom_point(aes(size = Count, color = neglog10FDR), alpha = 0.9) +
  scale_y_reordered() +
  scale_size_continuous(name = "Overlap genes") +
  scale_color_viridis_c(name = expression(-log[10]*"(FDR)"), limits = c(0, cap_log10)) +
  facet_grid(Database ~ ., scales = "free_y", space = "free_y") +
  labs(
    x = "Intersection (Region Pair)",
    y = "Pathway",
    title = "Pairwise Intersection Enrichment (Oligodendrocytes, Enrichr)",
    subtitle = paste0("Pathways with FDR < ", q_cutoff_plot, " in ≥1 pair; color capped at ", cap_log10)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text.y = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

print(p)


q_cutoff_plot <- 0.1
cap_log10     <- 10
top_k_per_pair <- 2
out_pdf <- "pairwise_enrichr_top2perpair_grey_ns.pdf"

library(dplyr)
library(tidyr)
library(ggplot2)
library(tidytext)  # reorder_within / scale_y_reordered

# 1) Select the top K significant pathways per (pair, Database)
selected_terms <- pair_results %>%
  filter(is.finite(q)) %>%
  dplyr::group_by(pair) %>%
  dplyr::arrange(q, .by_group = TRUE) %>%
  filter(q < q_cutoff_plot) %>%
  slice_head(n = top_k_per_pair) %>%
  ungroup() %>%
  dplyr::distinct(Database, Description)

# If nothing selected, bail early
if (nrow(selected_terms) == 0) {
  stop("No significant pathways found at the chosen threshold; try increasing top_k_per_pair or q_cutoff_plot.")
}

# 2) Keep only those selected pathways across ALL pairs (so we can grey non-sig)
df_disp <- pair_results %>%
  inner_join(selected_terms, by = c("Database","Description")) %>%
  mutate(
    neglog10FDR = pmin(-log10(pmax(q, .Machine$double.xmin)), cap_log10),
    sig_flag = q < q_cutoff_plot,
    pathway_label = Description,
    pair = factor(pair, levels = sort(unique(pair)))
  )

# Order Y within each database by max significance across pairs
df_disp <- df_disp %>%
  group_by(Database, pathway_label) %>%
  mutate(max_neglog10 = max(ifelse(sig_flag, neglog10FDR, 0), na.rm = TRUE)) %>%
  ungroup()

# Remove database facet strips, tighten spacing
p <- ggplot() +
  # grey background layer (all selected pathways, greyed out)
  geom_point(
    data = df_disp,
    aes(x = pair,
        y = reorder_within(pathway_label, max_neglog10, Database),
        size = Count),
    alpha = 0.35, color = "grey70"
  ) +
  # colored overlay for significant hits
  geom_point(
    data = df_disp %>% filter(sig_flag),
    aes(x = pair,
        y = reorder_within(pathway_label, max_neglog10, Database),
        size = Count,
        color = neglog10FDR),
    alpha = 0.95
  ) +  themeCorcesPubs() +
  scale_y_reordered() +
  scale_size_continuous(name = "Overlap genes") +
  scale_color_viridis_c(name = expression(-log[10]*"(FDR)"), limits = c(0, cap_log10)) +
  labs(
    x = "Intersection (Region Pair)",
    y = NULL,  # drop axis title
    title = "Pairwise intersections: top 2 sig pathways per pair by combined score",
    subtitle = "FDR < 0.05 in color, non-sig greyed · size = overlap genes"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, size = 9),
    axis.text.y = element_text(size = 8),
    strip.text.y = element_blank(),       # <— remove facet strip labels
    panel.spacing.y = unit(0, "lines"), # <— tighter vertical spacing
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9)
  )

p <- p + scale_color_gradientn(colors = rev(std_palettes$horizon), name = "-log10(FDR)") + themeCorcesPubs()
ggsave("../Figure_Plotting/Figure2/Oligo_PairwiseIntersection_enrichr_top2perpair.pdf", p,
       width = 9, height = 6, limitsize = FALSE)






