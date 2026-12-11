# Script for permutation based analysis of burden of effect variants per gene and cell type
# Updated Jan 2026


## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(Matrix)     # for sparse matrices
  library(parallel)   # optional parallel
})

## =========================
##  Config
## =========================
IN_DIR    <- "rare_variant_burden_enrichment_outputs"
OUT_DIR   <- file.path(IN_DIR, "permutation_enrichment_fast")
N_PERM    <- 500000          # increase for stability
SEED      <- 42
DO_PER_CT <- TRUE
DO_GLOBAL <- TRUE

# Performance knobs
USE_PARALLEL <- FALSE       # set TRUE to use mclapply (Unix/Mac)
N_CORES      <- max(1, detectCores() - 1)
PROG_STEP    <- 100         # update progress bar every this many perms

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)

## =========================
##  Load previous collapsed outputs
## =========================
all_collapsed_path    <- file.path(IN_DIR, "ALL_celltypes_all_rare_variant_collapsed.tsv")
effect_collapsed_path <- file.path(IN_DIR, "ALL_celltypes_effect_rare_variant_collapsed.tsv")

if (!file.exists(all_collapsed_path)) stop("Missing: ", all_collapsed_path)
if (!file.exists(effect_collapsed_path)) stop("Missing: ", effect_collapsed_path)

all_collapsed    <- fread(all_collapsed_path)    # expects columns: cell_type, variant_id, genes,...
effect_collapsed <- fread(effect_collapsed_path)

# explode "genes" (comma) to long rows (variant x gene)
explode_variant_genes <- function(dt) {
  if (!nrow(dt)) return(data.table())
  out <- dt %>%
    mutate(target_gene = strsplit(genes, ",")) %>%
    tidyr::unnest(target_gene) %>%
    mutate(target_gene = trimws(target_gene)) %>%
    dplyr::select(cell_type, variant_id, target_gene)
  as.data.table(out)
}

all_long    <- explode_variant_genes(all_collapsed)
effect_long <- explode_variant_genes(effect_collapsed)

## =========================
##  Core permutation worker (sparse + progress bar)
## =========================
permute_ct_sparse <- function(ct, all_long, effect_long, n_perm, prog_step = 100) {
  # Build universe for this CT
  map_ct <- all_long[cell_type == ct, .(variant_id, target_gene)]
  if (!nrow(map_ct)) return(NULL)
  
  # Factorize variants and genes
  v_levels <- sort(unique(map_ct$variant_id))
  g_levels <- sort(unique(map_ct$target_gene))
  v_index  <- match(map_ct$variant_id, v_levels)
  g_index  <- match(map_ct$target_gene, g_levels)
  
  # Build sparse gene x variant incidence matrix G (1 if variant maps to gene)
  G <- sparseMatrix(i = g_index, j = v_index, x = 1L,
                    dims = c(length(g_levels), length(v_levels)),
                    dimnames = list(g_levels, v_levels))
  
  # Observed counts
  eff_ids <- unique(effect_long[cell_type == ct, variant_id])
  K       <- length(eff_ids)               # number of effect variants (preserve)
  nV      <- length(v_levels)              # number of rare variants (universe)
  
  # Gene denominators (n_rare per gene)
  n_rare_vec <- Matrix::rowSums(G > 0)
  
  # Observed effect counts per gene: G %*% indicator of eff variants
  if (K > 0) {
    eff_idx    <- match(eff_ids, v_levels, nomatch = 0L)
    eff_idx    <- eff_idx[eff_idx > 0L]
    obs_vec    <- as.numeric(G[, eff_idx, drop = FALSE] %*% rep(1L, length(eff_idx)))
  } else {
    obs_vec <- integer(nrow(G))
  }
  
  # If no effect variants observed, return trivial p=1
  if (K == 0) {
    return(data.table(
      cell_type  = ct,
      target_gene = g_levels,
      n_rare     = as.integer(n_rare_vec),
      n_effect   = 0L,
      mean_perm  = 0,
      sd_perm    = 0,
      z          = NA_real_,
      p_emp      = 1
    ))
  }
  
  # Initialize running stats
  ge_counts <- integer(nrow(G))    # how many perms had >= obs
  mu        <- numeric(nrow(G))    # running mean
  M2        <- numeric(nrow(G))    # running sum of squares for variance
  
  # Progress bar
  pb <- txtProgressBar(min = 0, max = n_perm, style = 3)
  on.exit(close(pb), add = TRUE)
  
  # Option A: serial loop (fast enough w/ sparse G); Option B: parallel in chunks
  if (!USE_PARALLEL) {
    for (t in seq_len(n_perm)) {
      idx <- sample.int(nV, size = K, replace = FALSE)
      # counts per gene this perm:
      cvec <- as.numeric(Matrix::rowSums(G[, idx, drop = FALSE]))
      # update running mean/var (Welford)
      delta   <- cvec - mu
      mu      <- mu + delta / t
      M2      <- M2 + delta * (cvec - mu)
      # update empirical tail count
      ge_counts <- ge_counts + as.integer(cvec >= obs_vec)
      
      if (t %% prog_step == 0L) setTxtProgressBar(pb, t)
    }
  } else {
    # Split into chunks and parallelize; combine running stats
    chunks <- split(seq_len(n_perm), ceiling(seq_along(seq_len(n_perm)) / prog_step))
    chunk_results <- mclapply(chunks, function(tt) {
      ge_loc <- integer(nrow(G))
      mu_loc <- numeric(nrow(G))
      M2_loc <- numeric(nrow(G))
      k <- 0L
      for (t in tt) {
        idx  <- sample.int(nV, size = K, replace = FALSE)
        cvec <- as.numeric(Matrix::rowSums(G[, idx, drop = FALSE]))
        k    <- k + 1L
        d    <- cvec - mu_loc
        mu_loc <- mu_loc + d / k
        M2_loc <- M2_loc + d * (cvec - mu_loc)
        ge_loc <- ge_loc + as.integer(cvec >= obs_vec)
      }
      list(ge = ge_loc, mu = mu_loc, M2 = M2_loc, n = k)
    }, mc.cores = N_CORES)
    
    # Combine chunks
    total_n <- 0L
    for (res in chunk_results) {
      # Combine Welford across chunks
      n2 <- res$n
      if (n2 == 0L) next
      mu2 <- res$mu; M22 <- res$M2
      # merge (Chan's parallel variance algorithm)
      n1 <- total_n
      if (n1 == 0L) {
        mu <- mu2; M2 <- M22; total_n <- n2
      } else {
        delta <- mu2 - mu
        total_n_new <- n1 + n2
        mu_new <- mu + delta * (n2 / total_n_new)
        M2_new <- M2 + M22 + delta * delta * (n1 * n2 / total_n_new)
        mu <- mu_new; M2 <- M2_new; total_n <- total_n_new
      }
      ge_counts <- ge_counts + res$ge
      setTxtProgressBar(pb, min(total_n, n_perm))
    }
  }
  
  # Final stats
  mean_perm <- mu
  sd_perm   <- sqrt(pmax(0, M2 / pmax(1, (N_PERM - 1))))
  p_emp     <- (ge_counts + 1) / (N_PERM + 1)   # one-sided enrichment tail
  z         <- (obs_vec - mean_perm) / ifelse(sd_perm > 0, sd_perm, NA_real_)
  
  data.table(
    cell_type   = ct,
    target_gene = g_levels,
    n_rare      = as.integer(n_rare_vec),
    n_effect    = as.integer(obs_vec),
    mean_perm   = as.numeric(mean_perm),
    sd_perm     = as.numeric(sd_perm),
    z           = as.numeric(z),
    p_emp       = as.numeric(p_emp)
  )
}

## =========================
##  Run per-CT permutations (progress bars included)
## =========================
if (DO_PER_CT) {
  cts <- sort(unique(all_long$cell_type))
  res_list <- vector("list", length(cts))
  names(res_list) <- cts
  for (j in seq_along(cts)) {
    ct <- cts[j]
    message(sprintf("Permuting cell type: %s (%d/%d)", ct, j, length(cts)))
    res_list[[j]] <- permute_ct_sparse(ct, all_long, effect_long, N_PERM, PROG_STEP)
  }
  perm_ct <- rbindlist(res_list, use.names = TRUE, fill = TRUE)
  # FDR within CT
  perm_ct <- perm_ct[, .(cell_type, target_gene, n_rare, n_effect, mean_perm, sd_perm, z, p_emp)][
    , fdr_emp := p.adjust(p_emp, method = "fdr"), by = cell_type][]
  out_ct <- file.path(OUT_DIR, sprintf("permutation_enrichment_per_celltype_fast_%dperms.tsv", N_PERM))
  fwrite(perm_ct, out_ct, sep = "\t", quote = FALSE, na = "NA")
  message("Saved: ", out_ct)
}

## =========================
##  Global permutations (union across CTs; progress bar included)
## =========================
if (DO_GLOBAL) {
  message("Permuting GLOBAL (union of mappings across CTs)")
  # Collapse to variant->gene ignoring CT (union of mappings)
  all_global <- unique(all_long[, .(variant_id, target_gene)])
  effect_global_ids <- unique(effect_long$variant_id)
  
  if (!nrow(all_global)) stop("No global mappings found.")
  v_levels <- sort(unique(all_global$variant_id))
  g_levels <- sort(unique(all_global$target_gene))
  v_index  <- match(all_global$variant_id, v_levels)
  g_index  <- match(all_global$target_gene, g_levels)
  
  G <- sparseMatrix(i = g_index, j = v_index, x = 1L,
                    dims = c(length(g_levels), length(v_levels)),
                    dimnames = list(g_levels, v_levels))
  
  nV <- length(v_levels)
  eff_idx <- match(effect_global_ids, v_levels, nomatch = 0L)
  eff_idx <- eff_idx[eff_idx > 0L]
  K <- length(eff_idx)
  
  n_rare_vec <- Matrix::rowSums(G > 0)
  if (K > 0) {
    obs_vec <- as.numeric(G[, eff_idx, drop = FALSE] %*% rep(1L, length(eff_idx)))
  } else {
    obs_vec <- integer(nrow(G))
  }
  
  ge_counts <- integer(nrow(G))
  mu <- numeric(nrow(G)); M2 <- numeric(nrow(G))
  pb <- txtProgressBar(min = 0, max = N_PERM, style = 3)
  on.exit(close(pb), add = TRUE)
  
  for (t in seq_len(N_PERM)) {
    idx  <- sample.int(nV, size = K, replace = FALSE)
    cvec <- as.numeric(Matrix::rowSums(G[, idx, drop = FALSE]))
    delta <- cvec - mu
    mu    <- mu + delta / t
    M2    <- M2 + delta * (cvec - mu)
    ge_counts <- ge_counts + as.integer(cvec >= obs_vec)
    if (t %% PROG_STEP == 0L) setTxtProgressBar(pb, t)
  }
  
  mean_perm <- mu
  sd_perm   <- sqrt(pmax(0, M2 / pmax(1, (N_PERM - 1))))
  p_emp     <- (ge_counts + 1) / (N_PERM + 1)
  z         <- (obs_vec - mean_perm) / ifelse(sd_perm > 0, sd_perm, NA_real_)
  
  out_g <- data.table(
    target_gene = g_levels,
    n_rare      = as.integer(n_rare_vec),
    n_effect    = as.integer(obs_vec),
    mean_perm   = as.numeric(mean_perm),
    sd_perm     = as.numeric(sd_perm),
    z           = as.numeric(z),
    p_emp       = as.numeric(p_emp)
  )
  out_g[, fdr_emp := p.adjust(p_emp, method = "fdr")]
  out_global <- file.path(OUT_DIR, sprintf("permutation_enrichment_global_fast_%dperms.tsv", N_PERM))
  fwrite(out_g, out_global, sep = "\t", quote = FALSE, na = "NA")
  message("Saved: ", out_global)
}

message("Done.")


library(dplyr)
library(tidyr)
library(forcats)
library(ggplot2)
library(scales)
library(tibble)
library(data.table)



safe_mlog10 <- function(x) -log10(pmax(x, .Machine$double.xmin))

# ---------------------------
# 1) Start from perm_ct ONLY
# ---------------------------
# perm_ct must have: cell_type, target_gene, n_rare, n_effect, p_emp

# (a) Filter to genes with at least one effect variant and compute FDR per CT
perm_ct_filt <- as.data.table(perm_ct)[n_effect > 0]
perm_ct_filt[, fdr_emp := p.adjust(p_emp, method = "fdr"), by = cell_type]

# (b) Genes significant in ≥1 CT using the filtered-FDR definition
sig_genes <- perm_ct_filt[, .(min_fdr = min(fdr_emp, na.rm = TRUE)), by = target_gene][
  is.finite(min_fdr) & min_fdr < 0.10, target_gene]

# Early exit guard (optional)
if (length(sig_genes) == 0L) {
  stop("No genes pass FDR < 0.10 (after filtering n_effect>0).")
}

# (c) Canonical alphabetical CT order
ct_levels <- sort(unique(as.character(perm_ct$cell_type)))

# -------------------------------------------
# 2) Build CT×gene grid from FULL perm_ct
#    (for proportions across all CTs)
# -------------------------------------------
grid_df <- tidyr::expand_grid(
  cell_type   = ct_levels,
  target_gene = sort(unique(sig_genes))
) %>%
  left_join(
    as.data.frame(perm_ct)[, c("cell_type","target_gene","n_rare","n_effect")],
    by = c("cell_type","target_gene")
  ) %>%
  mutate(
    n_rare   = coalesce(n_rare, 0L),
    n_effect = coalesce(n_effect, 0L),
    prop     = ifelse(n_rare > 0, n_effect / n_rare, NA_real_)
  )

# -------------------------------------------
# 3) Asterisk layer from filtered-FDR table
# -------------------------------------------
aster_df <- as.data.frame(perm_ct_filt) %>%
  filter(target_gene %in% sig_genes, fdr_emp < 0.10) %>%
  dplyr::select(cell_type, target_gene, fdr_emp)

# --------------------------------------------------------
# 4) Reverse-diagonal gene ordering (cluster-free heuristic)
#    - keep CTs alphabetical
#    - order genes by weighted centroid of significant CTs
# --------------------------------------------------------
aster_w <- aster_df %>%
  mutate(
    cell_type = as.character(cell_type),
    ct_index  = match(cell_type, ct_levels),
    w         = safe_mlog10(fdr_emp)
  )

gene_diag_order <- aster_w %>%
  group_by(target_gene) %>%
  summarise(
    centroid = weighted.mean(ct_index, w, na.rm = TRUE),  # where sig sits along x
    best_w   = max(w, na.rm = TRUE),                      # tie-breaker: stronger sig
    n_ct     = dplyr::n(),                                # tie-breaker: more CTs
    .groups  = "drop"
  ) %>%
  arrange(desc(centroid), desc(best_w), desc(n_ct), target_gene) %>%  # reversed diagonal
  pull(target_gene)

# Apply orders
grid_df  <- grid_df  %>%
  filter(target_gene %in% gene_diag_order) %>%
  mutate(
    cell_type   = factor(as.character(cell_type), levels = ct_levels),
    target_gene = factor(target_gene, levels = gene_diag_order)
  )

aster_df <- aster_df %>%
  filter(target_gene %in% gene_diag_order) %>%
  mutate(
    cell_type   = factor(as.character(cell_type), levels = ct_levels),
    target_gene = factor(target_gene, levels = gene_diag_order)
  )

# -------------------
# 5) Plot
# -------------------
p <- ggplot(grid_df, aes(x = cell_type, y = target_gene)) +
  geom_tile(aes(fill = prop)) +
  geom_text(
    data = aster_df,
    aes(x = cell_type, y = target_gene),
    label = "*", size = 4, color = "black"
  ) +
  scale_fill_gradientn(
    colors = c("#FFFFCC", "#C2E699", "#78C3A1", "#2B8CBE", "#08306B"),
    name   = "Effect / Rare",
    labels = percent_format(accuracy = 1),
    na.value = "grey90"
  ) +
  scale_x_discrete(limits = ct_levels, drop = FALSE) +
  labs(
    x = NULL, y = NULL,
    title = "Proportion of effect among rare variants\n(* = FDR < 0.10)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  )
pdf(paste0(PDM_FIG_DIR, "/Figure4/RareEffect_HeatmapProp_PermEnriched.pdf"))
p
dev.off()

