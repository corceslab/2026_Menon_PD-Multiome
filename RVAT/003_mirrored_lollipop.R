# Function to plot lollipop plots from RVAT results 
# Updated Jan 2026 

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

plot_gene_lollipop_from_files <- function(
    variants_path,
    mapping_path,
    gene = "LRFN2",
    score_col = "probs_jsd_diff",
    pos_col   = "POS0",
    chr_col   = "CHR",
    ref_col   = "REF",
    alt_col   = "ALT",
    mapping_zero_based = TRUE,
    show_peaks = TRUE,
    peak_min_abc = 0,
    show_exons = TRUE,
    exons_df = NULL,
    fetch_exons = TRUE,
    genome = c("hg38","hg19"),
    force_show_exons = TRUE,
    pad_bp = 10000,
    label_abs_threshold = 0.05,
    
    # -------- frequency inputs (mirrored mode) --------
    pd_freq_path = NULL,         # PD .afreq-like file
    control_freq_path = NULL,    # Control .afreq-like file
    color_freq_path = NULL,      # OPTIONAL: merged .afreq for color weighting; if NULL we'll pool PD+Control
    freq_id_col = "ID",
    freq_af_col = "ALT_FREQS",
    freq_obs_col = "OBS_CT",
    obs_is_alleles = TRUE,        # TRUE if OBS_CT already counts alleles; otherwise multiply by ploidy
    ploidy = 2,
    use_maf = TRUE,
    min_af = 1e-12,
    freq_transform = c("ac_bins","quantile","logcap","rank"),
    ac_breaks = c(1, 2, 5, 10, Inf),
    ac_labels = NULL,
    freq_quantiles = c(0, 0.50, 0.90, 0.99, 1.0),
    freq_cap = 6,
    freq_gamma = 1.25,
    size_range = c(3, 11),
    size_low_ac_big = TRUE,      # lower AC -> bigger circles (for ac_bins)
    
    # -------- color (combined score) --------
    combined_midpoint = 0.005,
    combined_steepness = 1000,
    combined_na_color = "#BDBDBD",
    combined_palette = c("#440154","#30678D","#35B779","#FDE725"),
    combined_legend_title = "Combined score",
    maf_filter_threshold = NULL,
    
    # -------- alpha control --------
    point_stem_alpha = 0.5,
    
    # -------- bands --------
    exon_band_frac = 0.18,
    peak_band_frac = 0.10,
    exon_fill = "black",
    peak_fill = "#d0d7de",
    
    # -------- labels --------
    labels_group = "both"  # PD, Control, both, none
) {
  suppressPackageStartupMessages({
    library(readr); library(dplyr); library(ggplot2); library(ggrepel); library(scales)
    library(GenomicRanges); library(GenomeInfoDb); library(AnnotationDbi); library(GenomicFeatures); library(tidyr)
  })
  
  # ---- normalize enum args (avoid NSE masking) ----
  genome <- match.arg(genome)
  freq_transform_opt <- match.arg(freq_transform, c("ac_bins","quantile","logcap","rank"))
  labels_group <- match.arg(labels_group, c("PD","Control","both","none"))
  stopifnot(length(size_range) == 2)
  
  norm01 <- function(x) {
    x <- as.numeric(x)
    ok <- is.finite(x)
    if (!any(ok)) return(rep(NA_real_, length(x)))
    r <- range(x[ok], na.rm = TRUE)
    if (!is.finite(diff(r)) || diff(r) == 0) y <- rep(0.5, sum(ok)) else y <- (x[ok] - r[1]) / diff(r)
    out <- rep(NA_real_, length(x)); out[ok] <- pmax(0, pmin(1, y)); out
  }
  
  # robust parser for afreq (no tidy-eval pitfalls)
  parse_freq <- function(path) {
    fr <- tryCatch(readr::read_tsv(path, col_types = cols(.default = col_guess())),
                   error = function(e) readr::read_csv(path, col_types = cols(.default = col_guess())))
    if (!all(c(freq_id_col, freq_af_col, freq_obs_col) %in% names(fr))) {
      stop("freq file must contain: ", freq_id_col, ", ", freq_af_col, ", ", freq_obs_col)
    }
    parts <- strsplit(fr[[freq_id_col]], "_", fixed = TRUE)
    parts <- lapply(parts, function(x) { length(x) <- 4; x })
    mat <- do.call(rbind, parts)
    parsed <- fr
    parsed$chr <- ifelse(grepl("^chr", mat[,1]), mat[,1], paste0("chr", mat[,1]))
    parsed$pos <- as.integer(mat[,2])
    parsed$ref <- mat[,3]
    parsed$alt <- mat[,4]
    dplyr::transmute(parsed, chr, pos, ref, alt,
                     af  = as.numeric(.data[[freq_af_col]]),
                     obs = as.numeric(.data[[freq_obs_col]]))
  }
  
  mk_ac_labels <- function(edges) {
    k <- length(edges) - 1; out <- character(k)
    for (i in seq_len(k)) {
      lo <- edges[i]; hi <- edges[i+1]
      if (is.infinite(hi)) out[i] <- paste0("AC > ", round(lo))
      else if (round(hi) - round(lo) == 1) out[i] <- paste0("AC = ", round(hi))
      else if (lo == 0) out[i] <- paste0("AC 1–", round(hi))
      else out[i] <- paste0("AC ", round(lo + 1), "–", round(hi))
    }
    out
  }
  
  ac_binner <- function(af, obs, ac_breaks, ac_labels = NULL, obs_is_alleles = TRUE, ploidy = 2) {
    obs_alleles <- ifelse(is.finite(obs), if (obs_is_alleles) obs else obs * ploidy, NA_real_)
    ac <- round(pmax(af, 0) * obs_alleles)
    edges <- unique(c(0, sort(ac_breaks))); edges[!is.finite(edges)] <- Inf
    labs <- if (is.null(ac_labels)) mk_ac_labels(edges) else ac_labels
    cut(ac, breaks = edges, include.lowest = TRUE, right = TRUE, labels = labs)
  }
  
  # --- 1) Read inputs ---
  v <- tryCatch(readr::read_tsv(variants_path, col_types = cols(.default = col_guess())),
                error = function(e) readr::read_csv(variants_path, col_types = cols(.default = col_guess())))
  m <- readr::read_csv(mapping_path, col_types = cols(.default = col_guess()))
  need_v <- c(chr_col, pos_col, ref_col, alt_col, score_col)
  if (!all(need_v %in% names(v))) stop("Variants file must contain: ", paste(need_v, collapse = ", "))
  if (!all(c("chr","start","end","target_gene") %in% names(m))) stop("Mapping file must contain: chr, start, end, target_gene.")
  
  # --- 2) Peaks mapped to gene ---
  m_gene <- dplyr::filter(m, .data$target_gene == gene)
  if (nrow(m_gene) == 0) stop("No peaks mapped to '", gene, "'.")
  if ("ABC_score" %in% names(m_gene) && peak_min_abc > 0)
    m_gene <- dplyr::filter(m_gene, is.na(ABC_score) | ABC_score >= peak_min_abc)
  if (nrow(m_gene) == 0) stop("After ABC filter, no peaks remain for '", gene, "'.")
  if (mapping_zero_based) { m_gene$start1 <- m_gene$start + 1L; m_gene$end1 <- m_gene$end }
  else                   { m_gene$start1 <- m_gene$start;      m_gene$end1 <- m_gene$end }
  peaks_gr <- GRanges(seqnames = m_gene$chr, ranges = IRanges(start = m_gene$start1, end = m_gene$end1))
  GenomeInfoDb::seqlevelsStyle(peaks_gr) <- "UCSC"
  message("Peaks mapped to ", gene, ": ", length(peaks_gr))
  
  # --- 3) Variants & overlaps ---
  v$pos1 <- v[[pos_col]] + 1L
  v[[chr_col]] <- ifelse(grepl("^chr", v[[chr_col]]), v[[chr_col]], paste0("chr", v[[chr_col]]))
  v <- v[v[[chr_col]] %in% unique(as.character(seqnames(peaks_gr))), , drop = FALSE]
  if (nrow(v) == 0) stop("No variants on the same chromosomes as the gene's peaks.")
  var_gr <- GRanges(seqnames = v[[chr_col]], ranges = IRanges(start = v$pos1, end = v$pos1))
  GenomeInfoDb::seqlevelsStyle(var_gr) <- "UCSC"
  ov <- as.data.frame(findOverlaps(var_gr, peaks_gr, ignore.strand = TRUE))
  if (nrow(ov) == 0) stop("No variants overlapped peaks mapped to ", gene, ".")
  
  var_key <- paste(v[[chr_col]], v$pos1, v[[ref_col]], v[[alt_col]], sep = ":")
  ov$key  <- var_key[ov$queryHits]
  ov_df <- data.frame(
    key = ov$key,
    ABC = if ("ABC_score" %in% names(m_gene)) m_gene$ABC_score[ov$subjectHits] else NA_real_,
    distTSS = if ("distance_to_tss" %in% names(m_gene)) m_gene$distance_to_tss[ov$subjectHits] else NA_real_
  )
  ov_sum <- ov_df %>%
    group_by(key) %>%
    summarise(
      ABC_agg   = if (all(is.na(ABC))) NA_real_ else max(ABC, na.rm = TRUE),
      dist_min  = if (all(is.na(distTSS))) NA_real_ else min(abs(distTSS), na.rm = TRUE),
      peak_count = n(),
      .groups = "drop"
    )
  
  keys_unique <- unique(ov$key)
  idx_unique  <- match(keys_unique, var_key)
  v_sub <- v[idx_unique, , drop = FALSE]
  message("Unique variants overlapping peaks: ", nrow(v_sub), " (across ", nrow(ov), " overlaps)")
  
  # --- 4) Exons ---
  exon_gr <- GRanges()
  gene_chr <- as.character(unique(seqnames(peaks_gr)))[1]
  if (show_exons) {
    if (!is.null(exons_df)) {
      if (!all(c("start","end") %in% names(exons_df))) stop("exons_df must have start,end (and optionally chr).")
      if (!("chr" %in% names(exons_df))) exons_df$chr <- gene_chr
      exon_gr <- GRanges(seqnames = exons_df$chr, ranges = IRanges(start = exons_df$start, end = exons_df$end))
      GenomeInfoDb::seqlevelsStyle(exon_gr) <- "UCSC"
    } else if (fetch_exons || force_show_exons) {
      suppressPackageStartupMessages({
        library(org.Hs.eg.db)
        if (genome == "hg38") library(TxDb.Hsapiens.UCSC.hg38.knownGene)
        if (genome == "hg19") library(TxDb.Hsapiens.UCSC.hg19.knownGene)
      })
      entrez <- AnnotationDbi::select(org.Hs.eg.db, keys = gene, keytype = "SYMBOL", columns = "ENTREZID")$ENTREZID
      if (length(entrez) > 0 && !is.na(entrez[1])) {
        txdb <- if (genome == "hg38") TxDb.Hsapiens.UCSC.hg38.knownGene else TxDb.Hsapiens.UCSC.hg19.knownGene
        ex_list <- GenomicFeatures::exonsBy(txdb, by = "gene")[as.character(entrez[1])]
        if (length(ex_list) > 0) {
          exon_gr <- (unlist(ex_list, use.names = FALSE))
          GenomeInfoDb::seqlevelsStyle(exon_gr) <- "UCSC"
          exon_gr <- exon_gr[seqnames(exon_gr) %in% seqlevels(peaks_gr)]
        } else warning("No exons found for ", gene, " in TxDb; plotting without exons.")
      } else warning("Could not map SYMBOL to ENTREZ for ", gene, "; plotting without exons.")
    }
  }
  message("Exon intervals: ", length(exon_gr))
  
  # --- 5) Build base variant dataframe ---
  df <- data.frame(
    chrom = v_sub[[chr_col]],
    pos   = v_sub$pos1,
    ref   = v_sub[[ref_col]],
    alt   = v_sub[[alt_col]],
    key   = paste(v_sub[[chr_col]], v_sub$pos1, v_sub[[ref_col]], v_sub[[alt_col]], sep = ":"),
    label = paste0(v_sub[[ref_col]], ">", v_sub[[alt_col]]),
    score = v_sub[[score_col]],
    stringsAsFactors = FALSE
  )
  if (!is.numeric(df$score)) stop("'", score_col, "' must be numeric.")
  df <- df %>% left_join(ov_sum, by = "key")
  df$abs_score <- abs(df$score)
  
  # jitter positions if multiple variants have same POS
  dup_idx <- ave(df$pos, df$pos, FUN = function(x) seq_along(x) - mean(seq_along(x)))
  df$pos_jitter <- df$pos + dup_idx * 0.1
  
  # label only if above threshold (full variant ID = chr:pos:ref:alt)
  df$variant_id <- paste(df$chrom, df$pos, df$ref, df$alt, sep = ":")
  df$label_plot <- ifelse(
    df$abs_score > label_abs_threshold,
    paste0(df$label, "\n", df$variant_id),
    NA_character_
  )
  
  # --- 6) Frequencies: PD + Control (required for mirrored plot) ---
  if (is.null(pd_freq_path) || is.null(control_freq_path)) {
    stop("Please provide both 'pd_freq_path' and 'control_freq_path' for the mirrored plot.")
  }
  pd  <- parse_freq(pd_freq_path)
  ctrl <- parse_freq(control_freq_path)
  
  # join
  df <- df %>%
    left_join(pd,   by = c("chrom" = "chr", "pos" = "pos", "ref" = "ref", "alt" = "alt")) %>%
    rename(pd_af = af, pd_obs = obs) %>%
    left_join(ctrl, by = c("chrom" = "chr", "pos" = "pos", "ref" = "ref", "alt" = "alt")) %>%
    rename(ctrl_af = af, ctrl_obs = obs)
  
  # compute AC per group + presence flags
  pd_obs_alleles   <- ifelse(is.finite(df$pd_obs),   if (obs_is_alleles) df$pd_obs   else df$pd_obs   * ploidy, NA_real_)
  ctrl_obs_alleles <- ifelse(is.finite(df$ctrl_obs), if (obs_is_alleles) df$ctrl_obs else df$ctrl_obs * ploidy, NA_real_)
  df$pd_ac   <- ifelse(is.finite(df$pd_af)   & is.finite(pd_obs_alleles),   round(pmax(df$pd_af,   0) * pd_obs_alleles),   NA_real_)
  df$ctrl_ac <- ifelse(is.finite(df$ctrl_af) & is.finite(ctrl_obs_alleles), round(pmax(df$ctrl_af, 0) * ctrl_obs_alleles), NA_real_)
  df$pd_present   <- is.finite(df$pd_ac)   & df$pd_ac   > 0
  df$ctrl_present <- is.finite(df$ctrl_ac) & df$ctrl_ac > 0
  
  # --- 7) Color AF/OBS source ---
  if (!is.null(color_freq_path)) {
    colf <- parse_freq(color_freq_path) %>% dplyr::rename(color_af = af, color_obs = obs)
    df <- df %>%
      dplyr::select(-dplyr::any_of(c("color_af","color_obs","af","obs"))) %>%
      dplyr::left_join(colf, by = c("chrom" = "chr", "pos" = "pos", "ref" = "ref", "alt" = "alt"))
  } else {
    pooled_ac  <- rowSums(cbind(df$pd_ac, df$ctrl_ac), na.rm = TRUE)
    pooled_obs <- rowSums(cbind(pd_obs_alleles, ctrl_obs_alleles), na.rm = TRUE)
    pooled_obs[pooled_obs == 0] <- NA_real_
    df$color_af  <- pooled_ac / pooled_obs
    df$color_obs <- pooled_obs
  }
  
  # --- 8) Combined score for color ---
  weight_norm <- norm01(log1p(df$abs_score + 1e-6))
  if (any(is.finite(df$color_af))) {
    maf <- if (use_maf) pmin(df$color_af, 1 - df$color_af) else df$color_af
    maf <- pmax(maf, min_af)
    if (!is.null(maf_filter_threshold)) {
      keep_idx <- is.finite(maf) & (maf <= maf_filter_threshold)
      df <- df[keep_idx | !is.finite(maf), , drop = FALSE]
      weight_norm <- weight_norm[keep_idx | !is.finite(maf)]
      maf <- maf[keep_idx | !is.finite(maf)]
    }
    maf_weight      <- 1 / (1 + exp(combined_steepness * (maf - combined_midpoint)))
    maf_weight_norm <- norm01(maf_weight)
    df$combined_score <- norm01(weight_norm * maf_weight_norm)
  } else {
    warning("No AF for color weighting; combined_score = normalized |score| only.")
    df$combined_score <- weight_norm
  }
  
  # --- 9) Size bins / rarity per group ---
  if (freq_transform_opt == "ac_bins") {
    df$pd_size_bin   <- ac_binner(df$pd_af,   df$pd_obs,   ac_breaks, ac_labels, obs_is_alleles, ploidy)
    df$ctrl_size_bin <- ac_binner(df$ctrl_af, df$ctrl_obs, ac_breaks, ac_labels, obs_is_alleles, ploidy)
  } else if (freq_transform_opt == "quantile") {
    pd_maf   <- pmax(if (use_maf) pmin(df$pd_af,   1 - df$pd_af)   else df$pd_af,   min_af)
    ctrl_maf <- pmax(if (use_maf) pmin(df$ctrl_af, 1 - df$ctrl_af) else df$ctrl_af, min_af)
    qs_pd   <- sort(unique(as.numeric(stats::quantile(pd_maf[is.finite(pd_maf)],   probs = freq_quantiles, na.rm = TRUE))))
    qs_ctrl <- sort(unique(as.numeric(stats::quantile(ctrl_maf[is.finite(ctrl_maf)], probs = freq_quantiles, na.rm = TRUE))))
    df$pd_size_bin   <- cut(pd_maf,   breaks = qs_pd,   include.lowest = TRUE, right = TRUE)
    df$ctrl_size_bin <- cut(ctrl_maf, breaks = qs_ctrl, include.lowest = TRUE, right = TRUE)
  } else {
    pd_maf   <- pmax(if (use_maf) pmin(df$pd_af,   1 - df$pd_af)   else df$pd_af,   min_af)
    ctrl_maf <- pmax(if (use_maf) pmin(df$ctrl_af, 1 - df$ctrl_af) else df$ctrl_af, min_af)
    if (freq_transform_opt == "logcap") {
      r_pd   <- pmin(-log10(pd_maf),   freq_cap)
      r_ctrl <- pmin(-log10(ctrl_maf), freq_cap)
      scale01 <- function(x) { rng <- range(x[is.finite(x)], na.rm = TRUE); if (diff(rng) == 0) rep(0.5, length(x)) else (x - rng[1]) / (rng[2] - rng[1]) }
      df$pd_rarity   <- (scale01(r_pd))   ^ freq_gamma
      df$ctrl_rarity <- (scale01(r_ctrl)) ^ freq_gamma
    } else if (freq_transform_opt == "rank") {
      rank01 <- function(x) { ord <- order(x); ranks <- integer(length(x)); ranks[ord] <- seq_along(x); maxr <- max(ranks, na.rm = TRUE); if (maxr > 0) ranks / maxr else rep(0.5, length(ranks)) }
      df$pd_rarity   <- (rank01(pd_maf))   ^ freq_gamma
      df$ctrl_rarity <- (rank01(ctrl_maf)) ^ freq_gamma
    }
  }
  
  # --- 10) Assemble long df for mirrored plot (presence-filtered) ---
  to_long <- list()
  pd_rows <- df %>%
    filter(pd_present) %>%
    transmute(group = "PD",
              chrom, pos, pos_jitter, label_plot,
              y = +abs_score,
              combined_score,
              size_bin = if ("pd_size_bin" %in% names(df)) pd_size_bin else NA,
              rarity   = if ("pd_rarity"   %in% names(df)) pd_rarity   else NA)
  to_long[[1]] <- pd_rows
  
  ctrl_rows <- df %>%
    filter(ctrl_present) %>%
    transmute(group = "Control",
              chrom, pos, pos_jitter, label_plot,
              y = -abs_score,
              combined_score,
              size_bin = if ("ctrl_size_bin" %in% names(df)) ctrl_size_bin else NA,
              rarity   = if ("ctrl_rarity"   %in% names(df)) ctrl_rarity   else NA)
  to_long[[2]] <- ctrl_rows
  
  df_long <- bind_rows(to_long)
  
  # --- 11) Plot ranges & bands ---
  y_abs_max <- max(df$abs_score[is.finite(df$abs_score)], na.rm = TRUE)
  y_abs_max <- if (!is.finite(y_abs_max)) 1 else y_abs_max
  pad_y <- 0.07 * y_abs_max
  y_lim <- y_abs_max + pad_y
  
  x_min <- if (length(peaks_gr) > 0) min(start(peaks_gr)) else min(df$pos, na.rm = TRUE)
  x_max <- if (length(peaks_gr) > 0) max(end(peaks_gr))   else max(df$pos, na.rm = TRUE)
  x_min <- x_min - pad_bp
  x_max <- x_max + pad_bp
  
  exon_half <- exon_band_frac * (2 * y_lim) / 2
  peak_half <- peak_band_frac * (2 * y_lim) / 2
  exon_band <- c(-exon_half, exon_half)
  peak_band <- c(-peak_half, peak_half)
  peaks_df <- if (show_peaks && length(peaks_gr) > 0) data.frame(xmin = start(peaks_gr), xmax = end(peaks_gr)) else NULL
  exons_df_plot <- if (show_exons && length(exon_gr) > 0) data.frame(xmin = start(exon_gr), xmax = end(exon_gr)) else NULL
  
  # --- 12) Build plot ---
  p <- ggplot()
  if (!is.null(exons_df_plot) && nrow(exons_df_plot) > 0) {
    p <- p + geom_rect(
      data = exons_df_plot,
      aes(xmin = xmin, xmax = xmax, ymin = exon_band[1], ymax = exon_band[2]),
      inherit.aes = FALSE, fill = exon_fill, alpha = 1, color = NA
    )
  }
  if (!is.null(peaks_df) && nrow(peaks_df) > 0) {
    p <- p + geom_rect(
      data = peaks_df,
      aes(xmin = xmin, xmax = xmax, ymin = peak_band[1], ymax = peak_band[2]),
      inherit.aes = FALSE, fill = peak_fill, alpha = 1, color = "white", linewidth = 0.2
    )
  }
  
  # central baseline
  p <- p + geom_segment(aes(x = x_min, xend = x_max, y = 0, yend = 0), linewidth = 0.9, alpha = 1)
  
  # stems
  p <- p + geom_segment(
    data = df_long,
    aes(x = pos_jitter, xend = pos_jitter, y = 0, yend = y, color = combined_score),
    linewidth = 0.6, alpha = point_stem_alpha
  )
  
  # points (size mapping depends on transform)
  if (freq_transform_opt == "ac_bins" && any(!is.na(df_long$size_bin))) {
    # factor-order bins (low AC -> high AC)
    bins <- levels(droplevels(df_long$size_bin))
    if (is.null(bins) || length(bins) == 0) {
      bins <- sort(unique(as.character(stats::na.omit(df_long$size_bin))))
    }
    vals <- if (isTRUE(size_low_ac_big))
      seq(size_range[2], size_range[1], length.out = length(bins))
    else
      seq(size_range[1], size_range[2], length.out = length(bins))
    
    p <- p + geom_point(
      data = df_long,
      aes(x = pos_jitter, y = y, fill = combined_score, size = size_bin),
      shape = 21, stroke = 0.25, colour = "black", alpha = point_stem_alpha
    ) +
      scale_size_manual(name = "Allele count (AC)",
                        values = vals,
                        breaks = bins, labels = bins)
  } else if (freq_transform_opt %in% c("logcap","rank","quantile") && any(is.finite(df_long$rarity))) {
    p <- p + geom_point(
      data = df_long,
      aes(x = pos_jitter, y = y, fill = combined_score, size = rarity),
      shape = 21, stroke = 0.25, colour = "black", alpha = point_stem_alpha
    ) + scale_size_continuous(name = "Rarity", range = size_range)
  } else {
    p <- p + geom_point(
      data = df_long,
      aes(x = pos_jitter, y = y, fill = combined_score),
      shape = 21, size = mean(size_range), stroke = 0.25, colour = "black", alpha = point_stem_alpha
    )
  }
  
  # labels (absolute y tick labels)
  if (labels_group != "none" && any(!is.na(df$label_plot))) {
    lab_df <- df_long %>% mutate(use_lab = dplyr::case_when(
      labels_group == "both"    ~ TRUE,
      labels_group == "PD"      ~ group == "PD",
      labels_group == "Control" ~ group == "Control",
      TRUE ~ FALSE
    )) %>% filter(use_lab, !is.na(label_plot))
    
    p <- p + geom_text_repel(
      data = lab_df,
      aes(x = pos_jitter, y = y, label = label_plot),
      colour = "black", min.segment.length = 0.05, segment.size = 0.25,
      box.padding = 0.2, point.padding = 0.2, seed = 1,
      size = 3, max.overlaps = Inf, na.rm = TRUE
    )
  }
  
  p <- p +
    scale_fill_gradientn(name = combined_legend_title,
                         colours = combined_palette,
                         na.value = combined_na_color,
                         guide = guide_colorbar(order = 1)) +
    scale_color_gradientn(name = combined_legend_title,
                          colours = combined_palette,
                          na.value = combined_na_color,
                          guide = "none") +
    scale_x_continuous(labels = label_comma(), limits = c(x_min, x_max)) +
    scale_y_continuous(name = paste0("|", score_col, "| (mirrored: PD up, Control down)"),
                       labels = function(y) scales::label_number(accuracy = 0.01)(abs(y)),
                       limits = c(-y_lim, y_lim)) +
    labs(
      x = paste0("Genomic position on ", if (length(unique(df$chrom)) == 1) unique(df$chrom) else gene_chr),
      title = paste0("Variants mapped to ", gene, " (PD vs Control)")
    ) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.margin = margin(10, 20, 10, 20),
      legend.position = "right"
    )
  
  print(p)
  invisible(p)
}


plot_gene_lollipop_from_files(
  variants_path      = paste0(PDM_ROOT, "/GP2/plink2/reformatted_snps/DRD1.DRD2.MSNs_scored.tsv"),
  mapping_path       = paste0(PDM_FINAL, "/PeakSets/Mapped_ABC/DRD1-DRD2-MSNs_peak_to_target_mapping.csv"),
  gene               = "LRFN2",
  score_col          = "probs_jsd_diff",
  pd_freq_path       = "PD_freq.afreq",
  control_freq_path  = "Control_freq.afreq",
  # Optional — if you already made a merged .afreq for color weighting:
  color_freq_path  = "merged_freq.afreq",
  freq_id_col        = "ID",         # expects ID like chr_pos_ref_alt
  freq_af_col        = "ALT_FREQS",
  freq_obs_col       = "OBS_CT",
  freq_transform     = "ac_bins",    # sizes by AC bins per group
  ac_breaks          = c(1, 2, 5, 10, Inf),
  size_range         = c(3, 11),
  labels_group       = "",          # or "both", "Control", "none"
  combined_palette = rev(std_palettes$horizon), 
  label_abs_threshold = 0.038
)
