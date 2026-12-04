# rs33 allelilc imbalance script and plotting
# Updated Jan 2026

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

library(data.table)

celltypes <- c("Microglia", "Astrocyte", "Oligo", "Granule")

all_df <- rbindlist(lapply(celltypes, function(ct) {
  df <- fread(paste0(ct, "_rs72836333.txt"), header = FALSE)
  sample_ids <- fread("sample_ids.txt", header = FALSE)[[1]]
  
  setnames(df, c("CHR", "POS", "SNP", sample_ids))
  
  df_long <- melt(df, id.vars = c("CHR", "POS", "SNP"),
                  variable.name = "Sample", value.name = "GT_AS")
  
  df_long[, c("GT", "AS") := tstrsplit(GT_AS, ":", fixed = TRUE)]
  df_long <- df_long[GT %in% c("0|1", "1|0") & !is.na(AS)]
  df_long[, c("RefCount", "AltCount") := tstrsplit(AS, ",", fixed = TRUE)]
  df_long[, `:=`(RefCount = as.integer(RefCount),
                 AltCount = as.integer(AltCount),
                 CellType = ct)]
  
  df_long[, .(Sample, RefCount, AltCount, CellType)]
}))

ggplot(all_df, aes(x = RefCount, y = AltCount)) +
  geom_point(alpha = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
  theme_minimal()


# ---- shell step (run in bash, not R): source "$PDM_REPO/config/paths.env" first ----
# Define paths
REF=${BROAD_HG38_FASTA}
BED=snp.bed

celltypes=("Microglia" "Astrocyte" "Oligo" "Granule")

for CELL in "${celltypes[@]}"; do
for SAMPLE in $(ls ${PDM_ROOT}/Curated_Final/10X_SplitBams/WASP/Outputs/${CELL}/); do
BAM="${PDM_ROOT}/Curated_Final/10X_SplitBams/WASP/Outputs/${CELL}/${SAMPLE}/merge/${SAMPLE}_${CELL}.keep.merge.sort.bam"
OUT="${CELL}_${SAMPLE}_rs72836333.readcount.txt"

bam-readcount -f $REF -l $BED $BAM > $OUT
done
done

parse_readcount <- function(file, celltype, ref_allele = "A", alt_allele = "G") {
  # Read in line
  line <- readLines(file, warn = FALSE)
  if (length(line) == 0) return(NULL)  # skip empty files
  
  parts <- strsplit(line, "\t")[[2]]
  
  # First 4 fields: chr, pos, ref_base, total_depth
  chr <- parts[1]
  pos <- parts[2]
  ref_base <- parts[3]
  total_depth <- as.integer(parts[4])
  
  # Remaining fields are allele info: e.g. A:8:...
  allele_fields <- parts[5:length(parts)]
  
  # Split each into base + counts
  base_counts <- lapply(allele_fields, function(field) {
    split <- unlist(strsplit(field, ":"))
    base <- split[1]
    count <- as.integer(split[2])
    return(setNames(count, base))
  })
  
  # Collapse into named vector
  counts_vec <- unlist(base_counts)
  
  # Ensure both alleles are present
  ref_count <- if (ref_allele %in% names(counts_vec)) counts_vec[ref_allele] else 0
  alt_count <- if (alt_allele %in% names(counts_vec)) counts_vec[alt_allele] else 0
  
  # Sample name from file
  sample_name <- gsub("_rs72836333.readcount.txt", "", basename(file))
  
  data.frame(
    Sample = sample_name,
    RefCount = ref_count,
    AltCount = alt_count,
    CellType = celltype,
    stringsAsFactors = FALSE
  )
}

library(data.table)

# Adjust if filenames are elsewhere
files <- list.files(pattern = "rs72836333.readcount.txt", full.names = TRUE)

plot_df <- rbindlist(lapply(files, function(f) {
  ct <- strsplit(basename(f), "_")[[1]][1]
  parse_readcount(f, celltype = ct, ref_allele = "G", alt_allele = "A")
}))


plot_df$ID <- str_split(plot_df$Sample, "_", simplify = T)[,2]

# ---- shell step (bash): source "$PDM_REPO/config/paths.env" first ----
bcftools query \
-r chr17:46192815 \
-i 'ID="rs72836333"' \
-f '[%SAMPLE\t%GT\n]' \
${PDM_FINAL}/WGS/BANNER.PASS.vcf.gz > genotypes_rs72836333.txt

hets <- read.table("het_samples.txt")

plot_df_hets <- plot_df[plot_df$ID   %in% hets$V1,]

p2 <- ggplot(plot_df_hets1, aes(x = AltCount, y = RefCount, color = CellType)) +
  geom_point(alpha = 0.4) +
  geom_smooth(aes(color = CellType), method = "lm", se = FALSE, formula = y ~x + 0) +
  geom_abline(slope = 1, intercept = 0, 
              linetype = "dashed", color = "gray40") + xlim(0,350) + ylim(0,350) + 
  theme_minimal()+ themeCorcesPubs() + scale_color_manual(values = cell_colors)


library(dplyr)

summary_df <- plot_df_hets1 %>%
  mutate(AllelicRatio = AltCount / (AltCount + RefCount)) %>%
  group_by(CellType) %>%
  summarize(median_ratio = median(AllelicRatio, na.rm = TRUE))

p <- ggplot(plot_df_hets1, aes(x = CellType, y = AltCount / (AltCount + RefCount), color = CellType)) +
  geom_jitter(width = 0.2, alpha = 0.4) +
  geom_point(data = summary_df, aes(y = median_ratio), size = 4, shape = 18, color = "black") +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  theme_minimal() + themeCorcesPubs() + scale_color_manual(values = cell_colors)


pdf("../../Figure_Plotting/Figure3/AllelelicRatio_rs33.pdf")
p
dev.off()

p2 <- ggplot(plot_df_hets1, aes(x = AltCount, y = RefCount, color = CellType)) +
  geom_point(alpha = 0.4) +
  geom_smooth(aes(color = CellType), method = "lm", se = FALSE, formula = y ~x + 0) +
  geom_abline(slope = 1, intercept = 0, 
              linetype = "dashed", color = "gray40") + xlim(0,350) + ylim(0,350) + 
  theme_minimal()+ themeCorcesPubs() + scale_color_manual(values = cell_colors)


pdf("../../Figure_Plotting/Figure3/AllelelicImbalance_TrendLines_rs33.pdf")
p2
dev.off()
