# Plotting QC statistics -- specificially about sex and age of the cohort
# Updated Jan 2026

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

setwd(paste0(PDM_FIG_DIR, "/"))
source(file.path(PDM_REPO, "FigurePlotting", "002_plotting_helper_corces.R"))
source(file.path(PDM_REPO, "FigurePlotting", "001_Colors_Mapping.R"))


metadata <- read.csv(paste0(PDM_FINAL, "/Metadata/BANNER_PD_CohortMetadata.csv"))
metadata$Disease <- grepl("Parkinson's", metadata$neurological_dx)
metadata$Disease <- gsub("TRUE", "PD", metadata$Disease)
metadata$Disease <- gsub("FALSE", "nd",  metadata$Disease)


disease_colors <- c(
  "nd" = "#6A3D9A",
  "PD" = "#FDBF6F"
)

p1 <- ggplot(metadata) +
  # Density curves for age by group
  geom_density(aes(x = expired_age, color = Disease),
               linewidth = 1) +
  # Add neurological dx age density
  geom_density(aes(x = neurological_dx_age),
               linetype = "dashed",
               color = "#FDBF6F",
               linewidth = 1) +
  # Colors
  scale_color_manual(values = disease_colors) +
  # Theme and labels
  theme_minimal() +
  labs(title = "Age Distribution by Group",
       subtitle = "Dashed line shows age at neurological diagnosis",
       x = "Age (years)",
       y = "Density") +
  # Add mean indicators
  stat_summary(aes(x = expired_age, y = 0, color = Disease), 
               fun = mean, 
               geom = "point", 
               size = 4, 
               shape = 18) 

p1 <- p1 + themeCorcesPubs()

pdf("Figure1/Age_disease_distribution.pdf")
p1
dev.off()


metadata$sex <- gsub("1", "Male", metadata$gender)
metadata$sex <- gsub("2", "Female", metadata$sex)

sex_data <- data.frame(table(metadata$sex))
colnames(sex_data) <- c("sex", "count")
sex_data$category <- "Total"

# Create horizontal stacked bar plot for sex
sex_plot <- ggplot(sex_data, aes(x = category, y = count, fill = sex)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +  # Makes the bar plot horizontal
  scale_fill_manual(values = sex_colors) +
  theme_minimal() +
  labs(title = "Sex Distribution", x = "", y = "Count")

# LBD diagnosis breakdown
diagnosis_data <- data.frame(table(metadata$Unified.LB.Stage)
)
colnames(diagnosis_data) <- c("diagnosis", "count")
diagnosis_data$category <- "Total"

more_disease_colors <- c(
  "0. No Lewy bodies" = "#6A3D9A",
  "lla. Brainstem Predominant" = "#F7D4A8", 
  "lll. Brainstem/Limbic" = "#FCD93D",
  "lV. Neocortical" = "#FAB05F"
)


# Create horizontal stacked bar plot for diagnosis
diagnosis_plot <- ggplot(diagnosis_data, aes(x = category, y = count, fill = diagnosis)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +
  scale_fill_manual(values = more_disease_colors) +
  theme_minimal() +
  labs(title = "LBD Diagnosis Distribution", x = "", y = "Count")

# Display plots
sex_plot <- sex_plot + themeCorcesPubs()
diagnosis_plot <- diagnosis_plot + themeCorcesPubs()
combined_plot <- sex_plot / diagnosis_plot

pdf("Figure1/Disease_Sex.pdf")
combined_plot
dev.off()

p2 <- ggplot(metadata, aes(x = Unified.LB.Stage, y =expired_age, color = sex)) +
  geom_jitter(width = 0.2, height = 0) + scale_color_manual(values = sex_colors) + 
  labs(title = "Age Distribution by Disease Stage",
       x = "Lewy Body Stage",
       y = "Expired Age") +
  theme_minimal() + themeCorcesPubs()

pdf("Figure1/Age_DiseaseStage_StripPlot.pdf")
p2
dev.off()

