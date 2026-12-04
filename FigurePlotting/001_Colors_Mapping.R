# Script to provide color scheme for figures
## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
if (!exists("PDM_REPO")) {
  .f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  PDM_REPO <- Sys.getenv("PDM_REPO", if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd())
}
source(file.path(PDM_REPO, "config", "load_config.R"))

library(ggrastr)
library(BuenColors)
library(ArchR)
library(Seurat)

## Script contains mapping and color palettes used


# Old Label Mapping
labels = c("Astrocytes" = "Astrocyte",
           "Bregmann Glia" = "Bregmann-Glia", 
           "Capillary" = "Capillary",
           "Chandelier" = "Chandelier",
           "DopaN" = "Dopaminergic",
           "Ependymal" = "Ependymal",
           "Excitatory" = "Excitatory",
           "Fibroblast" = "Fibroblast",
           "GABA_PUT" = "GABA-Put",
           "GABA_SN" = "GABA-SN",
           "GC" = "Granule",
           "LAMP5" = "LAMP5",
           "Microglia" = "Microglia",
           "Neuron_Other" = "GABA",
           "Oligodendrocyte" = "Oligo",
           "OPC" = "OPC",
           "PC" = "Purkinje",
           "Pericyte" = "Pericyte",
           "Perivascular_Fibroblast" = "PV-Fibroblast",
           "PVALB" = "PVALB",
           "PVMs" = "PV-Macrophage",
           "SMC" = "SMC",
           "SST" = "SST",
           "Striatonigral_MSNs" = "StriatoN-MSN",
           "Striatopallidal_MSNs" = "StriatoP-MSN",
           "TCell" = "T-cell",
           "UBC" = "UBC",
           "VIP" = "VIP")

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


region_abbrev <- c(
  "Substantia Nigra" = "SN",
  "Putamen" = "PUT",
  "Middle Temporal Gyrus" = "MTG",
  "Cingulate Gyrus"="CING",
  "Cerebellum"="CBL",
  "All Regions Combined"= "ALL"
)


#### COLOR PALETTES

broad_colors <- c(
  "Astrocyte" = "#D60000",
  "Excitatory Neuron" = "#F97E2B",
  "Inhibitory Neuron" = "#00B26E",
  "Microglia/Immune" = "#50ADF9",
  "Neuron" = 	"#686868",
  "Oligo" = "#7C0EDD",
  "OPC" = "#DB65D2",
  "Vascular/Endothelial" = "#262C6B")

region_colors <- c(
  "Substantia Nigra" = "#3C8E8E",
  "Putamen" = "#013456",
  "Middle Temporal Gyrus" = "#DD7357",
  "Cingulate Gyrus"="#67001E",
  "Cerebellum"="#2C5642",
  "All Regions Combined"= "#BEBEBE"
)

colors <- read.table(paste0(PDM_FIG_DIR, "/ColorPalette_RefCellTypes.txt"), sep = "\t", header = F)
cell_colors <- colors$V2
cell_colors <- paste0("#", cell_colors)
names(cell_colors) <- colors$V1

disease_colors <- c(
  "nd" = "#4575B4",
  "PD" = "#992222"
)

sex_colors <- c(
  "Male" = "#8398FF",
  "Female" = "#F77F7F"
)

dopa_colors <- c("#FF6666", "#66B2FF", "#FF9966", "#52D452", "#8C00FF", "#FFD700", "#FF4500", "#7B68EE", "#FF69B4", "#40E0D0")


