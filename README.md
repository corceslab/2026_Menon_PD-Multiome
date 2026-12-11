# 2026_Menon_PD-Multiome

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![DOI](https://zenodo.org/badge/DOI/nnnnn/zenodo.nnnnn.svg)](https://doi.org/nnnnn/zenodo.nnnnn)

**Last updated:** Nov 2026

## Summary

This repository contains code required to reproduce the analyses and figures reported in Menon et. al 2026. 

## Data statement

Some data used in the preparation of this article were obtained from the Global Parkinson’s Genetics Program (GP2; https://gp2.org).

All GP2 data are hosted in collaboration with the Accelerating Medicines Partnership in Parkinson’s disease, and are available via application on the website (https://amp-pd.org/register-for-amp-pd). For up-to-date information on GP2 data acquisition, access, and policies, visit https://gp2.org/. Tier 1 data can be accessed by completing a form on the Accelerating Medicines Partnership in Parkinson’s Disease (AMP®-PD) website (https://amp-pd.org/register-for-amp-pd). Tier 2 data access requires approval and a Data Use Agreement signed by your institution.

In this analysis we used Tier [2] GP2 Release [8] data ([10.5281/zenodo.13755496](https://doi.org/10.5281/zenodo.13755496)).


### Helpful Links

- [GP2 Website](https://gp2.org/)
  - [GP2 Cohort Dashboard](https://gp2.org/cohort-dashboard-advanced/)
- [Introduction to GP2](https://movementdisorders.onlinelibrary.wiley.com/doi/10.1002/mds.28494)
  - [Other GP2 Manuscripts (PubMed)](https://pubmed.ncbi.nlm.nih.gov/?term=%22global+parkinson%27s+genetics+program%22)

## Citation
*(pending publication)*

## Tables
*(pending publication)*

## Figures
*(pending publication)*

## Repository Orientation

Each top-level folder is one analysis module. Scripts are numbered in the order they were run.
The modules run in this order:

```
Preprocessing ─► QC_CelltypeAnnotation ─► GeneExpression ─┐
                                        └► ChromatinAccessibility (peaks, ABC, ChromBPNet, variant scoring) ─► RVAT
                                        └► QTLs
MicroC (independent; used for enhancer–gene support)          FigurePlotting (helpers sourced by every figure script)
```

### Configuration: set paths once

Every script reads its file-system locations from **`config/paths.env`**. No script contains a hard-coded path.

- **To relocate the project,** edit that file or export the variable (e.g. `export PDM_ROOT=/data/pd_multiome`). Values already in the environment take precedence.
- **R scripts** start with a short header that finds the repository and runs `source(file.path(PDM_REPO, "config", "load_config.R"))`. This defines `PDM_ROOT`, `PDM_FINAL`, `PDM_FIG_DIR`, … as R variables.
- **Shell scripts** run `source "$PDM_REPO/config/paths.env"`. SGE/SLURM copy job scripts to a spool directory, so pass the repository location when submitting: `qsub -v PDM_REPO=$PWD ...` or `sbatch --export=ALL,PDM_REPO=$PWD ...`.
- **Python and notebooks** use `config/load_config.py`.

| Variable | Meaning |
|---|---|
| `PDM_ROOT` | project data root (Cell Ranger outputs, curated ArchR/Seurat objects, WGS, GP2 data) |
| `PDM_FINAL` | `$PDM_ROOT/Final_Objects`: curated objects, peak sets, models, metadata, supplementary tables |
| `PDM_FIG_DIR` | where figure PDFs are written |
| `PDM_MODEL_TRAINING` | ChromBPNet training inputs: `sizes.genome`, `blacklist.bed.gz`, `splits/fold_{0..4}.json` |
| `GENOME_FASTA`, `CELLRANGER_ARC_REF`, `BROAD_HG38_FASTA` | reference genome (GRCh38) |
| `SOFTWARE_DIR`, `DEMUXAFY_SIF`, `PY38_BIN` | third-party software locations |
| `CHROMBPNET_DATA`, `WYNTON_HG38_DIR`, `MICROC_RUN_DIR` | cluster-specific inputs (UCSF Wynton) |

Some scripts also `setwd()` into an output folder under `PDM_FINAL`/`PDM_FIG_DIR` and then read or write relative file names.

### Software environments
- **R:** `renv.lock` pins the R packages the scripts load. It was recorded from the analysis library (R 4.1.1).
  - Restore with `renv::restore()`.
  - Bioconductor packages are listed with their Bioconductor version.
- **Python / ChromBPNet:** `environment.yml` reproduces the ChromBPNet environment (Python 3.8, TensorFlow 2.8, chrombpnet 0.1.x).
  - Create it with `conda env create -f environment.yml`.
  - GPU training additionally needs CUDA 11.x / cuDNN 8.

### Modules

#### 1. `Preprocessing/`: raw 10x Multiome data to demultiplexed, QC'd cells
Donors were pooled 8 per library, so donor identity comes from genotypes (demuxlet).

| # | Script | Purpose | Main inputs | Main outputs |
|---|---|---|---|---|
| 001 | `001_runCellRanger.sh` | `cellranger-arc count` per library | FASTQs, `complete_sample.txt`, `CELLRANGER_ARC_REF` | `Cellranger_Final/Outputs_All/<lib>/` (BAMs, fragments, matrices) |
| 002 | `002_runCellBender.sh` | ambient-RNA removal and cell calling (GEX) | Cell Ranger raw GEX matrices | `Curated_Final/Cellbender_Seurat/*.h5` |
| 003 | `003_runSCDS.sh` | RNA doublet scores | CellBender matrices | `Scds_Outs/<lib>/` |
| 004 | `004_runDemuxlet.sh` | assign ATAC (and GEX) barcodes to donors | sorted BAMs, per-batch donor VCFs from WGS | `ATAC_Demuxlet_Outs/<lib>/`, `Demuxlet_Final/` |
| 005 | `005_QC_Script.R` | merge demuxlet + doublet calls; build ArchR Arrow files and BPCells matrices | outputs of 001–004, `QC/231129_PD_Multiome_QC*.tsv` | `Curated_Final/QC/ArrowFiles_DemuxletFiltered`, `Curated_Final/barcodes_singlets_demuxlet.txt` |
| 006 | `006_Preprocess_Data_forIGVF.R` | export per-donor matrices and metadata for the IGVF portal | ArchR project, annotated Seurat object | IGVF upload tables |

#### 2. `QC_CelltypeAnnotation/`: QC figures, cell-type annotation, composition (Figs 1–2)
Uses the ArchR project `Curated_Final/Regions/ATAC_Demuxlet_Doublet_SCDS` and the Seurat object `Final_Objects/GeneExpression/RNA_objects/gex_anno_celltype.rds`.
- **001 Sex/age:** cohort demographics (Fig 1).
- **002 UMAPs:** RNA/ATAC UMAPs (Fig 1).
- **003 QC:** per-library and per-cell QC (Fig S1).
- **004 Region heatmap:** region-stratified DE summary (Fig 2).
- **005 Marker heatmap:** marker genes/peaks (Fig 1).
- **006 Proportions:** PD vs control composition with propeller (Fig 2).
- **007 Oligo modules:** hdWGCNA oligodendrocyte modules (Fig 2).
- **008 Composition:** cell-type composition by region and donor (Fig 1).
- **009 Dopaminergic:** dopaminergic subclusters (Fig 1).
- **010 Regional subclustering:** across cell types (Fig 1).
- **Outputs:** PDFs under `PDM_FIG_DIR/Figure1|Figure2`.

#### 3. `GeneExpression/`: pseudobulk DE and disease-stage trajectories (Fig 2)
| # | Script | Purpose | Inputs | Outputs |
|---|---|---|---|---|
| 001 | `001_Fig2_DEGs.R` | pseudobulk DESeq2 PD vs control with covariates; permutation test of DEG counts | `GeneExpression/Pseudobulks_DE/*` | Fig 2 DEG panels, Sup Table 2 |
| 002 | `002_trajectory_analysis.R` | genes that change with Lewy-body stage | `pseudobulks.rds`, `metadata.rds` | trajectory patterns, Sup Table 5 |
| 003 | `003_trajectory_analysis_peaks.R` | matching accessibility trajectories at linked peaks | 002 outputs, `PeakSets/Mapped_ABC/*` | peak trajectory tables |
| 004 | `004_Fig2_DEGs_Trajectory_Pathways.R` | pathway enrichment of DEGs and trajectories | 001–002 outputs | Sup Tables 3 and 6, Fig 2 pathway panels |

#### 4. `ChromatinAccessibility/`: peaks, enhancer–gene links, ChromBPNet, variant effects (Figs 2 and 4)
| # | Script | Purpose | Inputs | Outputs |
|---|---|---|---|---|
| 001 | `001_mapPeaks2genes.R` | link each cell type's peaks to genes by ABC, ArchR peak-to-gene or nearest-TSS links (recorded per link in `mapping_method`) | ABC results, `peak2genes_nd.rds`, peak GRanges | `PeakSets/Mapped_ABC/<ct>_peak_to_target_mapping.csv` |
| 002 | `002_CorcesLab_ATAC_bamToFragsPeaksBW.R` | lab utility: BAM to fragments, peaks and bigwigs | BAMs | fragments, bigwigs |
| 003 | `003_Fig2_DARs.R` | differential accessibility at DEG-linked peaks | `PeakSets/PeakSE`, DE results | Fig 2 DAR panels, Sup Table 4 |
| 004 | `004_Fig4_EG_QC.R` | QC of enhancer–gene mapping | `Mapped_ABC/*` | Fig 4 / Sup EG panels |
| 005 | `005_BiasModel_Train.sh` | per-cell-type Tn5 bias model (`chrombpnet bias pipeline`) | control-donor pseudobulk BAM, non-peaks, fold 0 split | `Models/<ct>/bias_model_peaks/models/<ct>_bias.h5` |
| 006 | `006_TF_Train.sh` | ChromBPNet (bias-factorized) model; run once per fold 0–4 | same BAM, peaks, bias model, `splits/fold_k.json` | `Models/<ct>/chrombpnet_model_fold<k>/` (models, evaluation, auxiliary) |
| 007 | `007_Fig4_RareVariant_Permutation.R` | permutation test for genes/cell types enriched for effect variants | variant mappings | Fig 4 heatmap |
| 008 | `008_ Fig4_ML_Variant.R` | elbow/knee thresholds on JSD scores; classify rare in-peak variants as increase / decrease / no effect; map to genes | BANNER and GP2 `*_snp_scores.tsv`, `Mapped_ABC`, ANNOVAR gnomAD AFs | `RareVariants/rare_variant_mappings.csv`, `ML_Thresholds.tsv`, **Supplementary Data 2**, Fig 4e |
| 009 | `009_Fig4_plotModel.R` | model performance (Pearson r, JSD) across cell types and folds | `Models/<ct>/chrombpnet_model_fold*/evaluation/*metrics.json` | Fig 4 model-performance panels |

**What trains ChromBPNet** is laid out step by step in `notebooks/ChromBPNet_training_dataflow.ipynb`. In brief:
- **Reads:** per-cell-type pseudobulk BAMs of the **control (nd) donors** (the 80 PD donors are never used).
- **Regions:** that cell type's peak set, plus GC-matched non-peaks.
- **Bias model:** a per-cell-type Tn5 bias model trained on non-peaks.
- **Splits:** five chromosome-held-out folds.

#### 5. `QTLs/`: caQTL and eQTL mapping (Fig 3)
- **001 `001_rasqual_process.R`:** builds RASQUAL inputs (per-donor peak counts, size factors, genotype PCs, feature–SNP windows) from `PeakSets/GRanges`, the WGS VCF and ancestry PCs.
- **002 `002_runRasqual.sh`:** runs RASQUAL on SGE, per cell type and per chunk.
- **003 `003_runTensoqtl_sge.sh`:** runs tensorQTL cis-eQTL mapping per cell type.
- **004 `004_Fig3_eQTL.R`:** Fig 3 summaries (counts vs nuclei, GTEx overlap), Supplementary Data 1.
- **005 `005_Fig3_rs33_allelicimbalance.R`:** rs72836333 allelic imbalance from WASP-filtered BAMs. This file mixes bash blocks with R; source `config/paths.env` before running the bash blocks.

#### 6. `RVAT/`: rare-variant association (Sup Tables 7–8)
- **001 `001_runSKAT_gnomad_gene.R`:** gene-set SKAT-O in GP2 cases/controls, weighting variants by ChromBPNet effect.
- **002 `002_skat_peak_gnomad_maf.sh`:** the peak-level version.
- **003 `003_mirrored_lollipop.R`:** plots the results.

#### 7. `MicroC/`: Micro-C contact maps
Runs in order 001 align → 002 combine replicates → 003 QC → 004 build `.cool` files.

#### 8. `FigurePlotting/`
- `001_Colors_Mapping.R`: cell-type labels and colours.
- `002_plotting_helper_corces.R`: `themeCorcesPubs()` and plotting helpers.

### Data on Zenodo
`docs/zenodo_file_descriptions.tsv` is the file-description table for the Zenodo deposit: for each file or folder, its contents, format, producing script and the figure or table it supports. Paths are relative to `PDM_FINAL`.


## Software
| **Software**                        | **Version(s)** | **Resource URL**                                                                                                                 | **RRID**        | **Notes**                                                          |
| ----------------------------------- | -------------- | -------------------------------------------------------------------------------------------------------------------------------- | --------------- | ------------------------------------------------------------------ |
| ANNOVAR                             | d.06.08.2020   | [http://www.openbioinformatics.org/annovar/](http://www.openbioinformatics.org/annovar/)                                         | RRID:SCR_012821 | Used for variant annotation.                                       |
| BCFtools                            | v.1.17+        | [http://samtools.sourceforge.net/mpileup.shtml](http://samtools.sourceforge.net/mpileup.shtml)                                   | RRID:SCR_005227 | Used for genomic file manipulation.                                |
| BWA                                 | v.0.7.17       | [http://bio-bwa.sourceforge.net/](http://bio-bwa.sourceforge.net/)                                                               | RRID:SCR_010910 | Used to align sequencing reads.                                    |
| GATK                                | v.4.3.0.0      | [https://gatk.broadinstitute.org/](https://gatk.broadinstitute.org/)                                                             | RRID:SCR_001876 | Used for variant calling and genotyping.                           |
| gnomAD                              | v.4.1          | [http://gnomad.broadinstitute.org/](http://gnomad.broadinstitute.org/)                                                           | RRID:SCR_014964 | Used to retrieve population allele frequency data.                 |
| ggplot2                             | v.3.4.4        | [https://ggplot2.tidyverse.org/](https://ggplot2.tidyverse.org/)                                                                 | RRID:SCR_014601 | Used for data visualization in R.                                  |
| propeller                           | v.1.0.0        | [https://bioconductor.org/packages/speckle/](https://bioconductor.org/packages/speckle/)                                         | NA              | Used for differential cell type proportion analysis.               |
| Seurat                              | v.5.0.1        | [https://satijalab.org/seurat/](https://satijalab.org/seurat/)                                                                   | RRID:SCR_007322 | Used for single-cell and single-nucleus RNA-seq analysis.          |
| ArchR                               | v.1.0.2        | [https://www.archrproject.com/](https://www.archrproject.com/)                                                                   | RRID:SCR_022282 | Used for single-cell chromatin accessibility analysis.             |
| ChromBPNet                          | v.0.1          | [https://github.com/kundajelab/chrombpnet](https://github.com/kundajelab/chrombpnet)                                             | NA              | Used to model chromatin accessibility and predict variant effects. |
| VCFtools                            | v.0.1.16       | [https://vcftools.github.io/index.html](https://vcftools.github.io/index.html)                                                   | RRID:SCR_001235 | Used for processing and filtering VCF files.                       |
| Mustache                            | v.1.0          | [https://github.com/ay-lab/mustache](https://github.com/ay-lab/mustache)                                                         | NA              | Used to identify chromatin loops from Hi-C data.                   |
| Cooler                              | v.0.9.3        | [https://github.com/open2c/cooler](https://github.com/open2c/cooler)                                                             | RRID:SCR_017328 | Used to store, process, and analyze Hi-C contact matrices.         |
| Juicer                              | v.1.6          | [https://github.com/aidenlab/juicer](https://github.com/aidenlab/juicer)                                                         | RRID:SCR_017226 | Used for processing and visualizing Hi-C data.                     |
| R Project for Statistical Computing | v.4.2.2        | [http://www.r-project.org/](http://www.r-project.org/)                                                                           | RRID:SCR_001905 | Used for statistical computing and data analysis.                  |
| Python Programming Language         | v.3.8–3.11     | [http://www.python.org/](http://www.python.org/)                                                                                 | RRID:SCR_008394 | Used for general data processing, analysis, and visualization.     |
| PLINK                               | v.1.9, v.2.0   | [http://www.nitrc.org/projects/plink](http://www.nitrc.org/projects/plink)                                                       | RRID:SCR_001757 | Used for genetic and association analyses.                         |
| SKAT                                | v.2.0          | [https://cran.r-project.org/package=SKAT](https://cran.r-project.org/package=SKAT)                                               | RRID:SCR_014442 | Used for rare variant association testing.                         |
| ABC (Activity-By-Contact) Model     | NA             | [https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction](https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction) | NA              | Used to map regulatory elements to target genes.                   |
                   |
