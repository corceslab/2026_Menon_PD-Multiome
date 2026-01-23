# 2026_Menon_PD-Multiome

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![DOI](https://zenodo.org/badge/DOI/nnnnn/zenodo.nnnnn.svg)](https://doi.org/nnnnn/zenodo.nnnnn)

**Last updated:** Jan 2026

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
- The `analysis/` directory includes all analyses discussed in the manuscript.

<pre> 
├── ChromatinAccessibility
│   ├── 001_mapPeaks2genes.R
│   ├── 002_CorcesLab_ATAC_bamToFragsPeaksBW.R
│   ├── 003_Fig2_DARs.R
│   ├── 004_Fig4_EG_QC.R
│   ├── 005_BiasModel_Train.sh
│   ├── 006_TF_Train.sh
│   ├── 007_Fig4_RareVariant_Permutation.R
│   ├── 008_ Fig4_ML_Variant.R
│   └── 009_Fig4_plotModel.R
├── FigurePlotting
│   ├── 001_Colors_Mapping.R
│   └── 002_plotting_helper_corces.R
├── GeneExpression
│   ├── 001_Fig2_DEGs.R
│   ├── 002_trajectory_analysis.R
│   ├── 003_trajectory_analysis_peaks.R
│   └── 004_Fig2_DEGs_Trajectory_Pathways.R
├── MicroC
│   ├── 001_run_align.sh
│   ├── 002_combine.sh
│   ├── 003_qc_script.sh
│   └── 004_run_cooler.sh
├── Preprocessing
│   ├── 001_runCellRanger.sh
│   ├── 002_runCellBender.sh
│   ├── 003_runSCDS.sh
│   ├── 004_runDemuxlet.sh
│   ├── 005_QC_Script.R
│   ├── 006_Preprocess_Data_forIGVF.R
│   └── complete_sample.txt
├── QC_CelltypeAnnotation
│   ├── 001_Fig1_Sex_Age.R
│   ├── 002_Fig1_UMAPs.R
│   ├── 003_Fig1_QC.R
│   ├── 004_Fig2_RegionHeatmap.R
│   ├── 005_Fig1_markerGeneHeatmap.R
│   ├── 006_Fig2_PropChanges.R
│   ├── 007_Fig2_OligoModules.R
│   ├── 008_Fig1_CellTypeComposition.R
│   ├── 009_Fig1_DopaSubcluster.R
│   └── 010_Fig1_RegionalSubclustering.R
├── QTLs
│   ├── 001_rasqual_process.R
│   ├── 002_runRasqual.sh
│   ├── 003_runTensoqtl_sge.sh
│   ├── 004_Fig3_eQTL.R
│   └── 005_Fig3_rs33_allelicimbalance.R
├── README.md
└── RVAT
    ├── 001_runSKAT_gnomad_gene.R
    ├── 002_skat_peak_gnomad_maf.sh
    └── 003_mirrored_lollipop.R
</pre>



## Software
| **Software** | **Version(s)** | **Resource URL** | **RRID** | **Notes** |
|--------------|----------------|------------------|----------|-----------|
|Admix-Kit|v.0.1.3|https://github.com/KangchengHou/admix-kit|NA|Used for local ancestry GWAS.|
|ADMIXTURE|v.1.3.0|https://dalexander.github.io/admixture/|RRID:SCR_001263|Used for population structure estimation.|
|ANNOVAR|d.06.08.2020|http://www.openbioinformatics.org/annovar/|RRID:SCR_012821|Used for variant annotation.|
|BCFtools|v.1.17+|http://samtools.sourceforge.net/mpileup.shtml|RRID:SCR_005227|Used for genomic file manipulation.|
|bcl2fastq|v.2.20.0.422|https://support.illumina.com/sequencing/sequencing_software/bcl2fastq-conversion-software.html|RRID:SCR_015058|Used to convert Illumina binary files to FASTQ.|
|Beagle|v.5.4|https://faculty.washington.edu/browning/beagle/beagle.html|NA|Used for phasing.|
|Biorender||https://www.biorender.com/|RRID:SCR_018361|Used to generate plots.|
|Branchpointer|v.4.3.0|https://www.bioconductor.org/packages/release/bioc/html/branchpointer.html|NA|Used to predict branchpoint. Algorithm|
|BWA|v.0.5.9|http://bio-bwa.sourceforge.net/|RRID:SCR_010910|Used to map CAGE-seq data.|
|Clair3|v.1.0.3|https://github.com/HKU-BAL/Clair3|NA|Used to call small variants for long-read DNA sequencing.|
|CNV-Finder|latest|https://github.com/GP2code/CNV-Finder|NA|Used for CNV analysis.|
|DRAGEN|v.3.7.8|https://developer.illumina.com/dragen|NA|Used for variant calling for Illumina data.|
|GATK |v.4.3.0.0|https://gatk.broadinstitute.org/hc/en-us/articles/360037593851-Mutect2|RRID:SCR_001876|Used for variant calling.|
|GenoTools|v.1.2.3|https://github.com/GP2code/GenoTools|NA|Used for quality control and genetic ancestry inferrence.|
|gnomAD|v.4.1|http://gnomad.broadinstitute.org/|RRID:SCR_014964|Used to retrieve population frequency data.|
|Gnomix|v.1.0|https://github.com/AI-sandbox/gnomix|NA|Used for global and local ancestry inferrence.|
|Guppy|v.6.1.2|https://community.nanoporetech.com/docs/prepare/library_prep_protocols/Guppy-protocol/v/gpb_2003_v1_revax_14dec2018/guppy-software-overview|RRID:SCR_023196|Used to basecall Oxford Nanopore R9.4.1 files.|
|KING|v.2.3.0|http://people.virginia.edu/~wc9c/KING/|RRID:SCR_009251|Used for relationship inferrence.|
|LDSC|v.1.0.1|https://github.com/bulik/ldsc|RRID:SCR_022801|Used for estimating heritability and genetic correlation.|
|Mascot||http://www.matrixscience.com/server.html|RRID:SCR_014322|Used for protein search.|
|METAL|d.5.5.2020|http://csg.sph.umich.edu//abecasis/Metal/|RRID:SCR_002013|Used for averaging effect allele frequency in meta-analyses.|
|Minimap2|v.2.24, v.2.26|https://github.com/lh3/minimap2|RRID:SCR_018550|Used for mapping long-read sequencing files|
|Minknow|v.22.10.7|https://community.nanoporetech.com/docs/prepare/library_prep_protocols/Guppy-protocol/v/gpb_2003_v1_revao_14dec2018|RRID:SCR_023196|Used for Oxford Nanopore sequencing.|
|PLINK|v.1.9,v. 2.0|http://www.nitrc.org/projects/plink|RRID:SCR_001757|Used for genetic analyses.|
|Proteome Discoverer|v.2.4|https://www.thermofisher.com/us/en/home/industrial/mass-spectrometry/liquid-chromatography-mass-spectrometry-lc-ms/lc-ms-software/multi-omics-data-analysis/proteome-discoverer-software.html|RRID:SCR_014477|Used for protein database search.|
|PRSice|v.2.0|https://choishingwan.github.io/PRSice/|RRID:SCR_017057|Used for PRS estimation.|
|Pychopper|v.2.7.1|https://github.com/epi2me-labs/pychopper|RRID:SCR_018966|Used for identification, orientation, and trimming of Oxford Nanopore cDNA full length reads.|
|PycoQC|v.2.5.2|https://a-slide.github.io/pycoQC/|RRID:SCR_024185|Used to generate quality reports for Oxford Nanopore sequencing runs.|
|Python Programming Language|3.7, 3.8, 3.9, 3.10|http://www.python.org/|RRID:SCR_008394|pandas; numpy; seaborn; matplotlib; statsmodel; Used for general data wrangling/plotting/analyses|
|R Project for Statistical Computing|v.4.2.2|http://www.r-project.org/|RRID:SCR_001905|tidyverse; dplyr; tidyr; ggplot; data.table; Used for general data wrangling/plotting/analyses	|"
|Real Time Analysis|v.3|http://support.illumina.com/sequencing/sequencing_software/real-time_analysis_rta.html|RRID:SCR_014332|Used for basecalling raw images generated by Illumina.|
|RegulomeDB|v.2.2|http://www.regulomedb.org/|RRID:SCR_017905|Used to assess elements in non-coding regions.|
|RVTests|v.2.1.0|http://genome.sph.umich.edu/wiki/RvTests|RRID:SCR_007639|Used for burden analyses.|
|SAIGE|v.1.0.0|https://saigegit.github.io/SAIGE-doc/|NA|Used for association analysis|
|SAMtools|latest|http://samtools.sourceforge.net/mpileup.shtml|RRID:SCR_005227|Used for genomic file manipulation.|
|Seqkit|v.2.2.0|https://bioinf.shenwei.me/seqkit/|RRID:SCR_018926|Used for generating sequencing statistics from Oxford Nanopore raw data.|
|Sniffles|v.2.2|https://github.com/fritzsedlazeck/Sniffles|RRID:SCR_017619|Used to call structural variants from long-read data|
|SpliceAI|v.1.3|https://pypi.org/project/spliceai/|RRID:SCR_024532|Used to predict splice junctions in mRNA.|
|STAR|v.2.7.10|https://github.com/alexdobin/STAR|RRID:SCR_004463|Used to map short-read sequencing files.|
|Stringtie2|v.2.2.1|https://ccb.jhu.edu/software/stringtie/|RRID:SCR_016323|Used for transcript calling and quantification.|
