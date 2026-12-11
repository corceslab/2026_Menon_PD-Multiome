# Script to run demuxlet on ATAC modality 

#!/bin/bash           # the shell language when run outside of the job scheduler
#                     # lines starting with #$ is an instruction to the job scheduler
#$ -S /bin/bash       # the shell language when run via the job scheduler [IMPORTANT]
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=70G     # job requires up to 1 GiB of RAM per slot
#$ -l scratch=10G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=24:00:00   # job requires up to 24 hours of runtime
#$ -t 1-514           # array job with 10 tasks (remove first '#' to enable)
#$ -tc 514
#$ -r y               # if job crashes, it should be restarted


## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
## Schedulers copy job scripts to a spool dir, so set PDM_REPO when submitting (qsub -v PDM_REPO=... / sbatch --export=ALL).
PDM_REPO="${PDM_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "$PDM_REPO/config/paths.env"

readarray -t SAMPLES < samples_atac.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"

DEMUXLET_OUTDIR=${PDM_ROOT}/ATAC_Demuxlet_Outs/${SAMPLE}
mkdir $DEMUXLET_OUTDIR

BAM=${PDM_ROOT}/Sorted_ATAC_Bam/${SAMPLE}_sorted.bam
REF=${BROAD_HG38_FASTA}
BATCH=${SAMPLE:0:4}

VCF=${PDM_ROOT}/Batch_VCFs/VCF_noblacklist_all/${BATCH}_noblacklist.recode.vcf
BARCODES=${PDM_ROOT}/Cellranger_Outs/${SAMPLE}/outs/filtered_feature_bc_matrix/barcodes.tsv.gz

singularity exec --bind ${LAB_DIR}/ ${DEMUXAFY_SIF} popscle dsc-pileup --sam $BAM --vcf $VCF --group-list $BARCODES --out $DEMUXLET_OUTDIR/pileup

FIELD=GT
singularity exec --bind ${LAB_DIR}/ ${DEMUXAFY_SIF} popscle demuxlet --plp $DEMUXLET_OUTDIR/pileup --vcf $VCF --field $FIELD --group-list $BARCODES --geno-error-coeff 1.0 --geno-error-offset 0.05 --r2-info QD --out $DEMUXLET_OUTDIR/demuxlet

FREEMUXLET_OUTDIR=${PDM_ROOT}/Freemuxlet_Outs/${SAMPLE}
# mkdir $FREEMUXLET_OUTDIR
N=12
# singularity exec --bind ${LAB_DIR}/ ${DEMUXAFY_SIF} popscle freemuxlet --plp $DEMUXLET_OUTDIR/pileup --out $FREEMUXLET_OUTDIR/freemuxlet --group-list $BARCODES --nsample $N

# VCF=${LAB_DIR}/PD_WGS/WGS/processed/FINAL_FILES/SNP.recalibrated_99.9_1.vcf.gz
# singularity exec --bind ${LAB_DIR}/ Demuxafy.sif Assign_Indiv_by_Geno.R -r $VCF -c $FREEMUXLET_OUTDIR/freemuxlet.clust1.vcf.gz -o $FREEMUXLET_OUTDIR

COUNTS=${PDM_ROOT}/Cellranger_Outs/${SAMPLE}/outs/filtered_feature_bc_matrix.h5
SCDS_OUTDIR=${PDM_ROOT}/Scds_Outs/${SAMPLE}
# mkdir $SCDS_OUTDIR

# singularity exec --bind ${LAB_DIR} ${DEMUXAFY_SIF} scds.R -o $SCDS_OUTDIR -t $COUNTS


module load r/3

readarray -t SAMPLES < samples_gex.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"
BATCH=$(echo $SAMPLE | (cut -d "_" -f 1))

#Redo the GEX Demuxlet
DEMUXLET_OUTDIR=${PDM_ROOT}/Deconv/Demuxlet_Outs_GEX/${SAMPLE}
mkdir $DEMUXLET_OUTDIR

BAM=${PDM_ROOT}/Sorted_GEX_Bam/${SAMPLE}_sorted.bam
REF=${BROAD_HG38_FASTA}
VCF=${PDM_ROOT}/Deconv/BatchVCFs/${BATCH}_biallelic_exon.vcf.gz
BARCODES=${PDM_ROOT}/Cellranger_Outs/${SAMPLE}/outs/filtered_feature_bc_matrix/barcodes.tsv.gz

singularity exec --bind ${LAB_DIR}/ ${DEMUXAFY_SIF} popscle dsc-pileup --sam $BAM --vcf $VCF --group-list $BARCODES --out $DEMUXLET_OUTDIR/pileup
FIELD=GT
singularity exec --bind ${LAB_DIR}/ ${DEMUXAFY_SIF} popscle demuxlet --plp $DEMUXLET_OUTDIR/pileup --vcf $VCF --field $FIELD --group-list $BARCODES --geno-error-coeff 1.0 --geno-error-offset 0.05 --r2-info QD --out $DEMUXLET_OUTDIR/demuxlet
