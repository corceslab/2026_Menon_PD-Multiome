# Script used to train bias model
# Updated Jan 2026

#$ -S /bin/bash
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=60G     # job requires up to 1 GiB of RAM per slot
##$ -l scratch=300G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=6:00:00   # job requires up to 24 hours of runtime
#$ -t 1-2           # array job with 10 tasks (remove first '#)

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
## Schedulers copy job scripts to a spool dir, so set PDM_REPO when submitting (qsub -v PDM_REPO=... / sbatch --export=ALL).
PDM_REPO="${PDM_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "$PDM_REPO/config/paths.env"

module load CBI miniconda3/23.5.2-0-py311
module load samtools

conda activate chrombpnet
trap 'conda deactivate' EXIT
module load cuda/11.0
export CUDA_VISIBLE_DEVICES=$SGE_GPU

readarray -t SAMPLES < redo_bias.txt
#SAMPLES=(Astrocytes BC Bregmann.Glia DopaN Endothelial Excitatory LAMP5 Microglia Oligodendrocyte OPC PVALB SST Striatopallidal_MSNs VIP VLMC GC Striatonigral_MSNs TCell)
#SAMPLE=(VLMC)
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"

GENOME=${GENOME_FASTA}
OUTPUT_PREFIX=${SAMPLE}
PEAKS=${PDM_FINAL}/PeakSets/Bed/${SAMPLE}_peak_set.bed
CHROM_SIZES=${PDM_MODEL_TRAINING}/sizes.genome
CHR_FOLD_PATH=${CHROMBPNET_DATA}/splits/fold_0.json
BLACKLIST_REGIONS=${PDM_MODEL_TRAINING}/blacklist.bed.gz
FRAGS=nd_${SAMPLE}.sort.bam
ID_FILE=${PDM_FINAL_SCRIPTS}/ChromatinAccessibility/nd_bams.txt
OUTPUT_FILE=nd_${SAMPLE}_bams.txt
ATAC_DIR=${PDM_FINAL}/ChromatinAccessibility/nd_Merged_Bams

cd ${PDM_FINAL}/Models
mkdir -p ${SAMPLE}
cd ${SAMPLE}

#rm -r ${OUTPUT_PREFIX}_auxiliary
rm -r bias_model_peaks
#rm ${OUTPUT_PREFIX}_negatives.bed


#chrombpnet prep nonpeaks -g $GENOME -o $OUTPUT_PREFIX -p $PEAKS -c $CHROM_SIZES -fl $CHR_FOLD_PATH -br $BLACKLIST_REGIONS
chrombpnet bias pipeline -ibam ${ATAC_DIR}/$FRAGS -d "ATAC" -g $GENOME -c $CHROM_SIZES -p $PEAKS -n ${OUTPUT_PREFIX}_negatives.bed -fl $CHR_FOLD_PATH -b 0.5 -o bias_model_peaks -fp ${OUTPUT_PREFIX}

