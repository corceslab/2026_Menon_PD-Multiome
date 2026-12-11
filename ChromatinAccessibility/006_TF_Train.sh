# Script to train TF model, same script used for all 5 folds
# Updated Jan 2026

#$ -S /bin/bash
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=30G     # job requires up to 1 GiB of RAM per slot
##$ -l scratch=300G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=48:00:00   # job requires up to 24 hours of runtime
#$ -t 1-13           # array job with 10 tasks (remove first '#)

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

#readarray -t SAMPLES < ${PDM_ROOT}/featureCounts_ATAC/merged_types.txt
SAMPLES=(Astrocytes DopaN Endothelial Excitatory LAMP5 Microglia Oligodendrocyte OPC PVALB SST Striatopallidal_MSNs VIP Striatonigral_MSNs)
#SAMPLES=(Striatopallidal_MSNs)
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"

dir=${CHROMBPNET_DATA}/downloads
GENOME=${GENOME_FASTA}
OUTPUT_PREFIX=${SAMPLE}_2
PEAKS=${SAMPLE}_peak_set_2.bed
CHROM_SIZES=$PWD/sizes.genome
CHR_FOLD_PATH=${CHROMBPNET_DATA}/splits/fold_0.json
BLACKLIST_REGIONS=${dir}/blacklist.bed.gz
FRAGS=nd_${SAMPLE}_merge.sort.bam


cd ${SAMPLE}

FILE=nd_${SAMPLE}_merge.sort.bam.bai   
if [ -f $FILE ]; then
   echo "File $FILE exists."
else
   echo "File $FILE does not exist."
   samtools merge -b nd_bams.txt -f -o nd_${SAMPLE}_merge.bam
   samtools sort -@4 nd_${SAMPLE}_merge.bam -o nd_${SAMPLE}_merge.sort.bam
   samtools index nd_${SAMPLE}_merge.sort.bam
fi

#rm -r ${OUTPUT_PREFIX}_auxiliary
#rm -r bias_model_peaks

#chrombpnet prep nonpeaks -g $GENOME -o $OUTPUT_PREFIX -p $PEAKS -c $CHROM_SIZES -fl $CHR_FOLD_PATH -br $BLACKLIST_REGIONS
#chrombpnet bias pipeline -ibam $FRAGS -d "ATAC" -g $GENOME -c $CHROM_SIZES -p $PEAKS -n ${OUTPUT_PREFIX}_negatives.bed -fl $CHR_FOLD_PATH -b 0.5 -o bias_model_peaks -fp ${OUTPUT_PREFIX}

chrombpnet pipeline \
        -ibam $FRAGS \
        -d "ATAC" \
        -g $GENOME \
        -c $CHROM_SIZES \
        -p $PEAKS  \
        -n ${OUTPUT_PREFIX}_negatives.bed  \
        -fl $CHR_FOLD_PATH \
        -b ${PDM_ROOT}/nd_training_set/training_data/bias_models/${OUTPUT_PREFIX}_bias.h5 \
        -o chrombpnet_model_fold0/ \
        -fp $OUTPUT_PREFIX

