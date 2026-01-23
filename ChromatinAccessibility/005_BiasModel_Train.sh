# Script used to train bias model
# Updated Jan 2026

#$ -S /bin/bash
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=60G     # job requires up to 1 GiB of RAM per slot
##$ -l scratch=300G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=6:00:00   # job requires up to 24 hours of runtime
#$ -t 1-2           # array job with 10 tasks (remove first '#)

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

GENOME=/gladstone/corces/lab/users/smenon/opt/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa
OUTPUT_PREFIX=${SAMPLE}
PEAKS=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/PeakSets/Bed/${SAMPLE}_peak_set.bed
CHROM_SIZES=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/ChromatinAccessibility/ModelTraining/sizes.genome
CHR_FOLD_PATH=/wynton/home/corces/smenon/CBP/chrombpnet/data/splits/fold_0.json
BLACKLIST_REGIONS=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/ChromatinAccessibility/ModelTraining/blacklist.bed.gz
FRAGS=nd_${SAMPLE}.sort.bam
ID_FILE=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Scripts/ChromatinAccessibility/nd_bams.txt
OUTPUT_FILE=nd_${SAMPLE}_bams.txt
ATAC_DIR=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/ChromatinAccessibility/nd_Merged_Bams

cd /gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Final_Objects/Models
mkdir -p ${SAMPLE}
cd ${SAMPLE}

#rm -r ${OUTPUT_PREFIX}_auxiliary
rm -r bias_model_peaks
#rm ${OUTPUT_PREFIX}_negatives.bed


#chrombpnet prep nonpeaks -g $GENOME -o $OUTPUT_PREFIX -p $PEAKS -c $CHROM_SIZES -fl $CHR_FOLD_PATH -br $BLACKLIST_REGIONS
chrombpnet bias pipeline -ibam ${ATAC_DIR}/$FRAGS -d "ATAC" -g $GENOME -c $CHROM_SIZES -p $PEAKS -n ${OUTPUT_PREFIX}_negatives.bed -fl $CHR_FOLD_PATH -b 0.5 -o bias_model_peaks -fp ${OUTPUT_PREFIX}

