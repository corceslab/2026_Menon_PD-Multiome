# Script to run alignment of MicroC reads
# Updated Jan 2026

#!/bin/bash           # the shell language when run outside of the job scheduler
#                     # lines starting with #$ is an instruction to the job scheduler
#$ -S /bin/bash       # the shell language when run via the job scheduler [IMPORTANT]
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=1G     # job requires up to 20 GiB of RAM per slot
##$ -l scratch=20G      # job requires up to 20 GiB of local /scratch space
#$ -l h_rt=200:00:00   # job requires up to 24 hours of runtime
#$ -t 9-9           # array job with 10 tasks (remove first '#' to enable)
#$ -tc 43
#$ -r y               # if job crashes, it should be restarted
#$ -pe smp 64

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
## Schedulers copy job scripts to a spool dir, so set PDM_REPO when submitting (qsub -v PDM_REPO=... / sbatch --export=ALL).
PDM_REPO="${PDM_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "$PDM_REPO/config/paths.env"

module load miniconda3
conda activate MicroC
module load CBI
module load samtools 
module load bwa


#UPDATE THIS
REF_GENOME=$GENOMES/hg38/bwa_index/default/hg38.fa
OUT_DIR=${MICROC_RUN_DIR}/QC_Outs_Merged
HG38_GENOME=$GENOMES/hg38/bwa_index/default/hg38.fa
FASTQ_DIR=${MICROC_RUN_DIR}/Fastqs_CombinedLanes/Merged_TechReps
MICROC_CODE_DIR=${LAB_DIR}/MicroC/

#Set the names of the libraries that we are going to do QC and alignment on

readarray -t SAMPLES < samples_merged.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"

#Create the directories
cd $OUT_DIR

# For each sample, do align with dedup and raw, and QC
FASTQ_R1=${FASTQ_DIR}/${SAMPLE}_R1_001.fastq.gz
FASTQ_R2=${FASTQ_DIR}/${SAMPLE}_R2_001.fastq.gz
OUTPUT_NAME=$(echo $SAMPLE | cut -f 1,2,3 -d"_")

bwa mem -5SP -T0 -t64 $REF_GENOME $FASTQ_R1 $FASTQ_R2| pairtools parse --min-mapq 40 --walks-policy 5unique --max-inter-align-gap 30 --nproc-in 64 --nproc-out 64 --chroms-path $HG38_GENOME | pairtools sort --tmpdir=$TEMP_DIR --nproc 30|pairtools dedup --nproc-in 64 --nproc-out 64 --mark-dups --output-stats ${OUTPUT_NAME}_stats.txt|pairtools split --nproc-in 64 --nproc-out 64 --output-pairs ${OUTPUT_NAME}_mapped.pairs --output-sam -|samtools view -bS -@64 | samtools sort -@64 -o ${OUTPUT_NAME}_mapped.PT.bam;samtools index ${OUTPUT_NAME}_mapped.PT.bam


python3 $MICROC_CODE_DIR/Micro-C/get_qc.py -p ${OUTPUT_NAME}_stats.txt > ${OUTPUT_NAME}_qc.txt
