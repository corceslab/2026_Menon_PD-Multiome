## Script to create cooler files
# Updated Jan 2026

#$ -S /bin/bash
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=1G     # job requires up to 1 GiB of RAM per slot
##$ -l scratch=300G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=48:00:00   # job requires up to 24 hours of runtime
#$ -t 1-9          # array job with 10 tasks (remove first '#)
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
module load htslib

TH=64
#UPDATE THIS
REF_GENOME=$GENOMES/hg38/bwa_index/default/hg38.fa
OUT_DIR=${MICROC_RUN_DIR}/QC_Outs_Merged
HG38_GENOME=$GENOMES/hg38/bwa_index/default/hg38.fa
FASTQ_DIR=${MICROC_RUN_DIR}/Fastqs_CombinedLanes/Merged_TechReps
MICROC_CODE_DIR=${LAB_DIR}/MicroC/

#Set the names of the libraries that we are going to do QC and alignment on

readarray -t SAMPLES < samples_prefix_2.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"

cd $OUT_DIR

FILE=${SAMPLE}_mapped.pairs.gz     
if [ -f $FILE ]; then
   echo "File $FILE exists."
else
   echo "File $FILE does not exist."
   FILE=${SAMPLE}_mapped.pairs
   bgzip $FILE
   FILE=${SAMPLE}_mapped.pairs.gz
fi

${SOFTWARE_DIR}/pairix/bin/pairix $FILE
cooler cload pairix -p $TH $GENOMES/hg38/fasta/default/hg38.chrom.sizes:1000 $FILE ${SAMPLE}_matrix_1kb.cool
cooler zoomify --balance -p $TH ${SAMPLE}_matrix_1kb.cool
