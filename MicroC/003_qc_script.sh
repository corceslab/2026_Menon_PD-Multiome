# Script for MicroC QC
# Updated Jan 2026

#!/bin/bash           # the shell language when run outside of the job scheduler
#                     # lines starting with #$ is an instruction to the job scheduler
#$ -S /bin/bash       # the shell language when run via the job scheduler [IMPORTANT]
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=10G     # job requires up to 20 GiB of RAM per slot
#$ -l scratch=20G      # job requires up to 20 GiB of local /scratch space
#$ -l h_rt=200:00:00   # job requires up to 24 hours of runtime
#$ -t 2-3           # array job with 10 tasks (remove first '#' to enable)
#$ -tc 43
#$ -r y               # if job crashes, it should be restarted
#$ -pe smp 6


#'''Things to do before running this script

#conda create --name MicroC

#conda config --add channels defaults
#conda config --add channels conda-forge
#conda config --add channels bioconda
#conda install pysam
#pip install tabulate
#conda install -c bioconda deeptools
#conda install preseq
#conda install -c conda-forge -c bioconda pairtools
#'''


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
OUT_DIR=${MICROC_RUN_DIR}/QC_Outs
HG38_GENOME=$GENOMES/hg38/bwa_index/default/hg38.fa
FASTQ_DIR=${MICROC_RUN_DIR}/Fastqs_CombinedLanes/
MICROC_CODE_DIR=${LAB_DIR}/MicroC/

#Set the names of the libraries that we are going to do QC and alignment on

readarray -t SAMPLES < samples_redo.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"

#Create the directories
cd $OUT_DIR
mkdir preseq_outs
mkdir qc_outs
mkdir dedup_bam
mkdir raw_bam

# For each sample, do align with dedup and raw, and QC
FASTQ_R1=${FASTQ_DIR}/${SAMPLE}_R1_001.fastq.gz
FASTQ_R2=${FASTQ_DIR}/${SAMPLE}_R2_001.fastq.gz
OUTPUT_NAME=$(echo $SAMPLE | cut -f 1,2,3 -d"_")
	
cd dedup_bam
bwa mem -5SP -T0 -t6 $REF_GENOME $FASTQ_R1 $FASTQ_R2| pairtools parse --min-mapq 40 --walks-policy 5unique --max-inter-align-gap 30 --nproc-in 6 --nproc-out 6 --chroms-path $HG38_GENOME | pairtools sort --tmpdir=$TEMP_DIR --nproc 6|pairtools dedup --nproc-in 6 --nproc-out 6 --mark-dups --output-stats ${OUTPUT_NAME}_stats.txt|pairtools split --nproc-in 6 --nproc-out 6 --output-pairs ${OUTPUT_NAME}_mapped.pairs --output-sam -|samtools view -bS -@6 | samtools sort -@6 -o ${OUTPUT_NAME}_mapped.PT.bam;samtools index ${OUTPUT_NAME}_mapped.PT.bam
	
cd .. 
cd raw_bam
bwa mem -5SP -T0 -t6 $REF_GENOME $FASTQ_R1 $FASTQ_R2| pairtools parse --min-mapq 40 --walks-policy 5unique --max-inter-align-gap 30 --nproc-in 6 --nproc-out 6 --chroms-path $HG38_GENOME | pairtools sort --tmpdir=$TEMP_DIR --nproc 6|pairtools split --nproc-in 6 --nproc-out 6 --output-pairs ${OUTPUT_NAME}_raw_mapped.pairs --output-sam -| samtools view -bS -@6 | samtools sort -@6 -o ${OUTPUT_NAME}_raw_mapped.PT.bam;samtools index ${OUTPUT_NAME}_raw_mapped.PT.bam

cd ..
	
python3 $MICROC_CODE_DIR/Micro-C/get_qc.py -p dedup_bam/${OUTPUT_NAME}_stats.txt > qc_outs/${OUTPUT_NAME}_qc.txt
preseq lc_extrap -bam -pe -extrap 2.1e9 -step 1e8 -seg_len 1000000000 -output preseq_outs/${OUTPUT_NAME}_out.preseq raw_bam/${OUTPUT_NAME}_raw_mapped.PT.bam
