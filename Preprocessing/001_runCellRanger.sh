# Script to run cellranger on 10X multiome fastq files for alignment and processing
# Updated Jan 2026

#!/bin/bash
# Specify name to be used to identify this run
#$ -N runCellRanger
# Specify mailing options: b=beginning, e=end, s=suspended, n=never, a=aborted or suspended
#$ -m n
# This sets the task range in the array from 1 to 25 with a step size of 1
#$ -t 1-650:1
# This sets the maximum number of concurrent tasks to 2, so that no more than 2 jobs will be run at once
#$ -tc 650
# Specify the number of processors for the single job
#$ -pe smp 16
# Specify the queue 

# Change directory to the current 
#$ -cwd

# Specify that bash shell should be used to process this script
#$ -S /bin/bash

# Specify the output file
#$ -o $JOB_NAME_$TASK_ID.out

# Specify the error file
#$ -e $JOB_NAME_$TASK_ID.err

#$ -l mem_free=10G     # job requires up to 1 GiB of RAM per slot
#$ -l scratch=20G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=20:30:00   # job requires up to 24 hours of runtime
#$ -r y               # if job crashes, it should be restarted






readarray -t SAMPLES < samples.txt
readarray -t SAMPLES_N < samples_names.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"
SAMPLE_NAME="${SAMPLES_N[$SGE_TASK_ID -1]}"

input="/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/CSV/"
mdir="/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/Outputs_All/"
cd $mdir

echo "$SAMPLE"
cellranger-arc count --id=$SAMPLE_NAME \
                       --reference=/gladstone/corces/lab/users/smenon/opt/refdata-cellranger-arc-GRCh38-2020-A-2.0.0 \
                       --libraries=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Final/CSV/${SAMPLE}.csv \
                       --jobmode=local --localcores=16 --localmem=120
