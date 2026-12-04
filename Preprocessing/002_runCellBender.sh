# Script to run cellbender for ambient RNA removal and cell calling
# Updated Jan 2026

#!/bin/bash           # the shell language when run outside of the job scheduler
#                     # lines starting with #$ is an instruction to the job scheduler
#$ -S /bin/bash       # the shell language when run via the job scheduler [IMPORTANT]
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=10G     # job requires up to 1 GiB of RAM per slot
#$ -l scratch=50G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=5:00:00   # job requires up to 24 hours of runtime
#$ -t 1-44           # array job with 10 tasks (remove first '#' to enable)
#$ -tc 44
#$ -r y               # if job crashes, it should be restarted

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
## Schedulers copy job scripts to a spool dir, so set PDM_REPO when submitting (qsub -v PDM_REPO=... / sbatch --export=ALL).
PDM_REPO="${PDM_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "$PDM_REPO/config/paths.env"

deactivate


conda activate cellbender-gpu
module load cuda
export CUDA_VISIBLE_DEVICES=$SGE_GPU


readarray -t SAMPLES < complete_sample.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"

cd CellBender/Redo
mkdir ${SAMPLE}
cd ${SAMPLE}

FILE=${SAMPLE}_cellbender_filtered_v5.h5 
if [ ! -f $FILE ]
then
    cellbender remove-background \
    --input ${PDM_ROOT}/Cellranger_Final/Outputs_All/${SAMPLE}/outs/raw_feature_bc_matrix.h5 \
    --output ${SAMPLE}_cellbender_v5.h5 \
    --exclude-feature-types Peaks --cuda  --fpr 0.01  --epochs 200 --expected-cells 40000 --total-droplets-included 100000 --learning-rate  0.000025
else
    echo "Cellbender done -- skipping "
fi


cellbender remove-background \
    --input ${PDM_ROOT}/Cellranger_Final/Outputs_All/${SAMPLE}/outs/raw_feature_bc_matrix.h5 \
    --output ${SAMPLE}_cellbender_v6.h5 \
    --exclude-feature-types Peaks --cuda  --fpr 0.01  --epochs 200 --expected-cells 40000 --total-droplets-included 60000 --learning-rate  0.000025

