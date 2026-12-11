# Script to run TensorQTL on SGE server across cell types
# Updated Jan 2026

#!/bin/bash
#$ -S /bin/bash
#$ -N tensorQTL_job
#$ -t 1-16
#$ -cwd
#$ -j y
#$ -o logs/tensorQTL_job_$TASK_ID.log
#$ -e logs/tensorQTL_job_$TASK_ID.err
#$ -l h_rt=24:00:00
#$ -l mem_free=2G
#$ -pe smp 6


## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
## Schedulers copy job scripts to a spool dir, so set PDM_REPO when submitting (qsub -v PDM_REPO=... / sbatch --export=ALL).
PDM_REPO="${PDM_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "$PDM_REPO/config/paths.env"

module load miniconda3
conda activate tensorqtl

# Create logs directory if it doesn't exist
mkdir -p logs

# Define all cell types
CELLTYPES=(
    "Capillary"
    "Chandelier"
)

# Define covariate values
COVARIATES=(10 20 30 40 50 60 70 80)

# Calculate cell type index and covariate index from task ID
# We have 20 cell types and 8 covariates, so 160 total combinations
let "CELLTYPE_IDX = (SGE_TASK_ID - 1) / 8"
let "COV_IDX = (SGE_TASK_ID - 1) % 8"

# Get the specific cell type and covariate for this task
CELLTYPE="${CELLTYPES[$CELLTYPE_IDX]}"
COV_NUM="${COVARIATES[$COV_IDX]}"

cd $CELLTYPE
# Print job information
echo "Running job $SGE_TASK_ID"
echo "Cell type: $CELLTYPE"
echo "Covariate number: PC$COV_NUM"
echo "Current working directory: $(pwd)"
echo "Hostname: $(hostname)"
echo "Date: $(date)"

# Define the results filename format
RESULTS_FILE="${CELLTYPE}_PC${COV_NUM}_tensorQTL.txt"

# Define output file to check (based on the actual output pattern)
OUTPUT_FILE="${RESULTS_FILE}.cis_qtl.txt.gz"

# Check if the output file exists
if [ -f "$OUTPUT_FILE" ]; then
    echo "Output file '$OUTPUT_FILE' already exists. Skipping TensorQTL run for ${CELLTYPE} PC${COV_NUM}."
    exit 0
else
    echo "Output file '$OUTPUT_FILE' not found. Running TensorQTL command for ${CELLTYPE} PC${COV_NUM}..."
    
    # Run the TensorQTL command
    python -m tensorqtl \
        ${PDM_ROOT}/WGS/Genotype/Ancestry_PCs/BANNER.PASS.ID \
        ${CELLTYPE}.bed.gz \
        $RESULTS_FILE \
        --covariates ${COV_NUM}_${CELLTYPE}_cov.tsv \
        --window 1000000 \
        --permutations 10000 \
        --mode cis \
        --maf_threshold 0.05 \
        --cis_output cis_permutations
    
    # Check if the command succeeded
    if [ $? -eq 0 ]; then
        echo "TensorQTL analysis for ${CELLTYPE} PC${COV_NUM} completed successfully."
    else
        echo "TensorQTL analysis for ${CELLTYPE} PC${COV_NUM} failed. Please check the error messages above."
        exit 1
    fi
fi

echo "TensorQTL analysis for ${CELLTYPE} PC${COV_NUM} finished at $(date)"
