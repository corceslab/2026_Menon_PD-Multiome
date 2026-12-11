# Script to run scds for doublet removal on RNA modality 
# Updated Jan 2026

#!/bin/bash           # the shell language when run outside of the job scheduler
#                     # lines starting with #$ is an instruction to the job scheduler
#$ -S /bin/bash       # the shell language when run via the job scheduler [IMPORTANT]
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=5G     # job requires up to 1 GiB of RAM per slot
#$ -l scratch=40G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=2:00:00   # job requires up to 24 hours of runtime
#$ -t 1-642           # array job with 10 tasks (remove first '#' to enable)
#$ -tc 642
#$ -r y               # if job crashes, it should be restarted

## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
## Schedulers copy job scripts to a spool dir, so set PDM_REPO when submitting (qsub -v PDM_REPO=... / sbatch --export=ALL).
PDM_REPO="${PDM_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "$PDM_REPO/config/paths.env"

readarray -t BARCODE_FILES < Cellbender_barcodes_file.txt
readarray -t SAMPLES < all_samples.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"
BARCODE="${BARCODE_FILES[$SGE_TASK_ID -1]}"
SCDS_OUTDIR=${PDM_ROOT}/Curated_Final/QC/scds_filtered/${SAMPLE}
mkdir $SCDS_OUTDIR
COUNTS=${PDM_ROOT}/Cellranger_Final/Outputs_All/${SAMPLE}/outs/raw_feature_bc_matrix.h5
singularity exec --bind ${LAB_DIR}/ ${DEMUXAFY_SIF} scds.R -o $SCDS_OUTDIR -t $COUNTS -b $BARCODE






