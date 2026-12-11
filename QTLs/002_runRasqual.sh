# Script to run RASQUAL on SGE server
# Updated Jan 2026

#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -j y
#$ -l mem_free=2G
#$ -l h_vmem=2G
#$ -l scratch=30G
#$ -l h_rt=12:00:00
#$ -pe smp 4
#$ -t 1-310
#$ -tc 10000
#$ -o log
#$ -e log

# Load required module
## ---- project paths: every hard-coded path lives in config/paths.env (see README) ----
## Schedulers copy job scripts to a spool dir, so set PDM_REPO when submitting (qsub -v PDM_REPO=... / sbatch --export=ALL).
PDM_REPO="${PDM_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source "$PDM_REPO/config/paths.env"

module load htslib

# Configuration
celltype="Microglia"
cd ${PDM_FINAL}/QTLs/caQTLs/${celltype}
param_file="rasqual.${celltype}.missing.input.txt"
Y="cell_type.counts.bin"
K="cell_type.size_factors.bin"
X="X.bin"
vcf_file="${celltype}.AS.filtered.out.recode.vcf.gz"
out_dir="${celltype}_output_nofix"
results_file="${out_dir}/rasqual_results.txt"
window_size=20000
THREADS=4

# Get number of samples
N_SAMPLE=$(wc -l < samples_include.txt)

# Create output directory
mkdir -p "$out_dir"

# Create a task-specific results file
task_results="${out_dir}/results_missing_${SGE_TASK_ID}.txt"

# Calculate which lines to process
n_lines=$(wc -l < "$param_file")
chunk_size=1000
start_line=$(( (SGE_TASK_ID - 1) * chunk_size + 1 ))
end_line=$(( SGE_TASK_ID * chunk_size ))

# Debug output
echo "Processing task ${SGE_TASK_ID}"
echo "Start line: ${start_line}"
echo "End line: ${end_line}"
echo "Total lines in file: ${n_lines}"

# Ensure we don't go past the end of the file
if [ $start_line -gt $n_lines ]; then
    echo "Start line ${start_line} exceeds file length ${n_lines}, exiting"
    exit 0
fi
if [ $end_line -gt $n_lines ]; then
    end_line=$n_lines
fi

# Process only the lines for this task
for (( i=start_line; i<=end_line; i++ )); do
    param=($(sed "${i}q;d" "$param_file"))
    
    if [[ ${#param[@]} -eq 0 ]]; then
        continue
    fi
    
    gene_id=${param[0]}
    gene_name=${param[1]}
    region=${param[2]}
    n_rsnp=${param[3]}
    n_fsnp=${param[4]}
    exon_start_positions=${param[5]}
    exon_end_positions=${param[6]}
    feat_id=$(grep -n "$gene_id" cell_type.counts.txt | cut -d":" -f1)
    
    echo "Processing $gene_id ($gene_name) at line $i"
    
    # Extract VCF data first
    vcf_temp="${out_dir}/vcf_${SGE_TASK_ID}_${i}.txt"
    tabix "$vcf_file" "$region" > "$vcf_temp"
    
    # Run RASQUAL if VCF data exists
    if [[ -s "$vcf_temp" ]]; then
        ${SOFTWARE_DIR}/rasqual/bin/rasqual \
            -y "$Y" \
            -k "$K" \
            -x "$X" \
            -n "$N_SAMPLE" \
            -j "$feat_id" \
            -l "$n_rsnp" \
            -m "$n_fsnp" \
            -s "$exon_start_positions" \
            -e "$exon_end_positions" \
            --imputation-quality 0.8 \
            --imputation-quality-fsnp 0.8 \
            --cis-window-size "$window_size" \
            -f "$gene_name" --no-posterior-update\
            --n_threads $THREADS \
            -t -p 9 \
            --force \
            -v < "$vcf_temp" |
            awk -v gid="$gene_id" -v gname="$gene_name" \
            '{print gid "\t" gname "\t" $0}' \
            >> "$task_results"
    fi
    rm -f "$vcf_temp"
done

# After all tasks are complete, combine results
if [ $SGE_TASK_ID -eq 310 ]; then
    echo '#!/bin/bash' > ${out_dir}/combine_results.sh
    echo "cat ${out_dir}/results_*.txt > ${results_file}" >> ${out_dir}/combine_results.sh
    echo "rm ${out_dir}/results_*.txt" >> ${out_dir}/combine_results.sh
    chmod +x ${out_dir}/combine_results.sh
    qsub -hold_jid $JOB_ID ${out_dir}/combine_results.sh
fi
