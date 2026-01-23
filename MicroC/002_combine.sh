# Script to combine MicroC reads across replicates
# Updated Jan 2026 

#!/bin/bash
#$ -l mem_free=10G     # job requires up to 1 GiB of RAM per slot
#$ -l scratch=100G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=10:30:00   # job requires up to 24 hours of runtime
#$ -r y               # if job crashes, it should be restarted
#$ -cwd

source_directory="/gladstone/corces/lab/users/smenon/Sequencing/MicroC_DeepSequence/"

# Destination directory to store concatenated files
destination_directory="/gladstone/corces/lab/users/smenon/240725_MicroC/Fastqs_CombinedLanes/"

unique_identifiers=$(find "$source_directory" -type f -name "*_R1_001.fastq.gz" -printf "%f\n" | cut -d'_' -f1-3 | sort -u)

# Loop through each unique identifier and concatenate files
for identifier in $unique_identifiers; do
  echo "Processing identifier: $identifier"
  cat "$source_directory$identifier"*"_R1_001.fastq.gz" > "$destination_directory$identifier"_"R1_001.fastq.gz"
  cat "$source_directory$identifier"*"_R2_001.fastq.gz" > "$destination_directory$identifier"_"R2_001.fastq.gz"
done

