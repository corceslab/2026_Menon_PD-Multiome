# Script to run demuxlet on ATAC modality 

#!/bin/bash           # the shell language when run outside of the job scheduler
#                     # lines starting with #$ is an instruction to the job scheduler
#$ -S /bin/bash       # the shell language when run via the job scheduler [IMPORTANT]
#$ -cwd               # job should run in the current working directory
#$ -j y               # STDERR and STDOUT should be joined
#$ -l mem_free=70G     # job requires up to 1 GiB of RAM per slot
#$ -l scratch=10G      # job requires up to 2 GiB of local /scratch space
#$ -l h_rt=24:00:00   # job requires up to 24 hours of runtime
#$ -t 1-514           # array job with 10 tasks (remove first '#' to enable)
#$ -tc 514
#$ -r y               # if job crashes, it should be restarted


readarray -t SAMPLES < samples_atac.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"

DEMUXLET_OUTDIR=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/ATAC_Demuxlet_Outs/${SAMPLE}
mkdir $DEMUXLET_OUTDIR

BAM=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Sorted_ATAC_Bam/${SAMPLE}_sorted.bam
REF=/gladstone/corces/lab/users/smenon/humandb/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
BATCH=${SAMPLE:0:4}

VCF=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Batch_VCFs/VCF_noblacklist_all/${BATCH}_noblacklist.recode.vcf
BARCODES=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Outs/${SAMPLE}/outs/filtered_feature_bc_matrix/barcodes.tsv.gz

singularity exec --bind /gladstone/corces/lab/users/smenon/ /gladstone/corces/lab/users/smenon/Demuxafy.sif popscle dsc-pileup --sam $BAM --vcf $VCF --group-list $BARCODES --out $DEMUXLET_OUTDIR/pileup

FIELD=GT
singularity exec --bind /gladstone/corces/lab/users/smenon/ /gladstone/corces/lab/users/smenon/Demuxafy.sif popscle demuxlet --plp $DEMUXLET_OUTDIR/pileup --vcf $VCF --field $FIELD --group-list $BARCODES --geno-error-coeff 1.0 --geno-error-offset 0.05 --r2-info QD --out $DEMUXLET_OUTDIR/demuxlet

FREEMUXLET_OUTDIR=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Freemuxlet_Outs/${SAMPLE}
# mkdir $FREEMUXLET_OUTDIR
N=12
# singularity exec --bind /gladstone/corces/lab/users/smenon/ /gladstone/corces/lab/users/smenon/Demuxafy.sif popscle freemuxlet --plp $DEMUXLET_OUTDIR/pileup --out $FREEMUXLET_OUTDIR/freemuxlet --group-list $BARCODES --nsample $N

# VCF=/gladstone/corces/lab/users/smenon/PD_WGS/WGS/processed/FINAL_FILES/SNP.recalibrated_99.9_1.vcf.gz
# singularity exec --bind /gladstone/corces/lab/users/smenon/ Demuxafy.sif Assign_Indiv_by_Geno.R -r $VCF -c $FREEMUXLET_OUTDIR/freemuxlet.clust1.vcf.gz -o $FREEMUXLET_OUTDIR

COUNTS=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Outs/${SAMPLE}/outs/filtered_feature_bc_matrix.h5
SCDS_OUTDIR=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Scds_Outs/${SAMPLE}
# mkdir $SCDS_OUTDIR

# singularity exec --bind /gladstone/corces/lab/users/smenon /gladstone/corces/lab/users/smenon/Demuxafy.sif scds.R -o $SCDS_OUTDIR -t $COUNTS


module load r/3

readarray -t SAMPLES < samples_gex.txt
SAMPLE="${SAMPLES[$SGE_TASK_ID -1]}"
BATCH=$(echo $SAMPLE | (cut -d "_" -f 1))

#Redo the GEX Demuxlet
DEMUXLET_OUTDIR=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Deconv/Demuxlet_Outs_GEX/${SAMPLE}
mkdir $DEMUXLET_OUTDIR

BAM=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Sorted_GEX_Bam/${SAMPLE}_sorted.bam
REF=/gladstone/corces/lab/users/smenon/humandb/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
VCF=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Deconv/BatchVCFs/${BATCH}_biallelic_exon.vcf.gz
BARCODES=/gladstone/corces/lab/users/smenon/2304_PDMultiome_Final/Cellranger_Outs/${SAMPLE}/outs/filtered_feature_bc_matrix/barcodes.tsv.gz

singularity exec --bind /gladstone/corces/lab/users/smenon/ /gladstone/corces/lab/users/smenon/Demuxafy.sif popscle dsc-pileup --sam $BAM --vcf $VCF --group-list $BARCODES --out $DEMUXLET_OUTDIR/pileup
FIELD=GT
singularity exec --bind /gladstone/corces/lab/users/smenon/ /gladstone/corces/lab/users/smenon/Demuxafy.sif popscle demuxlet --plp $DEMUXLET_OUTDIR/pileup --vcf $VCF --field $FIELD --group-list $BARCODES --geno-error-coeff 1.0 --geno-error-offset 0.05 --r2-info QD --out $DEMUXLET_OUTDIR/demuxlet
