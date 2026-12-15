#!/bin/bash
#SBATCH --job-name=STARMAP
#SBATCH -e errors_%j.txt
#SBATCH --cpus-per-task=16
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --mem=240G
#SBATCH --array=1-43
#SBATCH --partition=general
#SBATCH --mail-type=ALL
#SBATCH --mail-user=Sydney.Houston@uvm.edu


## change to directory
cd /users/s/r/srhousto/SydHoustonEcoGenomics/Homework/mydata/referencegenome/star_index
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export TMPDIR=/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/Star/tmp

## load software
module load gcc
module load star
module load samtools

READS=/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/fastp
OUT=/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/Star

# Get list of R1 files
R1_LIST=($(ls $READS/*_R1_fastp_trimmed.fastq.gz | sort))
R1=${R1_LIST[$SLURM_ARRAY_TASK_ID-1]}

# Derive R2
R2=${R1/_R1_fastp_trimmed.fastq.gz/_R2_fastp_trimmed.fastq.gz}

##3 = output prefix
SAMPLE=$(basename $R1 _1.fq.gz)

STAR --genomeDir . \
--runThreadN $SLURM_CPUS_PER_TASK \
--readFilesCommand gunzip -c \
--readFilesIn "${R1}" "${R2}" \
--outFileNamePrefix "${OUT}/${SAMPLE}" \
--outSAMtype SAM \
--outStd SAM \
--outSAMunmapped Within \
--outSAMattributes Standard \
--quantMode GeneCounts \
| samtools sort -@ $SLURM_CPUS_PER_TASK \
-o "${OUT}/${SAMPLE}.bam" \
-T "${TMPDIR}/${SAMPLE}.tmp"