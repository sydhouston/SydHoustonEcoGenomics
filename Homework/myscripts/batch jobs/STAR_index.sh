#!/bin/bash
#SBATCH --job-name=STAR
#SBATCH -e errors_%j.txt
#SBATCH --cpus-per-task=16
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --mem=240G
#SBATCH --partition=general
#SBATCH --mail-type=ALL
#SBATCH --mail-user=Sydney.Houston@uvm.edu

## change to directory
cd /users/s/r/srhousto/SydHoustonEcoGenomics/Homework/mydata/referencegenome
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export TMPDIR="$LOCAL_SCRATCH"

## load software
module load gcc
module load star

mkdir star_index

## run STAR
STAR \
--runMode genomeGenerate \
--genomeDir star_index \
--genomeFastaFiles GCF_052040795.2_GRCz13ab_genomic.fna \
--runThreadN 8 \
--sjdbGTFfile genomic.gff \
--sjdbGTFtagExonParentTranscript Parent 

