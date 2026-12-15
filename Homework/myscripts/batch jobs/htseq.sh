AZ#!/bin/bash

#SBATCH --job-name=STAR
#SBATCH -e errors_%j.txt
#SBATCH --account=project_2003522
#SBATCH --cpus-per-task=4
#SBATCH --nodes=1
#SBATCH --time=12:00:00
#SBATCH --mem=30G
#SBATCH --partition=small
#SBATCH --gres=nvme:200
#SBATCH --mail-type=END
#SBATCH --mail-user=daniel.e.sadler@jyu.fi


bam=$1
ref=$2
files=$3

## change to directory
cd /scratch/project_2003522/RNASeq2023/RNA/RNAtrimmed/bamfiles
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export TMPDIR="$LOCAL_SCRATCH"

## load software
module load biokit
module load htseq

## run STAR

htseq-count -m union -f bam ${bam} ${ref} > ${files}
