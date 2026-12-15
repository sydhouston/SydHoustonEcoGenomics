#!/bin/bash
#SBATCH --job-name=FeatureCounts
#SBATCH -e errors_%j.txt
#SBATCH --cpus-per-task=4
#SBATCH --nodes=1
#SBATCH --time=4:00:00
#SBATCH --mem=80G
#SBATCH --partition=general
#SBATCH --mail-type=ALL
#SBATCH --mail-user=Sydney.Houston@uvm.edu

# Load modules 
module load subread/2.0.8

# Define directories
BAM_DIR=/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/Star/

GTF=/users/s/r/srhousto/SydHoustonEcoGenomics/Homework/mydata/referencegenome/genomic.gtf
OUT_DIR=/gpfs1/home/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/featureCounts

mkdir -p $OUT_DIR

featureCounts \
    -T 4 \
    -p --countReadPairs \
    -s 0 \
    -a $GTF \
    -o $OUT_DIR/gene_counts.txt \
    $BAM_DIR/*.bam