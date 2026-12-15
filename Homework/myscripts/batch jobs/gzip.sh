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

