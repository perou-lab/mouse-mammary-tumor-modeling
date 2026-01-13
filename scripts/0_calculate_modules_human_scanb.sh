#!/bin/bash
#SBATCH --job-name process_scanb
#SBATCH --cpus-per-task 1
#SBATCH --mem 64G
#SBATCH --partition allnodes
#SBATCH --time=0-04:00:00
#SBATCH --output ./slurm_output_%A.out
#SBATCH --error  ./slurm_error_%A.error

echo "Start: $(date)"

source ~/.bashrc

conda activate r_bioinformatics

Rscript ./scripts/0_calculate_modules_human_scanb.R

echo "End:   $(date)"