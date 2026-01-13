#!/bin/bash
#SBATCH --job-name biomarker_io_genes
#SBATCH --cpus-per-task 1
#SBATCH --mem 64G
#SBATCH --partition allnodes
#SBATCH --time=0-04:00:00
#SBATCH --output ./slurm_output_%A.out
#SBATCH --error  ./slurm_error_%A.error

echo "Start: $(date)"

source ~/.bashrc

conda activate r_bioinformatics

Rscript ./scripts/4_biomarker_io_analysis_genes.R

echo "End:   $(date)"