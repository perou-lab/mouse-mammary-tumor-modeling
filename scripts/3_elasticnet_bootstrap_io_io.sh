#!/bin/bash
#SBATCH --job-name elasticnet_bootstrap_io_untreated
#SBATCH --cpus-per-task 1
#SBATCH --mem 4G
#SBATCH --partition allnodes
#SBATCH --time=0-01:00:00
#SBATCH --array=1-100%40
#SBATCH --output ./results/elastic_net/io/io/slurm_output/%A_%a.out
#SBATCH --error  ./results/elastic_net/io/io/slurm_error/%A_%a.error

write_dir="./results/elastic_net/io/io/"

mkdir -p "$write_dir"

mkdir -p "${write_dir}/bootstrap"
mkdir -p "${write_dir}/slurm_output"
mkdir -p "${write_dir}/slurm_error"

echo "Start: $(date)"

i_bootstrap=$(printf "%03d" $SLURM_ARRAY_TASK_ID)

rm -rf "${write_dir}/bootstrap/${i_bootstrap}"
mkdir -p "${write_dir}/bootstrap/${i_bootstrap}"

source ~/.bashrc

conda activate r_bioinformatics

Rscript ./scripts/3_elasticnet_bootstrap_io_io.R "${write_dir}/bootstrap/" $i_bootstrap

echo "End:   $(date)"
