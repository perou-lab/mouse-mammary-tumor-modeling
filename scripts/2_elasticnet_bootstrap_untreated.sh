#!/bin/bash
#SBATCH --job-name bootstrap_elasticnet
#SBATCH --cpus-per-task 1
#SBATCH --mem 4G
#SBATCH --partition allnodes
#SBATCH --time=0-01:00:00
#SBATCH --array=1-100%25
#SBATCH --output ./results/elastic_net/untreated/mouse/slurm_output/%A_%a.out
#SBATCH --error  ./results/elastic_net/untreated/mouse/slurm_error/%A_%a.error

write_dir="./results/elastic_net/untreated/mouse"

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

Rscript ./scripts/2_elasticnet_bootstrap_untreated.R "${write_dir}/bootstrap/" $i_bootstrap

echo "End:   $(date)"