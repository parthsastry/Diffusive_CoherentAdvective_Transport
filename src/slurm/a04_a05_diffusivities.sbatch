#!/bin/bash
#SBATCH --job-name=eddydiff-a04_a05_diffusivities
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=500G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# kappa_H on sigma0 (inside/outside eddies), remapped to depth
source src/slurm/common.sh

python -u src/analysis/a04_diffusivities_sigma.py
python -u src/analysis/a05_diffusivities_depth.py
