#!/bin/bash
#SBATCH --job-name=eddydiff-a06_diffusive_deposition
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Diffusive deposition for 500 m (paper) and 1000 m (sensitivity)
source src/slurm/common.sh

for D in 500 1000; do python -u src/analysis/a06_diffusive_deposition.py --eddy-depth $D; done
