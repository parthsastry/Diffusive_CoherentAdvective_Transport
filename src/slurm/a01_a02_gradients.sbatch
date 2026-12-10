#!/bin/bash
#SBATCH --job-name=eddydiff-a01_a02_gradients
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=250G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Time-mean climatology gradients on depth and sigma0 levels
source src/slurm/common.sh

python -u src/analysis/a01_gradients_depth.py
python -u src/analysis/a02_gradients_sigma.py
