#!/bin/bash
#SBATCH --job-name=eddydiff-p12_gled_subset
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# GLED catalogues restricted to eddies starting 2004 onwards
source src/slurm/common.sh

python -u src/processing/p12_gled_subset.py
