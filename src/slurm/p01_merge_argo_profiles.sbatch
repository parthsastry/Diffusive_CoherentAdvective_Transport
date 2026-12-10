#!/bin/bash
#SBATCH --job-name=eddydiff-p01_merge_argo_profiles
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=500G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Merge Simoes-Sousa background/matched T,S profiles
source src/slurm/common.sh

python -u src/processing/p01_merge_argo_profiles.py
