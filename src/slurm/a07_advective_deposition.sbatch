#!/bin/bash
#SBATCH --job-name=eddydiff-a07_advective_deposition
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=500G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Coherent advective deposition from GLED eddies, 500 m and 1000 m
source src/slurm/common.sh

for D in 500 1000; do python -u src/analysis/a07_advective_deposition.py --eddy-depth $D; done
