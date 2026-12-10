#!/bin/bash
#SBATCH --job-name=eddydiff-check_scripts
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Import / --help check of every pipeline and figure script (no data processed)
source src/slurm/common.sh

python -u src/check_scripts.py
