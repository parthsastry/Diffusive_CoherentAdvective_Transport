#!/bin/bash
#SBATCH --job-name=eddydiff-p04_p07_climatology
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=500G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# RG climatology: merge extensions, monthly depth and sigma0 grids, 1-year smoothing
source src/slurm/common.sh

python -u src/processing/p04_merge_rg_climatology.py
python -u src/processing/p05_rg_monthly_depth.py
python -u src/processing/p06_rg_monthly_sigma.py
python -u src/processing/p07_smooth_climatology.py
