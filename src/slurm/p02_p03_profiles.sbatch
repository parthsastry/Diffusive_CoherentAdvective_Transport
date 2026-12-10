#!/bin/bash
#SBATCH --job-name=eddydiff-p02_p03_profiles
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=200G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# TEOS-10 for the profiles, then the minimal profile dataset
source src/slurm/common.sh

python -u src/processing/p02_profiles_teos10.py
python -u src/processing/p03_minimal_profile_dataset.py
