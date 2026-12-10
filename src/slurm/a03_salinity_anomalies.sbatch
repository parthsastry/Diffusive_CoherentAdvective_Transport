#!/bin/bash
#SBATCH --job-name=eddydiff-a03_salinity_anomalies
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1000G
#SBATCH --time=72:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Local and eddy-track salinity anomalies (serial, ~3 days)
source src/slurm/common.sh

python -u src/analysis/a03_salinity_anomalies.py
