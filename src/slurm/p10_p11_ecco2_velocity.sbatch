#!/bin/bash
#SBATCH --job-name=eddydiff-p10_p11_ecco2_velocity
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=500G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# ECCO2: velocity anomalies and their time-RMS on sigma0
source src/slurm/common.sh

python -u src/processing/p10_ecco2_vel_anomalies.py
python -u src/processing/p11_ecco2_rms_vel_sigma.py
