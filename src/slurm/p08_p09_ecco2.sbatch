#!/bin/bash
#SBATCH --job-name=eddydiff-p08_p09_ecco2
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=500G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# ECCO2: merge monthly fields (+TEOS-10), coarsen to 1 degree
source src/slurm/common.sh

python -u src/processing/p08_ecco2_merge.py
python -u src/processing/p09_ecco2_downsample.py
