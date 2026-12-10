#!/bin/bash
#SBATCH --job-name=eddydiff-make_figures
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# All Python paper figures from the archived products (Fig. 5: fig5_eddy_drift.sbatch)
source src/slurm/common.sh

python -u src/figures/make_all_figures.py "$@"
