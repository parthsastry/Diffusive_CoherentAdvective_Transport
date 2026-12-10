#!/bin/bash -l
#SBATCH --job-name=eddydiff-fig5_eddy_drift
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=cpu-preempt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Fig. 5 from data/simulation/fields.jld2 (does not rerun the simulation)
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
[[ -f src/eddydiff/paths.py ]] || { echo "Submit from the repository root" >&2; exit 1; }
echo "host: $(hostname)   date: $(date)   job: ${SLURM_JOB_ID:-none}"
which julia && julia --version
export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
julia --project=src/simulation src/figures/fig5_eddy_drift.jl
