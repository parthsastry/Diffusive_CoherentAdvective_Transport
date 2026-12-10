#!/bin/bash -l
#SBATCH --job-name=eddydiff-eddy_drift_sim
#SBATCH --account=pi_atandon_umassd_edu
#SBATCH --partition=gpu-highvram
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gpus-per-task=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1000G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Idealised beta-plane eddy (Oceananigans, GPU) for Fig. 5.
# Writes ~1.5 TB (fields.jld2, turbulentFields.jld2) to data/simulation/.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
[[ -f src/eddydiff/paths.py ]] || { echo "Submit from the repository root" >&2; exit 1; }
mkdir -p logs
module load cuda/12.8

export JULIA_PROJECT="$PWD/src/simulation"
export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export JULIA_CPU_TARGET="generic;native"
# Node-local copy of compiled packages speeds up start-up
export JULIA_DEPOT_PATH="$HOME/.julia"
TMPDIR=$(mktemp -d)
mkdir -p "$TMPDIR/compiled"
rsync -au "$JULIA_DEPOT_PATH/compiled" "$TMPDIR/compiled"
export JULIA_DEPOT_PATH="$TMPDIR:$JULIA_DEPOT_PATH"

echo "host: $(hostname)   date: $(date)   job: ${SLURM_JOB_ID:-none}"
echo "CUDA_VISIBLE_DEVICES: ${CUDA_VISIBLE_DEVICES:-unset}"
module list 2>&1 || true
nvidia-smi -L

srun --export=ALL --ntasks=1 --gpus-per-task=1 --cpus-per-task="${SLURM_CPUS_PER_TASK:-1}" \
    julia --threads="${JULIA_NUM_THREADS}" src/simulation/eddyDrift.jl
echo "Simulation finished: $(date)"
