# Sourced by every job in src/slurm/. Submit jobs from the repository root:
#     sbatch src/slurm/<job>.sbatch
# Environment overrides: EDDYDIFF_CONDA_ENV (default FloatAnalysis).
set -euo pipefail

REPO="${SLURM_SUBMIT_DIR:-$(pwd)}"
if [[ ! -f "$REPO/src/eddydiff/paths.py" ]]; then
    echo "Submit from the repository root (sbatch src/slurm/<job>.sbatch)" >&2
    exit 1
fi
cd "$REPO"
mkdir -p logs

echo "host: $(hostname)   date: $(date)   job: ${SLURM_JOB_ID:-none}"
module load conda/latest
conda activate "${EDDYDIFF_CONDA_ENV:-FloatAnalysis}"
module list 2>&1 || true
which python && python --version

export PYTHONPATH="$REPO/src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export NUMBA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
