#!/bin/bash
# Submit the full pipeline as a chain of SLURM jobs (each starts only if the
# previous one succeeded). Run from the repository root on a login node:
#
#     bash src/slurm/run_pipeline.sh            # from the archived intermediates
#     bash src/slurm/run_pipeline.sh --from-raw # also re-run processing p01-p12
#     bash src/slurm/run_pipeline.sh --dry-run  # print the sbatch commands only
#
# The default starts from the processed intermediates in data/ (gradients ->
# anomalies -> diffusivities -> deposition -> figures). WARNING: a03 needs
# ~1 TB of memory and ~3 days; pass --skip-a03 to reuse the archived
# FullGlobe_profileAnomalies_v2.nc.
set -euo pipefail
[[ -f src/eddydiff/paths.py ]] || { echo "Run from the repository root" >&2; exit 1; }

FROM_RAW=0; DRY=0; SKIP_A03=0
for arg in "$@"; do
    case $arg in
        --from-raw) FROM_RAW=1 ;;
        --dry-run) DRY=1 ;;
        --skip-a03) SKIP_A03=1 ;;
        *) echo "unknown option $arg" >&2; exit 1 ;;
    esac
done

last=""
submit() {   # submit <job> [after-job-id(s)]; echoes the new job id
    local job=$1 deps=${2:-}
    local dep_flag=()
    [[ -n $deps ]] && dep_flag=(--dependency="afterok:$deps")
    if (( DRY )); then
        echo "sbatch --parsable ${dep_flag[*]} src/slurm/$job.sbatch" >&2
        echo "DRY_$job"
    else
        sbatch --parsable "${dep_flag[@]}" "src/slurm/$job.sbatch"
    fi
}

if (( FROM_RAW )); then
    prof=$(submit p01_merge_argo_profiles)
    prof=$(submit p02_p03_profiles "$prof")
    clim=$(submit p04_p07_climatology)
    ecco=$(submit p08_p09_ecco2)
    ecco=$(submit p10_p11_ecco2_velocity "$ecco")
    gled=$(submit p12_gled_subset)
    last_processing="$prof:$clim:$ecco:$gled"
else
    last_processing=""
fi

grad=$(submit a01_a02_gradients "$last_processing")
if (( SKIP_A03 )); then
    anom=$grad
else
    anom=$(submit a03_salinity_anomalies "$last_processing")
fi
kappa=$(submit a04_a05_diffusivities "$grad:$anom")
diffdep=$(submit a06_diffusive_deposition "$kappa")
advdep=$(submit a07_advective_deposition "$kappa")
figs=$(submit make_figures "$diffdep:$advdep")
echo "Submitted. Final figures job: $figs"
