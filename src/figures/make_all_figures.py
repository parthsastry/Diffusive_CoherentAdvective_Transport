#!/usr/bin/env python3
"""
Regenerate every manuscript figure from the archived data products.

Runs each figure script in turn (each in its own process, so memory is
released between figures) and reports failures at the end. Fig. 5 is made by
a Julia script and is included with --julia.

    PYTHONPATH=src python src/figures/make_all_figures.py [--only fig1 figS01] [--julia]

Use a compute node (src/slurm/make_figures.sbatch), not a login node:
several scripts read multi-GB inputs.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]

# key -> command (relative to this directory); order follows the manuscript
JOBS = {
    "fig1": ["fig1_kappa_sigma27.py"],
    "fig2_fig3": ["fig2_fig3_deposition_maps.py", "--eddy-depth", "500"],
    "fig4": ["fig4_eddy_origins.py"],
    "figS01": ["figS01_natre_profile.py"],
    "figS02_S05": ["figS02_S05_deposition_ratios.py", "--eddy-depth", "500"],
    "figS06_S08": ["figS06_S08_cast19209065.py"],
    "figS09_S12": ["figS09_S12_lagrangian_eddy.py"],
    "figS13_S14": ["fig2_fig3_deposition_maps.py", "--eddy-depth", "1000"],
    "figS15": ["figS15_anomaly_vs_distance.py"],
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--only", nargs="+", choices=list(JOBS) + ["fig5"],
                        help="Subset of figures to make.")
    parser.add_argument("--julia", action="store_true",
                        help="Also make Fig. 5 with Julia (needs data/simulation/fields.jld2).")
    args = parser.parse_args()

    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(
        p for p in (str(REPO / "src"), env.get("PYTHONPATH", "")) if p)

    selected = args.only or list(JOBS)
    failed = []
    for key in selected:
        if key == "fig5":
            continue
        cmd = [sys.executable, str(HERE / JOBS[key][0]), *JOBS[key][1:]]
        print(f"\n=== {key}: {' '.join(cmd[1:])}", flush=True)
        if subprocess.run(cmd, env=env).returncode != 0:
            failed.append(key)

    if args.julia or (args.only and "fig5" in args.only):
        cmd = ["julia", f"--project={REPO / 'src' / 'simulation'}",
               str(HERE / "fig5_eddy_drift.jl")]
        print(f"\n=== fig5: {' '.join(cmd)}", flush=True)
        if subprocess.run(cmd, env=env).returncode != 0:
            failed.append("fig5")

    print("\nFailed: " + (", ".join(failed) if failed else "none"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
