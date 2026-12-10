#!/usr/bin/env python3
"""
Smoke check of the code base: import every library module and pipeline /
figure script (without running it), call --help on every command-line
script, and list the canonical data files. No data are processed.

Run on a compute node: sbatch src/slurm/check_scripts.sbatch
"""

from __future__ import annotations

import importlib
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent
LIBRARY = ["eddydiff.paths", "eddydiff.grid", "eddydiff.mld", "eddydiff.teos10",
           "eddydiff.regions", "eddydiff.plotting"]
SCRIPTS = sorted([*SRC.glob("processing/p[0-9][0-9]_*.py"),
                  *SRC.glob("analysis/a[0-9][0-9]_*.py"),
                  *SRC.glob("figures/*.py")])


def main() -> int:
    failures = []
    for name in LIBRARY:
        try:
            importlib.import_module(name)
            print(f"ok      import {name}")
        except Exception as exc:  # noqa: BLE001
            failures.append(name)
            print(f"FAILED  import {name}: {exc!r}")

    env = dict(os.environ, PYTHONPATH=str(SRC))
    for script in SCRIPTS:
        rel = script.relative_to(SRC)
        spec = importlib.util.spec_from_file_location(f"_check_{script.stem}", script)
        try:
            spec.loader.exec_module(importlib.util.module_from_spec(spec))
        except Exception as exc:  # noqa: BLE001
            failures.append(str(rel))
            print(f"FAILED  import {rel}: {exc!r}")
            continue
        has_cli = "argparse" in script.read_text()
        if has_cli:
            proc = subprocess.run([sys.executable, str(script), "--help"], env=env,
                                  capture_output=True, text=True, timeout=300)
            if proc.returncode != 0:
                failures.append(str(rel))
                print(f"FAILED  --help {rel}: {proc.stderr.strip().splitlines()[-1:]}")
                continue
        print(f"ok      {rel}" + ("  (--help)" if has_cli else ""))

    print()
    subprocess.run([sys.executable, "-m", "eddydiff.paths", "--check"], env=env)
    print("\nFailures: " + (", ".join(failures) if failures else "none"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
