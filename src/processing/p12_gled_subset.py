#!/usr/bin/env python3
"""
Step p12 - restrict the GLED v1.0 eddy catalogues to the Argo era.

Input : data/GLEDv1.0_LagrangianEddies/eddyinfo/eddy_info_{30,90,180}d.json
Output: data/GLEDv1.0_LagrangianEddies/eddyinfo/eddy_info_{30,90,180}dSubset.json

Keeps eddies with date_start >= 2004-01-01 (start of the Roemmich-Gilson
Argo climatology), preserving the original row index, so that positional
indices into the subset (e.g. the example eddy in Figs. S9-S12) match.

NOTE: this step was originally done interactively; the rule was recovered
by comparing the archived subset files with the full catalogues. It
reproduces the archived 30-day and 180-day subsets exactly. The archived
90-day subset additionally lacks its first 2004 eddy
(2004-01-01_090day_000001, ending at 59 S, 243 E); this does not affect
any figure because that eddy ends outside all Fig. 4 regions.

AUTHOR: Parth Sastry
"""

import argparse

import pandas as pd

from eddydiff import paths

START = pd.Timestamp("2004-01-01")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--durations", type=int, nargs="+", default=list(paths.GLED_DURATIONS_DAYS),
        help="GLED catalogues (eddy lifetimes in days) to subset.",
    )
    args = parser.parse_args()

    for days in args.durations:
        df = pd.read_json(paths.GLED_INFO[days])
        subset = df[pd.to_datetime(df["date_start"]) >= START]
        subset.to_json(paths.GLED_INFO_SUBSET[days])
        print(f"{days:>3} d: kept {len(subset)} of {len(df)} eddies "
              f"-> {paths.GLED_INFO_SUBSET[days].name}")


if __name__ == "__main__":
    main()
