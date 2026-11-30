#!/bin/bash
# Generate NSSP (ED visits) forecasts for 2025/26, sequentially, for the same dates as the hub's other NSSP models
# (e.g. src/AR6_fourierP_thetaP_nssp). The list below holds run (today) dates; main.py moves each to the following
# Saturday, the reference date. Excludes the run dates 2025-11-26, 2025-12-24 and 2025-12-31 (reference dates
# 2025-11-29, 2025-12-27 and 2026-01-03; Thanksgiving, Christmas and New Year's): NSSP's holiday-week reporting lag
# gives invalid output for these reference dates. iddata has NSSP snapshots only from 2025-09-17, so earlier seasons
# can't be run.
# Usage: bash run-all-forecasts-nssp.sh [variant ...]   (default: slsp_nssp slsp_none_nssp)

variants=("$@")
[ ${#variants[@]} -eq 0 ] && variants=(slsp_nssp slsp_none_nssp)

dates=(
  2025-11-19 2025-12-03 2025-12-10 2025-12-17 2026-01-07 2026-01-14 2026-01-21 2026-01-28 2026-02-04 2026-02-11
  2026-02-18 2026-02-25 2026-03-04 2026-03-11 2026-03-18 2026-03-25 2026-04-01 2026-04-08 2026-04-15 2026-04-22
  2026-04-29 2026-05-06 2026-05-13 2026-05-20 2026-05-27
)

for variant in "${variants[@]}"
do
  for date in "${dates[@]}"
  do
    echo "Running variant $variant for date: $date"
    python main.py --variant="$variant" --today_date="$date"
  done
done
