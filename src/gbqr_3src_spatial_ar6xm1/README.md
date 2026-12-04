# GBQR 3-source spatial x AR6 ensemble, + gbqr_4src_nssp (production)

Production pipeline for the UMass-flusion submission from 2026-12-05 on, replacing `src/gbqr_3src_spatial_wisar`. For
hospitalizations it is candidate A of PR #88 (`src/gbqr_ar6xm1_ensembles`): the previous submission with the holiday AR
model `AR6_fP_tP_cal_xm1_slsp_shared` in place of WISAR6. ED visits are unchanged from the previous submission:
`gbqr_4src_nssp` alone (see "Why not the ED-visit ensemble" below).

Two published models:

- **`UMass-gbqr_3src_spatial_ar6xm1`** (target `wk inc flu hosp`): an equally weighted quantile average of
  - **GBQR 3-source spatial** (`gbqr/`), state level only (the wave features are state-level only), and
  - **GBQR 3-source** (`gbqr_us/`), the same GBQR without spatial features, used only for the US, with
  - **AR6_fP_tP_cal_xm1_slsp_shared** (`ar/`), state and US.
- **`UMass-gbqr_3src_spatial_ar6xm1_nssp`**: the above row-bound with **gbqr_4src_nssp** (`nssp/`, target
  `wk inc flu prop ed visits`), which is not blended with anything. This is the file submitted to FluSight as
  `UMass-flusion`.

`3_ensemble.R` builds both. For hospitalizations, every location must have both components, or the step stops. ED-visit
locations with NA values are dropped with a message. When `nssp` has no output for the reference date, the combined file
has hospitalizations only.

`UMass-gbqr_3src_spatial_ar6xm1` already holds a backfill for 2023/24 to 2025/26, built from existing component outputs
by `src/gbqr_ar6xm1_ensembles` (see its README). Reference dates from 2026-12-05 on come from this pipeline.

This directory is self-contained: each component's code is copied in rather than shelling out to its sibling `src/`
directory, so it keeps working if those change.

- `gbqr/`, `gbqr_us/`, `nssp/`: copied unchanged from `src/gbqr_3src_spatial_wisar/`.
- `ar/main.py`: copied from `src/AR6_fourierP_holiday_sl/main.py`, keeping only the `slsp_shared` variant, writing to
  `intermediate-output/`, and without that directory's holdout guard. The guard (`LAST_REFERENCE_DATE`) blocked 2026/27
  while that season was held out of model development; running this pipeline for a 2026/27 date unblinds the season
  for this model.

## Why not the ED-visit ensemble

Candidate A also replaced `gbqr_4src_nssp` with `UMass-gbqr_4src_ar6xm1_nssp`, its average with the AR model fit to NSSP
(`AR6_fP_tP_cal_xm1_slsp_nssp`). FluSight rejects `wk inc flu prop ed visits` values above 0.25, and that AR model's
upper quantiles go far above it:

- 2026-12-05 run: the ensemble had 29 values above 0.25 in 17 states. The AR model's 99% quantiles reached 0.88
  (Delaware) and 0.89 (Wyoming), against season highs of about 0.11 and 0.08. Its horizon-3 medians were often about
  twice GBQR's.
- 2025/26 backfill: the AR model went above 0.25 on 15 of 25 reference dates, with 99% quantiles up to 1.0. The
  ensemble went above 0.25 on 8 of 25 dates. `gbqr_4src_nssp` alone never went above 0.215.

The sandbox hub has no such cap, so its validation didn't catch this.

## Data

Every component reads point-in-time data from reichlab's `iddata` (on S3), with `as_of` = the reference date, so each
run needs network access to S3. Before launching anything, `main.py` checks the NHSN and NSSP snapshots the components
will read (the newest one dated on or before the reference date, as iddata picks them):

- If NHSN's newest week isn't the week before the reference date (for example, a live run before this week's release
  is on S3), it stops.
- If NSSP's is behind, it skips `nssp` and the submission has hospitalizations only.

## Python environments

Three venvs, one per idmodels pin:

- `.venv-gbqr/` (`requirements-gbqr.txt`, idmodels `bffe814c`): `gbqr/` and `gbqr_us/`.
- `.venv-nssp/` (`requirements-nssp.txt`, idmodels `a8ad6840`): `nssp/`.
- `.venv-ar/` (`requirements-ar.txt`, idmodels `262c341a`): `ar/`. This is reichlab/idmodels PR 49 (`sigma-level`),
  which pins reichlab/sarix PR 19 (`elr/sigma-level`). **Neither is merged yet**; update the pin when they are.

All three need Python >= 3.11 (macOS's system `python3` is too old; use e.g. Homebrew's `python3.12`).

```bash
for v in gbqr nssp ar; do
  python3.12 -m venv .venv-$v && .venv-$v/bin/python -m pip install -r requirements-$v.txt
done
Rscript -e "renv::restore()"
```

On Mac, you may also need `brew install libomp` for LightGBM (used by GBQR).

## Running

`main.py` only needs `click` and `python-dateutil` (plus `s3fs`/`pandas` for the data check), all in `.venv-gbqr`. It
runs each component with that component's own venv:

```bash
.venv-gbqr/bin/python main.py --today_date=2026-12-05
.venv-gbqr/bin/python main.py --today_date=2026-12-05 --short_run   # testing only
```

The four components run concurrently, then `3_ensemble.R` runs. `gbqr`, `gbqr_us` and `ar` are required; if `nssp`
fails, the pipeline logs a warning and publishes hospitalizations only. `nssp` is skipped for the known-invalid NSSP
reference dates 2025-11-29, 2025-12-27 and 2026-01-03 (`NSSP_KNOWN_INVALID_DATES`).

Each component's output goes to `intermediate-output/model-output/` (gitignored); `main.py` first deletes that
reference date's files there, so a leftover file from an earlier run (such as a `--short_run`) can't be ensembled.
Each component's output is tailed to the console with a `[label]` prefix and written to
`logs/<component>-<reference_date>.log`.

GBQR fits use LightGBM, which uses every core by default, so `main.py` caps each of `gbqr`/`gbqr_us`/`nssp` to a third
of the cores left after the AR fit. The AR fit (JAX) is not capped and uses every core while it runs, which slows the
GBQR fits; the 2026-12-05 run took about 3 hours (with a second AR fit for NSSP, since removed), against about 1h45m
for `gbqr_3src_spatial_wisar`. The spatial GBQR's feature step (about 1 hour, single-threaded, also in `--short_run`)
is the longest part.

## Files

- `main.py`: orchestrator; runs the four components and the R ensemble step for one reference date.
- `gbqr/main.py`, `gbqr_us/main.py`, `nssp/main.py`: GBQR components (see above).
- `ar/main.py`: AR6_fP_tP_cal_xm1_slsp_shared.
- `3_ensemble.R`: builds the hosp ensemble and the combined submission file.
- `requirements-{gbqr,nssp,ar}.txt`: pip requirements for each venv.
- `renv.lock`, `.Rprofile`, `renv/`: R environment for the ensemble step (copied from `src/gbqr_3src_spatial_wisar`).
