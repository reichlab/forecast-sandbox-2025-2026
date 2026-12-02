"""Orchestrator for the gbqr_3src_spatial_ar6xm1_nssp pipeline: runs all
component models and the R ensembling/rbind step with one command.

Components (all run concurrently - none of them depend on each other's
output, only the final ensemble step does):
  1. gbqr/    - GBQR 3-source spatial model (state-level forecasts; no US)
  2. gbqr_us/ - GBQR 3-source model, no spatial features (US-level forecast)
  3. ar/ --variant=slsp_shared - AR6_fP_tP_cal_xm1_slsp_shared (NHSN; state + US)
  4. nssp/    - gbqr_4src_nssp ("wk inc flu prop ed visits")
  5. ar/ --variant=slsp_nssp - AR6_fP_tP_cal_xm1_slsp_nssp (NSSP)
  6. 3_ensemble.R - two simple_ensemble()s: gbqr (state) + gbqr_us (US) with
     ar_hosp, published alone to ../../model-output/UMass-gbqr_3src_spatial_ar6xm1/;
     nssp with ar_nssp, published alone to ../../model-output/UMass-gbqr_4src_ar6xm1_nssp/;
     then the two row-bound and published to
     ../../model-output/UMass-gbqr_3src_spatial_ar6xm1_nssp/

Usage (from this directory):
    .venv-gbqr/bin/python main.py --today_date=2026-12-05
    .venv-gbqr/bin/python main.py --today_date=2026-12-05 --short_run

Per-component logs are written to logs/<component>-<reference_date>.log
(gitignored scratch space) so concurrent output doesn't interleave on the
terminal; each is also tailed live with a "[<component>]" prefix.

See README.md for environment setup (three Python venvs, one per idmodels
pin: gbqr/gbqr_us, nssp, and ar).
"""

import datetime
import os
import shutil
import subprocess
import sys
import threading
from pathlib import Path
from typing import Optional

import click
from dateutil import relativedelta

HERE = Path(__file__).resolve().parent
GBQR_VENV_PYTHON = HERE / ".venv-gbqr" / "bin" / "python"
NSSP_VENV_PYTHON = HERE / ".venv-nssp" / "bin" / "python"
AR_VENV_PYTHON = HERE / ".venv-ar" / "bin" / "python"

# NSSP's reporting lag makes some holiday-adjacent reference dates produce
# invalid output; gbqr_4src_nssp's own run-all-forecasts.sh skips these.
# When the ED-visit components fail or are skipped, 3_ensemble.R publishes
# the hosp ensemble alone under the combined model name.
NSSP_KNOWN_INVALID_DATES = {"2025-11-29", "2025-12-27", "2026-01-03"}

# gbqr, gbqr_us, and nssp all fit LightGBM models, which by default use every
# available core; running three of them at once would oversubscribe the
# machine. Cap each to a share of the available cores, leaving the two AR
# fits (one MCMC chain each) out of this split.
_GBQR_STEP_COUNT = 3  # gbqr, gbqr_us, nssp
_CPU_COUNT = os.cpu_count() or 4
_THREADS_PER_GBQR_STEP = max(1, (_CPU_COUNT - 2) // _GBQR_STEP_COUNT)

S3_DATA_RAW = "infectious-disease-data/data-raw/"

# component model_ids under intermediate-output/model-output/, as read by 3_ensemble.R
INTERMEDIATE_MODEL_IDS = ["UMass-gbqr_3src_spatial", "UMass-gbqr_3src", "UMass-AR6_fP_tP_cal_xm1_slsp_shared",
                          "UMass-gbqr_4src_nssp", "UMass-AR6_fP_tP_cal_xm1_slsp_nssp"]


class ComponentRun:
    """One component's subprocess: launches immediately, streams its output
    live to both a per-component log file and the console (prefixed), and
    exposes wait()/returncode like subprocess.Popen."""

    def __init__(self, label: str, cmd: list[str], cwd: Path, log_path: Path, env: Optional[dict] = None):
        self.label = label
        self.log_path = log_path
        full_env = {**os.environ, "PYTHONUNBUFFERED": "1", **(env or {})}
        self.log_file = open(log_path, "w")
        self.proc = subprocess.Popen(
            cmd, cwd=cwd, env=full_env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1,
        )
        self._thread = threading.Thread(target=self._pump, daemon=True)
        self._thread.start()

    def _pump(self):
        for line in self.proc.stdout:
            self.log_file.write(line)
            self.log_file.flush()
            print(f"[{self.label}] {line}", end="")

    def wait(self) -> int:
        returncode = self.proc.wait()
        self._thread.join()
        self.log_file.close()
        return returncode


def _gbqr_step_env():
    # idmodels' bagging uses joblib with n_jobs=-1, which ignores the BLAS-level
    # OMP/MKL/OPENBLAS env vars entirely - LOKY_MAX_CPU_COUNT is the one joblib's
    # default (loky) backend actually respects to cap how many workers -1 means.
    n = str(_THREADS_PER_GBQR_STEP)
    return {
        "OMP_NUM_THREADS": n, "MKL_NUM_THREADS": n, "OPENBLAS_NUM_THREADS": n,
        "LOKY_MAX_CPU_COUNT": n,
    }


def _latest_week(source: str, week_col: str, reference_date: datetime.date) -> tuple[str, datetime.date]:
    """The iddata snapshot the components will read for reference_date (the
    newest one dated on or before it, as iddata picks it) and its newest week."""
    import pandas as pd
    import s3fs

    fs = s3fs.S3FileSystem(anon=True)
    pattern = f"{S3_DATA_RAW}{source}-????-??-??.csv"
    as_of_path = pattern.replace("????-??-??", str(reference_date))
    eligible = sorted(f for f in fs.glob(pattern) if f <= as_of_path)
    if not eligible:
        raise FileNotFoundError(f"no {source} snapshot on or before {reference_date}")
    weeks = pd.read_csv(f"s3://{eligible[-1]}", usecols=[week_col], storage_options={"anon": True})[week_col]
    return eligible[-1].rsplit("/", 1)[-1], pd.to_datetime(weeks).max().date()


def check_data_fresh(reference_date: datetime.date, check_nssp: bool) -> bool:
    """Stop if the NHSN snapshot doesn't reach the week before reference_date
    (e.g. a live run before this week's release is on S3). An NSSP snapshot
    that's behind only skips the ED-visit components, as the hosp ensemble
    still makes sense without them. Returns whether NSSP is fresh."""
    expected = reference_date - datetime.timedelta(days=7)
    name, latest = _latest_week("influenza-nhsn/nhsn", "Week Ending Date", reference_date)
    print(f"NHSN: {name}, latest week {latest}")
    if latest != expected:
        print(f"ERROR: NHSN's latest week is {latest}, expected {expected}", file=sys.stderr)
        sys.exit(1)
    if not check_nssp:
        return False
    name, latest = _latest_week("nssp/nssp", "week_end", reference_date)
    print(f"NSSP: {name}, latest week {latest}")
    if latest != expected:
        print(f"WARNING: NSSP's latest week is {latest}, expected {expected}; skipping the ED-visit components")
        return False
    return True


@click.command()
@click.option(
    "--today_date",
    type=str,
    required=False,
    help="Date to use as effective model run date (YYYY-MM-DD)",
)
@click.option(
    "--short_run",
    is_flag=True,
    help="Perform a short run (fewer quantiles/MCMC draws/bags; for testing only).",
)
def main(today_date: Optional[str] = None, short_run: bool = False):
    """Generate flu predictions from the gbqr_3src_spatial_ar6xm1_nssp pipeline."""
    try:
        today_date = datetime.date.fromisoformat(today_date)
    except (TypeError, ValueError):  # if today_date is None or a bad format
        today_date = datetime.date.today()
    reference_date = today_date + relativedelta.relativedelta(weekday=5)

    short_run_flag = ["--short_run"] if short_run else []

    print(f"Running gbqr_3src_spatial_ar6xm1_nssp pipeline for reference date: {reference_date}")
    print(f"({_CPU_COUNT} CPUs detected; capping each of gbqr/gbqr_us/nssp to {_THREADS_PER_GBQR_STEP} threads)")
    print("=" * 60)

    for python_bin, label in [
        (GBQR_VENV_PYTHON, "gbqr/gbqr_us"),
        (NSSP_VENV_PYTHON, "nssp"),
        (AR_VENV_PYTHON, "ar"),
    ]:
        if not python_bin.exists():
            print(f"ERROR: {label} venv not found at {python_bin}", file=sys.stderr)
            print("See README.md for environment setup.", file=sys.stderr)
            sys.exit(1)

    known_invalid = str(reference_date) in NSSP_KNOWN_INVALID_DATES
    run_nssp = check_data_fresh(reference_date, check_nssp=not known_invalid)

    # remove this date's component outputs from earlier runs (e.g. a --short_run, or an ED-visit run that is
    # skipped this time), so 3_ensemble.R only sees what this run produces
    for model_id in INTERMEDIATE_MODEL_IDS:
        (HERE / "intermediate-output" / "model-output" / model_id / f"{reference_date}-{model_id}.csv").unlink(
            missing_ok=True)

    logs_dir = HERE / "logs"
    logs_dir.mkdir(exist_ok=True)

    print("\nLaunching gbqr, gbqr_us, ar_hosp"
          + (", nssp, ar_nssp" if run_nssp else "") + " concurrently...")
    if known_invalid:
        print(f"  (nssp and ar_nssp skipped: {reference_date} is a known-invalid NSSP reference date, "
              "holiday reporting lag)")

    def ref_args(*extra):
        return ["main.py", *extra, "--today_date", str(reference_date)] + short_run_flag

    runs = [
        ComponentRun("gbqr", [str(GBQR_VENV_PYTHON), *ref_args()], cwd=HERE / "gbqr",
                     log_path=logs_dir / f"gbqr-{reference_date}.log", env=_gbqr_step_env()),
        ComponentRun("gbqr_us", [str(GBQR_VENV_PYTHON), *ref_args()], cwd=HERE / "gbqr_us",
                     log_path=logs_dir / f"gbqr_us-{reference_date}.log", env=_gbqr_step_env()),
        ComponentRun("ar_hosp", [str(AR_VENV_PYTHON), *ref_args("--variant=slsp_shared")], cwd=HERE / "ar",
                     log_path=logs_dir / f"ar_hosp-{reference_date}.log"),
    ]
    if run_nssp:
        runs += [
            ComponentRun("nssp", [str(NSSP_VENV_PYTHON), *ref_args()], cwd=HERE / "nssp",
                         log_path=logs_dir / f"nssp-{reference_date}.log", env=_gbqr_step_env()),
            ComponentRun("ar_nssp", [str(AR_VENV_PYTHON), *ref_args("--variant=slsp_nssp")], cwd=HERE / "ar",
                         log_path=logs_dir / f"ar_nssp-{reference_date}.log"),
        ]

    # the ED-visit components are optional; if either fails, the submission is hosp-only
    required = {"gbqr", "gbqr_us", "ar_hosp"}
    failed_required = []
    for run in runs:
        returncode = run.wait()
        if returncode == 0:
            print(f"\n[{run.label}] finished OK")
        elif run.label in required:
            print(f"\n[{run.label}] FAILED (exit {returncode}) - see {run.log_path}", file=sys.stderr)
            failed_required.append(run.label)
        else:
            print(f"\n[{run.label}] WARNING: failed (exit {returncode}) - see {run.log_path}; "
                  "the combined submission will publish the hosp ensemble alone for this date.")

    if failed_required:
        print(f"\nERROR: required component(s) failed: {', '.join(failed_required)}", file=sys.stderr)
        sys.exit(1)

    print("\nCreating ensemble forecast...")
    rscript_path = shutil.which("Rscript")
    if rscript_path is None:
        print("ERROR: Rscript not found in PATH", file=sys.stderr)
        print("Please ensure R is installed and in your PATH", file=sys.stderr)
        sys.exit(1)

    print(f"Using Rscript: {rscript_path}")
    subprocess.run(
        [rscript_path, "3_ensemble.R", str(reference_date)],
        check=True, cwd=HERE,
    )

    print("\n" + "=" * 60)
    print(f"Pipeline complete for {reference_date}")
    print("Hosp-only output:     ../../model-output/UMass-gbqr_3src_spatial_ar6xm1/")
    print("ED-visit-only output: ../../model-output/UMass-gbqr_4src_ar6xm1_nssp/")
    print("Combined submission:  ../../model-output/UMass-gbqr_3src_spatial_ar6xm1_nssp/")


if __name__ == "__main__":
    main()
