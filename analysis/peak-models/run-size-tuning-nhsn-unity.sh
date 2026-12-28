#!/bin/bash
#SBATCH -J peakgb_nhsn
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -p cpu
#SBATCH --constraint=zen3
#SBATCH --exclude=cpu034
#SBATCH -t 12:00:00
#SBATCH --array=0-8
#SBATCH -o logs/slurm-%A_%a.out
#SBATCH -e logs/slurm-%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=nick@umass.edu

# NHSN real-time hindcasts (nhsn_validation.py) of the peakGB size-tuning candidates chosen on ILINet: the live
# configuration (T0) and two size-model variants, for 2023/24, 2024/25 and 2025/26. One task per (model, season), so
# each task's fit time is measured on its own; timings go to nhsn-hindcasts/timings/. NHSN data and vintages are read
# from the iddata S3 bucket as of each reference date. Finished reference dates are skipped (resubmit to fill in).

models=(gbqr__T0 gbqr__Tmed_lr1 gbqr__Tn100lr1)
seasons=(2023/24 2024/25 2025/26)

model="${models[$((SLURM_ARRAY_TASK_ID / ${#seasons[@]}))]}"
season="${seasons[$((SLURM_ARRAY_TASK_ID % ${#seasons[@]}))]}"
echo "task ${SLURM_ARRAY_TASK_ID}: ${model} ${season} on $(hostname), $(date)"

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
../../../.venv/bin/python -W ignore nhsn_validation.py --models "$model" --season "$season" --skip_existing
status=$?
echo "exit ${status}, $(date)"
exit $status
