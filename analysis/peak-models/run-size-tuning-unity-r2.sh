#!/bin/bash
#SBATCH -J peakgb_size2
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -p cpu
#SBATCH --constraint=zen3
#SBATCH -t 16:00:00
#SBATCH --array=0-11
#SBATCH -o logs/slurm-%A_%a.out
#SBATCH -e logs/slurm-%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=nick@umass.edu

# Round two (median start combined with other settings) of the peakGB size-model tuning screen on the ILINet development seasons (validate_ilinet.py --revisions, label @rtrev):
# one task per (variant, season). All tasks run on the same node type (zen3, 8 cores) so fit times are comparable;
# they are written to ilinet-validation/timings/. Run from analysis/peak-models with the venv at ../../../.venv
# (idmodels branch peakgb-size-tuning, lightgbm 4.6.0, numpy 2.3.4). A finished (variant, season) is skipped, so the
# script can be resubmitted to fill in failed tasks.

variants=(
  Tmed_lr1 Tmed_n300lr05 Tmed_n300lr1 Tmed_w10 Tmed_ew25 Tmm_lr1
)
seasons=(2018/19 2019/20)

model="gbqr__${variants[$((SLURM_ARRAY_TASK_ID / ${#seasons[@]}))]}"
season="${seasons[$((SLURM_ARRAY_TASK_ID % ${#seasons[@]}))]}"
echo "task ${SLURM_ARRAY_TASK_ID}: ${model} ${season} on $(hostname), $(date)"

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
../../../.venv/bin/python -W ignore validate_ilinet.py --models "$model" --seasons "$season" --revisions \
  --skip_existing --no_score
status=$?
echo "exit ${status}, $(date)"
exit $status
