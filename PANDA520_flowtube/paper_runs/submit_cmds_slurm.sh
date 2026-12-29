#!/bin/bash
# Generic Slurm array job for the command files in paper_runs/: task i runs line i+1 of $CMDFILE
# (one python command per line, run from PANDA520_flowtube/), each in its own scratch copy so the
# warm-start files of different tasks cannot mix. New Export_files results are copied back to $SRCDIR.
#
# Adapt the settings marked ADAPT (account, partition, Python environment, paths), then submit from
# PANDA520_flowtube/ (N = number of lines in the command file):
#   mkdir -p logs
#   sbatch --array=0-$((N-1)) --export=ALL,CMDFILE=paper_runs/cmds_xxx.txt paper_runs/submit_cmds_slurm.sh
#
# The isoprene runs (cmds_final_*, cmds_photolysis_test, cmds_CO_test) took ~11 min each on 24 cores
# (AMD EPYC 9335); the SA runs ~1 min.
#SBATCH --account=YOUR_ACCOUNT          # ADAPT
#SBATCH --job-name=marforce
#SBATCH --partition=small               # ADAPT
#SBATCH --time=0-06:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=32G
#SBATCH --nodes=1
#SBATCH --output=logs/log_cmds_%A_%a.out

SRCDIR=${SRCDIR:-$SLURM_SUBMIT_DIR}                           # PANDA520_flowtube/ (submit from there)
SCRATCH_RUNS=${SCRATCH_RUNS:-$SRCDIR/../runs}                 # ADAPT: fast scratch space for working copies
# ADAPT: load your Python environment (Python >= 3.10 with numpy, scipy, pandas, numba, numbalsoda)
# module load python-data/3.10
# source /path/to/venv/bin/activate

CMD=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$SRCDIR/$CMDFILE")

export NUMBA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMBA_CACHE_DIR=${NUMBA_CACHE_DIR:-$SCRATCH_RUNS/numba_cache}
export PYTHONUNBUFFERED=1
export PYTHONFAULTHANDLER=1
mkdir -p $NUMBA_CACHE_DIR

WORKDIR=$SCRATCH_RUNS/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
rm -rf $WORKDIR
mkdir -p $WORKDIR
rsync -a --exclude='Export_files' --exclude='logs' --exclude='__pycache__' \
    $SRCDIR/ $WORKDIR/ || { echo "code copy failed (quota?)"; exit 1; }
mkdir -p $WORKDIR/Export_files
cd $WORKDIR
export PYTHONPATH="$(pwd):$PYTHONPATH"

copy_back() {
    rsync -a --exclude='warmstart_*' --exclude='*_summary.csv' \
        $WORKDIR/Export_files/ $SRCDIR/Export_files/ \
        && cd $SCRATCH_RUNS && rm -rf $WORKDIR   # results copied back: remove the working copy
}
trap copy_back EXIT SIGTERM

echo "task=$SLURM_ARRAY_TASK_ID job=$SLURM_ARRAY_JOB_ID cpus=$SLURM_CPUS_PER_TASK start=$(date)"
echo "cmd: $CMD"
eval "$CMD"
status=$?
echo "end=$(date) exit=$status"
exit $status
