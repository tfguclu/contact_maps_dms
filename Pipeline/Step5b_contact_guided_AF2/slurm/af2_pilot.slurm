#!/bin/bash
# Quick 1-domain pilot on acc_debug: 1TUD WT + first 12 mutants (Step 3 + Step 4a) across 4x H100.
# Verifies end-to-end compile-once speed (~3-5 min total) before submitting the 64-domain array.
#
# Submit from MN5_full_AF2_3_dec/:
#   mkdir -p logs && sbatch slurm/af2_pilot.slurm
#
#SBATCH -q acc_debug
#SBATCH -A <account>
#SBATCH -J af2_pilot
#SBATCH --array=0-0
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=00:30:00
#SBATCH -o logs/pilot_%A_%a.out
#SBATCH -e logs/pilot_%A_%a.err

set -u

export ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$ROOT"
mkdir -p logs work_pilot results_pilot

module purge
module load bsc/1.0 openmpi/4.1.5-gcc cuda/12.6 colabfold/1.6.1-conda

ENV=/gpfs/apps/MN5/ACC/MINIFORGE/24.3.0-0/envs/colabfold161
NVLIBS=$(find "$ENV/lib/python3.13/site-packages/nvidia" -maxdepth 2 -name lib -type d | paste -sd:)
if [ -z "$NVLIBS" ]; then echo "ERROR: NVLIBS empty under $ENV"; exit 1; fi
export LD_LIBRARY_PATH="${NVLIBS}:${ENV}/lib:${LD_LIBRARY_PATH:-}"
export PYTHONPATH="${ROOT}/mn5_pydeps:${PYTHONPATH:-}"
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export MPLCONFIGDIR="/tmp/mpl_${SLURM_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-0}"
export PY_BIN="$ENV/bin/python"
export WORK="$ROOT/work_pilot"
export RESULTS="$ROOT/results_pilot"
export LOGS="$ROOT/logs_pilot"
export MAX_MUTANTS=12
export NGPU=4

did=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$ROOT/inputs/pilot_domains.txt")
echo "[$(date)] pilot task $SLURM_ARRAY_TASK_ID -> $did (first $MAX_MUTANTS mutants) on $(hostname)"
nvidia-smi -L
bash "$ROOT/scripts/run_domain.sh" "$did"
