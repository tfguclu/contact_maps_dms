#!/bin/bash
# Full 64-domain (640-mutant) shuffled AF2 pair_bias control on MareNostrum 5 ACC (acc_ehpc).
# 8 array tasks x 8 domains per task = 64 domains (10 mutants/domain = 640 mutants total).
# Outputs go to results_shuf640/ (never touches existing results/).
#
#SBATCH -q acc_ehpc
#SBATCH -A <account>
#SBATCH -J af2_shuf640
#SBATCH --array=0-7%4
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=03:00:00
#SBATCH -o logs_shuf640/shuf640_%A_%a.out
#SBATCH -e logs_shuf640/shuf640_%A_%a.err

set -u

export ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$ROOT"
mkdir -p logs_shuf640 work_shuf640 results_shuf640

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
export SHUF_DIR="${SHUF_DIR:-/gpfs/scratch/<account>/shuffle_control_640}"
export WORK="$ROOT/work_shuf640"
export RESULTS="$ROOT/results_shuf640"
export ORIG_RESULTS="$ROOT/results"
export LOGS="$ROOT/logs_shuf640"
export NGPU=4
export CLEAN_WORK=1

CHUNK=${CHUNK:-8}
START=$((SLURM_ARRAY_TASK_ID * CHUNK + 1))
END=$((START + CHUNK - 1))
echo "[$(date)] AF2 shuf640 chunk $SLURM_ARRAY_TASK_ID: domains $START..$END on $(hostname)"
nvidia-smi -L

FAIL=0
for idx in $(seq "$START" "$END"); do
  did=$(sed -n "${idx}p" "$SHUF_DIR/inputs/domains.txt")
  [ -n "$did" ] || continue
  echo "[$(date)] === [$idx/64] $did ==="
  if ! bash "$ROOT/scripts/run_domain_shuf640.sh" "$did"; then
    echo "[$(date)] ERROR: $did failed" >&2
    FAIL=1
  fi
done
echo "[$(date)] Chunk $SLURM_ARRAY_TASK_ID finished (FAIL=$FAIL)"
exit "$FAIL"
