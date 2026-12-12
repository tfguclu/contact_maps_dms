#!/bin/bash
# Full 64-domain AF2 pair_bias run on MareNostrum 5 ACC:
#   - 64 array tasks (1 domain per task, 1 ACC node = 4x H100 GPUs each)
#   - %4 throttles to 4 nodes in parallel x 16 sequential waves (matches 4x16 design)
#   - Compile-once-per-domain on each GPU, resumable via work/<DMS_id>/worker_<k>.csv
#   - Outputs per domain: results/<DMS_id>.summary.csv + results/<DMS_id>_pdbs.tar.gz
#
# Submit from MN5_full_AF2_3_dec/:
#   mkdir -p logs && sbatch slurm/af2_array.slurm
#
#SBATCH -q acc_ehpc
#SBATCH -A <account>
#SBATCH -J af2_64
#SBATCH --array=0-63%4
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=10:00:00
#SBATCH -o logs/af2_%A_%a.out
#SBATCH -e logs/af2_%A_%a.err

set -u

export ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$ROOT"
mkdir -p logs work results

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
export NGPU=4

did=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$ROOT/inputs/domains.txt")
echo "[$(date)] array task $SLURM_ARRAY_TASK_ID -> $did on $(hostname)"
nvidia-smi -L
bash "$ROOT/scripts/run_domain.sh" "$did"
