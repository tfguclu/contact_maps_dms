#!/bin/bash
# 1-domain pilot for the 640-mutant shuffled AF2 pair_bias control on MareNostrum 5 ACC (acc_debug).
# Runs the 10 selected mutants of AMFR_HUMAN_Tsuboyama_2023_4G3O (or DID=...) through step3_shuf & step4a_shuf,
# reusing the existing WT.pdb from results/<DMS_id>_pdbs.tar.gz.
#
#SBATCH -q acc_debug
#SBATCH -A <account>
#SBATCH -J af2_shuf_p
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=00:30:00
#SBATCH -o logs_shuf640/pilot_%j.out
#SBATCH -e logs_shuf640/pilot_%j.err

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
export MPLCONFIGDIR="/tmp/mpl_${SLURM_JOB_ID:-local}"
export PY_BIN="$ENV/bin/python"
export SHUF_DIR="${SHUF_DIR:-/gpfs/scratch/<account>/shuffle_control_640}"
export WORK="$ROOT/work_shuf640"
export RESULTS="$ROOT/results_shuf640"
export ORIG_RESULTS="$ROOT/results"
export LOGS="$ROOT/logs_shuf640"
export NGPU=4
export CLEAN_WORK=1

DID=${DID:-AMFR_HUMAN_Tsuboyama_2023_4G3O}
echo "[$(date)] AF2 shuf640 pilot: $DID on $(hostname)"
nvidia-smi -L
bash "$ROOT/scripts/run_domain_shuf640.sh" "$DID"
