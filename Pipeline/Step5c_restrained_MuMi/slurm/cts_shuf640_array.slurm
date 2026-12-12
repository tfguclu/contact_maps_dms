#!/bin/bash
# Full 64-domain (640-mutant) shuffled Constrained MuMi control on MareNostrum 5 ACC (acc_ehpc).
# 8 array tasks x 8 domains per task = 64 domains (10 mutants/domain = 640 mutants total).
# Outputs go to results_shuf640/ (never touches existing results/).
#
#SBATCH -q acc_ehpc
#SBATCH -A <account>
#SBATCH -J mumi_shuf640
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
module load openmpi/4.1.5-gcc-mt cuda fftw/3.3.10-gcc-ompi tcl namd/3.0.1-gcc-smp-cuda

export SHUF_DIR="${SHUF_DIR:-/gpfs/scratch/<account>/shuffle_control_640}"
export NAMD_BIN=${NAMD_BIN:-namd3}
export NGPU=4 NPERGPU=2
export WORK="$ROOT/work_shuf640"
export RESULTS="$ROOT/results_shuf640"
export ORIG_RESULTS="$ROOT/results"
export BUILT="${BUILT:-$ROOT/built}"
export VARIANTS="step3_shuf step4a_shuf"
export K_EDIT=200 K_KEEP=2 K_BB=1 BB_RELEASE=0.1
export MIN0_STEPS=2000 MIN1_STEPS=10000 MIN2_STEPS=5000
export CLEAN_WORK=1

CHUNK=${CHUNK:-8}
START=$((SLURM_ARRAY_TASK_ID * CHUNK + 1))
END=$((START + CHUNK - 1))
echo "[$(date)] MuMi shuf640 chunk $SLURM_ARRAY_TASK_ID: domains $START..$END on $(hostname)"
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
