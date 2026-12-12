#!/bin/bash
# Full 64-domain constrained MuMi minimization on MareNostrum 5 ACC:
#   - 64 array tasks (1 domain = 1 ACC node = 80 cores + 4x H100, 8 NAMD3 GPU-offload workers/node)
#   - Direct K_EDIT=200 (no 10->50->200 ramp, no shuffles), variants: free, cage, step3, step4a
#   - Automatic exact dedup (213,647 NAMD runs covering all 263,676 logical rows = 65,887 mutants + 64 WT)
#   - Reuses existing pre-built solvated boxes from $BUILT/<DMS_id>.build.tar.gz (zero VMD rebuild)
#   - Publishes 3 files per finished domain in results/ and cleans work/<DMS_id> to protect GPFS inodes
#
# Submit from full_mumi_k200/ (after symlinking built/ -> ../mn5_mumi/built or setting BUILT=...):
#   mkdir -p logs && sbatch slurm/cts_array.slurm
# Re-run a subset of failed/timed-out tasks:
#   sbatch --array=3,17 slurm/cts_array.slurm
#
#SBATCH -q acc_ehpc
#SBATCH -A <account>
#SBATCH -J cts200_64
#SBATCH --array=0-63
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=24:00:00
#SBATCH -o logs/cts200_%A_%a.out
#SBATCH -e logs/cts200_%A_%a.err

set -u
export ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$ROOT"
mkdir -p logs work results

module purge
module load openmpi/4.1.5-gcc-mt cuda fftw/3.3.10-gcc-ompi tcl namd/3.0.1-gcc-smp-cuda

export NAMD_BIN=${NAMD_BIN:-namd3}
export NGPU=4 NPERGPU=2
export WORK="$ROOT/work"
export RESULTS="$ROOT/results"
export BUILT="${BUILT:-$ROOT/built}"
export VARIANTS="free cage step3 step4a"
export K_EDIT=200 K_KEEP=2 K_BB=1 BB_RELEASE=0.1
export MIN0_STEPS=2000 MIN1_STEPS=10000 MIN2_STEPS=5000
export CLEAN_WORK=${CLEAN_WORK:-1}

did=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$ROOT/inputs/domains.txt")
if [ -z "$did" ]; then
  echo "ERROR: empty domain id for SLURM_ARRAY_TASK_ID=$SLURM_ARRAY_TASK_ID" >&2
  exit 1
fi
echo "[$(date)] array task $SLURM_ARRAY_TASK_ID -> $did (BUILT=$BUILT, K_EDIT=$K_EDIT) on $(hostname)"
nvidia-smi -L
bash "$ROOT/scripts/run_domain.sh" "$did"
