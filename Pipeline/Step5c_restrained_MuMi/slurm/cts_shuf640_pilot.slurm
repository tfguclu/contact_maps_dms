#!/bin/bash
# 1-domain pilot for the 640-mutant shuffled Constrained MuMi control on MareNostrum 5 ACC (acc_debug).
# Runs the 10 selected mutants of AMFR_HUMAN_Tsuboyama_2023_4G3O (or DID=...) through step3_shuf & step4a_shuf.
#
#SBATCH -q acc_debug
#SBATCH -A <account>
#SBATCH -J mumi_shuf_p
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

DID=${DID:-AMFR_HUMAN_Tsuboyama_2023_4G3O}
echo "[$(date)] MuMi shuf640 pilot: $DID on $(hostname)"
nvidia-smi -L
bash "$ROOT/scripts/run_domain_shuf640.sh" "$DID"
