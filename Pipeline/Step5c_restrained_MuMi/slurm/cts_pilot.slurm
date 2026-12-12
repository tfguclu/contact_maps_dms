#!/bin/bash
# Pilot on MareNostrum 5 ACC (acc_debug, 2h):
# Runs protein_wt + first 15 single mutants (16 systems total) of SPTN1_CHICK_Tsuboyama_2023_1TUD
# across free/cage/step3/step4a directly at K_EDIT=200 (no ramp, no shuffles, automatic exact dedup),
# reusing the pre-built solvated boxes in $BUILT.
#
# Submit from full_mumi_k200/:
#   mkdir -p logs && sbatch slurm/cts_pilot.slurm
# Optional overrides:
#   BUILT=/path/to/mn5_mumi/built PILOT_N=16 sbatch slurm/cts_pilot.slurm
#
#SBATCH -q acc_debug
#SBATCH -A <account>
#SBATCH -J cts200_pilot
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=02:00:00
#SBATCH -o logs/cts200_pilot_%j.out
#SBATCH -e logs/cts200_pilot_%j.err

set -u
export ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$ROOT"
mkdir -p logs work_pilot results_pilot

module purge
module load openmpi/4.1.5-gcc-mt cuda fftw/3.3.10-gcc-ompi tcl namd/3.0.1-gcc-smp-cuda

export NAMD_BIN=${NAMD_BIN:-namd3}
export NGPU=4 NPERGPU=2
export WORK="$ROOT/work_pilot"
export RESULTS="$ROOT/results_pilot"
export BUILT="${BUILT:-$ROOT/built}"
export VARIANTS="free cage step3 step4a"
export K_EDIT=200 K_KEEP=2 K_BB=1 BB_RELEASE=0.1
export MIN0_STEPS=2000 MIN1_STEPS=10000 MIN2_STEPS=5000
export MAX_SYSTEMS=${PILOT_N:-16}
export CLEAN_WORK=0

DID=${DID:-SPTN1_CHICK_Tsuboyama_2023_1TUD}
echo "[$(date)] pilot: $DID, MAX_SYSTEMS=$MAX_SYSTEMS, BUILT=$BUILT, variants=[$VARIANTS], K_EDIT=$K_EDIT on $(hostname)"
nvidia-smi -L
bash "$ROOT/scripts/run_domain.sh" "$DID"
