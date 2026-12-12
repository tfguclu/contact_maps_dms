#!/bin/bash
# Pilot on acc_debug: one protein (1TUD by default), four chosen systems (the WT box and one mutant from each
# opt_set category), every variant except step4a_shuf, across the full K_EDIT ramp.
# Checks the restraint machinery, the ramp and the per-system timing before the full array.
#
#   mkdir -p logs && sbatch slurm/cts_pilot.slurm
#
#SBATCH -q acc_debug
#SBATCH -A <account>
#SBATCH -J cts_pilot
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=02:00:00
#SBATCH -o logs/cts_pilot_%j.out
#SBATCH -e logs/cts_pilot_%j.err

set -u
export ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$ROOT"
mkdir -p logs work_pilot results_pilot

module purge
module load openmpi/4.1.5-gcc-mt cuda fftw/3.3.10-gcc-ompi tcl namd/3.0.1-gcc-smp-cuda

export NAMD_BIN=${NAMD_BIN:-namd3}
export NGPU=4 NPERGPU=1      # 4 systems: one worker per GPU, 20 cores each
export WORK="$ROOT/work_pilot" RESULTS="$ROOT/results_pilot"
export VARIANTS="free cage step3 step4a step3_shuf"
export K_EDIT_LIST="10 50 200" K_BB=1
PDB=${PDB:-1TUD}
# one system of each kind rather than the first few alphabetically: the WT box, and one mutant from each
# of the three opt_set categories
export ONLY_SYSTEMS=${ONLY_SYSTEMS:-"1TUD__wt 1TUD__Y26S_step3_reached 1TUD__V22T_step4a_reached 1TUD__D27F_step4b_reached"}

echo "[$(date)] pilot: $PDB, systems [$ONLY_SYSTEMS], variants [$VARIANTS] on $(hostname)"
nvidia-smi -L
bash "$ROOT/scripts/run_domain.sh" "$PDB"
