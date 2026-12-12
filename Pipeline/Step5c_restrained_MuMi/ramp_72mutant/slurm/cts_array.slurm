#!/bin/bash
# Restrained minimisation of the opt_set mutants on MareNostrum 5 ACC: 6 array tasks (one protein per task,
# 1 ACC node = 4x H100 each), 8 NAMD workers per node. Minimisation only, no MD.
#
# Submit from contact_to_structure_mumi/ after uploading built/ :
#   mkdir -p logs && sbatch slurm/cts_array.slurm
#
#SBATCH -q acc_ehpc
#SBATCH -A <account>
#SBATCH -J cts_mumi
#SBATCH --array=0-5
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=06:00:00
#SBATCH -o logs/cts_%A_%a.out
#SBATCH -e logs/cts_%A_%a.err

set -u
export ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$ROOT"
mkdir -p logs work results

module purge
module load openmpi/4.1.5-gcc-mt cuda fftw/3.3.10-gcc-ompi tcl namd/3.0.1-gcc-smp-cuda

export NAMD_BIN=${NAMD_BIN:-namd3}
export NGPU=4 NPERGPU=2
export VARIANTS="free cage step3 step4a step3_shuf step4a_shuf"
export K_EDIT_LIST="10 50 200" K_BB=1

pdb=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$ROOT/inputs/proteins.txt")
echo "[$(date)] array task $SLURM_ARRAY_TASK_ID -> $pdb on $(hostname)"
nvidia-smi -L
bash "$ROOT/scripts/run_domain.sh" "$pdb"
