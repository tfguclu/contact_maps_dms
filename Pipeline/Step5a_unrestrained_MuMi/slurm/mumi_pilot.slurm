#!/bin/bash
# Pilot: 2 small domains (1E0L, 2RRU), wild type + first 30 substitutions each, one ACC node per domain.
# Measures time per system and checks the pipeline end to end.
# Submit from the mn5_mumi folder:   mkdir -p logs && sbatch slurm/mumi_pilot.slurm
#SBATCH -q acc_ehpc
#SBATCH -A <account>
#SBATCH -J mumi_pilot
#SBATCH --array=0-1
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=02:00:00
#SBATCH -o logs/pilot_%A_%a.out
#SBATCH -e logs/pilot_%A_%a.err

module purge
module load openmpi/4.1.5-gcc-mt cuda fftw/3.3.10-gcc-ompi tcl namd/3.0.1-gcc-smp-cuda

export ROOT=$SLURM_SUBMIT_DIR
export WORK=$ROOT/work_pilot RESULTS=$ROOT/results_pilot
export NCPU=80 NGPU=4 NPERGPU=${NPERGPU:-2}
export NAMD_BIN=${NAMD_BIN:-namd3}
# systems are built on the local machine (scripts/build_local.sh) and uploaded as per-domain tarballs
export SKIP_BUILD=1 BUILT=$ROOT/built_pilot
did=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$ROOT/inputs/pilot_domains.txt")
echo "[$(date)] task $SLURM_ARRAY_TASK_ID -> $did on $(hostname)"; nvidia-smi -L
bash "$ROOT/scripts/run_domain.sh" "$did"
