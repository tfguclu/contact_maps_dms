#!/bin/bash
# Full run: one array task per domain (64), one MareNostrum 5 ACC node each (80 cores, 4 H100).
# NAMD3 CUDA build in GPU-offload mode (not GPU-resident; minimization needs the non-resident path).
# Submit from the mn5_mumi folder:   mkdir -p logs && sbatch slurm/mumi_array.slurm
#SBATCH -q acc_ehpc
#SBATCH -A <account>
#SBATCH -J mumi64
#SBATCH --array=0-63
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=3-00:00:00
#SBATCH -o logs/mumi_%A_%a.out
#SBATCH -e logs/mumi_%A_%a.err

module purge
module load openmpi/4.1.5-gcc-mt cuda fftw/3.3.10-gcc-ompi tcl namd/3.0.1-gcc-smp-cuda

export ROOT=$SLURM_SUBMIT_DIR
export NCPU=80 NGPU=4 NPERGPU=${NPERGPU:-2}        # 8 NAMD workers x 10 cores, 2 per GPU
export NAMD_BIN=${NAMD_BIN:-namd3}
# systems are built on the local machine (scripts/build_local.sh) and uploaded as per-domain tarballs
export SKIP_BUILD=1 BUILT=$ROOT/built
did=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$ROOT/inputs/domains.txt")
echo "[$(date)] task $SLURM_ARRAY_TASK_ID -> $did on $(hostname)"; nvidia-smi -L
bash "$ROOT/scripts/run_domain.sh" "$did"
