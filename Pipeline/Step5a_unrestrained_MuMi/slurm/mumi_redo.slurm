#!/bin/bash
# Rerun of individual systems after the full array (2026-12-02): the 38 namd_failed systems (live logs deleted during
# the run) and the 56 systems rebuilt at the correct residue (built_fix/mismapped_fix.build.tar.gz, unpacked into work/).
# Input: redo_systems.txt, one system folder per line (work/<DMS_id>/<sys>). Same run_system.sh as the array; then the
# affected domains' results/<DMS_id>.status.tsv and results/<DMS_id>.tar.gz are rewritten exactly as run_domain.sh does.
# Submit from the mn5_mumi folder:   sbatch slurm/mumi_redo.slurm
#SBATCH -q acc_ehpc
#SBATCH -A <account>
#SBATCH -J mumi_redo
#SBATCH -N 1
#SBATCH -n 80
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:4
#SBATCH --time=01:00:00
#SBATCH -o logs/mumi_redo_%j.out
#SBATCH -e logs/mumi_redo_%j.err
module purge
module load openmpi/4.1.5-gcc-mt cuda fftw/3.3.10-gcc-ompi tcl namd/3.0.1-gcc-smp-cuda
set -u
ROOT=$SLURM_SUBMIT_DIR; cd "$ROOT"
export SCRIPTS=$ROOT/scripts TOPPAR=$ROOT/toppar MIN_STEPS=10000
NGPU=4; NW=8; PPT=10; NAMD_BIN=${NAMD_BIN:-namd3}
L=$ROOT/redo_systems.txt; n=$(grep -c . "$L"); echo "[$(date)] $n systems on $(hostname)"; nvidia-smi -L
for k in $(seq 0 $((NW - 1))); do
  c0=$((k * PPT)); c1=$((c0 + PPT - 1))
  ( export NAMD_CMD="$NAMD_BIN +p$PPT +pemap $c0-$c1 +commap $c0 +setcpuaffinity +devices $((k % NGPU))"
    awk -v k=$k -v nw=$NW 'NF && (NR - 1) % nw == k' "$L" | while read -r s; do bash "$SCRIPTS/run_system.sh" "$ROOT/$s"; done ) &
done
wait
for did in $(awk -F/ 'NF{print $2}' "$L" | sort -u); do
  D=$ROOT/work/$did
  printf 'system\tstatus\tn_protein_atoms\tmin_seconds\tmin_last_step\tmin_last_potential\tmin_last_gradient\tsp_BOND\tsp_ANGLE\tsp_DIHED\tsp_IMPRP\tsp_ELECT\tsp_VDW\tsp_POTENTIAL\n' > "$ROOT/results/$did.status.tsv"
  cat "$D"/protein_*/status.tsv >> "$ROOT/results/$did.status.tsv" 2>/dev/null
  (cd "$D" && find . -name '*_min_protein.pdb' | sort > pack.txt && tar czf "$ROOT/results/$did.tar.gz" -T pack.txt)
  echo "[$(date)] $did: $(grep -c $'\tok\t' "$ROOT/results/$did.status.tsv") ok of $(($(wc -l < "$ROOT/results/$did.status.tsv") - 1))"
done
echo "[$(date)] redo: $(for s in $(cat "$L"); do cut -f2 "$ROOT/$s/status.tsv"; done | sort | uniq -c | tr '\n' ' ')"
