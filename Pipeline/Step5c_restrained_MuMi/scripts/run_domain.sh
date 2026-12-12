#!/bin/bash
# One domain on one MareNostrum 5 ACC node (80 cores, 4x H100):
#   1) Unpack pre-built solvated boxes from $BUILT/<DMS_id>.build.tar.gz (reuses mn5_mumi/built/)
#   2) Run every system (protein_wt + all measured single mutants) across 8 NAMD3 GPU-offload workers
#      at K_EDIT=200 (direct, no ramp, no shuffles), with automatic exact dedup
#   3) Collect <DMS_id>.status.tsv, archive <DMS_id>.structures.tar.gz, run cts_analyze.py -> <DMS_id>.analysis.csv
#   4) Clean $WORK/<DMS_id> when 100% ok and CLEAN_WORK=1 so GPFS keeps only 3 files per finished domain
#
# Usage: run_domain.sh DMS_ID
set -u
did=$1
: "${ROOT:?set ROOT to the full_mumi_k200 folder}"
: "${WORK:=$ROOT/work}"; : "${RESULTS:=$ROOT/results}"; : "${TOPPAR:=$ROOT/toppar}"
: "${BUILT:=$ROOT/built}"
: "${NCPU:=${SLURM_CPUS_ON_NODE:-80}}"; : "${NGPU:=4}"; : "${NPERGPU:=2}"
: "${PPT:=$((NCPU / (NGPU * NPERGPU)))}"
: "${NAMD_BIN:=namd3}"
: "${PY:=/gpfs/apps/MN5/ACC/MINIFORGE/24.3.0-0/envs/colabfold161/bin/python}"
[ -x "$PY" ] || PY=python3
"$PY" -c 'import numpy, pandas' 2>/dev/null || { echo "ERROR: $PY lacks numpy/pandas; set PY= to an interpreter that has them" >&2; exit 1; }

export SCRIPTS=$ROOT/scripts TOPPAR PY
export VARIANTS=${VARIANTS:-"free cage step3 step4a"}
export K_EDIT=${K_EDIT:-200} K_KEEP=${K_KEEP:-2} K_BB=${K_BB:-1} BB_RELEASE=${BB_RELEASE:-0.1}
export MIN0_STEPS=${MIN0_STEPS:-2000} MIN1_STEPS=${MIN1_STEPS:-10000} MIN2_STEPS=${MIN2_STEPS:-5000}
: "${MAX_SYSTEMS:=0}"; : "${ONLY_SYSTEMS:=}"; : "${CLEAN_WORK:=1}"

k_tag=$(printf 'k%03d' "$K_EDIT")

for f in par_all36_carb.prm par_all36_cgenff.prm par_all36_lipid.prm par_all36_na.prm par_all36_prot.prm \
         toppar_water_ions_namd.str; do
  [ -f "$TOPPAR/$f" ] || { echo "ERROR: missing $TOPPAR/$f" >&2; exit 1; }
done
mkdir -p "$WORK" "$RESULTS"

# Fast-skip already published full domain
if [ "$MAX_SYSTEMS" -eq 0 ] && [ -z "$ONLY_SYSTEMS" ] \
   && [ -s "$RESULTS/$did.status.tsv" ] && [ -s "$RESULTS/$did.structures.tar.gz" ] && [ -s "$RESULTS/$did.analysis.csv" ]; then
  echo "[$(date)] $did: already complete in $RESULTS, skipping"
  exit 0
fi

D=$WORK/$did
if [ ! -d "$D" ]; then
  [ -f "$BUILT/$did.build.tar.gz" ] || {
    echo "ERROR: missing $BUILT/$did.build.tar.gz (point BUILT= to mn5_mumi/built or symlink built/)" >&2
    exit 1
  }
  echo "[$(date)] $did: unpack $BUILT/$did.build.tar.gz"
  tar xzf "$BUILT/$did.build.tar.gz" -C "$WORK" --exclude='._*' --exclude='*/._*' || exit 1
fi

# Always put protein_wt first so MAX_SYSTEMS pilots include WT + mutants
: > "$D/systems.txt"
[ -d "$D/protein_wt" ] && echo "$D/protein_wt" >> "$D/systems.txt"
ls -d "$D"/protein_res*_mutated 2>/dev/null | sort >> "$D/systems.txt"

if [ -n "$ONLY_SYSTEMS" ]; then
  : > "$D/systems.trim"
  for want in $ONLY_SYSTEMS; do grep -x ".*/$want" "$D/systems.txt" >> "$D/systems.trim" || true; done
  mv "$D/systems.trim" "$D/systems.txt"
elif [ "$MAX_SYSTEMS" -gt 0 ]; then
  head -n "$MAX_SYSTEMS" "$D/systems.txt" > "$D/systems.trim" && mv "$D/systems.trim" "$D/systems.txt"
fi

n=$(wc -l < "$D/systems.txt" | tr -d ' ')
NW=$((NGPU * NPERGPU))
echo "[$(date)] $did: $n systems x [$VARIANTS] @ K_EDIT=$K_EDIT, $NW workers ($NPERGPU/GPU) x $PPT cores"

rm -f "$D"/runlist_*
"$PY" - "$D/systems.txt" "$NW" "$D/runlist_" <<'PY'
import sys
lines = [l for l in open(sys.argv[1]).read().splitlines() if l]
k = int(sys.argv[2])
for i in range(min(k, len(lines))):
    open(f'{sys.argv[3]}{i:03d}', 'w').write('\n'.join(lines[i::k]) + '\n')
PY

k=0
for list in $(ls "$D"/runlist_* | sort); do
  c0=$((k * PPT)); c1=$((c0 + PPT - 1))
  ( export NAMD_CMD="$NAMD_BIN +p$PPT +pemap $c0-$c1 +commap $c0 +setcpuaffinity +devices $((k % NGPU))"
    while read -r sysdir; do
      [ -n "$sysdir" ] || continue
      bash "$SCRIPTS/run_system.sh" "$did" "$sysdir"
    done < "$list" ) &
  k=$((k + 1))
done
wait

echo "[$(date)] $did: collect status & verify"
status_part="$RESULTS/$did.status.tsv.part"
printf 'system\tvariant\tk_edit\tstatus\tmin1_last_step\tmin1_potential\tmin1_grad_target\tmin2_last_step\tmin2_potential\tmin2_grad_target\tmin1_BOND\tmin1_ANGLE\tmin1_DIHED\tmin1_IMPRP\tmin1_ELECT\tmin1_VDW\tmin1_POTENTIAL\tmin2_BOND\tmin2_ANGLE\tmin2_DIHED\tmin2_IMPRP\tmin2_ELECT\tmin2_VDW\tmin2_POTENTIAL\n' > "$status_part"
while read -r sysdir; do
  [ -f "$sysdir/status.tsv" ] && cat "$sysdir/status.tsv" >> "$status_part"
done < "$D/systems.txt"
mv "$status_part" "$RESULTS/$did.status.tsv"

n_rows=$(( $(wc -l < "$RESULTS/$did.status.tsv" | tr -d ' ') - 1 ))
n_ok=$(awk -F'\t' 'NR>1 && $4=="ok"' "$RESULTS/$did.status.tsv" | wc -l | tr -d ' ')
n_fail=$((n_rows - n_ok))
n_done=0
while read -r sysdir; do
  [ -s "$sysdir/done.flag" ] && n_done=$((n_done + 1))
done < "$D/systems.txt"
echo "[$(date)] $did: systems done=$n_done/$n, status rows=$n_rows (ok=$n_ok, failed=$n_fail) -> $RESULTS/$did.status.tsv"

# Archive extracted protein PDBs + restraints.summary
( cd "$D" && find . -path "*/runs/*/${k_tag}/*" \
      \( -name 'min1_protein.pdb' -o -name 'min2_protein.pdb' -o -name 'restraints.summary' \) \
      -print | sort > "$D/.pack.txt" ) || true
npack=$(wc -l < "$D/.pack.txt" | tr -d ' ')
if [ "$npack" -gt 0 ] && ( cd "$D" && tar czf "$RESULTS/$did.structures.tar.gz.part" -T .pack.txt ); then
  mv "$RESULTS/$did.structures.tar.gz.part" "$RESULTS/$did.structures.tar.gz"
  echo "[$(date)] $did: archived $npack files -> $RESULTS/$did.structures.tar.gz"
else
  rm -f "$RESULTS/$did.structures.tar.gz.part"
  echo "[$(date)] $did: WARNING no structures archived (found $npack files)" >&2
fi

full_mode=0
[ "$MAX_SYSTEMS" -eq 0 ] && [ -z "$ONLY_SYSTEMS" ] && full_mode=1
all_complete=0
[ "$n_done" -eq "$n" ] && [ "$n_fail" -eq 0 ] && [ "$n_ok" -gt 0 ] && all_complete=1

# Run per-domain analysis right on the node
# In full mode, publish results/<DMS_id>.analysis.csv only on 100% completion so partial runs
# are flagged by Slurm (exit 1) and automatically resume on resubmission instead of fast-skipping.
out_csv="$RESULTS/$did.analysis.csv"
if [ "$full_mode" -eq 1 ] && [ "$all_complete" -eq 0 ]; then
  out_csv="$RESULTS/$did.analysis.partial.csv"
  rm -f "$RESULTS/$did.analysis.csv"
fi
echo "[$(date)] $did: run cts_analyze.py -> $out_csv"
"$PY" "$SCRIPTS/cts_analyze.py" --only "$did" --work "$WORK" --results "$RESULTS" --out "$out_csv" || {
  echo "[$(date)] $did: ERROR cts_analyze.py failed" >&2
  exit 1
}

if [ "$full_mode" -eq 1 ] && [ "$all_complete" -eq 0 ]; then
  echo "[$(date)] $did: INCOMPLETE (done=$n_done/$n, failed=$n_fail) -> keeping $D for resume" >&2
  exit 1
fi

# Clean work/<DMS_id> on full 100% ok completion to protect GPFS inode quota
if [ "$CLEAN_WORK" = "1" ] && [ "$full_mode" -eq 1 ] && [ "$all_complete" -eq 1 ] \
   && [ -s "$RESULTS/$did.structures.tar.gz" ] && [ -s "$RESULTS/$did.analysis.csv" ]; then
  rm -f "$RESULTS/$did.analysis.partial.csv"
  echo "[$(date)] $did: 100% ok ($n_done/$n systems, $n_ok rows) -> cleaning $D to save GPFS inodes"
  rm -rf "$D"
fi
echo "[$(date)] $did: done"
