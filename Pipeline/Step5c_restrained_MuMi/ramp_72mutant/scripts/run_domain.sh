#!/bin/bash
# One protein on one MareNostrum 5 ACC node (80 cores, 4 H100): unpack the locally built boxes, then run every
# system through run_system.sh. NGPU x NPERGPU NAMD workers at once; worker k uses GPU k % NGPU and its own block
# of cores (+pemap/+commap), so workers never share cores. NAMD3 CUDA build, GPU offload (minimisation is not
# supported GPU-resident). Resumable: a finished variant is skipped.
# Usage: run_domain.sh PDB_ID     (environment: see defaults below; ROOT = this submission folder)
set -u
pdb=$1
: "${ROOT:?set ROOT to the contact_to_structure_mumi folder}"
: "${WORK:=$ROOT/work}"; : "${RESULTS:=$ROOT/results}"; : "${TOPPAR:=$ROOT/toppar}"; : "${BUILT:=$ROOT/built}"
: "${NCPU:=${SLURM_CPUS_ON_NODE:-80}}"; : "${NGPU:=4}"; : "${NPERGPU:=2}"
: "${PPT:=$((NCPU / (NGPU * NPERGPU)))}"
: "${NAMD_BIN:=namd3}"
# MN5's module environment has no numpy/pandas; use an interpreter that does (the colabfold env is already
# on the machine and is what the AF2 package uses). Override with PY=... if the path changes.
: "${PY:=/gpfs/apps/MN5/ACC/MINIFORGE/24.3.0-0/envs/colabfold161/bin/python}"
[ -x "$PY" ] || PY=python3
"$PY" -c 'import numpy, pandas' 2>/dev/null || { echo "ERROR: $PY lacks numpy/pandas; set PY= to an interpreter that has them" >&2; exit 1; }
: "${VARIANTS:=}"          # empty: run whatever variants.csv declares for each system (includes cage)
export SCRIPTS=$ROOT/scripts TOPPAR VARIANTS PY CTS_ROOT=$ROOT
export MIN0_STEPS=${MIN0_STEPS:-2000} MIN1_STEPS=${MIN1_STEPS:-10000} MIN2_STEPS=${MIN2_STEPS:-5000}
# stiffness ramp on the edit walls. NAMD positional restraints are U = k dr^2 (no 1/2) over 4 backbone atoms
# per residue, Colvars walls are U = 1/2 k d^2 on one Cb pair, so K_BB must be well below K_EDIT or the
# backbone tether, not the force field, decides whether an edit can be made.
export K_EDIT_LIST=${K_EDIT_LIST:-"10 50 200"} K_KEEP=${K_KEEP:-2} K_BB=${K_BB:-1} BB_RELEASE=${BB_RELEASE:-0.1}
for f in par_all36_carb.prm par_all36_cgenff.prm par_all36_lipid.prm par_all36_na.prm par_all36_prot.prm \
         toppar_water_ions_namd.str; do
  [ -f "$TOPPAR/$f" ] || { echo "missing $TOPPAR/$f" >&2; exit 1; }; done
mkdir -p "$WORK" "$RESULTS"; D=$WORK/$pdb

if [ ! -d "$D" ]; then
  [ -f "$BUILT/$pdb.build.tar.gz" ] || { echo "missing $BUILT/$pdb.build.tar.gz (run scripts/build_local.sh on the Mac)" >&2; exit 1; }
  echo "[$(date)] $pdb: unpack $BUILT/$pdb.build.tar.gz"; tar xzf "$BUILT/$pdb.build.tar.gz" -C "$WORK" || exit 1
fi
ls -d "$D"/*__* > "$D/systems.txt"
if [ -n "${ONLY_SYSTEMS:-}" ]; then
  : > "$D/systems.trim"
  for want in $ONLY_SYSTEMS; do grep -x ".*/$want" "$D/systems.txt" >> "$D/systems.trim" || true; done
  mv "$D/systems.trim" "$D/systems.txt"
elif [ "${MAX_SYSTEMS:-0}" -gt 0 ]; then
  head -n "$MAX_SYSTEMS" "$D/systems.txt" > "$D/systems.trim" && mv "$D/systems.trim" "$D/systems.txt"
fi
n=$(wc -l < "$D/systems.txt")
NW=$((NGPU * NPERGPU))
echo "[$(date)] $pdb: $n systems x [${VARIANTS:-all}] x K_EDIT [$K_EDIT_LIST], $NW NAMD workers ($NPERGPU per GPU) x $PPT cores"
rm -f "$D"/runlist_*; split -n l/$NW -d -a 3 "$D/systems.txt" "$D/runlist_"
k=0
for list in $(ls "$D"/runlist_* | sort); do
  c0=$((k * PPT)); c1=$((c0 + PPT - 1))
  ( export NAMD_CMD="$NAMD_BIN +p$PPT +pemap $c0-$c1 +commap $c0 +setcpuaffinity +devices $((k % NGPU))"
    while read -r sysdir; do bash "$SCRIPTS/run_system.sh" "$sysdir"; done < "$list" ) &
  k=$((k + 1))
done
wait
echo "[$(date)] $pdb: collect"
printf 'system\tvariant\tk_edit\tstatus\tmin1_last_step\tmin1_potential\tmin1_grad_target\tmin2_last_step\tmin2_potential\tmin2_grad_target\tmin1_BOND\tmin1_ANGLE\tmin1_DIHED\tmin1_IMPRP\tmin1_ELECT\tmin1_VDW\tmin1_POTENTIAL\tmin2_BOND\tmin2_ANGLE\tmin2_DIHED\tmin2_IMPRP\tmin2_ELECT\tmin2_VDW\tmin2_POTENTIAL\n' > "$RESULTS/$pdb.status.tsv"
cat "$D"/*__*/status.tsv >> "$RESULTS/$pdb.status.tsv" 2>/dev/null
# pack what cts_analyze.py needs, so the analysis can run on the Mac from results/ alone
( cd "$D" && find . -path '*/runs/*/k[0-9][0-9][0-9]/*' \
      \( -name 'min1_protein.pdb' -o -name 'min2_protein.pdb' -o -name 'restraints.summary' \) \
      -print > "$D/.pack.txt" ) || true
npack=$(wc -l < "$D/.pack.txt" | tr -d ' ')
echo "[$(date)] $pdb: $(( $(wc -l < "$RESULTS/$pdb.status.tsv") - 1 )) variant rows -> $RESULTS/$pdb.status.tsv"
if [ "$npack" -gt 0 ] && ( cd "$D" && tar czf "$RESULTS/$pdb.structures.tar.gz.part" -T .pack.txt ); then
  mv "$RESULTS/$pdb.structures.tar.gz" "$RESULTS/$pdb.structures.tar.gz.old" 2>/dev/null
  mv "$RESULTS/$pdb.structures.tar.gz.part" "$RESULTS/$pdb.structures.tar.gz"
  rm -f "$RESULTS/$pdb.structures.tar.gz.old"
  echo "[$(date)] $pdb: $npack structure files -> $RESULTS/$pdb.structures.tar.gz"
else
  rm -f "$RESULTS/$pdb.structures.tar.gz.part"
  echo "[$(date)] $pdb: ERROR no structures archived (found $npack files under runs/*/k*/)" >&2
  exit 1
fi
