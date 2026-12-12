#!/bin/bash
# One domain on one MareNostrum 5 ACC node (80 cores, 4 H100): mutate -> build (parallel VMD, CPU) ->
# minimize (NAMD3 CUDA build, GPU offload, NOT GPU-resident: minimization is not supported GPU-resident) -> pack.
# The minimization stage runs NGPU x NPERGPU NAMD workers at once; worker k uses GPU k % NGPU and its own block of
# PPT cores (+pemap/+commap), so workers never share cores.
# Usage: run_domain.sh DMS_ID      (environment: see defaults below; ROOT = this submission folder)
set -u
did=$1
: "${ROOT:?set ROOT to the mn5_mumi folder}"
: "${WORK:=$ROOT/work}"; : "${RESULTS:=$ROOT/results}"; : "${TOPPAR:=$ROOT/toppar}"
: "${NCPU:=${SLURM_CPUS_ON_NODE:-80}}"; : "${NGPU:=4}"; : "${NPERGPU:=2}"
: "${PPT:=$((NCPU / (NGPU * NPERGPU)))}"; : "${NBUILD:=$NCPU}"
: "${MAX_SYSTEMS:=0}"; : "${MIN_STEPS:=10000}"; : "${SKIP_BUILD:=0}"; : "${BUILT:=$ROOT/built}"
: "${NAMD_BIN:=namd3}"; : "${VMD_CMD:=vmd}"
export SCRIPTS=$ROOT/scripts TOPPAR MIN_STEPS
for f in par_all36_carb.prm par_all36_cgenff.prm par_all36_lipid.prm par_all36_na.prm par_all36_prot.prm \
         toppar_water_ions_namd.str top_all36_prot.rtf top_all36_lipid.rtf; do
  [ -f "$TOPPAR/$f" ] || { echo "missing $TOPPAR/$f" >&2; exit 1; }; done
mkdir -p "$WORK" "$RESULTS"; D=$WORK/$did
if [ "$SKIP_BUILD" = "1" ]; then
  # systems built on the local machine (scripts/build_local.sh): unpack this domain's tarball once
  if [ ! -d "$D" ]; then
    [ -f "$BUILT/$did.build.tar.gz" ] || { echo "missing $BUILT/$did.build.tar.gz" >&2; exit 1; }
    echo "[$(date)] $did: unpack $BUILT/$did.build.tar.gz"; tar xzf "$BUILT/$did.build.tar.gz" -C "$WORK" || exit 1
  fi
else
  echo "[$(date)] $did: mutate"
  extra=""; [ "$MAX_SYSTEMS" -gt 0 ] && extra="--max $MAX_SYSTEMS"
  python3 "$SCRIPTS/mumi_mutate.py" "$ROOT/inputs" "$did" "$WORK" $extra || exit 1
fi
ls -d "$D"/protein_* > "$D/systems.txt"; n=$(wc -l < "$D/systems.txt")
if [ "$SKIP_BUILD" != "1" ]; then
  echo "[$(date)] $did: build $n systems with $NBUILD VMD processes"
  rm -f "$D"/buildlist_*; split -n l/$NBUILD -d -a 3 "$D/systems.txt" "$D/buildlist_"
  ls "$D"/buildlist_* | grep -v '\.log$' | xargs -P "$NBUILD" -I{} sh -c "$VMD_CMD -dispdev text -e $SCRIPTS/mumi_build.tcl -args {} $TOPPAR > {}.log 2>&1"
fi
NW=$((NGPU * NPERGPU))
echo "[$(date)] $did: minimize, $NW NAMD workers ($NPERGPU per GPU) x $PPT cores, GPU offload"
rm -f "$D"/minlist_*; split -n l/$NW -d -a 3 "$D/systems.txt" "$D/minlist_"
k=0
for list in $(ls "$D"/minlist_* | sort); do
  c0=$((k * PPT)); c1=$((c0 + PPT - 1))
  ( export NAMD_CMD="$NAMD_BIN +p$PPT +pemap $c0-$c1 +commap $c0 +setcpuaffinity +devices $((k % NGPU))"
    while read -r sysdir; do bash "$SCRIPTS/run_system.sh" "$sysdir"; done < "$list" ) &
  k=$((k + 1))
done
wait
echo "[$(date)] $did: pack"
printf 'system\tstatus\tn_protein_atoms\tmin_seconds\tmin_last_step\tmin_last_potential\tmin_last_gradient\tsp_BOND\tsp_ANGLE\tsp_DIHED\tsp_IMPRP\tsp_ELECT\tsp_VDW\tsp_POTENTIAL\n' > "$RESULTS/$did.status.tsv"
cat "$D"/protein_*/status.tsv >> "$RESULTS/$did.status.tsv" 2>/dev/null
(cd "$D" && find . -name '*_min_protein.pdb' | sort > pack.txt && tar czf "$RESULTS/$did.tar.gz" -T pack.txt)
ok=$(grep -c $'\tok\t' "$RESULTS/$did.status.tsv"); echo "[$(date)] $did: done, $ok of $n ok"
