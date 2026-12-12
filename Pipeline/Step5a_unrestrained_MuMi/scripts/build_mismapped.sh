#!/bin/bash
# Local (Mac) rebuild of the 56 systems that were mutated at the wrong residue (2026-12-02 fix: the last DMS residue
# of 3DKM, 1V1C, 1W4G was aligned past an internal gap; P79->P75, L68->L66, G45->G44). Same steps as build_local.sh,
# from inputs_fix/ (only the corrected rows), no wild type; one tarball built_fix/mismapped_fix.build.tar.gz whose
# paths are <DMS_id>/<sys>/..., to unpack into work/ on MareNostrum 5. Runs with macOS bash 3.2.
# Usage (from the mn5_mumi folder):  VMD_CMD=/full/path/to/vmd2 bash scripts/build_mismapped.sh
set -u
ROOT=$(cd "$(dirname "$0")/.." && pwd)
VMD_CMD=${VMD_CMD:-vmd2}; TOPPAR=$ROOT/toppar; IN=$ROOT/inputs_fix; WORK=$ROOT/work_fix; OUT=$ROOT/built_fix
NBUILD=${NBUILD:-$(sysctl -n hw.ncpu 2>/dev/null || nproc)}
mkdir -p "$WORK" "$OUT"; : > "$WORK/pack.txt"; total=0; okall=0
while read -r did; do
  [ -z "$did" ] && continue
  python3 "$ROOT/scripts/mumi_mutate.py" "$IN" "$did" "$WORK" < /dev/null || exit 1
  D=$WORK/$did; rm -rf "$D/protein_wt"
  ls -d "$D"/protein_res* > "$D/systems.txt"; n=$(wc -l < "$D/systems.txt" | tr -d ' '); total=$((total + n))
  rm -f "$D"/buildlist_*
  python3 - "$D/systems.txt" "$NBUILD" "$D/buildlist_" <<'PY'
import sys
lines = [l for l in open(sys.argv[1]).read().split('\n') if l]; k = int(sys.argv[2])
for i in range(min(k, len(lines))):
    open(f'{sys.argv[3]}{i:03d}', 'w').write('\n'.join(lines[i::k]) + '\n')
PY
  echo "[$(date)] $did: build $n systems"
  for L in "$D"/buildlist_???; do
    $VMD_CMD -dispdev text -e "$ROOT/scripts/mumi_build.tcl" -args "$L" "$TOPPAR" < /dev/null > "$L.log" 2>&1 &
  done
  wait
  while read -r s; do
    b=$(basename "$s")
    if [ -f "$s/${b}_autopsf_wb_ionized.psf" ] && [ -f "$s/${b}_autopsf_wb_ionized.pdb" ]; then
      okall=$((okall + 1))
      for x in "$b.pdb" "${b}_autopsf.psf" "${b}_autopsf.pdb" "${b}_autopsf_wb_ionized.psf" "${b}_autopsf_wb_ionized.pdb"; do
        echo "$did/$b/$x" >> "$WORK/pack.txt"; done
    else echo "$did: build failed for $b (see $D/buildlist_*.log)"; fi
  done < "$D/systems.txt"
done < "$IN/domains.txt"
if [ "$okall" -ne "$total" ]; then echo "only $okall of $total built; no tarball written"; exit 1; fi
(cd "$WORK" && COPYFILE_DISABLE=1 tar czf "$OUT/mismapped_fix.build.tar.gz" -T pack.txt)
echo "[$(date)] $okall of $total built -> $OUT/mismapped_fix.build.tar.gz ($(du -h "$OUT/mismapped_fix.build.tar.gz" | cut -f1)). Upload it to mn5_mumi/ on MareNostrum 5."
