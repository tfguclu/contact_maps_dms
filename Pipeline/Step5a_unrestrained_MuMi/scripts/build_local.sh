#!/bin/bash
# Local build on the Mac (VMD does not run on MareNostrum 5): MuMi steps 1-2 for every domain, then one transfer
# tarball per domain with exactly what the minimization needs. Runs with macOS's default bash 3.2.
#   per system: <sys>.pdb, <sys>_autopsf.psf/.pdb (protein only, for the energy readout),
#               <sys>_autopsf_wb_ionized.psf/.pdb (solvated + ionized, for the minimization)
# Usage (from the mn5_mumi folder):
#   VMD_CMD=vmd2 bash scripts/build_local.sh                                   # all 64 domains -> built/
#   VMD_CMD=vmd2 MAX_SYSTEMS=30 DOMAINS=inputs/pilot_domains.txt OUT=built_pilot bash scripts/build_local.sh
# Environment: VMD_CMD (full path if vmd2 is only a shell alias), NBUILD (parallel VMD processes, default: CPU count),
#   DOMAINS (list file, default inputs/domains.txt), MAX_SYSTEMS (0 = all), OUT (default built),
#   WORK (default work_local), CLEAN=1 removes a domain's local work folder after its tarball is written.
set -u
ROOT=$(cd "$(dirname "$0")/.." && pwd)
VMD_CMD=${VMD_CMD:-vmd2}; DOMAINS=${DOMAINS:-$ROOT/inputs/domains.txt}; MAX_SYSTEMS=${MAX_SYSTEMS:-0}
OUT=${OUT:-built}; case "$OUT" in /*) ;; *) OUT=$ROOT/$OUT;; esac
WORK=${WORK:-$ROOT/work_local}; CLEAN=${CLEAN:-0}; TOPPAR=${TOPPAR:-$ROOT/toppar}
NBUILD=${NBUILD:-$(sysctl -n hw.ncpu 2>/dev/null || nproc)}
for f in top_all36_prot.rtf top_all36_lipid.rtf; do [ -f "$TOPPAR/$f" ] || { echo "missing $TOPPAR/$f"; exit 1; }; done
mkdir -p "$OUT" "$WORK"
while read -r did; do
  [ -z "$did" ] && continue
  if [ -f "$OUT/$did.build.tar.gz" ]; then echo "$did: already packed, skipping"; continue; fi
  echo "[$(date)] $did: mutate"
  extra=""; [ "$MAX_SYSTEMS" -gt 0 ] && extra="--max $MAX_SYSTEMS"
  python3 "$ROOT/scripts/mumi_mutate.py" "$ROOT/inputs" "$did" "$WORK" $extra < /dev/null || exit 1
  D=$WORK/$did; ls -d "$D"/protein_* > "$D/systems.txt"; n=$(wc -l < "$D/systems.txt" | tr -d ' ')
  rm -f "$D"/buildlist_*
  python3 - "$D/systems.txt" "$NBUILD" "$D/buildlist_" <<'PY'
import sys
lines = [l for l in open(sys.argv[1]).read().split('\n') if l]; k = int(sys.argv[2])
for i in range(min(k, len(lines))):
    open(f'{sys.argv[3]}{i:03d}', 'w').write('\n'.join(lines[i::k]) + '\n')
PY
  echo "[$(date)] $did: build $n systems with $NBUILD x $VMD_CMD"
  # one background VMD per list (at most NBUILD lists); macOS xargs -I caps commands at 255 bytes, so no xargs here
  for L in "$D"/buildlist_???; do
    $VMD_CMD -dispdev text -e "$ROOT/scripts/mumi_build.tcl" -args "$L" "$TOPPAR" < /dev/null > "$L.log" 2>&1 &
  done
  wait
  ok=0; : > "$D/pack.txt"
  while read -r s; do
    b=$(basename "$s")
    if [ -f "$s/${b}_autopsf_wb_ionized.psf" ] && [ -f "$s/${b}_autopsf_wb_ionized.pdb" ]; then
      ok=$((ok + 1))
      for x in "$b.pdb" "${b}_autopsf.psf" "${b}_autopsf.pdb" "${b}_autopsf_wb_ionized.psf" "${b}_autopsf_wb_ionized.pdb"; do
        echo "$did/$b/$x" >> "$D/pack.txt"; done
    else
      echo "$did: build failed for $b"
    fi
  done < "$D/systems.txt"
  if [ "$ok" -ne "$n" ]; then
    echo "[$(date)] $did: only $ok of $n built; no tarball written. Fix the error in $D/buildlist_*.log and rerun."
    continue
  fi
  echo "[$(date)] $did: $ok of $n built; packing"
  (cd "$WORK" && tar czf "$OUT/$did.build.tar.gz.part" -T "$D/pack.txt") && mv "$OUT/$did.build.tar.gz.part" "$OUT/$did.build.tar.gz"
  [ "$CLEAN" = "1" ] && rm -rf "$D"
done < "$DOMAINS"
echo "[$(date)] done. Upload $OUT/ to the mn5_mumi folder on MareNostrum 5."
