#!/bin/bash
# Build every solvated box on the Mac (VMD does not run on MareNostrum 5), then one transfer tarball per protein.
# Per system it keeps exactly what the minimisation needs:
#   <sys>.pdb, <sys>_autopsf.psf/.pdb (protein only, for the GBIS energy readout),
#   <sys>_autopsf_wb_ionized.psf/.pdb (solvated + ionized, for the minimisation)
# Usage (from the contact_to_structure_mumi folder):
#   VMD_CMD=vmd2 bash scripts/build_local.sh              # all 6 proteins -> built/
#   VMD_CMD=vmd2 ONLY=1TUD bash scripts/build_local.sh    # one protein
# Environment: VMD_CMD (full path if vmd2 is only a shell alias), NBUILD (parallel VMD processes),
#   OUT (default built), WORK (default work_local), CLEAN=1 removes the work folder after packing.
set -u
ROOT=$(cd "$(dirname "$0")/.." && pwd)
VMD_CMD=${VMD_CMD:-vmd2}; ONLY=${ONLY:-}
OUT=${OUT:-built}; case "$OUT" in /*) ;; *) OUT=$ROOT/$OUT;; esac
WORK=${WORK:-$ROOT/work_local}; CLEAN=${CLEAN:-0}; TOPPAR=${TOPPAR:-$ROOT/toppar}
NBUILD=${NBUILD:-$(sysctl -n hw.ncpu 2>/dev/null || nproc)}
for f in top_all36_prot.rtf top_all36_lipid.rtf; do
  [ -f "$TOPPAR/$f" ] || { echo "missing $TOPPAR/$f"; exit 1; }; done
mkdir -p "$OUT" "$WORK"
FAILED=0

if [ -n "$ONLY" ]; then PROTS=$ONLY; else PROTS=$(cat "$ROOT/inputs/proteins.txt"); fi
for p in $PROTS; do
  if [ -f "$OUT/$p.build.tar.gz" ]; then echo "$p: already packed, skipping"; continue; fi
  echo "[$(date)] $p: mutate"
  python3 "$ROOT/scripts/cts_mutate.py" "$WORK" --only "$p" < /dev/null || exit 1
  D=$WORK/$p; ls -d "$D"/*__* > "$D/systems.txt"; n=$(wc -l < "$D/systems.txt" | tr -d ' ')
  rm -f "$D"/buildlist_*
  python3 - "$D/systems.txt" "$NBUILD" "$D/buildlist_" <<'PY'
import sys
lines = [l for l in open(sys.argv[1]).read().split('\n') if l]; k = int(sys.argv[2])
for i in range(min(k, len(lines))):
    open(f'{sys.argv[3]}{i:03d}', 'w').write('\n'.join(lines[i::k]) + '\n')
PY
  echo "[$(date)] $p: build $n systems with $NBUILD x $VMD_CMD"
  for L in "$D"/buildlist_???; do
    $VMD_CMD -dispdev text -e "$ROOT/scripts/cts_build.tcl" -args "$L" "$TOPPAR" < /dev/null > "$L.log" 2>&1 &
  done
  wait
  ok=0; : > "$D/pack.txt"
  while read -r s; do
    b=$(basename "$s")
    if [ -f "$s/${b}_autopsf_wb_ionized.psf" ] && [ -f "$s/${b}_autopsf_wb_ionized.pdb" ]; then
      ok=$((ok + 1))
      for x in "$b.pdb" "${b}_autopsf.psf" "${b}_autopsf.pdb" "${b}_autopsf_wb_ionized.psf" "${b}_autopsf_wb_ionized.pdb"; do
        echo "$p/$b/$x" >> "$D/pack.txt"; done
    else
      echo "$p: build failed for $b"
    fi
  done < "$D/systems.txt"
  if [ "$ok" -ne "$n" ]; then
    echo "[$(date)] $p: only $ok of $n built; no tarball written. See $D/buildlist_*.log and rerun."
    FAILED=$((FAILED + 1)); continue
  fi
  echo "[$(date)] $p: $ok of $n built; packing"
  (cd "$WORK" && tar czf "$OUT/$p.build.tar.gz.part" -T "$D/pack.txt") && mv "$OUT/$p.build.tar.gz.part" "$OUT/$p.build.tar.gz"
  [ "$CLEAN" = "1" ] && rm -rf "$D"
done
if [ "$FAILED" -gt 0 ]; then
  echo "[$(date)] FAILED: $FAILED protein(s) did not build. Nothing to upload yet." >&2
  exit 1
fi
echo "[$(date)] done. Upload $OUT/ with the rest of the folder to MareNostrum 5."
