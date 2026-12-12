#!/bin/bash
# One MuMi system: config -> NAMD minimization (scheme) -> protein extraction (scheme) -> GBIS single point (added
# readout) -> clean-up of the large solvated files. Writes status.tsv in the system directory. Safe to rerun.
# Needs: SCRIPTS, TOPPAR, NAMD_CMD (set per worker by run_domain.sh), MIN_STEPS. Usage: run_system.sh SYSTEM_DIR
set -u
d=$1; sys=$(basename "$d"); cd "$d" || exit 1
base=${sys}_autopsf_wb_ionized
if [ -f status.tsv ] && grep -q $'\tok\t' status.tsv; then exit 0; fi
if [ ! -f ${base}.psf ]; then printf '%s\tbuild_failed\n' "$sys" > status.tsv; exit 0; fi
python3 "$SCRIPTS/mumi_config.py" ${base}.pdb "$TOPPAR" "$MIN_STEPS"
t0=$(date +%s); $NAMD_CMD ${base}_config.conf > ${base}_min.log 2>&1; t1=$(date +%s)
# NAMD prints "End of program" even after a FATAL ERROR, so require no fatal error and a written .coor
if grep -q "FATAL ERROR" ${base}_min.log || ! grep -q "End of program" ${base}_min.log || [ ! -s ${base}.coor ]; then
  printf '%s\tnamd_failed\t%s\n' "$sys" $((t1-t0)) > status.tsv; exit 0; fi
natom=$(python3 "$SCRIPTS/mumi_extract.py" ${base}.coor ${sys}_min_protein.pdb) && [ -n "$natom" ] && [ -s ${sys}_min_protein.pdb ] || {
  printf '%s\textract_failed\t%s\n' "$sys" $((t1-t0)) > status.tsv; exit 0; }
minsum=$(python3 "$SCRIPTS/mumi_energy.py" minsummary ${base}_min.log)
python3 "$SCRIPTS/mumi_energy.py" write ${sys}_autopsf.psf ${sys}_min_protein.pdb "$TOPPAR" ${sys}_sp
$NAMD_CMD ${sys}_sp.conf > ${sys}_sp.log 2>&1
sp=$(python3 "$SCRIPTS/mumi_energy.py" parse ${sys}_sp.log)
if grep -q "FATAL ERROR" ${sys}_sp.log || [ -z "$sp" ]; then
  printf '%s\tsp_failed\t%s\t%s\t%s\n' "$sys" "$natom" $((t1-t0)) "$minsum" > status.tsv; exit 0; fi
printf '%s\tok\t%s\t%s\t%s\t%s\n' "$sys" "$natom" $((t1-t0)) "$minsum" "$sp" > status.tsv
# keep: <sys>_min_protein.pdb, <sys>_autopsf.psf/.pdb (protein only), logs, status.tsv; drop the solvated system files
rm -f ${base}.dcd ${base}.pdb ${base}.psf ${base}.coor ${base}.vel ${base}.xsc ${base}.xst ${base}.restart.* \
      ${sys}_autopsf_wb.psf ${sys}_autopsf_wb.pdb ${sys}_autopsf_wb.log ${sys}_sp.coor ${sys}_sp.vel ${sys}_sp.xsc
# only the last frame is kept (<sys>_min_protein.pdb); its energies are in status.tsv, so the 6 MB minimisation log goes too
rm -f ${base}_min.log
