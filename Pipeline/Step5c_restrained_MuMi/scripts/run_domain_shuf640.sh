#!/bin/bash
# One domain (10 selected mutants) of the 640-mutant shuffled Constrained MuMi control on 1 MN5 ACC node:
#   1) Unpack ONLY the 10 target mutant solvated boxes from $BUILT/<DMS_id>.build.tar.gz
#   2) Run step3_shuf & step4a_shuf across 8 NAMD3 GPU-offload workers at K_EDIT=200 (exact dedup)
#   3) Collect <DMS_id>.status.tsv, archive <DMS_id>.structures.tar.gz, extract the 10 mutants'
#      existing real free/step3/step4a PDBs to $RESULTS/real_ref/<DMS_id>.real_ref.tar.gz,
#      and run cts_analyze_shuf640.py -> <DMS_id>.analysis.csv (referencing existing free & cage!)
#   4) Clean $WORK/<DMS_id> when 100% ok and CLEAN_WORK=1
#
# Copied from run_domain.sh without modifying the original.
# Usage: run_domain_shuf640.sh DMS_ID
set -u
did=$1
: "${ROOT:?set ROOT to the full_mumi_k200 folder}"
: "${SHUF_DIR:?set SHUF_DIR to shuffle_control_640 folder}"
: "${WORK:=$ROOT/work_shuf640}"; : "${RESULTS:=$ROOT/results_shuf640}"; : "${ORIG_RESULTS:=$ROOT/results}"
: "${TOPPAR:=$ROOT/toppar}"; : "${BUILT:=$ROOT/built}"
: "${STEP4A_DIR:=$SHUF_DIR/inputs/step4a_shuf1}"
: "${MANIFEST:=$SHUF_DIR/manifest_640.csv}"
: "${NCPU:=${SLURM_CPUS_ON_NODE:-80}}"; : "${NGPU:=4}"; : "${NPERGPU:=2}"
: "${PPT:=$((NCPU / (NGPU * NPERGPU)))}"
: "${NAMD_BIN:=namd3}"
: "${PY:=/gpfs/apps/MN5/ACC/MINIFORGE/24.3.0-0/envs/colabfold161/bin/python}"
[ -x "$PY" ] || PY=python3
"$PY" -c 'import numpy, pandas' 2>/dev/null || { echo "ERROR: $PY lacks numpy/pandas" >&2; exit 1; }

export SCRIPTS=$ROOT/scripts TOPPAR PY STEP4A_DIR
export VARIANTS=${VARIANTS:-"step3_shuf step4a_shuf"}
export K_EDIT=${K_EDIT:-200} K_KEEP=${K_KEEP:-2} K_BB=${K_BB:-1} BB_RELEASE=${BB_RELEASE:-0.1}
export MIN0_STEPS=${MIN0_STEPS:-2000} MIN1_STEPS=${MIN1_STEPS:-10000} MIN2_STEPS=${MIN2_STEPS:-5000}
: "${CLEAN_WORK:=1}"

k_tag=$(printf 'k%03d' "$K_EDIT")

for f in par_all36_carb.prm par_all36_cgenff.prm par_all36_lipid.prm par_all36_na.prm par_all36_prot.prm \
         toppar_water_ions_namd.str; do
  [ -f "$TOPPAR/$f" ] || { echo "ERROR: missing $TOPPAR/$f" >&2; exit 1; }
done
[ -f "$STEP4A_DIR/$did.csv" ] || { echo "ERROR: missing $STEP4A_DIR/$did.csv" >&2; exit 1; }
[ -f "$ORIG_RESULTS/$did.structures.tar.gz" ] || { echo "ERROR: missing $ORIG_RESULTS/$did.structures.tar.gz" >&2; exit 1; }
[ -f "$ORIG_RESULTS/$did.status.tsv" ] || { echo "ERROR: missing $ORIG_RESULTS/$did.status.tsv" >&2; exit 1; }
mkdir -p "$WORK" "$RESULTS" "$RESULTS/real_ref"

# Fast-skip already published domain
if [ -s "$RESULTS/$did.status.tsv" ] && [ -s "$RESULTS/$did.structures.tar.gz" ] \
   && [ -s "$RESULTS/$did.analysis.csv" ] && [ -s "$RESULTS/real_ref/$did.real_ref.tar.gz" ]; then
  echo "[$(date)] $did: already complete in $RESULTS, skipping"
  exit 0
fi

D=$WORK/$did
mkdir -p "$D"

# Determine the exact 10 target system names from step4a_shuf1/<did>.csv
"$PY" - "$STEP4A_DIR/$did.csv" "$D/want_names.txt" <<'PY'
import csv, sys
AA1to3 = dict(
    A='ALA', R='ARG', N='ASN', D='ASP', C='CYS', Q='GLN', E='GLU', G='GLY', H='HIS', I='ILE',
    L='LEU', K='LYS', M='MET', F='PHE', P='PRO', S='SER', T='THR', W='TRP', Y='TYR', V='VAL',
)
names = []
with open(sys.argv[1], newline='') as f:
    for r in csv.DictReader(f):
        names.append(f"protein_res{int(r['res']) + 1}_{AA1to3[r['mut']]}_mutated")
names = sorted(set(names))
with open(sys.argv[2], 'w') as out:
    out.write('\n'.join(names) + '\n')
PY

# Unpack ONLY missing target mutant directories from built/<did>.build.tar.gz
missing_members=()
while read -r sysname; do
  [ -n "$sysname" ] || continue
  if [ ! -s "$D/$sysname/done.flag" ] && [ ! -f "$D/$sysname/${sysname}_autopsf_wb_ionized.pdb" ]; then
    missing_members+=("$did/$sysname")
  fi
done < "$D/want_names.txt"

if [ "${#missing_members[@]}" -gt 0 ]; then
  [ -f "$BUILT/$did.build.tar.gz" ] || {
    echo "ERROR: missing $BUILT/$did.build.tar.gz" >&2
    exit 1
  }
  echo "[$(date)] $did: unpack ${#missing_members[@]} mutant boxes from $BUILT/$did.build.tar.gz"
  tar xzf "$BUILT/$did.build.tar.gz" -C "$WORK" --warning=no-unknown-keyword \
      --exclude='._*' --exclude='*/._*' "${missing_members[@]}" || exit 1
fi

: > "$D/systems.txt"
while read -r sysname; do
  [ -n "$sysname" ] || continue
  if [ ! -d "$D/$sysname" ]; then
    echo "ERROR: $D/$sysname missing after unpack!" >&2
    exit 1
  fi
  echo "$D/$sysname" >> "$D/systems.txt"
done < "$D/want_names.txt"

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
      bash "$SCRIPTS/run_system_shuf640.sh" "$did" "$sysdir"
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
n_var=$(echo "$VARIANTS" | wc -w | tr -d ' ')
expected_rows=$((n * n_var))
echo "[$(date)] $did: systems done=$n_done/$n, status rows=$n_rows/$expected_rows (ok=$n_ok, failed=$n_fail) -> $RESULTS/$did.status.tsv"

# Archive extracted protein PDBs + restraints.summary for the shuffled variants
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

# Repack ONLY the 10 mutants' existing real (free, step3, step4a) PDBs for local pair-level enrichment analysis
if [ ! -s "$RESULTS/real_ref/$did.real_ref.tar.gz" ]; then
  "$PY" - "$ORIG_RESULTS/$did.structures.tar.gz" "$D/want_names.txt" "$RESULTS/real_ref/$did.real_ref.tar.gz.part" <<'PY'
import io, os, sys, tarfile
src_tar, names_file, dst_tar = sys.argv[1], sys.argv[2], sys.argv[3]
want_sys = set(l.strip() for l in open(names_file) if l.strip())
want_vars = {'free', 'step3', 'step4a'}
kept = 0
with tarfile.open(src_tar, 'r:gz') as tin, tarfile.open(dst_tar, 'w:gz') as tout:
    for m in tin:
        if not m.isfile():
            continue
        parts = m.name.lstrip('./').split('/')
        if len(parts) == 5 and parts[0] in want_sys and parts[1] == 'runs' and parts[2] in want_vars and parts[3] == 'k200':
            if parts[4] in ('min1_protein.pdb', 'min2_protein.pdb'):
                data = tin.extractfile(m).read()
                ti = tarfile.TarInfo(name='/'.join(parts))
                ti.size = len(data)
                tout.addfile(ti, io.BytesIO(data))
                kept += 1
expected = len(want_sys) * 3 * 2
assert kept == expected, f"Expected {expected} real ref PDBs, found {kept}"
print(f"Repacked {kept} existing real ref PDBs -> {dst_tar}")
PY
  if [ $? -eq 0 ]; then
    mv "$RESULTS/real_ref/$did.real_ref.tar.gz.part" "$RESULTS/real_ref/$did.real_ref.tar.gz"
  else
    rm -f "$RESULTS/real_ref/$did.real_ref.tar.gz.part"
    echo "[$(date)] $did: ERROR repacking real ref PDBs" >&2
    exit 1
  fi
fi

all_complete=0
[ "$n_done" -eq "$n" ] && [ "$n_fail" -eq 0 ] && [ "$n_ok" -eq "$expected_rows" ] && all_complete=1

out_csv="$RESULTS/$did.analysis.csv"
if [ "$all_complete" -eq 0 ]; then
  out_csv="$RESULTS/$did.analysis.partial.csv"
  rm -f "$RESULTS/$did.analysis.csv"
fi
echo "[$(date)] $did: run cts_analyze_shuf640.py -> $out_csv"
"$PY" "$SCRIPTS/cts_analyze_shuf640.py" --only "$did" \
    --step4a-dir "$STEP4A_DIR" --manifest "$MANIFEST" \
    --orig-results "$ORIG_RESULTS" --work "$WORK" --results "$RESULTS" \
    --variants "$VARIANTS" --out "$out_csv" || {
  echo "[$(date)] $did: ERROR cts_analyze_shuf640.py failed" >&2
  exit 1
}

if [ "$all_complete" -eq 0 ]; then
  echo "[$(date)] $did: INCOMPLETE (done=$n_done/$n, ok=$n_ok/$expected_rows, failed=$n_fail) -> keeping $D for resume" >&2
  exit 1
fi

if [ "$CLEAN_WORK" = "1" ] && [ "$all_complete" -eq 1 ] \
   && [ -s "$RESULTS/$did.structures.tar.gz" ] && [ -s "$RESULTS/$did.analysis.csv" ]; then
  rm -f "$RESULTS/$did.analysis.partial.csv"
  echo "[$(date)] $did: 100% ok ($n_done/$n systems, $n_ok rows) -> cleaning $D to save GPFS inodes"
  rm -rf "$D"
fi
echo "[$(date)] $did: done"
