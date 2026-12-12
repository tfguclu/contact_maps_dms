#!/bin/bash
# One system through step3_shuf / step4a_shuf directly at K_EDIT=200 (640-mutant shuffle control).
# Copied from run_system.sh without modifying the original; uses cts_restraints_shuf640.py and STEP4A_DIR.
#
#   min0  solvent relaxation, protein fixed                (2,000 steps, shared across both shuffled variants)
#   min1  backbone restrained (K_BB=1) + Colvars (K_EDIT=200, K_KEEP=2)  (10,000 steps)
#   min2  Colvars off, backbone restraint x0.1             (5,000 steps; persistence test)
#
# Automatic exact dedup via plan.tsv: when step4a_shuf == step3_shuf (~401/640), step4a_shuf copies step3_shuf.
# Does NOT rerun free, cage, step3, or step4a.
# Needs: SCRIPTS, TOPPAR, NAMD_CMD, PY, STEP4A_DIR. Usage: run_system_shuf640.sh DMS_ID SYSTEM_DIR
set -u
did=$1
d=$2
sys=$(basename "$d")
cd "$d" || exit 1
base=${sys}_autopsf_wb_ionized

: "${PY:=python3}"
: "${VARIANTS:=step3_shuf step4a_shuf}"
: "${STEP4A_DIR:?set STEP4A_DIR to shuffle_control_640/inputs/step4a_shuf1}"
: "${K_EDIT:=200}"; : "${K_KEEP:=2}"; : "${K_BB:=1}"; : "${BB_RELEASE:=0.1}"
: "${MIN0_STEPS:=2000}"; : "${MIN1_STEPS:=10000}"; : "${MIN2_STEPS:=5000}"

k_tag=$(printf 'k%03d' "$K_EDIT")
proto="V=$VARIANTS K_EDIT=$K_EDIT K_KEEP=$K_KEEP K_BB=$K_BB BB_RELEASE=$BB_RELEASE MIN0=$MIN0_STEPS MIN1=$MIN1_STEPS MIN2=$MIN2_STEPS"

# Fast-skip if the entire system already finished cleanly under this exact protocol
if [ -s done.flag ] && [ -s status.tsv ] && [ "$(cat done.flag 2>/dev/null)" = "$proto" ]; then
  exit 0
fi

if [ ! -f "${base}.psf" ] || [ ! -f "${base}.pdb" ]; then
  printf '%s\t-\t-\tbuild_failed\n' "$sys" > status.tsv
  exit 0
fi

namd_ok () {
  [ -f "$1.log" ] && ! grep -q "FATAL ERROR" "$1.log" && grep -q "End of program" "$1.log" && [ -s "$1.coor" ]
}

# ---- Step 1: prepare fixed.pdb, bb.pdb, colvars.in, restraints.summary, and exact dedup plan.tsv ----
"$PY" "$SCRIPTS/cts_restraints_shuf640.py" "$did" "$sys" "$PWD" \
    --step4a-dir "$STEP4A_DIR" \
    --variants "$VARIANTS" --k-edit "$K_EDIT" --k-keep "$K_KEEP" --k-bb "$K_BB" \
    > restraints.log 2>&1 || {
  printf '%s\t-\t%s\trestraints_failed\n' "$sys" "$K_EDIT" > status.tsv
  exit 0
}

# ---- Step 2: min0 solvent relaxation (shared across all variants of this system) ----
if [ ! -s min0.coor ]; then
  "$PY" "$SCRIPTS/cts_config.py" min0 "${base}.pdb" "$TOPPAR" min0 \
      --fixed fixed.pdb --steps "$MIN0_STEPS" >> restraints.log 2>&1 || {
    printf '%s\t-\t%s\tmin0_config_failed\n' "$sys" "$K_EDIT" > status.tsv; exit 0; }
  $NAMD_CMD min0.conf > min0.log 2>&1
  if ! namd_ok min0; then
    printf '%s\t-\t%s\tmin0_failed\n' "$sys" "$K_EDIT" > status.tsv
    exit 0
  fi
  rm -f min0.vel min0.xsc min0.xst
fi

# ---- Step 3: run or copy each planned variant ----
: > status.tsv
all_ok=1
while IFS=$'\t' read -r v action src; do
  [ -n "$v" ] || continue
  kd="runs/$v/$k_tag"
  mkdir -p "$kd"
  vproto="V=$v K_EDIT=$K_EDIT K_KEEP=$K_KEEP K_BB=$K_BB BB_RELEASE=$BB_RELEASE MIN0=$MIN0_STEPS MIN1=$MIN1_STEPS MIN2=$MIN2_STEPS"

  # Skip variant if already complete under identical protocol
  if [ -s "$kd/min1_protein.pdb" ] && [ -s "$kd/min2_protein.pdb" ] \
     && [ "$(cat "$kd/protocol.txt" 2>/dev/null)" = "$vproto" ] \
     && grep -q $'\tok\t' "$kd/status.line" 2>/dev/null; then
    cat "$kd/status.line" >> status.tsv
    continue
  fi

  if [ "$action" = "copy" ]; then
    srcd="runs/$src/$k_tag"
    if [ -s "$srcd/min1_protein.pdb" ] && [ -s "$srcd/min2_protein.pdb" ] \
       && grep -q $'\tok\t' "$srcd/status.line" 2>/dev/null; then
      cp -f "$srcd/min1_protein.pdb" "$srcd/min2_protein.pdb" "$kd/"
      awk -v v="$v" -v k="$K_EDIT" 'BEGIN{FS=OFS="\t"} {$2=v; $3=k; print}' "$srcd/status.line" > "$kd/status.line"
      echo "$vproto" > "$kd/protocol.txt"
      cat "$kd/status.line" >> status.tsv
      continue
    else
      printf '%s\t%s\t%s\tcopy_source_failed\n' "$sys" "$v" "$K_EDIT" > "$kd/status.line"
      cat "$kd/status.line" >> status.tsv
      all_ok=0
      continue
    fi
  fi

  # Run min1 + min2
  cvopt=""
  [ -f "$kd/colvars.in" ] && cvopt="--colvars colvars.in"
  ( cd "$kd" || exit 1
    "$PY" "$SCRIPTS/cts_config.py" min1 "../../../${base}.pdb" "$TOPPAR" min1 --prev ../../../min0.coor \
        --bb ../../../bb.pdb --bb-scaling 1.0 $cvopt --steps "$MIN1_STEPS"
    $NAMD_CMD min1.conf > min1.log 2>&1 ) >> "$kd/stage.log" 2>&1

  if namd_ok "$kd/min1"; then
    ( cd "$kd" || exit 1
      "$PY" "$SCRIPTS/cts_config.py" min2 "../../../${base}.pdb" "$TOPPAR" min2 --prev min1.coor \
          --bb ../../../bb.pdb --bb-scaling "$BB_RELEASE" --steps "$MIN2_STEPS"
      $NAMD_CMD min2.conf > min2.log 2>&1 ) >> "$kd/stage.log" 2>&1
  fi

  st=ok
  namd_ok "$kd/min1" || st=min1_failed
  [ "$st" = ok ] && { namd_ok "$kd/min2" || st=min2_failed; }
  if [ "$st" != ok ]; then
    printf '%s\t%s\t%s\t%s\n' "$sys" "$v" "$K_EDIT" "$st" > "$kd/status.line"
    cat "$kd/status.line" >> status.tsv
    all_ok=0
    continue
  fi

  # Extract protein & run GBIS single-point energy for min1 and min2
  sp=""
  for m in min1 min2; do
    if ! "$PY" "$SCRIPTS/cts_extract.py" "$kd/$m.coor" "$kd/${m}_protein.pdb" > /dev/null; then
      st=extract_failed
      e=$(printf 'NA\tNA\tNA\tNA\tNA\tNA\tNA')
    else
      "$PY" "$SCRIPTS/cts_energy.py" write "$PWD/${sys}_autopsf.psf" "$PWD/$kd/${m}_protein.pdb" \
          "$TOPPAR" "$PWD/$kd/${m}_sp"
      $NAMD_CMD "$kd/${m}_sp.conf" > "$kd/${m}_sp.log" 2>&1
      e=""
      if grep -q "FATAL ERROR" "$kd/${m}_sp.log" || ! grep -q "End of program" "$kd/${m}_sp.log"; then
        st=sp_failed
      else
        e=$("$PY" "$SCRIPTS/cts_energy.py" parse "$kd/${m}_sp.log") || st=sp_failed
      fi
      case "$e" in ''|*NA*|*nan*|*inf*) st=sp_failed; e=$(printf 'NA\tNA\tNA\tNA\tNA\tNA\tNA');; esac
    fi
    if [ -z "$sp" ]; then sp="$e"; else sp="${sp}	${e}"; fi
  done

  mm1=$("$PY" "$SCRIPTS/cts_energy.py" minsummary "$kd/min1.log")
  mm2=$("$PY" "$SCRIPTS/cts_energy.py" minsummary "$kd/min2.log")
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sys" "$v" "$K_EDIT" "$st" "$mm1" "$mm2" "$sp" > "$kd/status.line"
  cat "$kd/status.line" >> status.tsv

  if [ "$st" = ok ]; then
    echo "$vproto" > "$kd/protocol.txt"
    rm -f "$kd"/min1.coor "$kd"/min1.vel "$kd"/min1.xsc "$kd"/min1.xst "$kd"/min1.log "$kd"/min1.conf \
          "$kd"/min2.coor "$kd"/min2.vel "$kd"/min2.xsc "$kd"/min2.xst "$kd"/min2.log "$kd"/min2.conf \
          "$kd"/*_sp.coor "$kd"/*_sp.vel "$kd"/*_sp.xsc "$kd"/*_sp.log "$kd"/*_sp.conf \
          "$kd"/colvars.in "$kd"/stage.log
  else
    all_ok=0
  fi
done < plan.tsv

# When every variant of this system succeeded, drop the large solvated box files immediately
if [ "$all_ok" = 1 ]; then
  echo "$proto" > done.flag
  rm -f fixed.pdb bb.pdb min0.coor min0.log min0.conf plan.tsv restraints.log \
        "${base}.pdb" "${base}.psf" "${sys}_autopsf.pdb" "${sys}_autopsf.psf" "${sys}.pdb"
fi
