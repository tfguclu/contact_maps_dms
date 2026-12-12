#!/bin/bash
# One system (one solvated box) through every variant, with a stiffness ramp on the edit walls.
#
#   min0   solvent relaxation, protein fixed                     run once, shared by every variant
#   per K_EDIT in $K_EDIT_LIST, in increasing order:
#     min1 backbone restrained + Colvars walls at that stiffness, started from the PREVIOUS rung
#     min2 Colvars off, backbone restraint scaled down            persistence of what min1 achieved
#
# EVERY variant walks the same ramp, 'free' and 'cage' included. Their walls do not depend on K_EDIT, so for
# them the rungs are simply repeated minimisation -- which is the point: a k200 edited structure has had two
# prior restrained minimisations, and its baseline must have had the same, or the comparison confounds
# stiffness with minimisation history.
#
# Needs: SCRIPTS, TOPPAR, NAMD_CMD, CTS_ROOT, PY. Optional: VARIANTS, K_EDIT_LIST, MIN{0,1,2}_STEPS,
# K_KEEP, K_BB, BB_RELEASE. Usage: run_system.sh SYSTEM_DIR
set -u
d=$1; sys=$(basename "$d"); cd "$d" || exit 1
base=${sys}_autopsf_wb_ionized
: "${PY:=python3}"
: "${MIN0_STEPS:=2000}"; : "${MIN1_STEPS:=10000}"; : "${MIN2_STEPS:=5000}"
: "${K_EDIT_LIST:=10 50 200}"; : "${K_KEEP:=2}"; : "${K_BB:=1}"; : "${BB_RELEASE:=0.1}"

if [ ! -f ${base}.psf ]; then printf '%s\t-\t-\tbuild_failed\n' "$sys" > status.tsv; exit 0; fi

SYSVARS=$("$PY" - "$sys" "${VARIANTS:-}" <<'PY'
import os, sys, pandas as pd
V = pd.read_csv(os.path.join(os.environ['CTS_ROOT'], 'inputs', 'variants.csv'))
have = list(V[V.system == sys.argv[1]].variant)
want = sys.argv[2].split() if len(sys.argv) > 2 and sys.argv[2].strip() else have
print(' '.join([v for v in have if v in want]))
PY
)
[ -z "$SYSVARS" ] && { printf '%s\t-\t-\tno_variants\n' "$sys" > status.tsv; exit 0; }

# ---- min0: relax solvent around the rebuilt side chain (shared by every variant) --------------------------
if [ ! -s min0.coor ]; then
  "$PY" "$SCRIPTS/cts_restraints.py" "$sys" free "$PWD" "$PWD" --k-keep "$K_KEEP" --k-bb "$K_BB" \
      > restraints_free.log 2>&1 || exit 1
  "$PY" "$SCRIPTS/cts_config.py" min0 ${base}.pdb "$TOPPAR" min0 --fixed fixed.pdb --steps "$MIN0_STEPS" || exit 1
  $NAMD_CMD min0.conf > min0.log 2>&1
  if grep -q "FATAL ERROR" min0.log || ! grep -q "End of program" min0.log || [ ! -s min0.coor ]; then
    printf '%s\t-\t-\tmin0_failed\n' "$sys" > status.tsv; exit 0; fi
fi

# a NAMD run counts as finished only with no fatal error, a clean exit, and a non-empty output
namd_ok () { [ -f "$1.log" ] && ! grep -q "FATAL ERROR" "$1.log" && grep -q "End of program" "$1.log" \
             && [ -s "$1.coor" ]; }

: > status.tsv
DONE=""
for v in $SYSVARS; do
  prev=""; ramp_ok=1
  for k in $K_EDIT_LIST; do
    kd=$(printf 'runs/%s/k%03d' "$v" "$k")
    mkdir -p "$kd"
    # everything that changes the result; a rerun with different settings must not reuse an old run
    proto="K_EDIT=$k K_KEEP=$K_KEEP K_BB=$K_BB BB_RELEASE=$BB_RELEASE MIN0=$MIN0_STEPS MIN1=$MIN1_STEPS MIN2=$MIN2_STEPS"
    same_proto=0; [ "$(cat "$kd/protocol.txt" 2>/dev/null)" = "$proto" ] && same_proto=1

    have_struct=0
    [ -s "$kd/min1_protein.pdb" ] && [ -s "$kd/min2_protein.pdb" ] && have_struct=1
    if [ "$same_proto" = 1 ] && [ "$have_struct" = 1 ] && grep -q $'\tok\t' "$kd/status.line" 2>/dev/null; then
      cat "$kd/status.line" >> status.tsv; DONE="$DONE $kd"
      [ -s "$kd/min1.coor" ] && prev=$kd
      continue
    fi

    "$PY" "$SCRIPTS/cts_restraints.py" "$sys" "$v" "$PWD" "$PWD/$kd" --pdb-dir "$PWD" \
        --k-edit "$k" --k-keep "$K_KEEP" --k-bb "$K_BB" > "$kd/restraints.log" 2>&1 || {
      printf '%s\t%s\t%s\trestraints_failed\n' "$sys" "$v" "$k" > "$kd/status.line"
      cat "$kd/status.line" >> status.tsv; ramp_ok=0; break; }

    # reuse an identical wall set already run AT THE SAME RUNG of this system (step3 == step4a for 32 of 72
    # mutants). Restricting to the same rung keeps the minimisation history matched.
    twin=""
    if [ -f "$kd/colvars.in" ] && [ "$v" != free ] && [ "$v" != cage ]; then
      h=$(grep -v '^#' "$kd/colvars.in" | cksum | cut -d' ' -f1)   # the comment names the variant
      for p in $DONE; do
        [ "$(basename "$p")" = "$(basename "$kd")" ] || continue
        [ -f "$p/colvars.in" ] || continue
        [ "$(grep -v '^#' "$p/colvars.in" | cksum | cut -d' ' -f1)" = "$h" ] && { twin=$p; break; }
      done
    fi
    if [ -n "$twin" ] && [ -s "$twin/min1_protein.pdb" ] && [ -s "$twin/min2_protein.pdb" ]; then
      cp -f "$twin/min1_protein.pdb" "$twin/min2_protein.pdb" "$kd/" 2>/dev/null
      cp -f "$twin/min1.coor" "$kd/min1.coor" 2>/dev/null
      awk -v v="$v" -v k="$k" 'BEGIN{FS=OFS="\t"} {$2=v; $3=k; print}' "$twin/status.line" > "$kd/status.line"
      echo "$proto" > "$kd/protocol.txt"
      cat "$kd/status.line" >> status.tsv; DONE="$DONE $kd"
      [ -s "$kd/min1.coor" ] && prev=$kd
      continue
    fi

    # if the structures are already there under this protocol and only the scoring failed, rescore them:
    # re-minimising would break the ramp lineage that the downstream rungs were built on
    if [ "$same_proto" = 1 ] && [ "$have_struct" = 1 ]; then
      echo "[$sys/$v/k$k] structures present, redoing the energy readout only" >&2
    else
      cvopt=""; [ -f "$kd/colvars.in" ] && cvopt="--colvars colvars.in"
      start="../../../min0.coor"; [ -n "$prev" ] && start="../$(basename "$prev")/min1.coor"
      ( cd "$kd" || exit 1
        "$PY" "$SCRIPTS/cts_config.py" min1 "../../../${base}.pdb" "$TOPPAR" min1 --prev "$start" \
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
        printf '%s\t%s\t%s\t%s\n' "$sys" "$v" "$k" "$st" > "$kd/status.line"
        cat "$kd/status.line" >> status.tsv; ramp_ok=0; break; fi
      for m in min1 min2; do
        "$PY" "$SCRIPTS/cts_extract.py" "$kd/$m.coor" "$kd/${m}_protein.pdb" > /dev/null \
          || { printf '%s\t%s\t%s\textract_failed\n' "$sys" "$v" "$k" > "$kd/status.line"
               cat "$kd/status.line" >> status.tsv; ramp_ok=0; break 2; }
      done
    fi

    # ---- protein-only GBIS single point for each stage ----
    st=ok; sp=""
    for m in min1 min2; do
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
      if [ -z "$sp" ]; then sp="$e"; else sp="${sp}	${e}"; fi
    done
    mm1=$("$PY" "$SCRIPTS/cts_energy.py" minsummary "$kd/min1.log")
    mm2=$("$PY" "$SCRIPTS/cts_energy.py" minsummary "$kd/min2.log")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sys" "$v" "$k" "$st" "$mm1" "$mm2" "$sp" > "$kd/status.line"
    cat "$kd/status.line" >> status.tsv
    rm -f "$kd"/min1.vel "$kd"/min1.xsc "$kd"/min1.xst "$kd"/min2.vel "$kd"/min2.xsc "$kd"/min2.xst \
          "$kd"/*_sp.coor "$kd"/*_sp.vel "$kd"/*_sp.xsc

    # a rung that did not finish cleanly must not seed the next rung or serve as a twin
    if [ "$st" = ok ]; then
      echo "$proto" > "$kd/protocol.txt"
      rm -f "$kd/min2.coor"                 # nothing reads it again: min2_protein.pdb is the record
      DONE="$DONE $kd"; prev=$kd
    else
      ramp_ok=0; break
    fi
  done
  if [ "$ramp_ok" = 1 ]; then
    for k in $K_EDIT_LIST; do rm -f "$(printf 'runs/%s/k%03d' "$v" "$k")/min1.coor"; done
  else
    echo "[$sys/$v] ramp stopped at K_EDIT=${k:-?}; checkpoints kept for retry" >&2
  fi
done
rm -f min0.vel min0.xsc min0.xst
