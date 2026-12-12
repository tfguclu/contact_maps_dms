#!/bin/bash
# Runs one domain (10 selected mutants) of the 640-mutant shuffled AF2 pair_bias control on 1 MN5 ACC node:
#   1. Reuse existing WT.pdb and wt_metrics.json extracted from $ORIG_RESULTS/<DMS_id>_pdbs.tar.gz (never refold WT)
#   2. 4 parallel GPU workers (CUDA_VISIBLE_DEVICES=0..3), each compiling AF2 once
#   3. Verify exact 20 keys (10 mutants x {step3_shuf, step4a_shuf}) and non-empty PDBs,
#      publish $RESULTS/<DMS_id>.summary.csv, <DMS_id>.wt.json, and <DMS_id>_pdbs.tar.gz
#   4. Clean $WORK/<DMS_id> when CLEAN_WORK=1
#
# Copied from run_domain.sh without modifying the original.
set -u

did="$1"
ROOT="${ROOT:-$(cd "$(dirname "$0")/.." && pwd)}"
SHUF_DIR="${SHUF_DIR:-/gpfs/scratch/<account>/shuffle_control_640}"
STEP4A_DIR="${STEP4A_DIR:-$SHUF_DIR/inputs/step4a_shuf1}"
MANIFEST="${MANIFEST:-$SHUF_DIR/manifest_640.csv}"
WORK="${WORK:-$ROOT/work_shuf640}"
RESULTS="${RESULTS:-$ROOT/results_shuf640}"
ORIG_RESULTS="${ORIG_RESULTS:-$ROOT/results}"
LOGS="${LOGS:-$ROOT/logs_shuf640}"
MAX_MUTANTS="${MAX_MUTANTS:-0}"
STEPS="${STEPS:-60}"
LR="${LR:-0.05}"
RECYCLES="${RECYCLES:-3}"
EVAL_RECYCLES="${EVAL_RECYCLES:-3}"
NGPU="${NGPU:-4}"
CLEAN_WORK="${CLEAN_WORK:-1}"

mkdir -p "$WORK/$did" "$RESULTS" "$LOGS/$did"

ENV=/gpfs/apps/MN5/ACC/MINIFORGE/24.3.0-0/envs/colabfold161
PY="${PY_BIN:-$ENV/bin/python}"

if [ -s "$RESULTS/${did}.summary.csv" ] && [ -s "$RESULTS/${did}_pdbs.tar.gz" ] && [ -s "$RESULTS/${did}.wt.json" ]; then
  echo "[$(date)] $did already complete in $RESULTS, skipping."
  exit 0
fi

echo "[$(date)] [$did] Step 1/3: extracting existing WT.pdb & wt_metrics.json from $ORIG_RESULTS/${did}_pdbs.tar.gz"
if [ ! -f "$ORIG_RESULTS/${did}_pdbs.tar.gz" ]; then
  echo "[$(date)] [$did] ERROR: missing existing $ORIG_RESULTS/${did}_pdbs.tar.gz" >&2
  exit 1
fi
if [ ! -s "$WORK/$did/WT.pdb" ] || [ ! -s "$WORK/$did/wt_metrics.json" ]; then
  tar xzf "$ORIG_RESULTS/${did}_pdbs.tar.gz" -C "$WORK/$did" WT.pdb wt_metrics.json || {
    echo "[$(date)] [$did] ERROR: failed to extract WT.pdb / wt_metrics.json" >&2
    exit 1
  }
fi
if [ ! -s "$WORK/$did/WT.pdb" ] || [ ! -s "$WORK/$did/wt_metrics.json" ]; then
  echo "[$(date)] [$did] ERROR: WT.pdb or wt_metrics.json missing/empty after extract" >&2
  exit 1
fi

echo "[$(date)] [$did] Step 2/3: launching $NGPU GPU workers (step3_shuf, step4a_shuf; MAX_MUTANTS=$MAX_MUTANTS)"
PIDS=()
for k in $(seq 0 $((NGPU - 1))); do
  (
    export CUDA_VISIBLE_DEVICES=$k
    "$PY" "$ROOT/scripts/run_domain_worker_shuf640.py" \
      --did "$did" --step4a-dir "$STEP4A_DIR" --manifest "$MANIFEST" \
      --step3-name step3_shuf --step4a-name step4a_shuf \
      --worker-id "$k" --num-workers "$NGPU" \
      --steps "$STEPS" --lr "$LR" --recycles "$RECYCLES" --eval-recycles "$EVAL_RECYCLES" \
      --max-mutants "$MAX_MUTANTS" --work-dir "$WORK/$did" \
      > "$LOGS/$did/worker_${k}.log" 2>&1
  ) &
  PIDS+=($!)
done

FAIL=0
for k in $(seq 0 $((NGPU - 1))); do
  if ! wait "${PIDS[$k]}"; then
    echo "[$(date)] [$did] ERROR: worker $k failed — see $LOGS/$did/worker_${k}.log"
    FAIL=1
  fi
done
if [ "$FAIL" -ne 0 ]; then
  echo "[$(date)] [$did] Aborting merge/pack so domain can be cleanly resumed."
  exit 1
fi

echo "[$(date)] [$did] Step 3/3: verifying exact keys & PDBs, packing archive, and publishing summary CSV"
"$PY" - "$WORK/$did" "$STEP4A_DIR/${did}.csv" "$MAX_MUTANTS" "$RESULTS/${did}.summary.csv.tmp" <<'PY'
import glob, sys, pandas as pd
from pathlib import Path
wdir, step4a_csv, max_m, tmp_csv = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
inp = pd.read_csv(step4a_csv)
if max_m > 0:
    inp = inp.iloc[:max_m]
expected_keys = {(int(r.res), str(r.mut), st) for r in inp.itertuples() for st in ("step3_shuf", "step4a_shuf")}
files = sorted(glob.glob(f"{wdir}/worker_*.csv"))
assert files, f"No worker CSVs in {wdir}"
df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
df = df.drop_duplicates(subset=["res", "mut", "step"]).sort_values(["res", "mut", "step"]).reset_index(drop=True)
observed_keys = {(int(r.res), str(r.mut), str(r.step)) for r in df.itertuples()}
assert observed_keys == expected_keys and len(df) == len(expected_keys), (
    f"Key mismatch: missing={len(expected_keys - observed_keys)}, extra={len(observed_keys - expected_keys)}"
)
pdb_dir = Path(wdir) / "pdbs"
missing_pdbs = [
    f"{r.mutation}_{r.step}.pdb" for r in df.itertuples()
    if not (pdb_dir / f"{r.mutation}_{r.step}.pdb").is_file() or (pdb_dir / f"{r.mutation}_{r.step}.pdb").stat().st_size == 0
]
assert not missing_pdbs, f"Missing/empty PDBs ({len(missing_pdbs)}): {missing_pdbs[:5]}"
df.to_csv(tmp_csv, index=False)
print(f"Verified exact {len(df)}/{len(expected_keys)} mutation-step keys and non-empty PDBs")
PY
if [ $? -ne 0 ]; then
  rm -f "$RESULTS/${did}.summary.csv.tmp"
  echo "[$(date)] [$did] ERROR: exact-key completeness check failed; not publishing results."
  exit 1
fi

if ! ( cd "$WORK/$did" && tar czf "$RESULTS/${did}_pdbs.tar.gz.tmp" WT.pdb wt_metrics.json pdbs && mv "$RESULTS/${did}_pdbs.tar.gz.tmp" "$RESULTS/${did}_pdbs.tar.gz" ); then
  rm -f "$RESULTS/${did}_pdbs.tar.gz.tmp" "$RESULTS/${did}.summary.csv.tmp"
  echo "[$(date)] [$did] ERROR: PDB archive failed; not publishing summary."
  exit 1
fi

cp "$WORK/$did/wt_metrics.json" "$RESULTS/${did}.wt.json" || exit 1
if ! mv "$RESULTS/${did}.summary.csv.tmp" "$RESULTS/${did}.summary.csv"; then
  echo "[$(date)] [$did] ERROR: failed to publish summary CSV."
  exit 1
fi

if [ "$CLEAN_WORK" = "1" ]; then
  rm -rf "$WORK/$did"
fi

echo "[$(date)] [$did] DONE -> $RESULTS/${did}.summary.csv, ${did}.wt.json & ${did}_pdbs.tar.gz"
