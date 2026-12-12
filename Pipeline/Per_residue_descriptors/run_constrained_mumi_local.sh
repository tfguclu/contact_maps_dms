#!/bin/bash
# Run per-residue extraction and per-domain linear regression locally for Constrained MuMi (min1 & min2, step3 & step4a),
# then regenerate the unified comparison against Free MuMi and AF2 (step3 & step4a).
#
# Usage:
#   bash run_constrained_mumi_local.sh [STRUCTURES_DIR] [WORKERS]
#
# Default STRUCTURES_DIR: ../results  (where the 64 <DMS_id>.structures.tar.gz files live after scp from MN5)
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
STRUCTURES_DIR="${1:-$HERE/../results}"
WORKERS="${2:-16}"
PY="/Users/tfguclu/miniforge3/envs/nitro_boro_sheeto/bin/python"
FIT_SCRIPT="/Users/tfguclu/Desktop/PDZ3_evo/contact_to_structure/MN5_full_AF2_3_dec/analysis/per_residue_regression/fit_linear_regression.py"

echo "1) Extracting Constrained MuMi per-residue descriptors (min1 & min2 x step3 & step4a) from: $STRUCTURES_DIR"
"$PY" "$HERE/extract_mumi_cts_perres.py" \
    --structures-dir "$STRUCTURES_DIR" \
    --out-dir "$HERE" \
    --variants step3 step4a \
    --stages min1 min2 \
    --wt-variant free \
    --workers "$WORKERS"

echo "2) Running unified per-domain linear regression across Free MuMi, AF2, and Constrained MuMi (min1 & min2)..."
"$PY" "$FIT_SCRIPT" \
    --datasets free_mumi af2_step3 af2_step4a mumi_min1_step3 mumi_min1_step4a mumi_min2_step3 mumi_min2_step4a \
    --out-dir "$HERE/combined_results"

echo "Done! Results in $HERE/combined_results/"
