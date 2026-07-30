#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
RESULTS_DIR="${1:-results}"
OUTDIR="${2:-extended_association_results}"
CONFIG="${3:-config/extended.yaml}"
mkdir -p "$OUTDIR" logs
exec > >(tee "logs/02_extended.log") 2>&1

python scripts/extended/00_check_inputs.py --results-dir "$RESULTS_DIR"
python scripts/extended/01_prioritize_pairs.py \
  --results-dir "$RESULTS_DIR" \
  --outdir "$OUTDIR/01_pair_prioritization" \
  --config "$CONFIG"
python scripts/extended/02_within_ST_residual_cooccurrence.py \
  --results-dir "$RESULTS_DIR" \
  --outdir "$OUTDIR/02_within_ST_residuals" \
  --config "$CONFIG"
python scripts/extended/03_ST_stratified_pair_diagnostics.py \
  --results-dir "$RESULTS_DIR" \
  --prioritization-dir "$OUTDIR/01_pair_prioritization" \
  --outdir "$OUTDIR/03_ST_stratified_pair_diagnostics" \
  --config "$CONFIG"
python scripts/extended/04_other_dominated_ST_breakdown.py \
  --results-dir "$RESULTS_DIR" \
  --outdir "$OUTDIR/04_other_dominated_ST_breakdown" \
  --config "$CONFIG"
python scripts/extended/05_make_extended_summary_plots.py \
  --prioritization-dir "$OUTDIR/01_pair_prioritization" \
  --residual-dir "$OUTDIR/02_within_ST_residuals" \
  --diagnostics-dir "$OUTDIR/03_ST_stratified_pair_diagnostics" \
  --other-dir "$OUTDIR/04_other_dominated_ST_breakdown" \
  --outdir "$OUTDIR/05_summary_plots" \
  --config "$CONFIG"
echo "[OK] Extended analyses completed: $OUTDIR"
