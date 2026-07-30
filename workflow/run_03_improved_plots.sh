#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
RESULTS_DIR="${1:-results}"
OUTDIR="${2:-improved_plots}"
TOP_ST="${TOP_ST:-20}"
TOP_ALLELES="${TOP_ALLELES:-12}"
TOP_PAIRS="${TOP_PAIRS:-35}"
FORMATS="${FORMATS:-png,pdf}"
mkdir -p "$OUTDIR" logs

python scripts/plots/plot_rif_associations.py \
  --results-dir "$RESULTS_DIR" \
  --outdir "$OUTDIR" \
  --top-st "$TOP_ST" \
  --top-alleles "$TOP_ALLELES" \
  --top-pairs "$TOP_PAIRS" \
  --formats "$FORMATS" 2>&1 | tee logs/03_improved_plots.log
