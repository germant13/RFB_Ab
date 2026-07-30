#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
CONFIG="${1:-config/closure.yaml}"
OUTDIR="${2:-closure_results}"
mkdir -p "$OUTDIR" logs
exec > >(tee "logs/04_lightweight_closure.log") 2>&1

python scripts/closure/01_balanced_ST_reanalysis.py \
  --config "$CONFIG" \
  --outdir "$OUTDIR/01_balanced_ST_reanalysis"
python scripts/closure/02_select_phylogenomic_subset.py \
  --config "$CONFIG" \
  --outdir "$OUTDIR/02_phylogenomic_subset"
python scripts/closure/04_make_tree_annotations.py \
  --config "$CONFIG" \
  --metadata "$OUTDIR/02_phylogenomic_subset/selected_metadata_with_paths.tsv" \
  --outdir "$OUTDIR/03_tree_annotations"
python scripts/closure/10_select_synteny_genomes.py \
  --config "$CONFIG" \
  --outdir "$OUTDIR/10_synteny_selection"

python scripts/closure/15_make_closure_plots.py \
  --balanced-summary "$OUTDIR/01_balanced_ST_reanalysis/balanced_global_metrics_summary.tsv" \
  --balanced-pair-summary "$OUTDIR/01_balanced_ST_reanalysis/balanced_pair_stability_summary.tsv" \
  --outdir "$OUTDIR/99_plots"
echo "[OK] Lightweight closure analyses completed: $OUTDIR"
