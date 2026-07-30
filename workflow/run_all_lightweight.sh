#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
ASSOC_CONFIG="${1:-config/association.yaml}"
EXT_CONFIG="${2:-config/extended.yaml}"
CLOSURE_CONFIG="${3:-config/closure.yaml}"
N_PERM="${4:-}"

bash workflow/run_01_association.sh "$ASSOC_CONFIG" "$N_PERM"
bash workflow/run_02_extended.sh results extended_association_results "$EXT_CONFIG"
bash workflow/run_03_improved_plots.sh results improved_plots
bash workflow/run_04_lightweight_closure.sh "$CLOSURE_CONFIG" closure_results

echo "[OK] All lightweight modules completed."
