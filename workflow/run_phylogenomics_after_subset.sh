#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
CONFIG="${1:-config/closure.yaml}"
OUTDIR="${2:-closure_results}"

read_yaml_value() {
  python - "$CONFIG" "$1" <<'PY'
import sys, yaml
with open(sys.argv[1]) as fh:
    cfg = yaml.safe_load(fh)
cur = cfg
for key in sys.argv[2].split('.'):
    cur = cur[key]
print(cur)
PY
}

REFERENCE="$(read_yaml_value inputs.reference_genome)"
THREADS="$(read_yaml_value core_tree.threads)"
THREADS_PER_JOB="$(read_yaml_value core_tree.threads_per_snippy_job)"
USE_GUBBINS="$(read_yaml_value core_tree.use_gubbins)"
MODEL="$(read_yaml_value core_tree.iqtree_model)"
BOOTSTRAP="$(read_yaml_value core_tree.iqtree_bootstrap)"
META="$OUTDIR/02_phylogenomic_subset/genome_paths.tsv"
CORE_OUT="$OUTDIR/04_core_tree"

[[ -s "$META" ]] || { echo "[ERROR] Missing $META. Run workflow/run_04_lightweight_closure.sh first." >&2; exit 2; }
[[ -s "$REFERENCE" ]] || { echo "[ERROR] Reference genome not found: $REFERENCE" >&2; exit 2; }

bash scripts/closure/03_make_core_tree_snippy.sh \
  "$META" "$REFERENCE" "$CORE_OUT" "$THREADS" "$THREADS_PER_JOB" "$MODEL" "$BOOTSTRAP"

GUBBINS_ALN="$CORE_OUT/core/core.clean.full.aln"
if [[ "$USE_GUBBINS" == "True" || "$USE_GUBBINS" == "true" ]]; then
  bash scripts/closure/05_run_recombination_gubbins.sh "$GUBBINS_ALN" "$OUTDIR/05_gubbins" "$THREADS"
fi

echo "[OK] Core tree: $CORE_OUT/core/core_iqtree.treefile"
