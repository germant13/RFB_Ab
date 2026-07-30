#!/usr/bin/env bash
set -euo pipefail

SOURCE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP="$(mktemp -d "${TMPDIR:-/tmp}/rif_assoc_smoke.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT
TEST_ROOT="$TMP/repository"
mkdir -p "$TEST_ROOT"
cp -a "$SOURCE_ROOT/config" "$SOURCE_ROOT/scripts" "$SOURCE_ROOT/workflow" "$SOURCE_ROOT/example_data" "$TEST_ROOT/"
mkdir -p "$TEST_ROOT/results" "$TEST_ROOT/extended_association_results" "$TEST_ROOT/improved_plots" "$TEST_ROOT/closure_results" "$TEST_ROOT/logs"
cd "$TEST_ROOT"

python -m compileall -q scripts
while IFS= read -r f; do bash -n "$f"; done < <(find workflow scripts/closure -type f -name '*.sh' | sort)

python scripts/association/run_pipeline.py \
  --config config/association.yaml \
  --n-permutations 19

bash workflow/run_02_extended.sh results extended_association_results config/extended.yaml
FORMATS=png bash workflow/run_03_improved_plots.sh results improved_plots
bash workflow/run_04_lightweight_closure.sh config/closure.example.yaml closure_results

required=(
  results/02_master_table/master_ST_ABUW0143_FhuE.tsv
  results/04_global_association/global_association_summary.tsv
  results/05_pairwise_ABUW0143_FhuE/pairwise_ABUW0143_FhuE_associations.tsv
  extended_association_results/01_pair_prioritization/all_pairs_annotated.tsv
  extended_association_results/02_within_ST_residuals/within_ST_expected_residuals.tsv
  improved_plots/tables/key_global_interpretation_metrics.tsv
  closure_results/01_balanced_ST_reanalysis/balanced_global_metrics_summary.tsv
  closure_results/02_phylogenomic_subset/selected_metadata_with_paths.tsv
)
for f in "${required[@]}"; do
  [[ -s "$f" ]] || { echo "[FAIL] Missing or empty: $f" >&2; exit 1; }
done

echo "[PASS] Lightweight smoke test completed in temporary directory: $TEST_ROOT"
