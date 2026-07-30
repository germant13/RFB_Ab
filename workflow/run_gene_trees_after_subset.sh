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
print('' if cur is None else cur)
PY
}

META="$OUTDIR/02_phylogenomic_subset/selected_metadata_with_paths.tsv"
THREADS="$(read_yaml_value protein_trees.threads)"
MODEL="$(read_yaml_value protein_trees.iqtree_model)"
ABUW_FASTA="$(read_yaml_value inputs.ABUW0143_protein_fasta)"
FHUE_FASTA="$(read_yaml_value inputs.FhuE_protein_fasta)"

[[ -s "$META" ]] || { echo "[ERROR] Missing selected metadata: $META" >&2; exit 2; }
for item in "ABUW0143:$ABUW_FASTA" "FhuE:$FHUE_FASTA"; do
  gene="${item%%:*}"; fasta="${item#*:}"
  [[ -s "$fasta" ]] || { echo "[ERROR] Missing protein FASTA for $gene: $fasta" >&2; exit 2; }
  sel_dir="$OUTDIR/06_selected_sequences/$gene"
  python scripts/closure/06_extract_sequences_from_multifasta.py \
    --metadata "$META" --fasta "$fasta" --gene "$gene" --outdir "$sel_dir"
  selected="$sel_dir/${gene}_selected.fasta"
  [[ -s "$selected" ]] || selected="$(find "$sel_dir" -maxdepth 1 -type f -name '*.fasta' | head -n1)"
  bash scripts/closure/07_build_gene_or_protein_trees.sh \
    "$selected" "$OUTDIR/07_protein_trees/$gene" "$gene" "$THREADS" "$MODEL"
done

echo "[OK] Protein trees completed."
