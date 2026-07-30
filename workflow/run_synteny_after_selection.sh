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

SEL="$OUTDIR/10_synteny_selection/synteny_selection_with_paths.tsv"
ABUW_QUERY="$(read_yaml_value inputs.ABUW0143_query_protein)"
FHUE_QUERY="$(read_yaml_value inputs.FhuE_query_protein)"
CPUS="$(read_yaml_value synteny.prokka_cpus)"
FLANK="$(read_yaml_value synteny.flank_genes)"
EVALUE="$(read_yaml_value synteny.blastp_evalue)"
IDENTITY="$(read_yaml_value synteny.min_blastp_identity)"
QCOV="$(read_yaml_value synteny.min_blastp_qcov)"

[[ -s "$SEL" ]] || { echo "[ERROR] Missing $SEL. Run lightweight closure selection first." >&2; exit 2; }
[[ -s "$ABUW_QUERY" ]] || { echo "[ERROR] Missing ABUW0143 query protein: $ABUW_QUERY" >&2; exit 2; }
[[ -s "$FHUE_QUERY" ]] || { echo "[ERROR] Missing FhuE query protein: $FHUE_QUERY" >&2; exit 2; }

bash scripts/closure/11_run_prokka_synteny.sh "$SEL" "$OUTDIR/11_prokka_synteny" "$CPUS"
python scripts/closure/12_extract_neighborhoods_from_prokka.py \
  --selection "$SEL" \
  --prokka-dir "$OUTDIR/11_prokka_synteny/prokka" \
  --ABUW0143-query "$ABUW_QUERY" \
  --FhuE-query "$FHUE_QUERY" \
  --outdir "$OUTDIR/12_neighborhoods" \
  --flank-genes "$FLANK" \
  --blastp-evalue "$EVALUE" \
  --min-identity "$IDENTITY" \
  --min-qcov "$QCOV"
bash scripts/closure/13_run_clinker.sh "$OUTDIR/12_neighborhoods" "$OUTDIR/13_clinker"
python scripts/closure/14_summarize_synteny.py \
  --gene-order "$OUTDIR/12_neighborhoods/neighborhood_gene_order_with_metadata.tsv" \
  --outdir "$OUTDIR/12_neighborhoods/summary"
python scripts/closure/15_make_closure_plots.py \
  --synteny-summary "$OUTDIR/12_neighborhoods/summary/synteny_summary.tsv" \
  --outdir "$OUTDIR/99_plots"

echo "[OK] Synteny analysis completed."
