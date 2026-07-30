#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 2 ]]; then echo "Usage: $0 neighborhoods_outdir clinker_outdir" >&2; exit 1; fi
IN="$1"; OUT="$2"; mkdir -p "$OUT"
command -v clinker >/dev/null || { echo "[ERROR] Install clinker-py (not the unrelated clinker package)" >&2; exit 2; }
for GENE in ABUW0143 FhuE; do
  DIR="$IN/$GENE/genbanks"; [[ -d "$DIR" ]] || { echo "[WARN] Missing $DIR" >&2; continue; }
  mapfile -t GBKS < <(find "$DIR" -maxdepth 1 -name '*.gbk' -type f | sort)
  [[ "${#GBKS[@]}" -ge 2 ]] || { echo "[WARN] Need >=2 GenBank files for $GENE" >&2; continue; }
  mkdir -p "$OUT/$GENE"
  clinker "${GBKS[@]}" -p "$OUT/$GENE/${GENE}_clinker.html" -o "$OUT/$GENE/${GENE}_alignments.tsv" -dl $'\t' -f > "$OUT/$GENE/${GENE}_clinker.log" 2>&1
done
