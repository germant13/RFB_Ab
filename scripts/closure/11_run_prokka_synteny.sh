#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 2 ]]; then echo "Usage: $0 selection.tsv outdir [cpus]" >&2; exit 1; fi
SEL="$1"; OUTDIR="$2"; CPUS="${3:-4}"; mkdir -p "$OUTDIR/logs" "$OUTDIR/prokka"
command -v prokka >/dev/null || { echo "[ERROR] prokka not found" >&2; exit 2; }
awk -F'\t' 'NR==1 {for(i=1;i<=NF;i++){if($i=="genome_id")gi=i;if($i=="genome_path")gp=i} if(!gi||!gp){print "[ERROR] required columns missing">"/dev/stderr";exit 3} next} {print $gi"\t"$gp}' "$SEL" | sort -u |
while IFS=$'\t' read -r SAMPLE FASTA; do
  [[ -z "$SAMPLE" || -z "$FASTA" ]] && continue
  [[ -s "$FASTA" ]] || { echo "[WARN] Missing genome: $FASTA" >&2; continue; }
  CLEAN=$(echo "$SAMPLE" | sed 's/[^A-Za-z0-9_.-]/_/g')
  [[ -s "$OUTDIR/prokka/$CLEAN/$CLEAN.gff" ]] && { echo "[SKIP] $CLEAN"; continue; }
  prokka --outdir "$OUTDIR/prokka/$CLEAN" --prefix "$CLEAN" --locustag "${CLEAN:0:16}" --cpus "$CPUS" --force "$FASTA" > "$OUTDIR/logs/$CLEAN.prokka.log" 2>&1
done
