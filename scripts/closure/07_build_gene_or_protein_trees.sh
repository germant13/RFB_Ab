#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  07_build_gene_or_protein_trees.sh input.fasta outdir gene_label [threads] [model]

Builds an alignment with MAFFT, trims with trimAl if available, and infers a tree with IQ-TREE.
Works for protein FASTA or nucleotide CDS FASTA. Choose model=MFP for automatic model search.
EOF
}

if [[ $# -lt 3 ]]; then usage; exit 1; fi
FASTA="$1"
OUTDIR="$2"
GENE="$3"
THREADS="${4:-16}"
MODEL="${5:-MFP}"
mkdir -p "$OUTDIR"
command -v mafft >/dev/null || { echo "[ERROR] mafft not found" >&2; exit 2; }
command -v iqtree2 >/dev/null || command -v iqtree >/dev/null || { echo "[ERROR] iqtree2/iqtree not found" >&2; exit 2; }
IQTREE=$(command -v iqtree2 || command -v iqtree)

ALN="$OUTDIR/${GENE}.mafft.aln.fasta"
TRIM="$OUTDIR/${GENE}.mafft.trimmed.fasta"

mafft --auto --thread "$THREADS" "$FASTA" > "$ALN" 2> "$OUTDIR/${GENE}.mafft.log"

if command -v trimal >/dev/null; then
  trimal -in "$ALN" -out "$TRIM" -automated1 > "$OUTDIR/${GENE}.trimal.log" 2>&1 || cp "$ALN" "$TRIM"
else
  echo "[WARN] trimAl not found; using untrimmed alignment." >&2
  cp "$ALN" "$TRIM"
fi

"$IQTREE" -s "$TRIM" -m "$MODEL" -B 1000 -T AUTO -pre "$OUTDIR/${GENE}_iqtree" > "$OUTDIR/${GENE}.iqtree.log" 2>&1

echo "[OK] Tree completed: $OUTDIR/${GENE}_iqtree.treefile"
