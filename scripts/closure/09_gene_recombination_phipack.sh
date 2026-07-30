#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  09_gene_recombination_phipack.sh cds_sequences.fna outdir gene_label [threads]

Runs MAFFT on CDS nucleotide sequences and PHIPack Phi test. This is only valid for nucleotide CDS alignments,
not amino-acid/protein alignments.
EOF
}

if [[ $# -lt 3 ]]; then usage; exit 1; fi
FASTA="$1"
OUTDIR="$2"
GENE="$3"
THREADS="${4:-8}"
mkdir -p "$OUTDIR"
command -v mafft >/dev/null || { echo "[ERROR] mafft not found" >&2; exit 2; }
command -v Phi >/dev/null || { echo "[ERROR] Phi from PHIPack not found" >&2; exit 2; }

ALN="$OUTDIR/${GENE}.cds.mafft.aln.fasta"
mafft --auto --thread "$THREADS" "$FASTA" > "$ALN" 2> "$OUTDIR/${GENE}.cds.mafft.log"
Phi -f "$ALN" > "$OUTDIR/${GENE}.PhiPack.txt" 2>&1 || {
  echo "[WARN] PhiPack returned non-zero exit code. Check output: $OUTDIR/${GENE}.PhiPack.txt" >&2
}

echo "[OK] PHI test output: $OUTDIR/${GENE}.PhiPack.txt"
