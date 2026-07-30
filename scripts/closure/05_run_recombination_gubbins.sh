#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  05_run_recombination_gubbins.sh core_alignment.fasta outdir [threads]

Runs Gubbins on a core genome alignment. Use this for whole/core-genome
recombination filtering and to obtain a recombination-filtered tree.
EOF
}

if [[ $# -lt 2 ]]; then usage; exit 1; fi
ALN="$1"
OUTDIR="$2"
THREADS="${3:-16}"
mkdir -p "$OUTDIR"
command -v run_gubbins.py >/dev/null || command -v gubbins >/dev/null || { echo "[ERROR] gubbins not found" >&2; exit 2; }
GUBBINS=$(command -v run_gubbins.py || command -v gubbins)

"$GUBBINS" --prefix "$OUTDIR/gubbins" --threads "$THREADS" "$ALN" > "$OUTDIR/gubbins.log" 2>&1

echo "[OK] Gubbins finished. Check $OUTDIR/gubbins.* and $OUTDIR/gubbins.log"
