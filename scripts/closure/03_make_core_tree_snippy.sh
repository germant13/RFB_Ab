#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 3 ]]; then echo "Usage: $0 genome_paths.tsv reference.fna outdir [threads] [threads_per_job] [iqtree_model] [bootstrap]" >&2; exit 1; fi
GENOME_TSV="$1"; REF="$2"; OUTDIR="$3"; THREADS="${4:-24}"; THREADS_PER_JOB="${5:-4}"; MODEL="${6:-GTR+F+R}"; BOOTSTRAP="${7:-1000}"
JOBS=$((THREADS / THREADS_PER_JOB)); [[ "$JOBS" -lt 1 ]] && JOBS=1
[[ -s "$GENOME_TSV" ]] || { echo "[ERROR] Missing genome table: $GENOME_TSV" >&2; exit 2; }
[[ -s "$REF" ]] || { echo "[ERROR] Missing reference: $REF" >&2; exit 2; }
mkdir -p "$OUTDIR/snippy_runs" "$OUTDIR/core" "$OUTDIR/logs"
for cmd in snippy snippy-core snippy-clean_full_aln snp-sites; do command -v "$cmd" >/dev/null || { echo "[ERROR] $cmd not found" >&2; exit 2; }; done
command -v iqtree2 >/dev/null || command -v iqtree >/dev/null || { echo "[ERROR] iqtree2/iqtree not found" >&2; exit 2; }
IQTREE=$(command -v iqtree2 || command -v iqtree)
CMD_FILE="$OUTDIR/snippy_commands.txt"; : > "$CMD_FILE"
awk -F'\t' 'NR==1 {for(i=1;i<=NF;i++){if($i=="genome_id")gi=i;if($i=="genome_path")gp=i} if(!gi||!gp){print "[ERROR] required columns missing">"/dev/stderr";exit 3} next} {print $gi"\t"$gp}' "$GENOME_TSV" |
while IFS=$'\t' read -r SAMPLE FASTA; do
  [[ -z "$SAMPLE" || -z "$FASTA" ]] && continue
  [[ -s "$FASTA" ]] || { echo "[ERROR] Missing genome for $SAMPLE: $FASTA" >&2; exit 3; }
  [[ -s "$OUTDIR/snippy_runs/$SAMPLE/snps.tab" ]] && { echo "[SKIP] $SAMPLE" >&2; continue; }
  printf "snippy --cpus %q --outdir %q --ref %q --ctgs %q > %q 2>&1\n" "$THREADS_PER_JOB" "$OUTDIR/snippy_runs/$SAMPLE" "$REF" "$FASTA" "$OUTDIR/logs/$SAMPLE.snippy.log" >> "$CMD_FILE"
done
N=$(wc -l < "$CMD_FILE" | awk '{print $1}')
if [[ "$N" -gt 0 ]]; then if command -v parallel >/dev/null; then parallel -j "$JOBS" < "$CMD_FILE"; else bash "$CMD_FILE"; fi; fi
mapfile -t RUNS < <(find "$OUTDIR/snippy_runs" -mindepth 1 -maxdepth 1 -type d -exec test -s '{}/snps.tab' ';' -print | sort)
[[ "${#RUNS[@]}" -ge 2 ]] || { echo "[ERROR] Need at least two completed Snippy runs" >&2; exit 3; }
snippy-core --ref "$REF" --prefix "$OUTDIR/core/core" "${RUNS[@]}" > "$OUTDIR/logs/snippy-core.log" 2>&1
if [[ -s "$OUTDIR/core/core.full.aln" ]]; then snippy-clean_full_aln "$OUTDIR/core/core.full.aln" > "$OUTDIR/core/core.clean.full.aln"; else cp "$OUTDIR/core/core.aln" "$OUTDIR/core/core.clean.full.aln"; fi
snp-sites -c -o "$OUTDIR/core/core.clean.aln" "$OUTDIR/core/core.clean.full.aln"
"$IQTREE" -s "$OUTDIR/core/core.clean.aln" -m "$MODEL" -B "$BOOTSTRAP" -T AUTO -pre "$OUTDIR/core/core_iqtree" > "$OUTDIR/logs/iqtree_core.log" 2>&1
echo "[OK] Core tree: $OUTDIR/core/core_iqtree.treefile"
echo "[OK] Gubbins input: $OUTDIR/core/core.clean.full.aln"
