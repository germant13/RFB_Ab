#!/usr/bin/env bash
set -euo pipefail
MODE="${1:-analysis}"
fail=0

check_cmd() {
  local cmd="$1"
  if command -v "$cmd" >/dev/null 2>&1; then
    printf '[OK] %-24s %s\n' "$cmd" "$(command -v "$cmd")"
  else
    printf '[MISSING] %s\n' "$cmd" >&2
    fail=1
  fi
}

check_any_cmd() {
  local found=""
  for cmd in "$@"; do
    if command -v "$cmd" >/dev/null 2>&1; then found="$cmd"; break; fi
  done
  if [[ -n "$found" ]]; then
    printf '[OK] %-24s %s\n' "$found" "$(command -v "$found")"
  else
    printf '[MISSING] one of: %s\n' "$*" >&2
    fail=1
  fi
}

check_python() {
  python - "$@" <<'PY' || fail=1
import importlib, sys
mods=sys.argv[1:]
missing=[]
for m in mods:
    try:
        importlib.import_module(m)
    except Exception as e:
        missing.append(f"{m}: {e}")
if missing:
    print('[MISSING PYTHON] ' + '; '.join(missing), file=sys.stderr)
    raise SystemExit(1)
print('[OK] Python modules: ' + ', '.join(mods))
PY
}

case "$MODE" in
  analysis)
    check_python pandas numpy scipy sklearn statsmodels matplotlib seaborn yaml openpyxl tabulate Bio dendropy
    ;;
  phylogenomics)
    check_python pandas numpy yaml Bio dendropy
    for c in snippy snippy-core snippy-clean_full_aln mafft trimal snp-sites seqkit parallel blastn Phi; do check_cmd "$c"; done
    check_any_cmd iqtree2 iqtree
    check_any_cmd run_gubbins.py gubbins
    ;;
  synteny)
    check_python pandas numpy yaml Bio
    for c in prokka blastp makeblastdb bedtools seqkit parallel clinker; do check_cmd "$c"; done
    ;;
  *)
    echo "Usage: $0 {analysis|phylogenomics|synteny}" >&2
    exit 2
    ;;
esac
exit "$fail"
