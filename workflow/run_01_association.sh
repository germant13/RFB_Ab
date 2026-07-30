#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
CONFIG="${1:-config/association.yaml}"
N_PERM="${2:-}"
mkdir -p logs

cmd=(python scripts/association/run_pipeline.py --config "$CONFIG")
if [[ -n "$N_PERM" ]]; then
  cmd+=(--n-permutations "$N_PERM")
fi
printf '[RUN] %q ' "${cmd[@]}"; printf '\n'
"${cmd[@]}" 2>&1 | tee logs/01_association.log
