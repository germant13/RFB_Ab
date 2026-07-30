#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
from common import results_paths

REQUIRED = ["master", "pairwise", "global_summary"]


def main():
    ap = argparse.ArgumentParser(description="Check that required pipeline result files exist.")
    ap.add_argument("--results-dir", required=True)
    args = ap.parse_args()
    paths = results_paths(args.results_dir)
    missing = []
    for key in REQUIRED:
        if not paths[key].exists():
            missing.append((key, str(paths[key])))
    if missing:
        print("[ERROR] Missing required files:")
        for k, p in missing:
            print(f"  {k}: {p}")
        raise SystemExit(1)
    print("[OK] Required input files found.")

if __name__ == "__main__":
    main()
