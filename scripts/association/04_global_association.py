#!/usr/bin/env python3
"""Métricas globales de asociación entre variables categóricas."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from assoc_utils import read_table, write_tsv, ensure_dir, categorical_metrics, per_group_dominance

COMPARISONS = [
    ("ST", "ABUW0143_allele"),
    ("ST", "FhuE_allele"),
    ("ST", "ABUW0143_FhuE_profile"),
    ("ABUW0143_allele", "FhuE_allele"),
]


def safe_name(x: str, y: str) -> str:
    return f"{x}_vs_{y}".replace("/", "_")


def main() -> None:
    parser = argparse.ArgumentParser(description="Asociación global categórica")
    parser.add_argument("--master", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    df = read_table(args.master)
    outdir = ensure_dir(args.outdir)
    all_stats = []

    for x, y in COMPARISONS:
        stats, tab = categorical_metrics(df, x, y)
        name = safe_name(x, y)
        write_tsv(tab, outdir / f"contingency_{name}.tsv")
        write_tsv(per_group_dominance(df, x, y), outdir / f"dominance_{name}.tsv")
        all_stats.append(stats)

    all_stats_df = pd.concat(all_stats, ignore_index=True)
    write_tsv(all_stats_df, outdir / "global_association_summary.tsv")
    print(f"[OK] asociación global -> {outdir}")


if __name__ == "__main__":
    main()
