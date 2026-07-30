#!/usr/bin/env python3
"""Genera controles de calidad básicos de la tabla maestra."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from assoc_utils import read_table, write_tsv, ensure_dir


def counts_table(df: pd.DataFrame, col: str) -> pd.DataFrame:
    out = df[col].value_counts(dropna=False).reset_index()
    out.columns = [col, "n"]
    out["fraction"] = out["n"] / len(df) if len(df) else 0
    return out


def missing_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for col in ["ST", "ABUW0143_allele", "FhuE_allele", "ABUW0143_FhuE_profile"]:
        rows.append({
            "column": col,
            "n_missing": int(df[col].isna().sum()),
            "fraction_missing": float(df[col].isna().mean()),
            "n_non_missing": int(df[col].notna().sum()),
            "n_categories": int(df[col].nunique(dropna=True)),
        })
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="QC de tabla maestra")
    parser.add_argument("--master", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    outdir = ensure_dir(args.outdir)
    df = read_table(args.master)

    write_tsv(missing_table(df), outdir / "missingness_summary.tsv")
    for col in ["ST", "ABUW0143_allele", "FhuE_allele", "ABUW0143_FhuE_profile"]:
        write_tsv(counts_table(df, col), outdir / f"counts_{col}.tsv")

    missing_rows = df[df[["ST", "ABUW0143_allele", "FhuE_allele"]].isna().any(axis=1)]
    write_tsv(missing_rows, outdir / "genomes_with_missing_data.tsv")

    complete = df.dropna(subset=["ST", "ABUW0143_allele", "FhuE_allele"])
    summary = pd.DataFrame([{
        "n_total_genomes": int(len(df)),
        "n_complete_ST_ABUW0143_FhuE": int(len(complete)),
        "n_ST": int(df["ST"].nunique(dropna=True)),
        "n_ABUW0143_alleles": int(df["ABUW0143_allele"].nunique(dropna=True)),
        "n_FhuE_alleles": int(df["FhuE_allele"].nunique(dropna=True)),
        "n_ABUW0143_FhuE_profiles": int(df["ABUW0143_FhuE_profile"].nunique(dropna=True)),
    }])
    write_tsv(summary, outdir / "dataset_summary.tsv")
    print(f"[OK] QC -> {outdir}")


if __name__ == "__main__":
    main()
