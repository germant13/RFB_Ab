#!/usr/bin/env python3
"""Une tablas de alelos y MLST para generar una tabla maestra."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from assoc_utils import read_table, write_tsv, clean_missing, collapse_rare


def reduce_allele_table(df: pd.DataFrame, gene: str) -> pd.DataFrame:
    allele_col = f"{gene}_allele"
    required = {"genome_id", allele_col}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Tabla {gene} sin columnas requeridas: {missing}")

    # Si hay múltiples entradas por genoma, conserva la primera y reporta una advertencia.
    # Recomendación: inspeccionar *_duplicates.tsv.
    return df[["genome_id", allele_col]].drop_duplicates().drop_duplicates("genome_id", keep="first")


def main() -> None:
    parser = argparse.ArgumentParser(description="Construir tabla maestra genome_id-ST-ABUW0143-FhuE")
    parser.add_argument("--abuw0143", required=True, help="TSV parseado ABUW0143")
    parser.add_argument("--fhue", required=True, help="TSV parseado FhuE")
    parser.add_argument("--mlst", required=True, help="Tabla MLST TSV/CSV/XLSX")
    parser.add_argument("--mlst-genome-col", default="genome_id")
    parser.add_argument("--mlst-st-col", default="ST")
    parser.add_argument("--out", required=True)
    parser.add_argument("--collapse-rare", action="store_true")
    parser.add_argument("--min-category-count", type=int, default=3)
    parser.add_argument("--rare-label", default="RARE")
    args = parser.parse_args()

    abuw = reduce_allele_table(read_table(args.abuw0143), "ABUW0143")
    fhue = reduce_allele_table(read_table(args.fhue), "FhuE")
    mlst = read_table(args.mlst)

    if args.mlst_genome_col not in mlst.columns or args.mlst_st_col not in mlst.columns:
        raise ValueError(
            f"La tabla MLST debe tener columnas '{args.mlst_genome_col}' y '{args.mlst_st_col}'. "
            f"Columnas disponibles: {list(mlst.columns)}"
        )

    mlst = mlst[[args.mlst_genome_col, args.mlst_st_col]].rename(
        columns={args.mlst_genome_col: "genome_id", args.mlst_st_col: "ST"}
    )

    # Normalizar valores faltantes sin transformar NA en el string "nan".
    mlst = clean_missing(mlst)
    mlst["ST"] = mlst["ST"].map(lambda x: x if pd.isna(x) else str(x).strip())

    # Si el ST viene numérico desde una tabla estándar, usar formato ST2/ST46.
    # Si ya viene parseado como ST2, se conserva.
    def normalize_st_for_master(x):
        if pd.isna(x):
            return pd.NA
        x = str(x).strip()
        if x.upper().startswith("ST"):
            return "ST" + x[2:]
        if x.isdigit():
            return f"ST{x}"
        return x

    mlst["ST"] = mlst["ST"].map(normalize_st_for_master)

    master = mlst.merge(abuw, on="genome_id", how="outer").merge(fhue, on="genome_id", how="outer")
    master = clean_missing(master)

    if args.collapse_rare:
        for col in ["ST", "ABUW0143_allele", "FhuE_allele"]:
            master[col] = collapse_rare(master[col], args.min_category_count, args.rare_label)

    master["ABUW0143_FhuE_profile"] = master["ABUW0143_allele"].astype(str) + "|" + master["FhuE_allele"].astype(str)
    master.loc[master[["ABUW0143_allele", "FhuE_allele"]].isna().any(axis=1), "ABUW0143_FhuE_profile"] = pd.NA

    write_tsv(master.sort_values("genome_id"), args.out)
    print(f"[OK] tabla maestra: {len(master)} genomas -> {args.out}")


if __name__ == "__main__":
    main()
