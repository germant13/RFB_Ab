#!/usr/bin/env python3
"""Parsea salida MLST tipo .tab sin encabezado y genera genome_id-ST.

Formato esperado del archivo de entrada:
columna 1: ruta al genoma .fna
columna 2: esquema MLST
columna 3: ST
columnas 4..n: alelos de loci MLST, que no se usan para el análisis ST-alelos.

Ejemplo:
ABUW0143/ncbi_dataset/data/GCA_001864475.1/GCA_001864475.1_ASM186447v1_genomic.fna\tabaumannii_2\t2\t...

Salida principal:
genome_id, ST, ST_raw, mlst_scheme, genome_file, genome_path, ST_status
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd


GENOME_EXT_RE = re.compile(r"\.(fna|fa|fasta|ffn|fas)(\.gz)?$", re.IGNORECASE)


def strip_genome_extension(filename: str) -> str:
    """Elimina extensiones habituales de FASTA genómico."""
    return GENOME_EXT_RE.sub("", filename.strip())


def extract_genome_id_from_path(path_value: str, genome_regex: str | None = None) -> str:
    """Extrae genome_id desde la ruta de entrada.

    Por defecto usa el basename sin .fna/.fa/.fasta/.gz.
    Si se proporciona genome_regex, se aplica sobre la ruta completa; si tiene grupo
    (?P<genome>...), se usa ese grupo. Si no, se usa el primer grupo o el match completo.
    """
    path_value = str(path_value).strip()
    if genome_regex:
        m = re.search(genome_regex, path_value)
        if not m:
            raise ValueError(
                f"No se pudo extraer genome_id desde path='{path_value}' usando regex='{genome_regex}'."
            )
        if "genome" in m.groupdict():
            return m.group("genome")
        if m.groups():
            return m.group(1)
        return m.group(0)

    filename = Path(path_value).name
    return strip_genome_extension(filename)


def normalize_st(
    st_value: object,
    prefix_st: bool = True,
    unassigned_as_missing: bool = True,
    unassigned_label: str = "UNASSIGNED",
) -> tuple[object, str]:
    """Normaliza ST y devuelve (ST_normalizado, status)."""
    if pd.isna(st_value):
        return (pd.NA if unassigned_as_missing else unassigned_label, "unassigned")

    raw = str(st_value).strip()
    if raw in {"", "-", "NA", "N/A", "nan", "None"}:
        return (pd.NA if unassigned_as_missing else unassigned_label, "unassigned")

    # Algunas herramientas pueden devolver números como 2.0 si se leyó como float.
    if re.fullmatch(r"\d+\.0", raw):
        raw = raw.split(".", 1)[0]

    if prefix_st and re.fullmatch(r"\d+", raw):
        return f"ST{raw}", "assigned"

    if prefix_st and raw.upper().startswith("ST"):
        return "ST" + raw[2:], "assigned"

    return raw, "assigned"


def parse_mlst_tab(
    input_path: Path,
    genome_regex: str | None,
    prefix_st: bool,
    unassigned_as_missing: bool,
    unassigned_label: str,
) -> pd.DataFrame:
    df = pd.read_csv(input_path, sep="\t", header=None, dtype=str, comment="#")
    if df.shape[1] < 3:
        raise ValueError(
            f"El archivo MLST debe tener al menos 3 columnas: ruta_genoma, esquema, ST. "
            f"Columnas detectadas: {df.shape[1]}"
        )

    out = pd.DataFrame()
    out["genome_path"] = df.iloc[:, 0].astype(str)
    out["genome_file"] = out["genome_path"].map(lambda x: Path(x).name)
    out["genome_id"] = out["genome_path"].map(lambda x: extract_genome_id_from_path(x, genome_regex))
    out["mlst_scheme"] = df.iloc[:, 1].astype(str)
    out["ST_raw"] = df.iloc[:, 2].astype(str)

    normalized = out["ST_raw"].map(
        lambda x: normalize_st(
            x,
            prefix_st=prefix_st,
            unassigned_as_missing=unassigned_as_missing,
            unassigned_label=unassigned_label,
        )
    )
    out["ST"] = normalized.map(lambda x: x[0])
    out["ST_status"] = normalized.map(lambda x: x[1])

    # Evitar duplicados exactos. Si hay varios ST distintos para el mismo genome_id,
    # los reporta el usuario con --duplicates-out.
    return out[["genome_id", "ST", "ST_raw", "ST_status", "mlst_scheme", "genome_file", "genome_path"]]


def main() -> None:
    parser = argparse.ArgumentParser(description="Parsear .tab de MLST sin encabezado a genome_id-ST.")
    parser.add_argument("--mlst-tab", required=True, help="Archivo .tab de MLST sin encabezado")
    parser.add_argument("--out", required=True, help="Salida TSV parseada")
    parser.add_argument("--duplicates-out", default=None, help="Salida TSV con genome_id duplicados")
    parser.add_argument("--genome-regex", default=None, help="Regex opcional para extraer genome_id desde la ruta")
    parser.add_argument("--no-prefix-st", action="store_true", help="No agregar prefijo ST a valores numéricos")
    parser.add_argument(
        "--keep-unassigned-as-category",
        action="store_true",
        help="Guardar '-' como una categoría, por defecto UNASSIGNED, en vez de NA. No recomendado para asociación ST.",
    )
    parser.add_argument("--unassigned-label", default="UNASSIGNED", help="Etiqueta si se usa --keep-unassigned-as-category")
    args = parser.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    parsed = parse_mlst_tab(
        input_path=Path(args.mlst_tab),
        genome_regex=args.genome_regex,
        prefix_st=not args.no_prefix_st,
        unassigned_as_missing=not args.keep_unassigned_as_category,
        unassigned_label=args.unassigned_label,
    )
    parsed.to_csv(out_path, sep="\t", index=False)

    duplicated = parsed[parsed.duplicated("genome_id", keep=False)].sort_values("genome_id")
    if args.duplicates_out:
        dup_path = Path(args.duplicates_out)
        dup_path.parent.mkdir(parents=True, exist_ok=True)
        duplicated.to_csv(dup_path, sep="\t", index=False)

    n_unassigned = int((parsed["ST_status"] == "unassigned").sum())
    print(
        f"[OK] MLST: {len(parsed)} filas, {parsed['genome_id'].nunique()} genomas, "
        f"{parsed['ST'].nunique(dropna=True)} ST asignados, {n_unassigned} sin ST -> {out_path}"
    )


if __name__ == "__main__":
    main()
