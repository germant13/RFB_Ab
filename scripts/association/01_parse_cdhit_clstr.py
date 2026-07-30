#!/usr/bin/env python3
"""Parsea un archivo .clstr de CD-HIT y genera una tabla genoma-alelo.

Soporta dos estilos de encabezado de cluster:

1) CD-HIT clásico:
   >Cluster 0
   0\t718aa, >GCA_000018445.1_ASM1844v1_genomic|CP000863|h1... *

2) Cluster renombrado, como los archivos del proyecto:
   >FhuE_C2
   0\t718aa, >GCA_000018445.1_ASM1844v1_genomic|CP000863|h1... *

Por defecto usa el nombre del cluster como alelo, por ejemplo FhuE_C2 o ABUW0143_C3.

Salida:
genome_id, <gene>_allele, gene, cluster_id, cluster_name, sequence_header,
protein_length_aa, identity_to_representative, is_representative, raw_clstr_line
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd


def parse_cluster_header(line: str) -> tuple[str, int | None]:
    """Devuelve cluster_name y cluster_id numérico si puede inferirse."""
    if not line.startswith(">"):
        raise ValueError(f"Encabezado de cluster inválido: {line}")

    label = line[1:].strip()

    # CD-HIT clásico: >Cluster 0
    m = re.match(r"^Cluster\s+(\d+)$", label)
    if m:
        cid = int(m.group(1))
        return f"Cluster_{cid}", cid

    # Estilo renombrado: >FhuE_C2, >ABUW0143_C15, etc.
    m = re.search(r"_C(\d+)$", label)
    if m:
        return label, int(m.group(1))

    # Fallback: tomar el último número del nombre, si existe.
    nums = re.findall(r"(\d+)", label)
    cid = int(nums[-1]) if nums else None
    return label, cid


def extract_header_from_clstr_line(line: str) -> str:
    """Extrae el header FASTA desde una línea de CD-HIT.

    Busca el texto entre '>' y '...'. Si no encuentra '...', toma desde '>' hasta el primer espacio.
    """
    if ">" not in line:
        raise ValueError(f"No se encontró '>' en línea .clstr: {line}")
    after = line.split(">", 1)[1]
    if "..." in after:
        return after.split("...", 1)[0].strip()
    return after.split()[0].strip()


def extract_genome_id(header: str, genome_regex: str | None) -> str:
    """Extrae genome_id desde el header FASTA usando una regex configurable.

    Para tus headers:
    GCA_028444165.1_ASM2844416v1_genomic|JAOWYS010000056|h1

    la regex recomendada es:
    ^(?P<genome>[^|\\s]+)
    """
    if not genome_regex:
        return header
    m = re.search(genome_regex, header)
    if not m:
        raise ValueError(
            f"No se pudo extraer genome_id desde header='{header}' usando regex='{genome_regex}'. "
            "Editar config.yaml: cdhit_parsing.*_genome_regex."
        )
    if "genome" in m.groupdict():
        return m.group("genome")
    if m.groups():
        return m.group(1)
    return m.group(0)


def extract_length_aa(line: str) -> int | None:
    m = re.search(r"\b(\d+)aa,", line)
    return int(m.group(1)) if m else None


def extract_identity(line: str) -> float | None:
    if line.endswith("*") or " *" in line:
        return 100.0
    m = re.search(r"at\s+([0-9]+(?:\.[0-9]+)?)%", line)
    return float(m.group(1)) if m else None


def make_allele_name(cluster_name: str, cluster_id: int | None, allele_mode: str, allele_prefix: str) -> str:
    if allele_mode == "cluster_name":
        return cluster_name
    if allele_mode == "prefix_number":
        if cluster_id is None:
            raise ValueError(f"allele_mode=prefix_number requiere cluster_id numérico. Cluster: {cluster_name}")
        return f"{allele_prefix}{cluster_id:05d}"
    raise ValueError("--allele-mode debe ser 'cluster_name' o 'prefix_number'")


def parse_clstr(
    clstr_path: Path,
    gene: str,
    allele_prefix: str,
    genome_regex: str | None,
    allele_mode: str = "cluster_name",
) -> pd.DataFrame:
    rows = []
    current_cluster_name: str | None = None
    current_cluster_id: int | None = None

    with open(clstr_path, "r", encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                current_cluster_name, current_cluster_id = parse_cluster_header(line)
                continue

            if current_cluster_name is None:
                raise ValueError(f"Línea de secuencia antes de declarar cluster, línea {line_number}: {line}")

            header = extract_header_from_clstr_line(line)
            genome_id = extract_genome_id(header, genome_regex)
            allele = make_allele_name(current_cluster_name, current_cluster_id, allele_mode, allele_prefix)

            rows.append({
                "genome_id": genome_id,
                f"{gene}_allele": allele,
                "gene": gene,
                "cluster_id": current_cluster_id,
                "cluster_name": current_cluster_name,
                "sequence_header": header,
                "protein_length_aa": extract_length_aa(line),
                "identity_to_representative": extract_identity(line),
                "is_representative": line.endswith("*") or " *" in line,
                "raw_clstr_line": line,
            })

    df = pd.DataFrame(rows)
    if df.empty:
        raise ValueError(f"No se extrajeron secuencias desde {clstr_path}")

    return df


def main() -> None:
    parser = argparse.ArgumentParser(description="Parsear .clstr de CD-HIT a tabla genoma-alelo.")
    parser.add_argument("--clstr", required=True, help="Archivo .clstr de CD-HIT")
    parser.add_argument("--gene", required=True, help="Nombre del gen/proteína. Ej: ABUW0143 o FhuE")
    parser.add_argument("--allele-prefix", required=True, help="Prefijo si se usa --allele-mode prefix_number")
    parser.add_argument(
        "--allele-mode",
        choices=["cluster_name", "prefix_number"],
        default="cluster_name",
        help="cluster_name usa FhuE_C2/ABUW0143_C3; prefix_number usa el prefijo + número.",
    )
    parser.add_argument("--genome-regex", default=None, help="Regex para extraer genome_id desde el header")
    parser.add_argument("--out", required=True, help="Salida TSV")
    parser.add_argument("--duplicates-out", default=None, help="TSV opcional con genomas duplicados")
    args = parser.parse_args()

    clstr_path = Path(args.clstr)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    df = parse_clstr(
        clstr_path=clstr_path,
        gene=args.gene,
        allele_prefix=args.allele_prefix,
        genome_regex=args.genome_regex,
        allele_mode=args.allele_mode,
    )
    df.to_csv(out_path, sep="\t", index=False)

    duplicated = df[df.duplicated("genome_id", keep=False)].sort_values("genome_id")
    if args.duplicates_out:
        dup_path = Path(args.duplicates_out)
        dup_path.parent.mkdir(parents=True, exist_ok=True)
        duplicated.to_csv(dup_path, sep="\t", index=False)

    allele_col = f"{args.gene}_allele"
    print(
        f"[OK] {args.gene}: {len(df)} secuencias, "
        f"{df['genome_id'].nunique()} genomas, "
        f"{df[allele_col].nunique()} alelos -> {out_path}"
    )
    if not duplicated.empty:
        print(f"[WARN] {args.gene}: hay {duplicated['genome_id'].nunique()} genomas con múltiples entradas. Revisar duplicates-out.")


if __name__ == "__main__":
    main()
