#!/usr/bin/env python3
"""Orquestador del pipeline de asociación ST-alelos."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import yaml


def run(cmd: list[str]) -> None:
    print("\n[RUN] " + " ".join(map(str, cmd)), flush=True)
    subprocess.run(cmd, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Correr pipeline completo ST-alelos")
    parser.add_argument("--config", default="config/association.yaml", help="Archivo YAML de configuración")
    parser.add_argument("--skip-permutations", action="store_true", help="Omitir permutaciones")
    parser.add_argument("--skip-plots", action="store_true", help="Omitir figuras")
    parser.add_argument("--n-permutations", type=int, default=None, help="Sobrescribir n_permutations del YAML")
    args = parser.parse_args()

    config_path = Path(args.config)
    project_root = config_path.resolve().parents[1] if config_path.parent.name == "config" else Path.cwd().resolve()
    with open(config_path, "r", encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)

    scripts_dir = Path(__file__).resolve().parent
    outdir = project_root / cfg["project"].get("outdir", "results")
    outdir.mkdir(parents=True, exist_ok=True)

    inputs = cfg["inputs"]
    cols = cfg["columns"]
    parsing = cfg["cdhit_parsing"]
    analysis = cfg["analysis"]
    mlst_parsing = cfg.get("mlst_parsing", {})

    parsed_dir = outdir / "01_parsed_inputs"
    master_dir = outdir / "02_master_table"
    qc_dir = outdir / "03_QC"
    assoc_dir = outdir / "04_global_association"
    pairwise_dir = outdir / "05_pairwise_ABUW0143_FhuE"
    perm_dir = outdir / "06_permutation_tests"
    fig_dir = outdir / "07_figures"

    abuw_parsed = parsed_dir / "ABUW0143_genome_allele.tsv"
    fhue_parsed = parsed_dir / "FhuE_genome_allele.tsv"
    mlst_parsed = parsed_dir / "MLST_parsed.tsv"
    master = master_dir / "master_ST_ABUW0143_FhuE.tsv"

    py = sys.executable

    run([
        py, str(scripts_dir / "01_parse_cdhit_clstr.py"),
        "--clstr", str(project_root / inputs["abuw0143_clstr"]),
        "--gene", "ABUW0143",
        "--allele-prefix", parsing.get("abuw0143_allele_prefix", "ABUW0143_A"),
        "--allele-mode", parsing.get("abuw0143_allele_mode", parsing.get("allele_mode", "cluster_name")),
        "--genome-regex", parsing.get("abuw0143_genome_regex", ""),
        "--out", str(abuw_parsed),
        "--duplicates-out", str(parsed_dir / "ABUW0143_duplicates.tsv"),
    ])

    run([
        py, str(scripts_dir / "01_parse_cdhit_clstr.py"),
        "--clstr", str(project_root / inputs["fhue_clstr"]),
        "--gene", "FhuE",
        "--allele-prefix", parsing.get("fhue_allele_prefix", "FhuE_A"),
        "--allele-mode", parsing.get("fhue_allele_mode", parsing.get("allele_mode", "cluster_name")),
        "--genome-regex", parsing.get("fhue_genome_regex", ""),
        "--out", str(fhue_parsed),
        "--duplicates-out", str(parsed_dir / "FhuE_duplicates.tsv"),
    ])

    # Parsear MLST si viene en formato .tab sin encabezado tipo mlst/chewBBACA/abricate-like:
    # columna 1 = ruta .fna, columna 2 = esquema, columna 3 = ST.
    mlst_format = mlst_parsing.get("format", "mlst_tab_no_header")
    if mlst_format in {"mlst_tab_no_header", "tab_no_header", "mlst_tab"}:
        mlst_cmd = [
            py, str(scripts_dir / "00_parse_mlst_tab.py"),
            "--mlst-tab", str(project_root / inputs["mlst_table"]),
            "--out", str(mlst_parsed),
            "--duplicates-out", str(parsed_dir / "MLST_duplicates.tsv"),
            "--unassigned-label", mlst_parsing.get("unassigned_label", "UNASSIGNED"),
        ]
        if mlst_parsing.get("genome_regex"):
            mlst_cmd.extend(["--genome-regex", mlst_parsing["genome_regex"]])
        if not mlst_parsing.get("prefix_ST", True):
            mlst_cmd.append("--no-prefix-st")
        if mlst_parsing.get("keep_unassigned_as_category", False):
            mlst_cmd.append("--keep-unassigned-as-category")
        run(mlst_cmd)
        mlst_input_for_master = mlst_parsed
        mlst_genome_col = "genome_id"
        mlst_st_col = "ST"
    elif mlst_format in {"standard_table", "table_with_header"}:
        mlst_input_for_master = project_root / inputs["mlst_table"]
        mlst_genome_col = cols.get("mlst_genome_col", "genome_id")
        mlst_st_col = cols.get("mlst_st_col", "ST")
    else:
        raise ValueError(
            "mlst_parsing.format debe ser 'mlst_tab_no_header' o 'standard_table'. "
            f"Valor recibido: {mlst_format}"
        )

    build_cmd = [
        py, str(scripts_dir / "02_build_master_table.py"),
        "--abuw0143", str(abuw_parsed),
        "--fhue", str(fhue_parsed),
        "--mlst", str(mlst_input_for_master),
        "--mlst-genome-col", mlst_genome_col,
        "--mlst-st-col", mlst_st_col,
        "--out", str(master),
        "--min-category-count", str(analysis.get("min_category_count", 3)),
        "--rare-label", analysis.get("rare_label", "RARE"),
    ]
    if analysis.get("collapse_rare_categories", False):
        build_cmd.append("--collapse-rare")
    run(build_cmd)

    run([py, str(scripts_dir / "03_qc_summary.py"), "--master", str(master), "--outdir", str(qc_dir)])
    run([py, str(scripts_dir / "04_global_association.py"), "--master", str(master), "--outdir", str(assoc_dir)])
    run([
        py, str(scripts_dir / "05_pairwise_allele_association.py"),
        "--master", str(master),
        "--outdir", str(pairwise_dir),
        "--min-pair-support", str(analysis.get("min_pair_support", 2)),
    ])

    if not args.skip_permutations:
        n_perm = args.n_permutations if args.n_permutations is not None else analysis.get("n_permutations", 9999)
        run([
            py, str(scripts_dir / "06_permutation_tests.py"),
            "--master", str(master),
            "--outdir", str(perm_dir),
            "--n-permutations", str(n_perm),
            "--seed", str(analysis.get("random_seed", 123)),
        ])

    if not args.skip_plots:
        run([
            py, str(scripts_dir / "07_plot_results.py"),
            "--master", str(master),
            "--outdir", str(fig_dir),
            "--top-n-ST", str(analysis.get("top_n_ST", 40)),
            "--top-n-alleles", str(analysis.get("top_n_alleles", 40)),
        ])

    print("\n[OK] Pipeline completo.")
    print(f"Tabla maestra: {master}")
    print(f"Resumen asociación global: {assoc_dir / 'global_association_summary.tsv'}")
    print(f"Asociación ABUW0143-FhuE por pares: {pairwise_dir / 'pairwise_ABUW0143_FhuE_associations.tsv'}")


if __name__ == "__main__":
    main()
