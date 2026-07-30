#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import hashlib
import pandas as pd

from common import load_config, ensure_dir, write_tsv

PALETTE = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b",
    "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#393b79", "#637939",
    "#8c6d31", "#843c39", "#7b4173", "#3182bd", "#e6550d", "#31a354",
]


def color_for(value: str) -> str:
    if value in ["", "NA", "nan", "None"]:
        return "#bdbdbd"
    h = int(hashlib.md5(value.encode()).hexdigest(), 16)
    return PALETTE[h % len(PALETTE)]


def write_itol_colorstrip(df, label_col, genome_col, outpath, dataset_label):
    values = sorted(df[label_col].dropna().astype(str).unique())
    color_map = {v: color_for(v) for v in values}
    with open(outpath, "w") as fh:
        fh.write("DATASET_COLORSTRIP\n")
        fh.write("SEPARATOR TAB\n")
        fh.write(f"DATASET_LABEL\t{dataset_label}\n")
        fh.write("COLOR\t#000000\n")
        fh.write("LEGEND_TITLE\t" + dataset_label + "\n")
        fh.write("LEGEND_SHAPES\t" + "\t".join(["1"] * len(values[:50])) + "\n")
        fh.write("LEGEND_COLORS\t" + "\t".join([color_map[v] for v in values[:50]]) + "\n")
        fh.write("LEGEND_LABELS\t" + "\t".join(values[:50]) + "\n")
        fh.write("DATA\n")
        for _, r in df.iterrows():
            val = str(r[label_col])
            fh.write(f"{r[genome_col]}\t{color_map.get(val, '#bdbdbd')}\t{val}\n")
    return color_map


def main():
    ap = argparse.ArgumentParser(description="Create metadata tables and iTOL colorstrips for core/protein trees.")
    ap.add_argument("--config", required=True)
    ap.add_argument("--metadata", required=True, help="selected_metadata_with_paths.tsv")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    cfg = load_config(args.config)
    cols = cfg["columns"]
    outdir = ensure_dir(args.outdir)
    df = pd.read_csv(args.metadata, sep="\t", dtype=str).fillna("NA")
    genome_col = cols["genome_id"]

    # Keep a simple metadata table for tree viewers.
    keep = [c for c in [genome_col, cols["ST"], cols["ABUW0143_allele"], cols["FhuE_allele"], cols["combined_profile"], "pair", "selection_reason"] if c in df.columns]
    write_tsv(df[keep], outdir / "tree_metadata.tsv")

    for c, label in [
        (cols["ST"], "ST"),
        (cols["ABUW0143_allele"], "ABUW0143 allele"),
        (cols["FhuE_allele"], "FhuE allele"),
        (cols["combined_profile"], "ABUW0143-FhuE profile"),
    ]:
        if c in df.columns:
            write_itol_colorstrip(df, c, genome_col, outdir / f"itol_colorstrip_{c}.txt", label)

    print(f"[OK] Tree annotations written to {outdir}")


if __name__ == "__main__":
    main()
