#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import re
import pandas as pd

from common import ensure_dir, write_tsv


def normalize_product(x: str) -> str:
    x = str(x).lower()
    x = re.sub(r"[^a-z0-9]+", "_", x).strip("_")
    if x in ["", "hypothetical_protein", "unknown"]:
        return "hypothetical_protein"
    return x[:80]


def main():
    ap = argparse.ArgumentParser(description="Summarize gene-neighborhood conservation and products around ABUW0143/FhuE.")
    ap.add_argument("--gene-order", required=True, help="neighborhood_gene_order_with_metadata.tsv or neighborhood_gene_order.tsv")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    outdir = ensure_dir(args.outdir)
    df = pd.read_csv(args.gene_order, sep="\t", dtype=str).fillna("")
    ok = df[df["status"].eq("ok")].copy() if "status" in df.columns else df.copy()
    if ok.empty:
        raise SystemExit("No successful neighborhood rows found.")
    ok["product_norm"] = ok["product"].map(normalize_product)
    ok["relative_gene_position"] = pd.to_numeric(ok["relative_gene_position"], errors="coerce")

    # Product presence matrix per sample and gene.
    pres = ok.groupby(["gene", "sample", "product_norm"]).size().reset_index(name="count")
    mat = pres.pivot_table(index=["gene", "sample"], columns="product_norm", values="count", fill_value=0, aggfunc="sum")
    mat = (mat > 0).astype(int).reset_index()
    write_tsv(mat, outdir / "neighborhood_product_presence_matrix.tsv")

    # Conservation by position.
    pos = ok.groupby(["gene", "relative_gene_position", "product_norm"]).agg(
        n_samples=("sample", "nunique")
    ).reset_index()
    total = ok.groupby(["gene"])["sample"].nunique().to_dict()
    pos["fraction_samples"] = pos.apply(lambda r: r["n_samples"] / total.get(r["gene"], 1), axis=1)
    pos = pos.sort_values(["gene", "relative_gene_position", "n_samples"], ascending=[True, True, False])
    write_tsv(pos, outdir / "neighborhood_position_product_conservation.tsv")

    # Per target pair/role if metadata exists.
    if "target_pair" in ok.columns and "synteny_role" in ok.columns:
        role = ok.groupby(["gene", "target_pair", "synteny_role", "product_norm"]).agg(
            n_samples=("sample", "nunique")
        ).reset_index()
        write_tsv(role, outdir / "neighborhood_products_by_pair_and_role.tsv")

    # Minimal text summary.
    summary = []
    for gene, g in ok.groupby("gene"):
        summary.append({
            "gene": gene,
            "n_samples_ok": g["sample"].nunique(),
            "n_unique_products_in_windows": g["product_norm"].nunique(),
            "n_unique_target_hits": g["target_id"].nunique() if "target_id" in g.columns else "NA",
        })
    write_tsv(pd.DataFrame(summary), outdir / "synteny_summary.tsv")
    print(f"[OK] Synteny summaries written to {outdir}")


if __name__ == "__main__":
    main()
