#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import dendropy
from dendropy.calculate import treecompare

from common import ensure_dir, write_tsv


def load_tree(path: str, taxa=None):
    if taxa is None:
        taxa = dendropy.TaxonNamespace()
    return dendropy.Tree.get(path=path, schema="newick", taxon_namespace=taxa, preserve_underscores=True)


def prune_to_common(t1, t2):
    labels1 = {tx.label for tx in t1.taxon_namespace}
    labels2 = {tx.label for tx in t2.taxon_namespace}
    common = labels1 & labels2
    t1 = t1.clone(depth=2)
    t2 = t2.clone(depth=2)
    t1.retain_taxa_with_labels(common)
    t2.retain_taxa_with_labels(common)
    t1.encode_bipartitions()
    t2.encode_bipartitions()
    return t1, t2, common


def rf_distance(tree_a_path, tree_b_path):
    taxa = dendropy.TaxonNamespace()
    t1 = load_tree(tree_a_path, taxa)
    t2 = load_tree(tree_b_path, taxa)
    t1, t2, common = prune_to_common(t1, t2)
    n = len(common)
    if n < 4:
        return {"n_common_taxa": n, "RF": np.nan, "normalized_RF": np.nan}
    rf = treecompare.symmetric_difference(t1, t2)
    max_rf = 2 * (n - 3)
    return {"n_common_taxa": n, "RF": rf, "normalized_RF": rf / max_rf if max_rf else np.nan}


def st_monophyly(tree_path, metadata, genome_col, st_col, min_st_size):
    taxa = dendropy.TaxonNamespace()
    tree = load_tree(tree_path, taxa)
    labels = {tx.label for tx in tree.taxon_namespace}
    meta = metadata[metadata[genome_col].isin(labels)].copy()
    rows = []
    for st, g in meta.groupby(st_col):
        leaves = sorted(set(g[genome_col]))
        if len(leaves) < min_st_size:
            continue
        try:
            mrca = tree.mrca(taxon_labels=leaves)
            desc = [leaf.taxon.label for leaf in mrca.leaf_nodes()]
        except Exception:
            continue
        desc_set = set(desc)
        st_in_clade = sum(1 for x in desc if metadata.set_index(genome_col).loc[x, st_col] == st) if desc else 0
        clade_size = len(desc)
        purity = st_in_clade / clade_size if clade_size else np.nan
        rows.append({
            "tree": Path(tree_path).name,
            "ST": st,
            "n_ST_in_tree": len(leaves),
            "MRCA_clade_size": clade_size,
            "ST_purity_in_MRCA": purity,
            "monophyletic_by_purity_1": purity == 1.0,
            "extra_non_ST_taxa_in_MRCA": clade_size - len(leaves),
        })
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description="Compare gene/protein trees to core tree and summarize ST monophyly/purity.")
    ap.add_argument("--metadata", required=True, help="selected_metadata_with_paths.tsv or tree_metadata.tsv")
    ap.add_argument("--core-tree", required=True)
    ap.add_argument("--gene-trees", required=True, nargs="+", help="One or more Newick tree files.")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--genome-column", default="genome_id")
    ap.add_argument("--st-column", default="ST")
    ap.add_argument("--min-ST-size", type=int, default=5)
    args = ap.parse_args()

    outdir = ensure_dir(args.outdir)
    meta = pd.read_csv(args.metadata, sep="\t", dtype=str).fillna("NA")
    meta_indexed = meta.set_index(args.genome_column)

    rf_rows = []
    mono_rows = []
    for gt in args.gene_trees:
        row = {"comparison": f"{Path(gt).stem}_vs_core", "gene_tree": gt, "core_tree": args.core_tree}
        row.update(rf_distance(args.core_tree, gt))
        rf_rows.append(row)
        mono = st_monophyly(gt, meta, args.genome_column, args.st_column, args.min_ST_size)
        if len(mono):
            mono_rows.append(mono)

    write_tsv(pd.DataFrame(rf_rows), outdir / "gene_tree_vs_core_RF_distances.tsv")
    if mono_rows:
        mono_df = pd.concat(mono_rows, ignore_index=True)
        write_tsv(mono_df, outdir / "gene_tree_ST_monophyly_purity.tsv")
        summary = mono_df.groupby("tree").agg(
            n_ST_tested=("ST", "nunique"),
            fraction_ST_monophyletic=("monophyletic_by_purity_1", "mean"),
            mean_ST_purity=("ST_purity_in_MRCA", "mean"),
            median_ST_purity=("ST_purity_in_MRCA", "median"),
        ).reset_index()
        write_tsv(summary, outdir / "gene_tree_ST_monophyly_summary.tsv")

    print(f"[OK] Tree comparison outputs written to {outdir}")


if __name__ == "__main__":
    main()
