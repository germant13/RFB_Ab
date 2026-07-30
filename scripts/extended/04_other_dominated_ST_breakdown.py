#!/usr/bin/env python3
from __future__ import annotations

import argparse
import numpy as np
import pandas as pd
from pathlib import Path

from common import (
    load_config, cfg_get, ensure_dir, write_tsv, read_master_complete,
    top_categories, clean_for_filename, setup_matplotlib, savefig_multi
)

VARIABLES = ["ABUW0143_allele", "FhuE_allele", "ABUW0143_FhuE_profile"]


def plot_one_ST_breakdown(df_st: pd.DataFrame, st: str, var: str, outdir: Path, max_cats: int, formats, dpi):
    import matplotlib.pyplot as plt
    counts = df_st[var].dropna().value_counts().head(max_cats)
    if counts.empty:
        return
    counts = counts.sort_values(ascending=True)
    setup_matplotlib()
    fig, ax = plt.subplots(figsize=(8, max(3, 0.28 * len(counts))))
    ax.barh(counts.index.astype(str), counts.values)
    ax.set_xlabel("Genomes")
    ax.set_ylabel(var)
    ax.set_title(f"{st}: {var} categories hidden inside global 'Other'")
    total = df_st[var].notna().sum()
    for i, (cat, n) in enumerate(counts.items()):
        ax.text(n + max(counts.max() * 0.01, 0.2), i, f"{n} ({n/total:.1%})", va="center", fontsize=7)
    savefig_multi(fig, outdir / clean_for_filename(f"{st}_{var}_breakdown"), formats=formats, dpi=dpi)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="Identify top STs where the majority of alleles are hidden in global 'Other' and plot each ST separately.")
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    top_n_ST = int(cfg_get(cfg, "thresholds.top_n_ST", 40))
    top_n_cat = int(cfg_get(cfg, "thresholds.top_n_categories_global", 40))
    other_threshold = float(cfg_get(cfg, "thresholds.other_fraction_threshold", 0.50))
    max_cats = int(cfg_get(cfg, "thresholds.max_categories_per_individual_ST_plot", 25))
    formats = cfg_get(cfg, "plotting.formats", ["png", "pdf"])
    dpi = int(cfg_get(cfg, "plotting.dpi", 300))

    outdir = ensure_dir(args.outdir)
    master = read_master_complete(args.results_dir)
    top_STs = master["ST"].value_counts().head(top_n_ST).index.tolist()
    master_topST = master[master["ST"].isin(top_STs)].copy()

    all_summaries = []
    for var in VARIABLES:
        var_dir = ensure_dir(outdir / var)
        plot_dir = ensure_dir(var_dir / "individual_ST_plots")
        top_cats_global = set(top_categories(master[var], top_n_cat))
        rows = []
        for st, sub in master_topST.groupby("ST", sort=False):
            n = sub[var].notna().sum()
            if n == 0:
                continue
            other_mask = ~sub[var].isin(top_cats_global)
            other_n = int(other_mask.sum())
            other_frac = other_n / n
            dominant_actual = sub[var].dropna().value_counts().idxmax()
            dominant_actual_count = int(sub[var].dropna().value_counts().max())
            dominant_actual_fraction = dominant_actual_count / n
            rows.append({
                "variable": var,
                "ST": st,
                "n_genomes_with_variable": n,
                "global_top_n_categories": top_n_cat,
                "n_hidden_as_Other_in_global_topN_plot": other_n,
                "other_fraction_in_global_topN_plot": other_frac,
                "dominant_actual_category_within_ST": dominant_actual,
                "dominant_actual_count": dominant_actual_count,
                "dominant_actual_fraction": dominant_actual_fraction,
                "needs_individual_breakdown": other_frac >= other_threshold,
            })
        summ = pd.DataFrame(rows).sort_values("other_fraction_in_global_topN_plot", ascending=False)
        write_tsv(summ, var_dir / f"other_dominated_STs_{var}.tsv")
        all_summaries.append(summ)

        selected = summ[summ["needs_individual_breakdown"]]
        for _, row in selected.iterrows():
            st = row["ST"]
            sub = master_topST[master_topST["ST"].eq(st)]
            plot_one_ST_breakdown(sub, st, var, plot_dir, max_cats, formats, dpi)

    combined = pd.concat(all_summaries, ignore_index=True) if all_summaries else pd.DataFrame()
    write_tsv(combined, outdir / "all_other_dominated_STs_summary.tsv")

    with open(outdir / "README_other_breakdown.txt", "w", encoding="utf-8") as fh:
        fh.write("This module reproduces the logic of top-N stacked plots: categories outside the global top N are collapsed as 'Other'.\n")
        fh.write("For top STs where 'Other' exceeds the configured fraction, individual ST plots are generated showing the actual categories inside that ST.\n")
        fh.write(f"Defaults: top ST={top_n_ST}, global top categories={top_n_cat}, other threshold={other_threshold}.\n")

    print(f"[OK] Wrote 'Other' dominated ST breakdown to {outdir}")
    if not combined.empty:
        print(combined.groupby("variable")["needs_individual_breakdown"].sum().astype(int).to_string())

if __name__ == "__main__":
    main()
    import sys, os
    sys.stdout.flush(); sys.stderr.flush()
    os._exit(0)
