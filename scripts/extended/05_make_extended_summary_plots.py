#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
from pathlib import Path
import numpy as np
import pandas as pd

from common import (
    load_config, cfg_get, ensure_dir, read_tsv, clean_for_filename,
    setup_matplotlib, savefig_multi, neglog10
)


def first_existing(paths):
    for p in paths:
        p = Path(p)
        if p.exists():
            return p
    return None


def plot_priority_scatter(all_pairs: pd.DataFrame, outdir: Path, formats, dpi):
    import matplotlib.pyplot as plt
    import seaborn as sns
    if all_pairs.empty:
        return
    setup_matplotlib()
    df = all_pairs.copy()
    df["log10_lift_plot"] = np.log10(df["lift"].replace([np.inf, -np.inf], np.nan).clip(lower=0) + 1)
    df["support_size"] = np.clip(np.sqrt(df["both_count_a"]), 2, 90)
    fig, ax = plt.subplots(figsize=(9, 6))
    sns.scatterplot(
        data=df,
        x="jaccard",
        y="log10_lift_plot",
        hue="priority_class",
        size="both_count_a",
        sizes=(20, 300),
        alpha=0.75,
        linewidth=0.2,
        edgecolor="black",
        ax=ax,
    )
    ax.set_xlabel("Jaccard co-occurrence")
    ax.set_ylabel("log10(lift + 1)")
    ax.set_title("ABUW0143-FhuE pair prioritization landscape")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", borderaxespad=0, frameon=True)
    savefig_multi(fig, outdir / "pair_priority_scatter_jaccard_lift", formats=formats, dpi=dpi)
    plt.close(fig)


def plot_cmh_candidates(all_pairs: pd.DataFrame, outdir: Path, formats, dpi, max_labels: int):
    import matplotlib.pyplot as plt
    import seaborn as sns
    df = all_pairs.dropna(subset=["cmh_q_FDR_BH", "cmh_n_strata", "cmh_common_oddsratio"]).copy()
    if df.empty:
        return
    setup_matplotlib()
    df["minus_log10_CMH_q_plot"] = df["cmh_q_FDR_BH"].map(neglog10).clip(upper=50)
    fig, ax = plt.subplots(figsize=(9, 6))
    sns.scatterplot(
        data=df,
        x="cmh_n_strata",
        y="minus_log10_CMH_q_plot",
        size="both_count_a",
        hue="priority_class",
        sizes=(40, 400),
        alpha=0.8,
        edgecolor="black",
        linewidth=0.2,
        ax=ax,
    )
    ax.axhline(-math.log10(0.05), linestyle="--", linewidth=1)
    ax.set_xlabel("Informative ST strata in CMH")
    ax.set_ylabel("-log10(CMH q-value)")
    ax.set_title("ST-controlled ABUW0143-FhuE signals")
    label_df = df.sort_values(["minus_log10_CMH_q_plot", "both_count_a"], ascending=False).head(max_labels)
    for _, r in label_df.iterrows():
        ax.text(r["cmh_n_strata"] + 0.03, r["minus_log10_CMH_q_plot"], f"{r['ABUW0143_allele']}|{r['FhuE_allele']}", fontsize=7)
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", borderaxespad=0, frameon=True)
    savefig_multi(fig, outdir / "CMH_candidates_by_ST_breadth", formats=formats, dpi=dpi)
    plt.close(fig)


def plot_residual_observed_expected(resid: pd.DataFrame, outdir: Path, formats, dpi, max_labels: int):
    import matplotlib.pyplot as plt
    import seaborn as sns
    if resid.empty:
        return
    df = resid.copy()
    df = df[df["expected_both_given_ST"].gt(0) & df["observed_both"].gt(0)]
    if df.empty:
        return
    df["log_observed"] = np.log10(df["observed_both"] + 1)
    df["log_expected"] = np.log10(df["expected_both_given_ST"] + 1)
    setup_matplotlib()
    fig, ax = plt.subplots(figsize=(7, 6))
    sns.scatterplot(
        data=df,
        x="log_expected",
        y="log_observed",
        hue="residual_effect_label" if "residual_effect_label" in df.columns else None,
        size="observed_both",
        sizes=(20, 300),
        alpha=0.75,
        edgecolor="black",
        linewidth=0.2,
        ax=ax,
    )
    lo = min(df["log_expected"].min(), df["log_observed"].min())
    hi = max(df["log_expected"].max(), df["log_observed"].max())
    ax.plot([lo, hi], [lo, hi], linestyle="--", linewidth=1)
    ax.set_xlabel("log10(expected co-occurrences given ST + 1)")
    ax.set_ylabel("log10(observed co-occurrences + 1)")
    ax.set_title("Observed vs ST-conditioned expected co-occurrence")
    label_df = df.sort_values(["within_ST_z", "observed_both"], ascending=False).head(max_labels)
    for _, r in label_df.iterrows():
        ax.text(r["log_expected"] + 0.02, r["log_observed"], f"{r['ABUW0143_allele']}|{r['FhuE_allele']}", fontsize=7)
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", borderaxespad=0, frameon=True)
    savefig_multi(fig, outdir / "observed_vs_expected_given_ST", formats=formats, dpi=dpi)
    plt.close(fig)


def plot_leave_one_out(loso: pd.DataFrame, outdir: Path, formats, dpi, max_pairs: int = 10):
    import matplotlib.pyplot as plt
    import seaborn as sns
    if loso.empty or "left_out_ST" not in loso.columns:
        return
    df = loso[loso["left_out_ST"].ne("NONE_full_dataset")].copy()
    if df.empty:
        return
    full = loso[loso["left_out_ST"].eq("NONE_full_dataset")][["pair_id", "cmh_pvalue"]].rename(columns={"cmh_pvalue":"full_cmh_pvalue"})
    if not full.empty:
        df = df.merge(full, on="pair_id", how="left")
    df["minus_log10_LOSO_p"] = df["cmh_pvalue"].map(neglog10).clip(upper=50)
    top_pairs = (
        df.groupby("pair_id")["minus_log10_LOSO_p"].max()
        .sort_values(ascending=False).head(max_pairs).index.tolist()
    )
    show = df[df["pair_id"].isin(top_pairs)].copy()
    if show.empty:
        return
    pivot = show.pivot_table(index="pair_id", columns="left_out_ST", values="minus_log10_LOSO_p", aggfunc="max")
    # Keep ST columns with at least one finite value and order by impact.
    pivot = pivot.loc[:, pivot.notna().any(axis=0)]
    if pivot.shape[1] > 30:
        cols = pivot.max(axis=0).sort_values(ascending=False).head(30).index
        pivot = pivot[cols]
    setup_matplotlib()
    fig, ax = plt.subplots(figsize=(max(8, 0.35*pivot.shape[1]), max(4, 0.35*pivot.shape[0])))
    sns.heatmap(pivot, cmap="viridis", ax=ax, cbar_kws={"label":"-log10(CMH p-value) after leaving ST out"})
    ax.set_title("Leave-one-ST-out CMH robustness")
    ax.set_xlabel("Removed ST")
    ax.set_ylabel("Pair")
    savefig_multi(fig, outdir / "leave_one_ST_out_CMH_heatmap", formats=formats, dpi=dpi)
    plt.close(fig)


def plot_other_summary(other_summary: pd.DataFrame, outdir: Path, formats, dpi):
    import matplotlib.pyplot as plt
    import seaborn as sns
    if other_summary.empty:
        return
    setup_matplotlib()
    show = other_summary[other_summary["needs_individual_breakdown"] == True].copy()
    if show.empty:
        show = other_summary.sort_values("other_fraction_in_global_topN_plot", ascending=False).head(30)
    else:
        show = show.sort_values("other_fraction_in_global_topN_plot", ascending=False).head(60)
    fig, ax = plt.subplots(figsize=(9, max(4, 0.22*len(show))))
    show["label"] = show["variable"].astype(str) + " | " + show["ST"].astype(str)
    show = show.sort_values("other_fraction_in_global_topN_plot", ascending=True)
    ax.barh(show["label"], show["other_fraction_in_global_topN_plot"])
    ax.axvline(0.5, linestyle="--", linewidth=1)
    ax.set_xlabel("Fraction collapsed as 'Other' in global top-N plot")
    ax.set_ylabel("Variable | ST")
    ax.set_title("Top STs requiring individual breakdown of 'Other'")
    savefig_multi(fig, outdir / "other_dominated_STs_summary", formats=formats, dpi=dpi)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="Make summary plots for extended association analysis.")
    ap.add_argument("--prioritization-dir", required=True)
    ap.add_argument("--residual-dir", required=True)
    ap.add_argument("--diagnostics-dir", required=True)
    ap.add_argument("--other-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    formats = cfg_get(cfg, "plotting.formats", ["png", "pdf"])
    dpi = int(cfg_get(cfg, "plotting.dpi", 300))
    max_labels = int(cfg_get(cfg, "plotting.max_labels_to_annotate", 15))
    outdir = ensure_dir(args.outdir)

    pdir = Path(args.prioritization_dir)
    rdir = Path(args.residual_dir)
    ddir = Path(args.diagnostics_dir)
    odir = Path(args.other_dir)

    all_pairs_path = pdir / "all_pairs_annotated.tsv"
    if all_pairs_path.exists():
        all_pairs = read_tsv(all_pairs_path)
        plot_priority_scatter(all_pairs, outdir, formats, dpi)
        plot_cmh_candidates(all_pairs, outdir, formats, dpi, max_labels)

    resid_path = rdir / "within_ST_expected_residuals.tsv"
    if resid_path.exists():
        resid = read_tsv(resid_path)
        plot_residual_observed_expected(resid, outdir, formats, dpi, max_labels)

    loso_path = ddir / "leave_one_ST_out_CMH.tsv"
    if loso_path.exists():
        loso = read_tsv(loso_path)
        plot_leave_one_out(loso, outdir, formats, dpi)

    other_path = odir / "all_other_dominated_STs_summary.tsv"
    if other_path.exists():
        other = read_tsv(other_path)
        plot_other_summary(other, outdir, formats, dpi)

    print(f"[OK] Wrote extended summary plots to {outdir}")

if __name__ == "__main__":
    main()
    import sys, os
    sys.stdout.flush(); sys.stderr.flush()
    os._exit(0)
