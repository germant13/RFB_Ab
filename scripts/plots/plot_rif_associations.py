#!/usr/bin/env python3
"""
Improved visualization and interpretation plots for the allele-ST association pipeline.

Input: results/ directory produced by allele_ST_association_pipeline.
Output: publication-oriented PNG/PDF figures and interpretation tables.

Usage:
  python scripts/plot_rif_associations.py \
      --results-dir /path/to/results \
      --outdir /path/to/improved_plots \
      --top-st 20 \
      --top-alleles 12 \
      --top-pairs 35 \
  --formats png,pdf
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Iterable, List, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


MISSING_LABEL = "Missing"
OUTPUT_FORMATS = ("png", "pdf")


def read_tsv(path: Path, required: bool = True) -> pd.DataFrame:
    if not path.exists():
        if required:
            raise FileNotFoundError(f"Required file not found: {path}")
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t")
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def clean_category_series(s: pd.Series) -> pd.Series:
    return s.astype("string").fillna(MISSING_LABEL).replace({"": MISSING_LABEL, "nan": MISSING_LABEL})


def savefig(fig: plt.Figure, outbase: Path, dpi: int = 300) -> None:
    outbase.parent.mkdir(parents=True, exist_ok=True)
    for fmt in OUTPUT_FORMATS:
        fig.savefig(outbase.with_suffix(f".{fmt}"), dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def short_label(label: str, max_len: int = 34) -> str:
    label = str(label)
    if len(label) <= max_len:
        return label
    return label[: max_len - 1] + "…"


def save_no_data_figure(outbase: Path, title: str, message: str) -> None:
    fig, ax = plt.subplots(figsize=(8, 3.8))
    ax.axis("off")
    ax.set_title(title)
    ax.text(0.5, 0.5, message, ha="center", va="center", wrap=True)
    savefig(fig, outbase)


def load_core(results_dir: Path) -> dict:
    paths = {
        "master": results_dir / "02_master_table" / "master_ST_ABUW0143_FhuE.tsv",
        "dataset": results_dir / "03_QC" / "dataset_summary.tsv",
        "missing": results_dir / "03_QC" / "missingness_summary.tsv",
        "global": results_dir / "04_global_association" / "global_association_summary.tsv",
        "perm": results_dir / "06_permutation_tests" / "permutation_summary.tsv",
        "pairwise": results_dir / "05_pairwise_ABUW0143_FhuE" / "pairwise_ABUW0143_FhuE_associations.tsv",
        "dom_abuw": results_dir / "04_global_association" / "dominance_ST_vs_ABUW0143_allele.tsv",
        "dom_fhue": results_dir / "04_global_association" / "dominance_ST_vs_FhuE_allele.tsv",
        "dom_profile": results_dir / "04_global_association" / "dominance_ST_vs_ABUW0143_FhuE_profile.tsv",
    }
    required_keys = {"master", "dataset", "missing", "global", "pairwise", "dom_abuw", "dom_fhue", "dom_profile"}
    data = {k: read_tsv(v, required=(k in required_keys)) for k, v in paths.items()}
    for col in ["ST", "ABUW0143_allele", "FhuE_allele", "ABUW0143_FhuE_profile"]:
        if col in data["master"].columns:
            data["master"][col] = clean_category_series(data["master"][col])
    return data


def comparison_label(x: str) -> str:
    mapping = {
        "ST_vs_ABUW0143_allele": "ST vs ABUW0143",
        "ST_vs_FhuE_allele": "ST vs FhuE",
        "ST_vs_ABUW0143_FhuE_profile": "ST vs ABUW0143-FhuE profile",
        "ABUW0143_allele_vs_FhuE_allele": "ABUW0143 vs FhuE",
    }
    return mapping.get(x, x)


def plot_dataset_overview(data: dict, outdir: Path) -> None:
    ds = data["dataset"].T.reset_index()
    ds.columns = ["metric", "value"]
    ds["value"] = pd.to_numeric(ds["value"], errors="coerce")
    ds.to_csv(outdir / "tables" / "dataset_summary_long.tsv", sep="\t", index=False)

    miss = data["missing"].copy()
    miss["column"] = miss["column"].replace({
        "ST": "ST",
        "ABUW0143_allele": "ABUW0143",
        "FhuE_allele": "FhuE",
        "ABUW0143_FhuE_profile": "ABUW0143-FhuE profile",
    })
    miss["fraction_missing_pct"] = miss["fraction_missing"] * 100

    fig, ax = plt.subplots(figsize=(8, 4.2))
    sns.barplot(data=miss, x="fraction_missing_pct", y="column", ax=ax, color=sns.color_palette()[0])
    ax.set_xlabel("Missing genomes (%)")
    ax.set_ylabel("")
    ax.set_title("Missing data by variable")
    for container in ax.containers:
        ax.bar_label(container, fmt="%.1f%%", padding=3, fontsize=9)
    savefig(fig, outdir / "01_overview" / "missingness_by_variable")


def plot_top_category_bars(data: dict, outdir: Path, top_n: int = 20) -> None:
    master = data["master"]
    configs = [
        ("ST", "Top STs"),
        ("ABUW0143_allele", "Top ABUW0143 alleles"),
        ("FhuE_allele", "Top FhuE alleles"),
        ("ABUW0143_FhuE_profile", "Top ABUW0143-FhuE profiles"),
    ]
    rows = []
    for col, title in configs:
        counts = master[col].value_counts(dropna=False).rename_axis("category").reset_index(name="n")
        counts["fraction_pct"] = 100 * counts["n"] / counts["n"].sum()
        counts["variable"] = col
        rows.append(counts.head(top_n))
        fig, ax = plt.subplots(figsize=(9, max(4.5, top_n * 0.28)))
        plotdf = counts.head(top_n).iloc[::-1].copy()
        plotdf["category_short"] = plotdf["category"].map(lambda x: short_label(x, 42))
        sns.barplot(data=plotdf, x="fraction_pct", y="category_short", ax=ax, color=sns.color_palette()[0])
        ax.set_xlabel("Genomes (%)")
        ax.set_ylabel("")
        ax.set_title(title)
        for container in ax.containers:
            ax.bar_label(container, fmt="%.1f%%", padding=3, fontsize=8)
        savefig(fig, outdir / "01_overview" / f"{col}_top{top_n}_bar")
    pd.concat(rows, ignore_index=True).to_csv(outdir / "tables" / "top_categories.tsv", sep="\t", index=False)


def plot_global_metrics(data: dict, outdir: Path) -> None:
    g = data["global"].copy()
    g["comparison_label"] = g["comparison"].map(comparison_label)
    metric_cols = [
        ("cramers_v_bias_corrected", "Cramer's V"),
        ("adjusted_mutual_info", "Adjusted mutual information"),
        ("normalized_mutual_info", "Normalized mutual information"),
        ("adjusted_rand_index", "Adjusted Rand index"),
        ("weighted_purity_x_to_y", "Weighted purity"),
    ]
    long = []
    for col, label in metric_cols:
        tmp = g[["comparison", "comparison_label", col]].copy()
        tmp.columns = ["comparison", "comparison_label", "value"]
        tmp["metric"] = label
        long.append(tmp)
    long = pd.concat(long, ignore_index=True)
    long.to_csv(outdir / "tables" / "global_metrics_long.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(11, 6))
    sns.barplot(data=long, x="value", y="comparison_label", hue="metric", ax=ax)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("Metric value")
    ax.set_ylabel("")
    ax.set_title("Strength of categorical association")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.35), ncol=2, frameon=False)
    savefig(fig, outdir / "02_global_association" / "global_association_metrics")

    # A compact interpretation-focused plot: only adjusted MI and Cramer's V.
    compact = long[long["metric"].isin(["Cramer's V", "Adjusted mutual information", "Adjusted Rand index"])]
    fig, ax = plt.subplots(figsize=(10, 5.2))
    sns.barplot(data=compact, x="value", y="comparison_label", hue="metric", ax=ax)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("Metric value")
    ax.set_ylabel("")
    ax.set_title("Main association metrics")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.32), ncol=3, frameon=False)
    savefig(fig, outdir / "02_global_association" / "global_association_metrics_compact")


def plot_permutation_results(data: dict, outdir: Path) -> None:
    p = data["perm"].copy()
    if p.empty:
        save_no_data_figure(outdir / "02_global_association" / "permutation_results_not_available", "Permutation results", "Permutation results are unavailable. Run the association workflow without --skip-permutations.")
        return
    p["comparison_label"] = p["comparison"].map(comparison_label)
    p["metric_label"] = p["metric"].replace({
        "cramers_v": "Cramer's V",
        "adjusted_mutual_info": "AMI",
        "normalized_mutual_info": "NMI",
        "adjusted_rand_index": "ARI",
    })
    p["delta_observed_minus_null"] = p["observed"] - p["null_mean"]
    p["fold_over_null95"] = p["observed"] / p["null_p95"].replace(0, np.nan)
    p.to_csv(outdir / "tables" / "permutation_summary_with_delta.tsv", sep="\t", index=False)

    # Plot observed vs null mean for all global comparisons.
    sub = p[p["permutation_mode"].eq("global") & p["metric"].isin(["cramers_v", "adjusted_mutual_info", "adjusted_rand_index"])].copy()
    sub = sub.sort_values(["comparison_label", "metric_label"])
    labels = sub["comparison_label"] + "\n" + sub["metric_label"]
    x = np.arange(len(sub))
    fig, ax = plt.subplots(figsize=(13, 5.6))
    ax.errorbar(x, sub["null_mean"], yerr=[sub["null_mean"]-sub["null_p05"], sub["null_p95"]-sub["null_mean"]], fmt="o", capsize=3, label="Permutation null, 5-95%")
    ax.scatter(x, sub["observed"], marker="D", s=42, label="Observed")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha="right")
    ax.set_ylim(-0.05, 1.02)
    ax.set_ylabel("Metric value")
    ax.set_title("Observed association compared with global permutation null")
    ax.legend(frameon=False)
    savefig(fig, outdir / "02_global_association" / "permutation_observed_vs_null_global")

    # Focused plot for ABUW0143 vs FhuE: global vs ST-stratified null.
    sub = p[p["comparison"].eq("ABUW0143_allele_vs_FhuE_allele")].copy()
    sub = sub[sub["metric"].isin(["cramers_v", "adjusted_mutual_info", "adjusted_rand_index"])]
    sub["mode_metric"] = sub["permutation_mode"].replace({"global": "Global", "stratified_by_ST": "Within ST"}) + "\n" + sub["metric_label"]
    x = np.arange(len(sub))
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    ax.errorbar(x, sub["null_mean"], yerr=[sub["null_mean"]-sub["null_p05"], sub["null_p95"]-sub["null_mean"]], fmt="o", capsize=3, label="Permutation null, 5-95%")
    ax.scatter(x, sub["observed"], marker="D", s=48, label="Observed")
    ax.set_xticks(x)
    ax.set_xticklabels(sub["mode_metric"], rotation=30, ha="right")
    ax.set_ylim(-0.05, 1.02)
    ax.set_ylabel("Metric value")
    ax.set_title("ABUW0143-FhuE association before and after ST control")
    ax.legend(frameon=False)
    savefig(fig, outdir / "02_global_association" / "ABUW0143_vs_FhuE_permutation_global_vs_ST_stratified")


def make_collapsed_crosstab(master: pd.DataFrame, row_col: str, value_col: str, top_rows: int, top_values: int, min_row_n: int = 0) -> pd.DataFrame:
    df = master[[row_col, value_col]].copy()
    df[row_col] = clean_category_series(df[row_col])
    df[value_col] = clean_category_series(df[value_col])
    if row_col == "ST":
        df = df[df[row_col] != MISSING_LABEL]
    row_counts = df[row_col].value_counts()
    eligible_rows = row_counts[row_counts >= min_row_n].head(top_rows).index.tolist()
    df = df[df[row_col].isin(eligible_rows)]
    value_counts = df[value_col].value_counts()
    top_value_list = [v for v in value_counts.index.tolist() if v != MISSING_LABEL][:top_values]
    df[value_col + "_collapsed"] = np.where(df[value_col].isin(top_value_list), df[value_col], "Other")
    ct = pd.crosstab(df[row_col], df[value_col + "_collapsed"])
    ct = ct.loc[eligible_rows]
    ordered_cols = [c for c in top_value_list if c in ct.columns] + (["Other"] if "Other" in ct.columns else [])
    return ct[ordered_cols]


def plot_stacked_row_percent(ct: pd.DataFrame, title: str, outbase: Path) -> None:
    if ct.empty or ct.shape[1] == 0:
        save_no_data_figure(outbase, title, "No ST met the minimum sample-size threshold for this plot.")
        return
    pct = ct.div(ct.sum(axis=1), axis=0).fillna(0) * 100
    fig, ax = plt.subplots(figsize=(11.5, max(5.5, 0.36 * len(pct))))
    y = np.arange(len(pct))
    left = np.zeros(len(pct))
    cmap = plt.get_cmap("tab20")
    for i, col in enumerate(pct.columns):
        ax.barh(y, pct[col].values, left=left, label=short_label(col, 28), color=cmap(i % 20))
        left += pct[col].values
    ax.set_yticks(y)
    ax.set_yticklabels(pct.index)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Within-ST composition (%)")
    ax.set_ylabel("ST")
    ax.set_title(title)
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, title="Allele/profile")
    savefig(fig, outbase)


def plot_top_st_composition(data: dict, outdir: Path, top_st: int, top_alleles: int) -> None:
    master = data["master"]
    for col, title, fname in [
        ("ABUW0143_allele", "ABUW0143 allele composition in the most frequent STs", "top_ST_ABUW0143_rowpct_stacked"),
        ("FhuE_allele", "FhuE allele composition in the most frequent STs", "top_ST_FhuE_rowpct_stacked"),
        ("ABUW0143_FhuE_profile", "Combined ABUW0143-FhuE profile composition in the most frequent STs", "top_ST_combined_profile_rowpct_stacked"),
    ]:
        ct = make_collapsed_crosstab(master, "ST", col, top_st, top_alleles, min_row_n=10)
        ct.to_csv(outdir / "tables" / f"{fname}_counts.tsv", sep="\t")
        plot_stacked_row_percent(ct, title, outdir / "03_ST_composition" / fname)


def plot_dominance_entropy(data: dict, outdir: Path) -> None:
    entries = []
    for name, df, frac_col, ent_col in [
        ("ABUW0143", data["dom_abuw"], "dominant_fraction", "entropy_ABUW0143_allele"),
        ("FhuE", data["dom_fhue"], "dominant_fraction", "entropy_FhuE_allele"),
        ("Combined profile", data["dom_profile"], "dominant_fraction", "entropy_ABUW0143_FhuE_profile"),
    ]:
        tmp = df[["ST", "n", "n_categories", frac_col, ent_col]].copy()
        tmp.columns = ["ST", "n", "n_categories", "dominant_fraction", "entropy"]
        tmp["variable"] = name
        entries.append(tmp)
    dom = pd.concat(entries, ignore_index=True)
    dom.to_csv(outdir / "tables" / "ST_dominance_entropy_long.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(9.8, 6.2))
    dom = dom[dom["ST"] != MISSING_LABEL].copy()
    sns.scatterplot(data=dom, x="n", y="dominant_fraction", hue="variable", alpha=0.65, s=36, ax=ax)
    ax.set_xscale("log")
    ax.set_ylim(0, 1.04)
    ax.set_xlabel("Genomes per ST, log scale")
    ax.set_ylabel("Dominant allele/profile fraction within ST")
    ax.set_title("Dominance of the main allele/profile within each ST")
    # Label selected high-frequency and heterogeneous STs.
    label_sts = set(dom.sort_values("n", ascending=False).head(8)["ST"])
    het = dom[(dom["n"] >= 100) & (dom["dominant_fraction"] < 0.75)].sort_values("dominant_fraction").head(8)
    label_sts.update(het["ST"].tolist())
    for _, r in dom[dom["ST"].isin(label_sts)].iterrows():
        ax.text(r["n"] * 1.03, r["dominant_fraction"], r["ST"], fontsize=7, alpha=0.75)
    ax.legend(frameon=False, title="Variable")
    savefig(fig, outdir / "03_ST_composition" / "ST_dominance_fraction_scatter")

    fig, ax = plt.subplots(figsize=(9.8, 6.2))
    sns.scatterplot(data=dom, x="n", y="entropy", hue="variable", alpha=0.65, s=36, ax=ax)
    ax.set_xscale("log")
    ax.set_xlabel("Genomes per ST, log scale")
    ax.set_ylabel("Entropy within ST")
    ax.set_title("Allelic/profile diversity within each ST")
    for _, r in dom[dom["ST"].isin(label_sts)].iterrows():
        ax.text(r["n"] * 1.03, r["entropy"], r["ST"], fontsize=7, alpha=0.75)
    ax.legend(frameon=False, title="Variable")
    savefig(fig, outdir / "03_ST_composition" / "ST_entropy_scatter")


def plot_heatmap_rowpct(data: dict, outdir: Path, top_st: int, top_alleles: int) -> None:
    master = data["master"]
    for col, title, fname in [
        ("ABUW0143_allele", "ST vs ABUW0143, row-normalized top categories", "heatmap_ST_vs_ABUW0143_top_rowpct"),
        ("FhuE_allele", "ST vs FhuE, row-normalized top categories", "heatmap_ST_vs_FhuE_top_rowpct"),
        ("ABUW0143_FhuE_profile", "ST vs combined profile, row-normalized top categories", "heatmap_ST_vs_profile_top_rowpct"),
    ]:
        ct = make_collapsed_crosstab(master, "ST", col, top_st, top_alleles, min_row_n=10)
        pct = ct.div(ct.sum(axis=1), axis=0).fillna(0) * 100
        if pct.empty or pct.shape[1] == 0:
            save_no_data_figure(outdir / "04_heatmaps" / fname, title, "No ST met the minimum sample-size threshold for this heatmap.")
            continue
        fig, ax = plt.subplots(figsize=(max(8, 0.6 * pct.shape[1] + 4), max(6, 0.32 * pct.shape[0] + 2)))
        sns.heatmap(pct, cmap="viridis", cbar_kws={"label": "Within-ST %"}, linewidths=0.2, linecolor="white", ax=ax)
        ax.set_xlabel("Allele/profile")
        ax.set_ylabel("ST")
        ax.set_title(title)
        ax.set_xticklabels([short_label(t.get_text(), 22) for t in ax.get_xticklabels()], rotation=45, ha="right")
        savefig(fig, outdir / "04_heatmaps" / fname)


def plot_abuw_fhue_enrichment_heatmap(data: dict, outdir: Path, top_abuw: int, top_fhue: int) -> None:
    master = data["master"].copy()
    df = master[(master["ABUW0143_allele"] != MISSING_LABEL) & (master["FhuE_allele"] != MISSING_LABEL)]
    abuw_top = df["ABUW0143_allele"].value_counts().head(top_abuw).index.tolist()
    fhue_top = df["FhuE_allele"].value_counts().head(top_fhue).index.tolist()
    if df.empty or not abuw_top or not fhue_top:
        save_no_data_figure(outdir / "04_heatmaps" / "heatmap_ABUW0143_vs_FhuE_top_log2OE", "ABUW0143-FhuE enrichment among top alleles", "No complete ABUW0143-FhuE observations are available.")
        return
    sub = df[df["ABUW0143_allele"].isin(abuw_top) & df["FhuE_allele"].isin(fhue_top)]
    obs = pd.crosstab(sub["ABUW0143_allele"], sub["FhuE_allele"]).reindex(index=abuw_top, columns=fhue_top, fill_value=0)
    # Expected counts are computed from the complete ABUW-FhuE subset, then restricted to the top matrix.
    full_obs = pd.crosstab(df["ABUW0143_allele"], df["FhuE_allele"])
    row_tot = full_obs.sum(axis=1)
    col_tot = full_obs.sum(axis=0)
    n = full_obs.values.sum()
    expected = pd.DataFrame(index=abuw_top, columns=fhue_top, dtype=float)
    for a in abuw_top:
        for f in fhue_top:
            expected.loc[a, f] = row_tot.get(a, 0) * col_tot.get(f, 0) / n
    log2oe = np.log2((obs + 0.5) / (expected + 0.5))
    log2oe.to_csv(outdir / "tables" / "ABUW0143_vs_FhuE_top_log2_observed_expected.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(max(9, 0.55 * top_fhue + 4), max(7, 0.35 * top_abuw + 2)))
    sns.heatmap(log2oe, cmap="vlag", center=0, cbar_kws={"label": "log2 observed/expected"}, linewidths=0.2, linecolor="white", ax=ax)
    ax.set_xlabel("FhuE allele")
    ax.set_ylabel("ABUW0143 allele")
    ax.set_title("ABUW0143-FhuE enrichment among top alleles")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
    savefig(fig, outdir / "04_heatmaps" / "heatmap_ABUW0143_vs_FhuE_top_log2OE")


def plot_pairwise(data: dict, outdir: Path, top_pairs: int) -> None:
    pw = data["pairwise"].copy()
    if pw.empty:
        save_no_data_figure(outdir / "05_pairwise_ABUW0143_FhuE" / "pairwise_no_pairs", "ABUW0143-FhuE pairwise associations", "No allele pair passed the configured minimum support.")
        return
    if "cmh_q_FDR_BH" not in pw.columns:
        pw["cmh_q_FDR_BH"] = np.nan
    # Robust signed log10 q and log2 lift.
    pw["neglog10_q_positive"] = -np.log10(pw["fisher_q_FDR_BH_positive_enrichment"].replace(0, np.nextafter(0, 1)))
    pw["log2_lift"] = np.log2(pw["lift"].replace(0, np.nan))
    pw["pair"] = pw["ABUW0143_allele"] + " | " + pw["FhuE_allele"]
    pw["cmh_supported"] = (pw["cmh_q_FDR_BH"].notna()) & (pw["cmh_q_FDR_BH"] <= 0.05)
    pw.sort_values(["both_count_a", "jaccard"], ascending=[False, False]).head(100).to_csv(
        outdir / "tables" / "pairwise_top100_by_support.tsv", sep="\t", index=False
    )
    pw[(pw["cmh_q_FDR_BH"].notna())].sort_values("cmh_q_FDR_BH").to_csv(
        outdir / "tables" / "pairwise_CMH_ranked.tsv", sep="\t", index=False
    )

    top = pw.sort_values(["both_count_a", "jaccard"], ascending=[False, False]).head(top_pairs).copy()
    top = top.iloc[::-1]
    max_support = pd.to_numeric(top["both_count_a"], errors="coerce").max()
    sizes = 40 + 360 * (top["both_count_a"] / max_support) if pd.notna(max_support) and max_support > 0 else np.full(len(top), 80.0)
    fig, ax = plt.subplots(figsize=(11, max(6, top_pairs * 0.27)))
    sc = ax.scatter(top["log2_lift"], np.arange(len(top)), s=sizes, c=top["jaccard"], cmap="viridis", alpha=0.8)
    ax.set_yticks(np.arange(len(top)))
    ax.set_yticklabels([short_label(x, 48) for x in top["pair"]])
    ax.set_xlabel("log2(lift): observed/expected co-occurrence")
    ax.set_ylabel("")
    ax.set_title(f"Top {top_pairs} ABUW0143-FhuE pairs by support")
    cbar = fig.colorbar(sc, ax=ax)
    cbar.set_label("Jaccard co-occurrence")
    # Mark CMH-supported pairs.
    for i, (_, r) in enumerate(top.iterrows()):
        if r.get("cmh_supported", False):
            ax.text(r["log2_lift"], i, "  *", va="center", fontsize=12)
    ax.text(0.99, 0.01, "* FDR-significant after ST stratification", transform=ax.transAxes, ha="right", va="bottom", fontsize=8)
    savefig(fig, outdir / "05_pairwise_ABUW0143_FhuE" / "pairwise_top_support_bubble")

    # CMH candidates: interpretable subset after ST control.
    cmh = pw[(pw["cmh_q_FDR_BH"].notna()) & (pw["both_count_a"] >= 20)].copy()
    cmh = cmh.sort_values("cmh_q_FDR_BH").head(max(10, min(top_pairs, len(cmh))))
    if not cmh.empty:
        cmh = cmh.iloc[::-1]
        cmh["direction"] = np.where(cmh["cmh_common_oddsratio"] >= 1, "Positive within-ST", "Negative within-ST")
        cmh["pair_short"] = cmh["pair"].map(lambda x: short_label(x, 50))
        fig, ax = plt.subplots(figsize=(11, max(4.5, len(cmh) * 0.33)))
        sns.scatterplot(
            data=cmh,
            x="cmh_common_oddsratio",
            y="pair_short",
            size="both_count_a",
            hue="direction",
            sizes=(60, 450),
            alpha=0.8,
            ax=ax,
        )
        ax.axvline(1, linestyle="--", linewidth=1)
        ax.set_xscale("symlog", linthresh=1)
        ax.set_xlabel("CMH common odds ratio after ST control")
        ax.set_ylabel("")
        ax.set_title("Pairwise ABUW0143-FhuE candidates after controlling by ST")
        ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False)
        savefig(fig, outdir / "05_pairwise_ABUW0143_FhuE" / "pairwise_CMH_candidates_after_ST_control")


def write_interpretation_tables(data: dict, outdir: Path) -> None:
    g = data["global"].copy()
    keep = [
        "comparison", "n_complete", "n_x_categories", "n_y_categories",
        "cramers_v_bias_corrected", "adjusted_mutual_info", "normalized_mutual_info",
        "adjusted_rand_index", "weighted_purity_x_to_y", "mean_entropy_y_within_x",
    ]
    key = g[keep].copy()
    key["comparison_label"] = key["comparison"].map(comparison_label)
    key.to_csv(outdir / "tables" / "key_global_interpretation_metrics.tsv", sep="\t", index=False)

    # Major ST dominance table.
    d1 = data["dom_abuw"].sort_values("n", ascending=False).head(25).rename(columns={
        "dominant_ABUW0143_allele": "dominant_ABUW0143",
        "dominant_fraction": "dominant_fraction_ABUW0143",
        "n_categories": "n_ABUW0143_alleles",
        "entropy_ABUW0143_allele": "entropy_ABUW0143",
    })
    d2 = data["dom_fhue"].rename(columns={
        "dominant_FhuE_allele": "dominant_FhuE",
        "dominant_fraction": "dominant_fraction_FhuE",
        "n_categories": "n_FhuE_alleles",
        "entropy_FhuE_allele": "entropy_FhuE",
    })
    d3 = data["dom_profile"].rename(columns={
        "dominant_ABUW0143_FhuE_profile": "dominant_profile",
        "dominant_fraction": "dominant_fraction_profile",
        "n_categories": "n_profiles",
        "entropy_ABUW0143_FhuE_profile": "entropy_profile",
    })
    major = d1[["ST", "n", "n_ABUW0143_alleles", "dominant_ABUW0143", "dominant_count", "dominant_fraction_ABUW0143", "entropy_ABUW0143"]]
    major = major.merge(d2[["ST", "n_FhuE_alleles", "dominant_FhuE", "dominant_fraction_FhuE", "entropy_FhuE"]], on="ST", how="left")
    major = major.merge(d3[["ST", "n_profiles", "dominant_profile", "dominant_fraction_profile", "entropy_profile"]], on="ST", how="left")
    major.to_csv(outdir / "tables" / "major_ST_dominance_summary.tsv", sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description="Create improved interpretation plots for allele-ST association pipeline results.")
    parser.add_argument("--results-dir", required=True, help="Path to results directory from allele_ST_association_pipeline.")
    parser.add_argument("--outdir", required=True, help="Output directory for improved plots.")
    parser.add_argument("--top-st", type=int, default=20, help="Number of most frequent STs to display.")
    parser.add_argument("--top-alleles", type=int, default=12, help="Number of top alleles/profiles to display before collapsing to Other.")
    parser.add_argument("--top-pairs", type=int, default=35, help="Number of pairwise allele pairs for the bubble plot.")
    parser.add_argument("--formats", default="png,pdf", help="Comma-separated output formats, e.g. png or png,pdf.")
    args = parser.parse_args()

    global OUTPUT_FORMATS
    OUTPUT_FORMATS = tuple(x.strip().lstrip(".") for x in args.formats.split(",") if x.strip())

    results_dir = Path(args.results_dir).resolve()
    outdir = Path(args.outdir).resolve()
    (outdir / "tables").mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="talk")

    data = load_core(results_dir)
    write_interpretation_tables(data, outdir)
    plot_dataset_overview(data, outdir)
    plot_top_category_bars(data, outdir, top_n=20)
    plot_global_metrics(data, outdir)
    plot_permutation_results(data, outdir)
    plot_top_st_composition(data, outdir, top_st=args.top_st, top_alleles=args.top_alleles)
    plot_dominance_entropy(data, outdir)
    plot_heatmap_rowpct(data, outdir, top_st=args.top_st, top_alleles=args.top_alleles)
    plot_abuw_fhue_enrichment_heatmap(data, outdir, top_abuw=min(25, max(10, args.top_alleles + 8)), top_fhue=min(25, max(10, args.top_alleles + 8)))
    plot_pairwise(data, outdir, top_pairs=args.top_pairs)

    print(f"[OK] Improved plots and interpretation tables written to: {outdir}")


if __name__ == "__main__":
    main()
