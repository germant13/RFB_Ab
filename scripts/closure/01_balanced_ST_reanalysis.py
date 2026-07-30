#!/usr/bin/env python3
from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, fisher_exact
from sklearn.metrics import adjusted_mutual_info_score, normalized_mutual_info_score, adjusted_rand_score
from statsmodels.stats.multitest import multipletests

from common import load_config, ensure_dir, load_master, clean_complete_cases, load_pairs, add_pair_column, write_tsv, sem_ci


def cramers_v(x, y):
    tab = pd.crosstab(x, y)
    if tab.shape[0] < 2 or tab.shape[1] < 2:
        return np.nan, np.nan
    chi2, p, _, _ = chi2_contingency(tab, correction=False)
    n = tab.values.sum()
    r, k = tab.shape
    phi2 = chi2 / n
    # Bias correction (Bergsma/Wicher-style) for large sparse categorical tables
    phi2corr = max(0, phi2 - ((k - 1) * (r - 1)) / max(n - 1, 1))
    rcorr = r - ((r - 1) ** 2) / max(n - 1, 1)
    kcorr = k - ((k - 1) ** 2) / max(n - 1, 1)
    denom = min(kcorr - 1, rcorr - 1)
    v = np.sqrt(phi2corr / denom) if denom > 0 else np.nan
    return float(v), float(p)


def purity(x, y):
    tab = pd.crosstab(x, y)
    if tab.empty:
        return np.nan
    return float(tab.max(axis=1).sum() / tab.values.sum())


def association_metrics(df, xcol, ycol, comparison):
    v, p = cramers_v(df[xcol], df[ycol])
    return {
        "comparison": comparison,
        "n": len(df),
        "n_x": df[xcol].nunique(),
        "n_y": df[ycol].nunique(),
        "cramers_v": v,
        "chi2_p": p,
        "AMI": adjusted_mutual_info_score(df[xcol], df[ycol]),
        "NMI": normalized_mutual_info_score(df[xcol], df[ycol]),
        "ARI": adjusted_rand_score(df[xcol], df[ycol]),
        "purity_x_to_y": purity(df[xcol], df[ycol]),
    }


def sample_balanced(df, st_col, cap, rng, min_st_size=1):
    parts = []
    for st, g in df.groupby(st_col, sort=False):
        if len(g) < min_st_size:
            continue
        n = min(len(g), cap)
        idx = rng.choice(g.index.to_numpy(), size=n, replace=False)
        parts.append(df.loc[idx])
    if not parts:
        return df.iloc[0:0].copy()
    return pd.concat(parts, axis=0).sample(frac=1, random_state=int(rng.integers(1, 1_000_000))).reset_index(drop=True)


def pair_stats(df, pair_df, columns):
    rows = []
    ab_col = columns["ABUW0143_allele"]
    fh_col = columns["FhuE_allele"]
    st_col = columns["ST"]
    for _, r in pair_df.iterrows():
        a = r["ABUW0143_allele"]
        f = r["FhuE_allele"]
        A = df[ab_col].eq(a)
        F = df[fh_col].eq(f)
        n11 = int((A & F).sum())
        n10 = int((A & ~F).sum())
        n01 = int((~A & F).sum())
        n00 = int((~A & ~F).sum())
        if n11 + n10 + n01 + n00 == 0:
            continue
        try:
            odds, p = fisher_exact([[n11, n10], [n01, n00]], alternative="greater")
        except Exception:
            odds, p = np.nan, np.nan
        exp = ((n11 + n10) / len(df)) * ((n11 + n01) / len(df)) if len(df) else np.nan
        obs = n11 / len(df) if len(df) else np.nan
        lift = obs / exp if exp and exp > 0 else np.nan
        jacc = n11 / (n11 + n10 + n01) if (n11 + n10 + n01) > 0 else np.nan
        rows.append({
            "ABUW0143_allele": a,
            "FhuE_allele": f,
            "pair": f"{a}|{f}",
            "n": len(df),
            "support": n11,
            "support_fraction": obs,
            "n_ST_with_pair": df.loc[A & F, st_col].nunique(),
            "odds_ratio": odds,
            "fisher_p_greater": p,
            "lift": lift,
            "jaccard": jacc,
        })
    out = pd.DataFrame(rows)
    if len(out) and "fisher_p_greater" in out.columns:
        mask = out["fisher_p_greater"].notna()
        out.loc[mask, "fisher_q_BH"] = multipletests(out.loc[mask, "fisher_p_greater"].astype(float), method="fdr_bh")[1]
    return out


def main():
    ap = argparse.ArgumentParser(description="Balanced-by-ST reanalysis to reduce dominance of ST2 or any over-represented ST.")
    ap.add_argument("--config", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-iterations", type=int, default=None)
    ap.add_argument("--caps", default=None, help="Comma-separated caps per ST, e.g. 10,25,50. Overrides config.")
    args = ap.parse_args()

    cfg = load_config(args.config)
    cols = cfg["columns"]
    outdir = ensure_dir(args.outdir)
    df = clean_complete_cases(load_master(cfg["inputs"]["master_table"], cols), cols)
    df = add_pair_column(df, cols)

    bcfg = cfg["balanced_reanalysis"]
    n_iter = args.n_iterations or int(bcfg.get("n_iterations", 200))
    caps = [int(x) for x in args.caps.split(",")] if args.caps else [int(x) for x in bcfg.get("caps_per_ST", [10, 25, 50])]
    seed = int(bcfg.get("seed", 13))
    min_st_size = int(bcfg.get("min_ST_size", 3))

    # Select pairs for stability analysis.
    pair_path = cfg["inputs"].get("pair_prioritization_table")
    pair_df = load_pairs(pair_path, max_pairs=int(bcfg.get("max_pairs_for_stability", 200)))
    # Always include independent candidate lists if available.
    extra = []
    for k in ["independent_candidates_min20", "independent_candidates_min50", "lineage_specific_markers"]:
        p = cfg["inputs"].get(k)
        tmp = load_pairs(p)
        if len(tmp):
            extra.append(tmp[["ABUW0143_allele", "FhuE_allele", "pair"]])
    if extra:
        pair_df = pd.concat([pair_df[["ABUW0143_allele", "FhuE_allele", "pair"]], *extra], ignore_index=True).drop_duplicates("pair")

    comparisons = [
        (cols["ST"], cols["ABUW0143_allele"], "ST_vs_ABUW0143"),
        (cols["ST"], cols["FhuE_allele"], "ST_vs_FhuE"),
        (cols["ST"], cols["combined_profile"], "ST_vs_ABUW0143_FhuE_profile"),
        (cols["ABUW0143_allele"], cols["FhuE_allele"], "ABUW0143_vs_FhuE"),
    ]

    rng = np.random.default_rng(seed)
    metric_rows = []
    pair_rows = []
    diag_rows = []

    for cap in caps:
        for i in range(n_iter):
            sub = sample_balanced(df, cols["ST"], cap=cap, rng=rng, min_st_size=min_st_size)
            diag_rows.append({
                "cap_per_ST": cap,
                "iteration": i + 1,
                "n_genomes": len(sub),
                "n_ST": sub[cols["ST"]].nunique(),
                "max_ST_fraction": sub[cols["ST"]].value_counts(normalize=True).max() if len(sub) else np.nan,
            })
            for x, y, name in comparisons:
                row = association_metrics(sub, x, y, name)
                row["cap_per_ST"] = cap
                row["iteration"] = i + 1
                metric_rows.append(row)
            if len(pair_df):
                ps = pair_stats(sub, pair_df, cols)
                if len(ps):
                    ps["cap_per_ST"] = cap
                    ps["iteration"] = i + 1
                    pair_rows.append(ps)

    metrics = pd.DataFrame(metric_rows)
    write_tsv(metrics, outdir / "balanced_global_metrics_all_iterations.tsv")

    summary_rows = []
    metric_cols = ["cramers_v", "AMI", "NMI", "ARI", "purity_x_to_y"]
    for (cap, comp), g in metrics.groupby(["cap_per_ST", "comparison"]):
        row = {"cap_per_ST": cap, "comparison": comp, "n_iterations": len(g)}
        for m in metric_cols:
            mean, sd, lo, hi = sem_ci(g[m].astype(float))
            row[f"{m}_mean"] = mean
            row[f"{m}_sd"] = sd
            row[f"{m}_q025"] = lo
            row[f"{m}_q975"] = hi
        summary_rows.append(row)
    write_tsv(pd.DataFrame(summary_rows), outdir / "balanced_global_metrics_summary.tsv")
    write_tsv(pd.DataFrame(diag_rows), outdir / "balanced_sampling_diagnostics.tsv")

    if pair_rows:
        pairs = pd.concat(pair_rows, ignore_index=True)
        write_tsv(pairs, outdir / "balanced_pair_stats_all_iterations.tsv")
        pair_summary = []
        for (cap, pair), g in pairs.groupby(["cap_per_ST", "pair"]):
            row = {"cap_per_ST": cap, "pair": pair, "n_iterations": len(g)}
            row["ABUW0143_allele"] = g["ABUW0143_allele"].iloc[0]
            row["FhuE_allele"] = g["FhuE_allele"].iloc[0]
            for m in ["support", "support_fraction", "n_ST_with_pair", "lift", "jaccard", "odds_ratio"]:
                mean, sd, lo, hi = sem_ci(pd.to_numeric(g[m], errors="coerce"))
                row[f"{m}_mean"] = mean
                row[f"{m}_q025"] = lo
                row[f"{m}_q975"] = hi
            row["fraction_FDR_significant"] = float((pd.to_numeric(g.get("fisher_q_BH", np.nan), errors="coerce") <= 0.05).mean()) if "fisher_q_BH" in g else np.nan
            pair_summary.append(row)
        pair_summary = pd.DataFrame(pair_summary).sort_values(["cap_per_ST", "support_mean"], ascending=[True, False])
        write_tsv(pair_summary, outdir / "balanced_pair_stability_summary.tsv")

    print(f"[OK] Balanced reanalysis written to {outdir}")


if __name__ == "__main__":
    main()
