#!/usr/bin/env python3
"""Pruebas de permutación para asociaciones categóricas.

Incluye:
1) Permutación global: mezcla una variable entre todos los genomas.
2) Permutación estratificada por ST para ABUW0143 vs FhuE: mezcla FhuE dentro de cada ST.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_mutual_info_score, normalized_mutual_info_score, adjusted_rand_score

from assoc_utils import read_table, write_tsv, ensure_dir, contingency, cramers_v_from_table, empirical_pvalue

COMPARISONS = [
    ("ST", "ABUW0143_allele", "global"),
    ("ST", "FhuE_allele", "global"),
    ("ST", "ABUW0143_FhuE_profile", "global"),
    ("ABUW0143_allele", "FhuE_allele", "global"),
    ("ABUW0143_allele", "FhuE_allele", "stratified_by_ST"),
]


def metrics_for_labels(x: pd.Series, y: pd.Series) -> dict:
    tmp = pd.DataFrame({"x": x, "y": y}).dropna()
    if tmp.empty or tmp["x"].nunique() < 2 or tmp["y"].nunique() < 2:
        return {
            "cramers_v": np.nan,
            "adjusted_mutual_info": np.nan,
            "normalized_mutual_info": np.nan,
            "adjusted_rand_index": np.nan,
        }
    tab = pd.crosstab(tmp["x"].astype(str), tmp["y"].astype(str))
    return {
        "cramers_v": cramers_v_from_table(tab.values, bias_correction=True),
        "adjusted_mutual_info": adjusted_mutual_info_score(tmp["x"].astype(str), tmp["y"].astype(str)),
        "normalized_mutual_info": normalized_mutual_info_score(tmp["x"].astype(str), tmp["y"].astype(str)),
        "adjusted_rand_index": adjusted_rand_score(tmp["x"].astype(str), tmp["y"].astype(str)),
    }


def permute_global(y: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    return rng.permutation(y)


def permute_within_strata(y: pd.Series, strata: pd.Series, rng: np.random.Generator) -> pd.Series:
    out = y.copy()
    tmp = pd.DataFrame({"y": y, "strata": strata})
    for _, idx in tmp.groupby("strata", dropna=False).groups.items():
        idx = list(idx)
        if len(idx) > 1:
            out.iloc[idx] = rng.permutation(out.iloc[idx].values)
    return out


def run_permutation(df: pd.DataFrame, x_col: str, y_col: str, mode: str, n_perm: int, rng: np.random.Generator) -> tuple[pd.DataFrame, pd.DataFrame]:
    if mode == "stratified_by_ST":
        sub = df[[x_col, y_col, "ST"]].dropna().copy()
    else:
        sub = df[[x_col, y_col]].dropna().copy()

    sub[x_col] = sub[x_col].astype(str)
    sub[y_col] = sub[y_col].astype(str)
    if "ST" in sub.columns:
        sub["ST"] = sub["ST"].astype(str)

    obs = metrics_for_labels(sub[x_col], sub[y_col])
    null_rows = []
    for i in range(n_perm):
        if mode == "stratified_by_ST":
            y_perm = permute_within_strata(sub[y_col].reset_index(drop=True), sub["ST"].reset_index(drop=True), rng)
            vals = metrics_for_labels(sub[x_col].reset_index(drop=True), y_perm)
        else:
            y_perm = permute_global(sub[y_col].values, rng)
            vals = metrics_for_labels(sub[x_col], pd.Series(y_perm, index=sub.index))
        vals.update({"perm_index": i + 1})
        null_rows.append(vals)

    null_df = pd.DataFrame(null_rows)
    summary_rows = []
    for metric, observed in obs.items():
        raw_null = null_df[metric].values if metric in null_df.columns else np.array([])
        null = np.asarray(raw_null, dtype=float)
        null_valid = null[~np.isnan(null)]

        summary_rows.append({
            "comparison": f"{x_col}_vs_{y_col}",
            "x_col": x_col,
            "y_col": y_col,
            "permutation_mode": mode,
            "n_complete": int(len(sub)),
            "n_permutations_requested": int(n_perm),
            "n_permutations_valid": int(null_valid.size),
            "metric": metric,
            "observed": observed,
            "null_mean": float(np.mean(null_valid)) if null_valid.size else np.nan,
            "null_sd": float(np.std(null_valid)) if null_valid.size else np.nan,
            "null_p05": float(np.percentile(null_valid, 5)) if null_valid.size else np.nan,
            "null_p50": float(np.percentile(null_valid, 50)) if null_valid.size else np.nan,
            "null_p95": float(np.percentile(null_valid, 95)) if null_valid.size else np.nan,
            "empirical_pvalue_greater": empirical_pvalue(observed, null_valid, "greater"),
        })
    summary = pd.DataFrame(summary_rows)
    null_df.insert(0, "comparison", f"{x_col}_vs_{y_col}")
    null_df.insert(1, "permutation_mode", mode)
    return summary, null_df


def main() -> None:
    parser = argparse.ArgumentParser(description="Permutaciones globales y estratificadas por ST")
    parser.add_argument("--master", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--n-permutations", type=int, default=9999)
    parser.add_argument("--seed", type=int, default=123)
    args = parser.parse_args()

    df = read_table(args.master)
    outdir = ensure_dir(args.outdir)
    rng = np.random.default_rng(args.seed)

    summaries = []
    nulls = []
    for x, y, mode in COMPARISONS:
        print(f"[INFO] Permutando {x} vs {y} ({mode}), n={args.n_permutations}")
        summary, null_df = run_permutation(df, x, y, mode, args.n_permutations, rng)
        summaries.append(summary)
        nulls.append(null_df)

    summary_df = pd.concat(summaries, ignore_index=True)
    null_df = pd.concat(nulls, ignore_index=True)
    write_tsv(summary_df, outdir / "permutation_summary.tsv")
    # Archivo comprimido para no ocupar tanto espacio.
    null_path = Path(outdir) / "permutation_null_distributions.tsv.gz"
    null_df.to_csv(null_path, sep="\t", index=False, compression="gzip")
    print(f"[OK] permutaciones -> {outdir}")


if __name__ == "__main__":
    main()
