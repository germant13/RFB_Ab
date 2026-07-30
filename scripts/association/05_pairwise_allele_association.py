#!/usr/bin/env python3
"""Asociaciones específicas entre pares de alelos ABUW0143-FhuE.

Para cada par ABUW0143_i vs FhuE_j genera una tabla 2x2:
                       FhuE_j    otros FhuE
ABUW0143_i                a          b
otros ABUW0143             c          d

Calcula Fisher exact, odds ratio, lift, Jaccard y FDR-BH.
Opcionalmente calcula CMH/Mantel-Haenszel estratificado por ST con statsmodels.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.contingency_tables import StratifiedTable

from assoc_utils import read_table, write_tsv, ensure_dir


def safe_float(x):
    try:
        if x is None:
            return np.nan
        return float(x)
    except Exception:
        return np.nan


def cmh_by_st(df: pd.DataFrame, a_allele: str, f_allele: str) -> dict:
    """Cochran-Mantel-Haenszel aproximado estratificado por ST.

    Devuelve NaN si no hay suficientes estratos informativos.
    """
    tables = []
    for _, g in df.groupby("ST"):
        if len(g) < 2:
            continue
        x = g["ABUW0143_allele"].eq(a_allele)
        y = g["FhuE_allele"].eq(f_allele)
        tab = np.array([
            [int((x & y).sum()), int((x & ~y).sum())],
            [int((~x & y).sum()), int((~x & ~y).sum())],
        ], dtype=float)
        # Estratos sin variación en filas o columnas no informan.
        if (tab.sum(axis=0) == 0).any() or (tab.sum(axis=1) == 0).any():
            continue
        tables.append(tab)

    if len(tables) < 2:
        return {
            "cmh_n_strata": len(tables),
            "cmh_common_oddsratio": np.nan,
            "cmh_pvalue": np.nan,
        }

    try:
        st = StratifiedTable(tables)
        test = st.test_null_odds()
        return {
            "cmh_n_strata": len(tables),
            "cmh_common_oddsratio": safe_float(st.oddsratio_pooled),
            "cmh_pvalue": safe_float(test.pvalue),
        }
    except Exception:
        return {
            "cmh_n_strata": len(tables),
            "cmh_common_oddsratio": np.nan,
            "cmh_pvalue": np.nan,
        }


def main() -> None:
    parser = argparse.ArgumentParser(description="Asociación par a par ABUW0143-FhuE")
    parser.add_argument("--master", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--min-pair-support", type=int, default=2)
    parser.add_argument("--skip-cmh", action="store_true", help="No calcular CMH estratificado por ST")
    args = parser.parse_args()

    outdir = ensure_dir(args.outdir)
    df = read_table(args.master).dropna(subset=["ABUW0143_allele", "FhuE_allele"])
    df["ABUW0143_allele"] = df["ABUW0143_allele"].astype(str)
    df["FhuE_allele"] = df["FhuE_allele"].astype(str)
    if "ST" in df.columns:
        df["ST"] = df["ST"].astype(str)

    n = len(df)
    rows = []
    abuw_alleles = sorted(df["ABUW0143_allele"].unique())
    fhue_alleles = sorted(df["FhuE_allele"].unique())

    for a_allele in abuw_alleles:
        x = df["ABUW0143_allele"].eq(a_allele)
        x_total = int(x.sum())
        for f_allele in fhue_alleles:
            y = df["FhuE_allele"].eq(f_allele)
            y_total = int(y.sum())
            both = int((x & y).sum())
            if both < args.min_pair_support:
                continue

            b = int((x & ~y).sum())
            c = int((~x & y).sum())
            d = int((~x & ~y).sum())
            tab = [[both, b], [c, d]]
            odds_ratio, p_two = fisher_exact(tab, alternative="two-sided")
            odds_ratio_greater, p_greater = fisher_exact(tab, alternative="greater")
            expected = (x_total * y_total) / n if n else np.nan
            lift = both / expected if expected and expected > 0 else np.nan
            jaccard = both / (x_total + y_total - both) if (x_total + y_total - both) > 0 else np.nan

            row = {
                "ABUW0143_allele": a_allele,
                "FhuE_allele": f_allele,
                "n_genomes": n,
                "both_count_a": both,
                "ABUW0143_allele_total": x_total,
                "FhuE_allele_total": y_total,
                "other_count_d": d,
                "support_fraction": both / n if n else np.nan,
                "expected_both_under_independence": expected,
                "lift": lift,
                "jaccard": jaccard,
                "odds_ratio_two_sided": odds_ratio,
                "fisher_p_two_sided": p_two,
                "odds_ratio_positive_enrichment": odds_ratio_greater,
                "fisher_p_positive_enrichment": p_greater,
            }
            if not args.skip_cmh and "ST" in df.columns:
                row.update(cmh_by_st(df.dropna(subset=["ST"]), a_allele, f_allele))
            rows.append(row)

    result_columns = [
        "ABUW0143_allele", "FhuE_allele", "n_genomes", "both_count_a",
        "ABUW0143_allele_total", "FhuE_allele_total", "other_count_d",
        "support_fraction", "expected_both_under_independence", "lift", "jaccard",
        "odds_ratio_two_sided", "fisher_p_two_sided",
        "odds_ratio_positive_enrichment", "fisher_p_positive_enrichment",
        "cmh_n_strata", "cmh_common_oddsratio", "cmh_pvalue",
    ]
    res = pd.DataFrame(rows, columns=result_columns)

    fdr_name = {
        "fisher_p_two_sided": "fisher_q_FDR_BH_two_sided",
        "fisher_p_positive_enrichment": "fisher_q_FDR_BH_positive_enrichment",
        "cmh_pvalue": "cmh_q_FDR_BH",
    }
    # Always create q-value columns, including when all CMH tests are non-informative.
    for pcol, qcol in fdr_name.items():
        res[qcol] = np.nan
        if pcol in res.columns and res[pcol].notna().any():
            mask = res[pcol].notna()
            _, qvals, _, _ = multipletests(res.loc[mask, pcol], method="fdr_bh")
            res.loc[mask, qcol] = qvals

    if res.empty:
        write_tsv(res, outdir / "pairwise_ABUW0143_FhuE_associations.tsv")
        print("[WARN] No se encontraron pares con soporte mínimo.")
        return

    res = res.sort_values(["fisher_q_FDR_BH_positive_enrichment", "lift", "both_count_a"], ascending=[True, False, False], na_position="last") \
        if "fisher_q_FDR_BH_positive_enrichment" in res.columns else res.sort_values("fisher_p_positive_enrichment")
    write_tsv(res, outdir / "pairwise_ABUW0143_FhuE_associations.tsv")
    print(f"[OK] asociaciones par a par -> {outdir}")


if __name__ == "__main__":
    main()
