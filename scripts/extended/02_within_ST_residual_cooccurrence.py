#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
import numpy as np
import pandas as pd
from scipy import stats

from common import (
    load_config, cfg_get, ensure_dir, read_tsv, write_tsv,
    results_paths, read_master_complete, bh_qvalues
)


def make_count_dicts(master: pd.DataFrame):
    st_size = master.groupby("ST", observed=True).size().astype(float)
    abuw_st = master.groupby(["ABUW0143_allele", "ST"], observed=True).size().astype(float)
    fhue_st = master.groupby(["FhuE_allele", "ST"], observed=True).size().astype(float)
    pair_st = master.groupby(["ABUW0143_allele", "FhuE_allele", "ST"], observed=True).size().astype(float)

    abuw_dict = {k: v.droplevel(0) for k, v in abuw_st.groupby(level=0, sort=False)}
    fhue_dict = {k: v.droplevel(0) for k, v in fhue_st.groupby(level=0, sort=False)}
    pair_dict = {(idx[0], idx[1]): grp.droplevel([0, 1]) for idx, grp in pair_st.groupby(level=[0, 1], sort=False)}
    return st_size, abuw_dict, fhue_dict, pair_dict


def expected_within_ST_fast(st_size, abuw_dict, fhue_dict, pair_dict, abuw: str, fhue: str):
    r1s = abuw_dict.get(abuw)
    c1s = fhue_dict.get(fhue)
    if r1s is None or c1s is None:
        return {
            "observed_both": 0,
            "expected_both_given_ST": np.nan,
            "residual_observed_minus_expected": np.nan,
            "observed_expected_ratio": np.nan,
            "within_ST_variance": np.nan,
            "within_ST_z": np.nan,
            "within_ST_p_greater": np.nan,
            "within_ST_p_two_sided": np.nan,
            "n_ST_with_both_alleles_present": 0,
            "n_ST_with_pair_observed": 0,
        }
    common = r1s.index.intersection(c1s.index)
    if len(common) == 0:
        return {
            "observed_both": 0,
            "expected_both_given_ST": 0.0,
            "residual_observed_minus_expected": 0.0,
            "observed_expected_ratio": np.nan,
            "within_ST_variance": 0.0,
            "within_ST_z": np.nan,
            "within_ST_p_greater": np.nan,
            "within_ST_p_two_sided": np.nan,
            "n_ST_with_both_alleles_present": 0,
            "n_ST_with_pair_observed": 0,
        }
    n = st_size.reindex(common).astype(float).values
    r1 = r1s.reindex(common).fillna(0).astype(float).values
    c1 = c1s.reindex(common).fillna(0).astype(float).values
    ps = pair_dict.get((abuw, fhue))
    a = ps.reindex(common).fillna(0).astype(float).values if ps is not None else np.zeros(len(common), dtype=float)

    exp = (r1 * c1 / n)
    # Hypergeometric variance per stratum with fixed margins.
    r0 = n - r1
    c0 = n - c1
    var = np.zeros_like(n, dtype=float)
    valid = n > 1
    var[valid] = (r1[valid] * r0[valid] * c1[valid] * c0[valid]) / ((n[valid] ** 2) * (n[valid] - 1))

    observed = float(a.sum())
    expected = float(exp.sum())
    variance = float(var.sum())
    residual = observed - expected
    z = residual / math.sqrt(variance) if variance > 0 else np.nan
    p_greater = 1 - stats.norm.cdf(z) if not pd.isna(z) else np.nan
    p_two = 2 * min(stats.norm.cdf(z), 1 - stats.norm.cdf(z)) if not pd.isna(z) else np.nan
    ratio = observed / expected if expected > 0 else np.nan
    return {
        "observed_both": int(observed),
        "expected_both_given_ST": expected,
        "residual_observed_minus_expected": residual,
        "observed_expected_ratio": ratio,
        "within_ST_variance": variance,
        "within_ST_z": z,
        "within_ST_p_greater": p_greater,
        "within_ST_p_two_sided": p_two,
        "n_ST_with_both_alleles_present": int(len(common)),
        "n_ST_with_pair_observed": int((a > 0).sum()),
    }


def main():
    ap = argparse.ArgumentParser(
        description="Compute observed-vs-expected ABUW0143-FhuE co-occurrence after conditioning on ST."
    )
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    min_support = int(cfg_get(cfg, "thresholds.min_support_residual_analysis", 2))
    q_alpha = float(cfg_get(cfg, "thresholds.residual_q_alpha", 0.05))

    outdir = ensure_dir(args.outdir)
    master = read_master_complete(args.results_dir)
    st_size, abuw_dict, fhue_dict, pair_dict = make_count_dicts(master)

    pairwise = read_tsv(results_paths(args.results_dir)["pairwise"])
    pairwise = pairwise[pairwise["both_count_a"].ge(min_support)].copy()

    records = []
    for _, row in pairwise.iterrows():
        abuw = row["ABUW0143_allele"]
        fhue = row["FhuE_allele"]
        rec = {
            "ABUW0143_allele": abuw,
            "FhuE_allele": fhue,
            "pair_id": f"{abuw}|{fhue}",
            "both_count_a_global": int(row["both_count_a"]),
            "lift_global": row.get("lift", np.nan),
            "jaccard_global": row.get("jaccard", np.nan),
            "fisher_q_FDR_BH_positive_enrichment": row.get("fisher_q_FDR_BH_positive_enrichment", np.nan),
            "cmh_n_strata": row.get("cmh_n_strata", np.nan),
            "cmh_common_oddsratio": row.get("cmh_common_oddsratio", np.nan),
            "cmh_q_FDR_BH": row.get("cmh_q_FDR_BH", np.nan),
        }
        rec.update(expected_within_ST_fast(st_size, abuw_dict, fhue_dict, pair_dict, abuw, fhue))
        records.append(rec)

    output_columns = [
        "ABUW0143_allele", "FhuE_allele", "pair_id", "both_count_a_global", "lift_global", "jaccard_global",
        "fisher_q_FDR_BH_positive_enrichment", "cmh_n_strata", "cmh_common_oddsratio", "cmh_q_FDR_BH",
        "observed_both", "expected_both_given_ST", "residual_observed_minus_expected", "observed_expected_ratio",
        "within_ST_variance", "within_ST_z", "within_ST_p_greater", "within_ST_p_two_sided",
        "n_ST_with_both_alleles_present", "n_ST_with_pair_observed",
    ]
    out = pd.DataFrame(records, columns=output_columns)
    if not out.empty:
        out["within_ST_q_greater_BH"] = bh_qvalues(out["within_ST_p_greater"])
        out["within_ST_q_two_sided_BH"] = bh_qvalues(out["within_ST_p_two_sided"])
        out["residual_positive_FDR_significant"] = out["within_ST_q_greater_BH"].le(q_alpha)
        out["residual_effect_label"] = np.select(
            [
                out["residual_positive_FDR_significant"] & out["observed_expected_ratio"].gt(1),
                out["within_ST_q_two_sided_BH"].le(q_alpha) & out["observed_expected_ratio"].lt(1),
            ],
            ["more_cooccurrence_than_expected_given_ST", "less_cooccurrence_than_expected_given_ST"],
            default="not_significant_or_small"
        )
        out = out.sort_values(
            ["residual_positive_FDR_significant", "within_ST_z", "observed_both"],
            ascending=[False, False, False]
        )

    else:
        out["within_ST_q_greater_BH"] = pd.Series(dtype=float)
        out["within_ST_q_two_sided_BH"] = pd.Series(dtype=float)
        out["residual_positive_FDR_significant"] = pd.Series(dtype=bool)
        out["residual_effect_label"] = pd.Series(dtype=str)

    write_tsv(out, outdir / "within_ST_expected_residuals.tsv")

    top = out[
        out["residual_positive_FDR_significant"]
        & out["observed_expected_ratio"].gt(1)
    ].sort_values(["within_ST_z", "observed_both"], ascending=False)
    write_tsv(top, outdir / "within_ST_positive_residual_candidates.tsv")

    with open(outdir / "README_within_ST_residuals.txt", "w", encoding="utf-8") as fh:
        fh.write("This analysis estimates expected ABUW0143-FhuE co-occurrence after conditioning on ST.\n")
        fh.write("For each pair, expected_both_given_ST = sum_ST(n_ABUW_in_ST * n_FhuE_in_ST / n_ST).\n")
        fh.write("A positive residual means the pair co-occurs more often than expected from ST composition alone.\n")
        fh.write("Use this as an effect-size complement to CMH, not as a replacement.\n")

    print(f"[OK] Wrote within-ST residual analysis to {outdir}")
    print(f"[INFO] Pairs analyzed: {len(out)}")
    print(f"[INFO] Positive residual candidates q<={q_alpha}: {len(top)}")

if __name__ == "__main__":
    main()
