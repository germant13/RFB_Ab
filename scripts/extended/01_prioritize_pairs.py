#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
from pathlib import Path
import numpy as np
import pandas as pd

from common import (
    load_config, cfg_get, ensure_dir, read_tsv, write_tsv,
    results_paths, neglog10, log2_safe
)


def main():
    ap = argparse.ArgumentParser(
        description="Prioritize ABUW0143-FhuE allele pairs as lineage-specific markers or ST-independent candidates."
    )
    ap.add_argument("--results-dir", required=True, help="Pipeline results/ directory")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    alpha = float(cfg_get(cfg, "thresholds.alpha", 0.05))
    min_support_lineage = int(cfg_get(cfg, "thresholds.min_support_lineage_marker", 10))
    min_lift_lineage = float(cfg_get(cfg, "thresholds.min_lift_lineage_marker", 10))
    min_jaccard_lineage = float(cfg_get(cfg, "thresholds.min_jaccard_lineage_marker", 0.25))
    min_support_20 = int(cfg_get(cfg, "thresholds.min_support_independent_20", 20))
    min_support_50 = int(cfg_get(cfg, "thresholds.min_support_independent_50", 50))
    min_cmh_strata = int(cfg_get(cfg, "thresholds.min_cmh_strata", 3))
    min_cmh_or = float(cfg_get(cfg, "thresholds.min_cmh_oddsratio", 1.0))

    outdir = ensure_dir(args.outdir)
    pairwise_path = results_paths(args.results_dir)["pairwise"]
    df = read_tsv(pairwise_path)

    required = [
        "ABUW0143_allele", "FhuE_allele", "both_count_a", "lift", "jaccard",
        "fisher_q_FDR_BH_positive_enrichment", "cmh_n_strata", "cmh_common_oddsratio", "cmh_q_FDR_BH"
    ]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns in pairwise file: {missing}")

    # Basic flags
    df["pair_id"] = df["ABUW0143_allele"].astype(str) + "|" + df["FhuE_allele"].astype(str)
    df["fisher_positive_FDR_significant"] = df["fisher_q_FDR_BH_positive_enrichment"].le(alpha)
    df["high_lift_for_marker"] = df["lift"].ge(min_lift_lineage)
    df["high_jaccard_for_marker"] = df["jaccard"].ge(min_jaccard_lineage)
    df["support_ok_for_marker"] = df["both_count_a"].ge(min_support_lineage)

    # CMH absent/few means the pair is not supported by multiple informative STs.
    df["CMH_absent_or_few_ST"] = df["cmh_q_FDR_BH"].isna() | df["cmh_n_strata"].fillna(0).lt(min_cmh_strata)
    df["CMH_multistrata_significant"] = (
        df["cmh_q_FDR_BH"].le(alpha)
        & df["cmh_n_strata"].fillna(0).ge(min_cmh_strata)
        & df["cmh_common_oddsratio"].gt(min_cmh_or)
    )

    df["lineage_specific_marker"] = (
        df["fisher_positive_FDR_significant"]
        & df["support_ok_for_marker"]
        & df["high_lift_for_marker"]
        & df["high_jaccard_for_marker"]
        & df["CMH_absent_or_few_ST"]
    )

    df[f"independent_candidate_min{min_support_20}"] = (
        df["CMH_multistrata_significant"] & df["both_count_a"].ge(min_support_20)
    )
    df[f"independent_candidate_min{min_support_50}"] = (
        df["CMH_multistrata_significant"] & df["both_count_a"].ge(min_support_50)
    )

    # Scores are not statistical tests; they are ranking aids.
    df["minus_log10_fisher_q_positive"] = df["fisher_q_FDR_BH_positive_enrichment"].map(neglog10)
    df["minus_log10_CMH_q"] = df["cmh_q_FDR_BH"].map(neglog10)
    df["log2_CMH_OR"] = df["cmh_common_oddsratio"].map(log2_safe)
    df["log10_lift"] = np.log10(df["lift"].replace([np.inf, -np.inf], np.nan).clip(lower=0) + 1)
    df["log10_support"] = np.log10(df["both_count_a"] + 1)

    df["lineage_marker_score"] = (
        df["log10_lift"].fillna(0)
        * df["jaccard"].fillna(0)
        * df["log10_support"].fillna(0)
        * np.where(df["CMH_absent_or_few_ST"], 1.0, 0.25)
    )
    df["independent_candidate_score"] = (
        df["minus_log10_CMH_q"].fillna(0)
        * df["log2_CMH_OR"].clip(lower=0).fillna(0)
        * np.log1p(df["cmh_n_strata"].fillna(0))
        * df["log10_support"].fillna(0)
    )

    # A simple class label, giving priority to the stricter independent class.
    def classify(row):
        if row.get(f"independent_candidate_min{min_support_50}", False):
            return f"independent_candidate_support_ge_{min_support_50}"
        if row.get(f"independent_candidate_min{min_support_20}", False):
            return f"independent_candidate_support_ge_{min_support_20}"
        if row.get("lineage_specific_marker", False):
            return "lineage_specific_marker"
        if row.get("fisher_positive_FDR_significant", False):
            if row.get("CMH_multistrata_significant", False):
                return "CMH_signal_but_low_support_or_filter_failed"
            return "Fisher_only_or_ST_confounded"
        return "not_prioritized"

    df["priority_class"] = df.apply(classify, axis=1)

    sort_cols = ["priority_class", "independent_candidate_score", "lineage_marker_score", "both_count_a"]
    df = df.sort_values(sort_cols, ascending=[True, False, False, False])

    write_tsv(df, outdir / "all_pairs_annotated.tsv")

    lineage = df[df["lineage_specific_marker"]].sort_values(
        ["lineage_marker_score", "both_count_a", "jaccard"], ascending=False
    )
    indep20 = df[df[f"independent_candidate_min{min_support_20}"]].sort_values(
        ["independent_candidate_score", "both_count_a", "cmh_n_strata"], ascending=False
    )
    indep50 = df[df[f"independent_candidate_min{min_support_50}"]].sort_values(
        ["independent_candidate_score", "both_count_a", "cmh_n_strata"], ascending=False
    )
    ambiguous = df[
        df["fisher_positive_FDR_significant"]
        & ~df["lineage_specific_marker"]
        & ~df[f"independent_candidate_min{min_support_20}"]
    ].sort_values(["both_count_a", "jaccard", "lift"], ascending=False)

    write_tsv(lineage, outdir / "lineage_specific_markers.tsv")
    write_tsv(indep20, outdir / f"independent_candidates_min{min_support_20}.tsv")
    write_tsv(indep50, outdir / f"independent_candidates_min{min_support_50}.tsv")
    write_tsv(ambiguous, outdir / "ambiguous_or_ST_confounded_pairs.tsv")

    summary = pd.DataFrame([
        {"category": "total_pairs_tested", "n_pairs": len(df)},
        {"category": "Fisher_positive_FDR_significant", "n_pairs": int(df["fisher_positive_FDR_significant"].sum())},
        {"category": "lineage_specific_markers", "n_pairs": len(lineage)},
        {"category": f"independent_candidates_min{min_support_20}", "n_pairs": len(indep20)},
        {"category": f"independent_candidates_min{min_support_50}", "n_pairs": len(indep50)},
        {"category": "ambiguous_or_ST_confounded_pairs", "n_pairs": len(ambiguous)},
    ])
    write_tsv(summary, outdir / "prioritization_summary.tsv")

    # Human-readable top tables.
    cols = [
        "ABUW0143_allele", "FhuE_allele", "both_count_a", "lift", "jaccard",
        "fisher_q_FDR_BH_positive_enrichment", "cmh_n_strata",
        "cmh_common_oddsratio", "cmh_q_FDR_BH", "priority_class"
    ]
    with open(outdir / "top_prioritized_pairs.md", "w", encoding="utf-8") as fh:
        fh.write("# Top prioritized ABUW0143-FhuE pairs\n\n")
        fh.write("## Thresholds used\n\n")
        fh.write(f"- alpha: {alpha}\n")
        fh.write(f"- lineage marker: support >= {min_support_lineage}, lift >= {min_lift_lineage}, Jaccard >= {min_jaccard_lineage}, CMH absent/few ST < {min_cmh_strata}\n")
        fh.write(f"- independent candidate: CMH q <= {alpha}, support >= {min_support_20}/{min_support_50}, CMH strata >= {min_cmh_strata}, CMH OR > {min_cmh_or}\n\n")
        fh.write("## Summary\n\n")
        fh.write(summary.to_markdown(index=False))
        fh.write("\n\n## Top independent candidates, support >= 20\n\n")
        fh.write(indep20[cols].head(25).to_markdown(index=False))
        fh.write("\n\n## Top lineage-specific markers\n\n")
        fh.write(lineage[cols].head(50).to_markdown(index=False))
        fh.write("\n")

    print(f"[OK] Wrote prioritization results to {outdir}")
    print(summary.to_string(index=False))

if __name__ == "__main__":
    main()
