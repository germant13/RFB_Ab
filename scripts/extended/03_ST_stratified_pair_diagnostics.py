#!/usr/bin/env python3
from __future__ import annotations

import argparse
import numpy as np
import pandas as pd
from pathlib import Path

from common import (
    load_config, cfg_get, ensure_dir, read_tsv, write_tsv,
    read_master_complete, build_2x2_for_pair, informative_2x2,
    fisher_safe, oddsratio_haldane, cmh_for_pair_by_ST, clean_for_filename,
    setup_matplotlib, savefig_multi
)

ST_DIAG_COLUMNS = [
    "ABUW0143_allele", "FhuE_allele", "pair_id", "ST", "n_ST",
    "both_a", "ABUW_only_b", "FhuE_only_c", "neither_d",
    "ABUW_total_in_ST", "FhuE_total_in_ST", "pair_prevalence_in_ST",
    "pair_fraction_of_global_pair_count", "ABUW_given_ST_fraction",
    "FhuE_given_ST_fraction", "FhuE_given_ABUW_in_ST",
    "ABUW_given_FhuE_in_ST", "oddsratio_Haldane_Anscombe",
    "fisher_OR_greater", "fisher_p_greater", "informative_for_CMH",
]

LOSO_COLUMNS = [
    "ABUW0143_allele", "FhuE_allele", "pair_id", "left_out_ST",
    "left_out_pair_count", "left_out_ST_size", "cmh_n_strata",
    "cmh_common_oddsratio", "cmh_pvalue", "cmh_informative_STs",
]


def load_pairs(prioritization_dir: Path, max_pairs: int) -> pd.DataFrame:
    files = [
        prioritization_dir / "independent_candidates_min20.tsv",
        prioritization_dir / "independent_candidates_min50.tsv",
        prioritization_dir / "lineage_specific_markers.tsv",
    ]
    rows = []
    seen = set()
    for f in files:
        if not f.exists():
            continue
        df = read_tsv(f)
        if df.empty:
            continue
        # keep ranked order from upstream files
        for _, r in df.iterrows():
            key = (r["ABUW0143_allele"], r["FhuE_allele"])
            if key in seen:
                continue
            seen.add(key)
            rows.append(r)
            if len(rows) >= max_pairs:
                break
        if len(rows) >= max_pairs:
            break
    if not rows:
        # fallback: use all_pairs_annotated top by support
        f = prioritization_dir / "all_pairs_annotated.tsv"
        df = read_tsv(f).sort_values("both_count_a", ascending=False).head(max_pairs)
        return df
    return pd.DataFrame(rows)


def per_st_for_pair(master: pd.DataFrame, abuw: str, fhue: str, min_st_size: int) -> pd.DataFrame:
    rows = []
    total_pair = int(((master["ABUW0143_allele"].eq(abuw)) & (master["FhuE_allele"].eq(fhue))).sum())
    for st, sub in master.groupby("ST", sort=False):
        n = len(sub)
        if n < min_st_size:
            continue
        a, b, c, d = build_2x2_for_pair(sub, abuw, fhue)
        if (a + b + c) == 0:
            continue
        or_ha = oddsratio_haldane(a, b, c, d)
        # Per-ST Fisher tests are intentionally skipped by default because broad alleles can make this step slow.
        # The main ST-controlled test is CMH; per-ST Haldane-Anscombe OR is retained as an effect-size diagnostic.
        or_f, p_f = (np.nan, np.nan)
        rows.append({
            "ABUW0143_allele": abuw,
            "FhuE_allele": fhue,
            "pair_id": f"{abuw}|{fhue}",
            "ST": st,
            "n_ST": n,
            "both_a": a,
            "ABUW_only_b": b,
            "FhuE_only_c": c,
            "neither_d": d,
            "ABUW_total_in_ST": a + b,
            "FhuE_total_in_ST": a + c,
            "pair_prevalence_in_ST": a / n if n else np.nan,
            "pair_fraction_of_global_pair_count": a / total_pair if total_pair else np.nan,
            "ABUW_given_ST_fraction": (a + b) / n if n else np.nan,
            "FhuE_given_ST_fraction": (a + c) / n if n else np.nan,
            "FhuE_given_ABUW_in_ST": a / (a + b) if (a + b) else np.nan,
            "ABUW_given_FhuE_in_ST": a / (a + c) if (a + c) else np.nan,
            "oddsratio_Haldane_Anscombe": or_ha,
            "fisher_OR_greater": or_f,
            "fisher_p_greater": p_f,
            "informative_for_CMH": informative_2x2(a, b, c, d),
        })
    out = pd.DataFrame(rows, columns=ST_DIAG_COLUMNS)
    if not out.empty:
        out = out.sort_values(["pair_id", "both_a", "n_ST"], ascending=[True, False, False])
    return out


def leave_one_ST_out_cmh(master: pd.DataFrame, abuw: str, fhue: str, min_st_size: int, max_leaveout_STs: int = 20) -> pd.DataFrame:
    base = cmh_for_pair_by_ST(master, abuw, fhue, min_st_size=min_st_size)
    # Only leave out STs that contribute at least one pair instance or are informative.
    per_st = per_st_for_pair(master, abuw, fhue, min_st_size=min_st_size)
    if per_st.empty:
        return pd.DataFrame(columns=LOSO_COLUMNS)
    candidate_df = per_st[(per_st["both_a"] > 0) | (per_st["informative_for_CMH"] == True)].copy()
    candidate_df = candidate_df.sort_values(["both_a", "n_ST"], ascending=False).head(max_leaveout_STs)
    candidate_STs = candidate_df["ST"].tolist()
    rows = []
    rows.append({
        "ABUW0143_allele": abuw,
        "FhuE_allele": fhue,
        "pair_id": f"{abuw}|{fhue}",
        "left_out_ST": "NONE_full_dataset",
        "left_out_pair_count": 0,
        "left_out_ST_size": 0,
        **base,
    })
    for st in candidate_STs:
        sub = master[master["ST"].ne(st)]
        left = per_st[per_st["ST"].eq(st)].iloc[0]
        rec = cmh_for_pair_by_ST(sub, abuw, fhue, min_st_size=min_st_size)
        rows.append({
            "ABUW0143_allele": abuw,
            "FhuE_allele": fhue,
            "pair_id": f"{abuw}|{fhue}",
            "left_out_ST": st,
            "left_out_pair_count": int(left["both_a"]),
            "left_out_ST_size": int(left["n_ST"]),
            **rec,
        })
    return pd.DataFrame(rows, columns=LOSO_COLUMNS)


def plot_pair_st_breakdown(per_st: pd.DataFrame, pair_id: str, outdir: Path, formats, dpi, min_pair_support_to_show: int):
    import matplotlib.pyplot as plt
    if per_st.empty:
        return
    setup_matplotlib()
    show = per_st[per_st["both_a"].ge(min_pair_support_to_show)].copy()
    if show.empty:
        show = per_st.sort_values("both_a", ascending=False).head(15).copy()
    show = show.sort_values("both_a", ascending=True).tail(30)
    fig, ax = plt.subplots(figsize=(8, max(3, 0.28 * len(show))))
    ax.barh(show["ST"].astype(str), show["both_a"])
    ax.set_xlabel("Genomes with both alleles")
    ax.set_ylabel("ST")
    ax.set_title(f"ST contribution for {pair_id}")
    for i, (_, row) in enumerate(show.iterrows()):
        ax.text(row["both_a"] + max(show["both_a"].max() * 0.01, 0.2), i,
                f"{row['pair_prevalence_in_ST']:.1%}", va="center", fontsize=7)
    savefig_multi(fig, outdir / clean_for_filename(pair_id), formats=formats, dpi=dpi)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="Generate ST-stratified diagnostics and leave-one-ST-out CMH analyses for prioritized pairs.")
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--prioritization-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    max_pairs = int(cfg_get(cfg, "thresholds.max_pairs_for_st_diagnostics", 80))
    min_st_size = int(cfg_get(cfg, "thresholds.min_st_size_for_pair_diagnostics", 5))
    min_pair_support_to_show = int(cfg_get(cfg, "thresholds.min_st_pair_support_to_show", 1))
    max_leaveout_STs = int(cfg_get(cfg, "thresholds.max_STs_for_leave_one_out", 20))
    formats = cfg_get(cfg, "plotting.formats", ["png", "pdf"])
    dpi = int(cfg_get(cfg, "plotting.dpi", 300))

    outdir = ensure_dir(args.outdir)
    plotdir = ensure_dir(outdir / "per_pair_ST_barplots")
    master = read_master_complete(args.results_dir)
    pairs = load_pairs(Path(args.prioritization_dir), max_pairs=max_pairs)

    all_st = []
    all_loso = []
    for _, row in pairs.iterrows():
        abuw = row["ABUW0143_allele"]
        fhue = row["FhuE_allele"]
        pid = f"{abuw}|{fhue}"
        per = per_st_for_pair(master, abuw, fhue, min_st_size=min_st_size)
        if not per.empty:
            all_st.append(per)
            plot_pair_st_breakdown(per, pid, plotdir, formats, dpi, min_pair_support_to_show)
        loso = leave_one_ST_out_cmh(master, abuw, fhue, min_st_size=min_st_size, max_leaveout_STs=max_leaveout_STs)
        if not loso.empty:
            all_loso.append(loso)

    st_diag = pd.concat(all_st, ignore_index=True) if all_st else pd.DataFrame(columns=ST_DIAG_COLUMNS)
    loso_diag = pd.concat(all_loso, ignore_index=True) if all_loso else pd.DataFrame(columns=LOSO_COLUMNS)

    write_tsv(st_diag, outdir / "pair_ST_diagnostics.tsv")
    write_tsv(loso_diag, outdir / "leave_one_ST_out_CMH.tsv")

    # Pair-level summary for discussion
    if not st_diag.empty:
        summary = (
            st_diag.groupby(["ABUW0143_allele", "FhuE_allele", "pair_id"], as_index=False)
            .agg(
                total_pair_count=("both_a", "sum"),
                n_ST_with_pair=("ST", lambda x: int((st_diag.loc[x.index, "both_a"] > 0).sum())),
                n_informative_ST=("informative_for_CMH", "sum"),
                max_ST_pair_count=("both_a", "max"),
                max_ST_pair_fraction=("pair_fraction_of_global_pair_count", "max"),
                median_pair_prevalence_in_ST=("pair_prevalence_in_ST", "median"),
            )
        )
        summary["single_ST_dominated"] = summary["max_ST_pair_fraction"].ge(0.8)
        write_tsv(summary.sort_values(["single_ST_dominated", "total_pair_count"], ascending=[False, False]),
                  outdir / "pair_ST_breadth_summary.tsv")

    with open(outdir / "README_ST_diagnostics.txt", "w", encoding="utf-8") as fh:
        fh.write("pair_ST_diagnostics.tsv contains one row per prioritized pair per ST.\n")
        fh.write("Use pair_fraction_of_global_pair_count to identify pairs driven by one ST.\n")
        fh.write("leave_one_ST_out_CMH.tsv recomputes CMH after removing each ST; if a signal disappears after removing one ST, it is not broadly replicated.\n")

    print(f"[OK] Wrote ST-stratified diagnostics to {outdir}")
    print(f"[INFO] Pairs diagnosed: {pairs.shape[0]}")

if __name__ == "__main__":
    main()
    import sys, os
    sys.stdout.flush(); sys.stderr.flush()
    os._exit(0)
