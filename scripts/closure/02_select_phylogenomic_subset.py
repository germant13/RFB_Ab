#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from common import (
    load_config, ensure_dir, load_master, clean_complete_cases, add_pair_column,
    load_pairs, index_genome_paths, write_tsv
)


def sample_group(g: pd.DataFrame, n: int, rng: np.random.Generator) -> pd.DataFrame:
    if n is None or n <= 0 or len(g) <= n:
        return g.copy()
    return g.sample(n=n, random_state=int(rng.integers(1, 1_000_000)))


def main():
    ap = argparse.ArgumentParser(description="Select a balanced and biologically informative subset for core-genome/protein/synteny analyses.")
    ap.add_argument("--config", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--genomes-dir", default=None)
    ap.add_argument("--genome-glob", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    cols = cfg["columns"]
    pcfg = cfg["phylogenomic_subset"]
    outdir = ensure_dir(args.outdir)
    rng = np.random.default_rng(int(pcfg.get("seed", 13)))

    df = clean_complete_cases(load_master(cfg["inputs"]["master_table"], cols), cols)
    df = add_pair_column(df, cols)
    focal_STs = [str(x) for x in cfg.get("focal_lineages", [])]

    selected_parts = []
    reason_parts = []

    # 1. Focal STs, capped.
    cap_focal = int(pcfg.get("cap_per_focal_ST", 75))
    focal = df[df[cols["ST"]].isin(focal_STs)].copy()
    for st, g in focal.groupby(cols["ST"], sort=False):
        s = sample_group(g, cap_focal, rng)
        s["selection_reason"] = f"focal_ST_{st}"
        selected_parts.append(s)

    # 2. Top background STs, capped.
    top_n = int(pcfg.get("top_background_STs", 30))
    cap_bg = int(pcfg.get("cap_per_background_ST", 10))
    top_STs = [x for x in df[cols["ST"]].value_counts().head(top_n).index.tolist() if x not in focal_STs]
    for st, g in df[df[cols["ST"]].isin(top_STs)].groupby(cols["ST"], sort=False):
        s = sample_group(g, cap_bg, rng)
        s["selection_reason"] = f"top_background_ST_{st}"
        selected_parts.append(s)

    # 3. Independent candidate pairs and lineage markers.
    pairs = []
    for key in ["independent_candidates_min50", "independent_candidates_min20", "lineage_specific_markers"]:
        tmp = load_pairs(cfg["inputs"].get(key))
        if len(tmp):
            tmp["pair_source"] = key
            pairs.append(tmp)
    if not pairs:
        tmp = load_pairs(cfg["inputs"].get("pair_prioritization_table"), max_pairs=50)
        if len(tmp):
            tmp["pair_source"] = "top_pair_prioritization_table"
            pairs.append(tmp)
    if pairs:
        pair_df = pd.concat(pairs, ignore_index=True).drop_duplicates("pair")
        cap_pair = int(pcfg.get("cap_per_priority_pair", 100))
        cap_pair_st = int(pcfg.get("cap_per_pair_per_ST", 20))
        include_all_if_under = int(pcfg.get("include_all_candidate_pair_carriers_if_under", 100))
        pair_records = []
        for _, p in pair_df.iterrows():
            carriers = df[df["pair"].eq(p["pair"])].copy()
            if carriers.empty:
                continue
            if len(carriers) <= include_all_if_under:
                s = carriers.copy()
            else:
                subparts = []
                for st, g in carriers.groupby(cols["ST"], sort=False):
                    subparts.append(sample_group(g, cap_pair_st, rng))
                s = pd.concat(subparts, ignore_index=True)
                if len(s) > cap_pair:
                    s = sample_group(s, cap_pair, rng)
            s["selection_reason"] = "priority_pair_" + p["pair"].astype(str) if hasattr(p["pair"], "astype") else f"priority_pair_{p['pair']}"
            selected_parts.append(s)
            pair_records.append({
                "pair": p["pair"],
                "ABUW0143_allele": p["ABUW0143_allele"],
                "FhuE_allele": p["FhuE_allele"],
                "pair_source": p.get("pair_source", "unknown"),
                "n_carriers_total": len(carriers),
                "n_carriers_selected_before_dedup": len(s),
                "n_ST_carriers_total": carriers[cols["ST"]].nunique(),
            })
        if pair_records:
            write_tsv(pd.DataFrame(pair_records), outdir / "priority_pair_selection_summary.tsv")

    if not selected_parts:
        raise SystemExit("No genomes selected. Check master table and config.")

    sel = pd.concat(selected_parts, ignore_index=True)
    # Preserve all selection reasons per genome.
    reasons = sel.groupby(cols["genome_id"])["selection_reason"].apply(lambda x: ";".join(sorted(set(map(str, x))))).reset_index()
    meta_cols = [cols["genome_id"], cols["ST"], cols["ABUW0143_allele"], cols["FhuE_allele"], cols["combined_profile"], "pair"]
    sel = sel[meta_cols].drop_duplicates(cols["genome_id"]).merge(reasons, on=cols["genome_id"], how="left")

    genomes_dir = args.genomes_dir or cfg["inputs"].get("genomes_dir")
    genome_glob = args.genome_glob or cfg["inputs"].get("genome_glob", "**/*.fna")
    idx = index_genome_paths(genomes_dir, genome_glob)
    sel["genome_path"] = sel[cols["genome_id"]].map(idx)
    missing = sel[sel["genome_path"].isna()].copy()
    found = sel[sel["genome_path"].notna()].copy()

    write_tsv(sel, outdir / "selected_metadata_all.tsv")
    write_tsv(found, outdir / "selected_metadata_with_paths.tsv")
    write_tsv(missing, outdir / "missing_genome_paths.tsv")
    (outdir / "genome_paths.list").write_text("\n".join(found["genome_path"].astype(str).tolist()) + "\n")
    write_tsv(found[[cols["genome_id"], "genome_path"]], outdir / "genome_paths.tsv")

    print(f"[OK] Selected {len(found)} genomes with paths; {len(missing)} missing paths. Output: {outdir}")


if __name__ == "__main__":
    main()
