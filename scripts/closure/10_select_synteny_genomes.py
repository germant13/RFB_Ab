#!/usr/bin/env python3
from __future__ import annotations

import argparse
import numpy as np
import pandas as pd

from common import load_config, ensure_dir, load_master, clean_complete_cases, add_pair_column, load_pairs, index_genome_paths, write_tsv


def sample(g, n, rng):
    if len(g) <= n:
        return g.copy()
    return g.sample(n=n, random_state=int(rng.integers(1, 1_000_000)))


def main():
    ap = argparse.ArgumentParser(description="Select representative genomes for synteny/neighborhood analysis of prioritized pairs.")
    ap.add_argument("--config", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    cfg = load_config(args.config)
    cols = cfg["columns"]
    scfg = cfg["synteny"]
    outdir = ensure_dir(args.outdir)
    rng = np.random.default_rng(int(scfg.get("seed", 13)))

    df = clean_complete_cases(load_master(cfg["inputs"]["master_table"], cols), cols)
    df = add_pair_column(df, cols)

    pair_tables = []
    # Independent candidates first.
    for key in ["independent_candidates_min50", "independent_candidates_min20"]:
        p = load_pairs(cfg["inputs"].get(key))
        if len(p):
            p["pair_class_for_synteny"] = key
            pair_tables.append(p)
    # Add top lineage markers as contrasts.
    lm = load_pairs(cfg["inputs"].get("lineage_specific_markers"), max_pairs=int(scfg.get("max_pairs", 8)))
    if len(lm):
        lm["pair_class_for_synteny"] = "lineage_specific_marker"
        pair_tables.append(lm)
    if not pair_tables:
        pair_tables.append(load_pairs(cfg["inputs"].get("pair_prioritization_table"), max_pairs=int(scfg.get("max_pairs", 8))))
    pairs = pd.concat(pair_tables, ignore_index=True).drop_duplicates("pair").head(int(scfg.get("max_pairs", 8)))

    selected = []
    pair_summary = []
    for _, p in pairs.iterrows():
        pair = p["pair"]
        carriers = df[df["pair"].eq(pair)].copy()
        if carriers.empty:
            continue
        # carriers across STs
        car_parts = []
        per_pair_n = int(scfg.get("carriers_per_pair", 8))
        # stratify to maximize ST breadth
        for st, g in carriers.groupby(cols["ST"], sort=False):
            car_parts.append(sample(g, max(1, per_pair_n // max(1, carriers[cols["ST"]].nunique())), rng))
        car = pd.concat(car_parts, ignore_index=True) if car_parts else carriers.iloc[0:0]
        if len(car) < per_pair_n:
            remaining = carriers[~carriers[cols["genome_id"]].isin(car[cols["genome_id"]])]
            if len(remaining):
                car = pd.concat([car, sample(remaining, per_pair_n - len(car), rng)], ignore_index=True)
        car["synteny_role"] = "carrier"
        car["target_pair"] = pair
        selected.append(car)

        # within-ST controls: same ST as carriers, but different pair
        control_sts = carriers[cols["ST"]].value_counts().index.tolist()
        ctrl_same = df[df[cols["ST"]].isin(control_sts) & ~df["pair"].eq(pair)].copy()
        ctrl_same = sample(ctrl_same, int(scfg.get("within_ST_controls_per_pair", 4)), rng) if len(ctrl_same) else ctrl_same
        if len(ctrl_same):
            ctrl_same["synteny_role"] = "within_ST_control_noncarrier"
            ctrl_same["target_pair"] = pair
            selected.append(ctrl_same)

        # background controls from other STs
        ctrl_bg = df[~df[cols["ST"]].isin(control_sts) & ~df["pair"].eq(pair)].copy()
        ctrl_bg = sample(ctrl_bg, int(scfg.get("background_controls_per_pair", 4)), rng) if len(ctrl_bg) else ctrl_bg
        if len(ctrl_bg):
            ctrl_bg["synteny_role"] = "background_control_noncarrier"
            ctrl_bg["target_pair"] = pair
            selected.append(ctrl_bg)

        pair_summary.append({
            "pair": pair,
            "pair_class_for_synteny": p.get("pair_class_for_synteny", "unknown"),
            "n_total_carriers": len(carriers),
            "n_ST_total_carriers": carriers[cols["ST"]].nunique(),
        })

    if not selected:
        raise SystemExit("No synteny genomes selected.")
    sel = pd.concat(selected, ignore_index=True).drop_duplicates([cols["genome_id"], "target_pair", "synteny_role"])

    idx = index_genome_paths(cfg["inputs"]["genomes_dir"], cfg["inputs"].get("genome_glob", "**/*.fna"))
    sel["genome_path"] = sel[cols["genome_id"]].map(idx)
    write_tsv(sel, outdir / "synteny_selection_all.tsv")
    write_tsv(sel[sel["genome_path"].notna()], outdir / "synteny_selection_with_paths.tsv")
    write_tsv(sel[sel["genome_path"].isna()], outdir / "synteny_missing_genome_paths.tsv")
    write_tsv(pd.DataFrame(pair_summary), outdir / "synteny_pair_summary.tsv")
    print(f"[OK] Synteny selection written to {outdir}; selected rows with paths: {sel['genome_path'].notna().sum()}")


if __name__ == "__main__":
    main()
