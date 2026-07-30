#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from common import ensure_dir


def savefig(path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()


def plot_balanced_metrics(infile, outdir):
    df = pd.read_csv(infile, sep="\t")
    metrics = ["cramers_v_mean", "AMI_mean", "ARI_mean"]
    for metric in metrics:
        if metric not in df.columns:
            continue
        plt.figure(figsize=(9, 5))
        for comp, g in df.groupby("comparison"):
            g = g.sort_values("cap_per_ST")
            y = g[metric]
            plt.plot(g["cap_per_ST"], y, marker="o", label=comp)
        plt.xlabel("Maximum genomes sampled per ST")
        plt.ylabel(metric.replace("_mean", ""))
        plt.title(f"Balanced-by-ST association stability: {metric.replace('_mean','')}")
        plt.legend(fontsize=8, loc="best")
        savefig(Path(outdir) / f"balanced_{metric}.png")


def plot_pair_stability(infile, outdir, top=25):
    df = pd.read_csv(infile, sep="\t")
    if df.empty or "support_mean" not in df.columns:
        return
    # Use largest cap summary and top pairs by support.
    cap = df["cap_per_ST"].max()
    g = df[df["cap_per_ST"].eq(cap)].copy().sort_values("support_mean", ascending=False).head(top)
    g["pair_short"] = g["pair"].astype(str)
    plt.figure(figsize=(8, max(4, 0.25 * len(g))))
    plt.barh(g["pair_short"][::-1], g["support_mean"][::-1])
    plt.xlabel("Mean support across balanced iterations")
    plt.ylabel("ABUW0143-FhuE pair")
    plt.title(f"Top pair stability after ST balancing, cap={cap}")
    savefig(Path(outdir) / "balanced_top_pair_support.png")


def plot_rf(infile, outdir):
    df = pd.read_csv(infile, sep="\t")
    if df.empty or "normalized_RF" not in df.columns:
        return
    plt.figure(figsize=(7, max(3, 0.4 * len(df))))
    plt.barh(df["comparison"][::-1], df["normalized_RF"][::-1])
    plt.xlabel("Normalized Robinson-Foulds distance")
    plt.ylabel("Tree comparison")
    plt.title("Gene/protein tree incongruence versus core tree")
    savefig(Path(outdir) / "gene_tree_vs_core_normalized_RF.png")


def plot_monophyly(infile, outdir):
    df = pd.read_csv(infile, sep="\t")
    if df.empty or "mean_ST_purity" not in df.columns:
        return
    plt.figure(figsize=(7, max(3, 0.4 * len(df))))
    plt.barh(df["tree"][::-1], df["mean_ST_purity"][::-1])
    plt.xlabel("Mean ST purity in MRCA clades")
    plt.ylabel("Tree")
    plt.title("How well gene/protein trees recapitulate ST structure")
    savefig(Path(outdir) / "gene_tree_ST_purity_summary.png")


def plot_synteny_summary(infile, outdir):
    df = pd.read_csv(infile, sep="\t")
    if df.empty:
        return
    plt.figure(figsize=(6, 4))
    plt.bar(df["gene"], df["n_unique_products_in_windows"])
    plt.ylabel("Unique product labels in neighborhoods")
    plt.xlabel("Target gene")
    plt.title("Neighborhood diversity around target genes")
    savefig(Path(outdir) / "synteny_neighborhood_product_diversity.png")


def main():
    ap = argparse.ArgumentParser(description="Generate compact plots from closure analyses outputs.")
    ap.add_argument("--balanced-summary", default=None)
    ap.add_argument("--balanced-pair-summary", default=None)
    ap.add_argument("--rf-distances", default=None)
    ap.add_argument("--monophyly-summary", default=None)
    ap.add_argument("--synteny-summary", default=None)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    outdir = ensure_dir(args.outdir)
    if args.balanced_summary and Path(args.balanced_summary).exists():
        plot_balanced_metrics(args.balanced_summary, outdir)
    if args.balanced_pair_summary and Path(args.balanced_pair_summary).exists():
        plot_pair_stability(args.balanced_pair_summary, outdir)
    if args.rf_distances and Path(args.rf_distances).exists():
        plot_rf(args.rf_distances, outdir)
    if args.monophyly_summary and Path(args.monophyly_summary).exists():
        plot_monophyly(args.monophyly_summary, outdir)
    if args.synteny_summary and Path(args.synteny_summary).exists():
        plot_synteny_summary(args.synteny_summary, outdir)
    print(f"[OK] Plots written to {outdir}")


if __name__ == "__main__":
    main()
