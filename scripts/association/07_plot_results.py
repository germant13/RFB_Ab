#!/usr/bin/env python3
"""Genera figuras básicas: heatmaps, barplots apilados y red simple de coocurrencia."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from assoc_utils import read_table, ensure_dir

COMPARISONS = [
    ("ST", "ABUW0143_allele"),
    ("ST", "FhuE_allele"),
    ("ST", "ABUW0143_FhuE_profile"),
    ("ABUW0143_allele", "FhuE_allele"),
]


def top_categories(series: pd.Series, n: int) -> list[str]:
    return list(series.dropna().astype(str).value_counts().head(n).index)


def subset_top(df: pd.DataFrame, x: str, y: str, top_n_x: int, top_n_y: int) -> pd.DataFrame:
    x_keep = top_categories(df[x], top_n_x)
    y_keep = top_categories(df[y], top_n_y)
    return df[df[x].astype(str).isin(x_keep) & df[y].astype(str).isin(y_keep)].copy()


def save_heatmap(df: pd.DataFrame, x: str, y: str, outpath: Path, top_n_x: int, top_n_y: int) -> None:
    sub = df[[x, y]].dropna().copy()
    if sub.empty or sub[x].nunique() < 2 or sub[y].nunique() < 2:
        return
    sub = subset_top(sub, x, y, top_n_x, top_n_y)
    tab = pd.crosstab(sub[x].astype(str), sub[y].astype(str))
    if tab.empty:
        return
    height = max(4, min(20, 0.35 * tab.shape[0] + 2))
    width = max(5, min(24, 0.35 * tab.shape[1] + 3))
    plt.figure(figsize=(width, height))
    sns.heatmap(tab, cmap="viridis", linewidths=0.2, linecolor="white")
    plt.title(f"{x} vs {y}")
    plt.xlabel(y)
    plt.ylabel(x)
    plt.tight_layout()
    plt.savefig(outpath, dpi=300)
    plt.close()


def save_stacked_bar(df: pd.DataFrame, x: str, y: str, outpath: Path, top_n_x: int, top_n_y: int) -> None:
    sub = df[[x, y]].dropna().copy()
    if sub.empty or sub[x].nunique() < 2 or sub[y].nunique() < 2:
        return
    sub = subset_top(sub, x, y, top_n_x, top_n_y)
    tab = pd.crosstab(sub[x].astype(str), sub[y].astype(str), normalize="index")
    counts = sub[x].astype(str).value_counts()
    tab = tab.loc[counts.index.intersection(tab.index)]
    height = max(4, min(18, 0.25 * tab.shape[0] + 2))
    plt.figure(figsize=(12, height))
    ax = tab.plot(kind="barh", stacked=True, figsize=(12, height), width=0.9)
    ax.set_title(f"Distribución proporcional: {x} vs {y}")
    ax.set_xlabel("Fracción dentro de categoría")
    ax.set_ylabel(x)
    ax.legend(title=y, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize="small")
    plt.tight_layout()
    plt.savefig(outpath, dpi=300)
    plt.close()


def main() -> None:
    parser = argparse.ArgumentParser(description="Generar figuras del análisis")
    parser.add_argument("--master", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--top-n-ST", type=int, default=40)
    parser.add_argument("--top-n-alleles", type=int, default=40)
    args = parser.parse_args()

    df = read_table(args.master)
    outdir = ensure_dir(args.outdir)

    for x, y in COMPARISONS:
        name = f"{x}_vs_{y}".replace("/", "_")
        top_x = args.top_n_ST if x == "ST" else args.top_n_alleles
        top_y = args.top_n_alleles
        save_heatmap(df, x, y, outdir / f"heatmap_{name}.pdf", top_x, top_y)
        save_stacked_bar(df, x, y, outdir / f"stacked_bar_{name}.pdf", top_x, top_y)

    print(f"[OK] figuras -> {outdir}")


if __name__ == "__main__":
    main()
