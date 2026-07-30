#!/usr/bin/env python3
"""Funciones auxiliares para el pipeline de asociación ST-alelos."""

from __future__ import annotations

import math
import os
from pathlib import Path
from typing import Iterable, Tuple, Optional

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, entropy
from sklearn.metrics import (
    adjusted_mutual_info_score,
    normalized_mutual_info_score,
    adjusted_rand_score,
    mutual_info_score,
)


def ensure_dir(path: str | Path) -> Path:
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    return path


def read_table(path: str | Path, **kwargs) -> pd.DataFrame:
    """Lee TSV/CSV/XLSX usando separador inferido por extensión."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"No existe el archivo: {path}")
    suffix = path.suffix.lower()
    if suffix in [".xlsx", ".xls"]:
        return pd.read_excel(path, **kwargs)
    if suffix == ".csv":
        return pd.read_csv(path, **kwargs)
    return pd.read_csv(path, sep="\t", **kwargs)


def write_tsv(df: pd.DataFrame, path: str | Path) -> None:
    path = Path(path)
    ensure_dir(path.parent)
    df.to_csv(path, sep="\t", index=False)


def clean_missing(df: pd.DataFrame, missing_values: Optional[Iterable[str]] = None) -> pd.DataFrame:
    if missing_values is None:
        missing_values = ["", "NA", "N/A", "nan", "None", "-"]
    out = df.copy()
    out = out.replace(list(missing_values), np.nan)
    return out


def collapse_rare(series: pd.Series, min_count: int = 3, rare_label: str = "RARE") -> pd.Series:
    counts = series.value_counts(dropna=True)
    rare = counts[counts < min_count].index
    return series.where(~series.isin(rare), rare_label)


def contingency(df: pd.DataFrame, x_col: str, y_col: str) -> pd.DataFrame:
    sub = df[[x_col, y_col]].dropna()
    if sub.empty:
        return pd.DataFrame()
    return pd.crosstab(sub[x_col].astype(str), sub[y_col].astype(str))


def cramers_v_from_table(tab: pd.DataFrame | np.ndarray, bias_correction: bool = True) -> float:
    """Cramér's V para una tabla de contingencia.

    Usa corrección de sesgo para tablas no 2x2 por defecto.
    """
    arr = np.asarray(tab, dtype=float)
    if arr.size == 0 or arr.ndim != 2:
        return np.nan
    if arr.shape[0] < 2 or arr.shape[1] < 2:
        return np.nan
    n = arr.sum()
    if n <= 0:
        return np.nan
    chi2, _, _, _ = chi2_contingency(arr, correction=False)
    phi2 = chi2 / n
    r, k = arr.shape
    if not bias_correction:
        denom = min(k - 1, r - 1)
        return math.sqrt(phi2 / denom) if denom > 0 else np.nan
    if n <= 1:
        return np.nan
    phi2corr = max(0.0, phi2 - ((k - 1) * (r - 1)) / (n - 1))
    rcorr = r - ((r - 1) ** 2) / (n - 1)
    kcorr = k - ((k - 1) ** 2) / (n - 1)
    denom = min(kcorr - 1, rcorr - 1)
    if denom <= 0:
        return np.nan
    return math.sqrt(phi2corr / denom)


def categorical_metrics(df: pd.DataFrame, x_col: str, y_col: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Calcula métricas globales entre dos variables categóricas."""
    sub = df[[x_col, y_col]].dropna().copy()
    sub[x_col] = sub[x_col].astype(str)
    sub[y_col] = sub[y_col].astype(str)
    tab = contingency(sub, x_col, y_col)

    result = {
        "comparison": f"{x_col}_vs_{y_col}",
        "x_col": x_col,
        "y_col": y_col,
        "n_complete": int(len(sub)),
        "n_x_categories": int(sub[x_col].nunique()) if len(sub) else 0,
        "n_y_categories": int(sub[y_col].nunique()) if len(sub) else 0,
        "cramers_v_bias_corrected": np.nan,
        "cramers_v_uncorrected": np.nan,
        "chi2": np.nan,
        "chi2_pvalue": np.nan,
        "chi2_dof": np.nan,
        "min_expected_count": np.nan,
        "fraction_expected_lt5": np.nan,
        "mutual_info": np.nan,
        "normalized_mutual_info": np.nan,
        "adjusted_mutual_info": np.nan,
        "adjusted_rand_index": np.nan,
        "weighted_purity_x_to_y": np.nan,
        "mean_entropy_y_within_x": np.nan,
    }

    if len(sub) > 0 and tab.shape[0] >= 2 and tab.shape[1] >= 2:
        arr = tab.values
        chi2, pvalue, dof, expected = chi2_contingency(arr, correction=False)
        result.update({
            "cramers_v_bias_corrected": cramers_v_from_table(arr, True),
            "cramers_v_uncorrected": cramers_v_from_table(arr, False),
            "chi2": chi2,
            "chi2_pvalue": pvalue,
            "chi2_dof": dof,
            "min_expected_count": float(np.min(expected)),
            "fraction_expected_lt5": float(np.mean(expected < 5)),
            "mutual_info": mutual_info_score(sub[x_col], sub[y_col]),
            "normalized_mutual_info": normalized_mutual_info_score(sub[x_col], sub[y_col]),
            "adjusted_mutual_info": adjusted_mutual_info_score(sub[x_col], sub[y_col]),
            "adjusted_rand_index": adjusted_rand_score(sub[x_col], sub[y_col]),
        })

        # Purity y entropía: para cada categoría de x, alelo/perfil dominante de y.
        row_sums = arr.sum(axis=1)
        max_per_row = arr.max(axis=1)
        result["weighted_purity_x_to_y"] = float(max_per_row.sum() / arr.sum())
        entropies = []
        weights = []
        for row, total in zip(arr, row_sums):
            if total > 0:
                entropies.append(entropy(row / total, base=2))
                weights.append(total)
        result["mean_entropy_y_within_x"] = float(np.average(entropies, weights=weights)) if entropies else np.nan

    return pd.DataFrame([result]), tab.reset_index()


def per_group_dominance(df: pd.DataFrame, group_col: str, category_col: str) -> pd.DataFrame:
    rows = []
    sub = df[[group_col, category_col]].dropna().copy()
    if sub.empty:
        return pd.DataFrame()
    sub[group_col] = sub[group_col].astype(str)
    sub[category_col] = sub[category_col].astype(str)
    for group, gdf in sub.groupby(group_col):
        counts = gdf[category_col].value_counts()
        dominant = counts.index[0]
        dominant_count = int(counts.iloc[0])
        total = int(counts.sum())
        rows.append({
            group_col: group,
            "n": total,
            "n_categories": int(counts.shape[0]),
            f"dominant_{category_col}": dominant,
            "dominant_count": dominant_count,
            "dominant_fraction": dominant_count / total if total else np.nan,
            f"entropy_{category_col}": float(entropy(counts.values / total, base=2)) if total else np.nan,
        })
    return pd.DataFrame(rows).sort_values(["dominant_fraction", "n"], ascending=[False, False])


def empirical_pvalue(observed: float, null_values: np.ndarray, alternative: str = "greater") -> float:
    """p-value empírico con corrección +1."""
    if np.isnan(observed):
        return np.nan
    null_values = np.asarray(null_values, dtype=float)
    null_values = null_values[~np.isnan(null_values)]
    if null_values.size == 0:
        return np.nan
    if alternative == "greater":
        return (np.sum(null_values >= observed) + 1) / (null_values.size + 1)
    if alternative == "less":
        return (np.sum(null_values <= observed) + 1) / (null_values.size + 1)
    extreme = np.sum(np.abs(null_values - np.mean(null_values)) >= abs(observed - np.mean(null_values)))
    return (extreme + 1) / (null_values.size + 1)
