#!/usr/bin/env python3
from __future__ import annotations

import math
import re
import warnings
from pathlib import Path
from typing import Iterable, Optional, Tuple, Dict, Any, List

import numpy as np
import pandas as pd
from pandas.errors import EmptyDataError
import yaml
from scipy import stats
from statsmodels.stats.multitest import multipletests


def load_config(path: str | Path | None) -> dict:
    if path is None:
        return {}
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Config file not found: {p}")
    with open(p, "r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh) or {}
    return cfg


def cfg_get(cfg: dict, dotted: str, default=None):
    cur = cfg
    for part in dotted.split('.'):
        if not isinstance(cur, dict) or part not in cur:
            return default
        cur = cur[part]
    return cur


def ensure_dir(path: str | Path) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def read_tsv(path: str | Path, **kwargs) -> pd.DataFrame:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    try:
        return pd.read_csv(path, sep="\t", **kwargs)
    except EmptyDataError:
        # A statistically valid empty result should not abort downstream plots.
        return pd.DataFrame()


def write_tsv(df: pd.DataFrame, path: str | Path) -> None:
    path = Path(path)
    ensure_dir(path.parent)
    df.to_csv(path, sep="\t", index=False)


def results_paths(results_dir: str | Path) -> dict:
    r = Path(results_dir)
    return {
        "master": r / "02_master_table" / "master_ST_ABUW0143_FhuE.tsv",
        "pairwise": r / "05_pairwise_ABUW0143_FhuE" / "pairwise_ABUW0143_FhuE_associations.tsv",
        "global_summary": r / "04_global_association" / "global_association_summary.tsv",
        "counts_ST": r / "03_QC" / "counts_ST.tsv",
        "counts_ABUW0143": r / "03_QC" / "counts_ABUW0143_allele.tsv",
        "counts_FhuE": r / "03_QC" / "counts_FhuE_allele.tsv",
        "counts_profile": r / "03_QC" / "counts_ABUW0143_FhuE_profile.tsv",
    }


def clean_for_filename(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s))


def neglog10(x) -> float:
    try:
        if pd.isna(x):
            return np.nan
        x = float(x)
        if x <= 0:
            return 300.0
        return -math.log10(x)
    except Exception:
        return np.nan


def log2_safe(x) -> float:
    try:
        if pd.isna(x):
            return np.nan
        x = float(x)
        if x <= 0:
            return np.nan
        if math.isinf(x):
            return 20.0
        return math.log2(x)
    except Exception:
        return np.nan


def oddsratio_haldane(a, b, c, d) -> float:
    return ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))


def fisher_safe(a, b, c, d, alternative="greater") -> Tuple[float, float]:
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            orr, p = stats.fisher_exact([[a, b], [c, d]], alternative=alternative)
        return float(orr), float(p)
    except Exception:
        return np.nan, np.nan


def bh_qvalues(pvals: Iterable[float]) -> np.ndarray:
    arr = pd.Series(list(pvals), dtype="float64")
    out = np.full(len(arr), np.nan, dtype=float)
    mask = arr.notna().values
    if mask.sum() > 0:
        out[mask] = multipletests(arr[mask].values, method="fdr_bh")[1]
    return out


def read_master_complete(results_dir: str | Path) -> pd.DataFrame:
    p = results_paths(results_dir)["master"]
    df = read_tsv(p)
    needed = ["genome_id", "ST", "ABUW0143_allele", "FhuE_allele"]
    missing = [c for c in needed if c not in df.columns]
    if missing:
        raise ValueError(f"Master table is missing columns: {missing}")
    df = df.dropna(subset=["ST", "ABUW0143_allele", "FhuE_allele"]).copy()
    return df


def build_2x2_for_pair(df: pd.DataFrame, abuw: str, fhue: str) -> Tuple[int, int, int, int]:
    x = df["ABUW0143_allele"].eq(abuw)
    y = df["FhuE_allele"].eq(fhue)
    a = int((x & y).sum())
    b = int((x & ~y).sum())
    c = int((~x & y).sum())
    d = int((~x & ~y).sum())
    return a, b, c, d


def informative_2x2(a: int, b: int, c: int, d: int) -> bool:
    # Both alleles must be present in the stratum, and there must be at least one non-carrier category.
    return (a + b) > 0 and (c + d) > 0 and (a + c) > 0 and (b + d) > 0


def cmh_for_pair_by_ST(df: pd.DataFrame, abuw: str, fhue: str, min_st_size: int = 1) -> Dict[str, Any]:
    from statsmodels.stats.contingency_tables import StratifiedTable
    tables = []
    st_rows = []
    for st, sub in df.groupby("ST", sort=False):
        n = len(sub)
        if n < min_st_size:
            continue
        a, b, c, d = build_2x2_for_pair(sub, abuw, fhue)
        if informative_2x2(a, b, c, d):
            tables.append(np.array([[a, b], [c, d]], dtype=float))
            st_rows.append((st, n, a, b, c, d))
    if len(tables) == 0:
        return {
            "cmh_n_strata": 0,
            "cmh_common_oddsratio": np.nan,
            "cmh_pvalue": np.nan,
            "cmh_informative_STs": "",
        }
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            stbl = StratifiedTable(tables)
            test = stbl.test_null_odds()
            orr = float(stbl.oddsratio_pooled)
            p = float(test.pvalue)
    except Exception:
        orr, p = np.nan, np.nan
    return {
        "cmh_n_strata": len(tables),
        "cmh_common_oddsratio": orr,
        "cmh_pvalue": p,
        "cmh_informative_STs": ";".join([str(x[0]) for x in st_rows]),
    }


def expected_within_ST_for_pair(df: pd.DataFrame, abuw: str, fhue: str) -> Dict[str, Any]:
    observed = 0
    expected = 0.0
    variance = 0.0
    n_strata = 0
    n_strata_with_pair = 0
    st_rows = []
    for st, sub in df.groupby("ST", sort=False):
        n = len(sub)
        if n <= 0:
            continue
        x = sub["ABUW0143_allele"].eq(abuw)
        y = sub["FhuE_allele"].eq(fhue)
        r1 = int(x.sum())
        c1 = int(y.sum())
        a = int((x & y).sum())
        if r1 == 0 or c1 == 0:
            continue
        exp = r1 * c1 / n
        var = 0.0
        if n > 1:
            # Hypergeometric variance for cell a under fixed margins within stratum.
            r0 = n - r1
            c0 = n - c1
            var = (r1 * r0 * c1 * c0) / ((n ** 2) * (n - 1))
        observed += a
        expected += exp
        variance += var
        n_strata += 1
        if a > 0:
            n_strata_with_pair += 1
        st_rows.append((st, n, a, r1, c1, exp, var))
    residual = observed - expected
    z = residual / math.sqrt(variance) if variance > 0 else np.nan
    p_greater = 1 - stats.norm.cdf(z) if not pd.isna(z) else np.nan
    p_two = 2 * min(stats.norm.cdf(z), 1 - stats.norm.cdf(z)) if not pd.isna(z) else np.nan
    ratio = observed / expected if expected > 0 else np.nan
    return {
        "observed_both": observed,
        "expected_both_given_ST": expected,
        "residual_observed_minus_expected": residual,
        "observed_expected_ratio": ratio,
        "within_ST_variance": variance,
        "within_ST_z": z,
        "within_ST_p_greater": p_greater,
        "within_ST_p_two_sided": p_two,
        "n_ST_with_both_alleles_present": n_strata,
        "n_ST_with_pair_observed": n_strata_with_pair,
    }


def setup_matplotlib():
    import matplotlib.pyplot as plt
    try:
        import seaborn as sns
        sns.set_theme(context="paper", style="whitegrid", font_scale=0.9)
    except Exception:
        pass
    plt.rcParams["figure.dpi"] = 120
    plt.rcParams["savefig.bbox"] = "tight"
    plt.rcParams["axes.titleweight"] = "bold"


def savefig_multi(fig, out_prefix: str | Path, formats: Iterable[str] = ("png", "pdf"), dpi: int = 300):
    out_prefix = Path(out_prefix)
    ensure_dir(out_prefix.parent)
    for fmt in formats:
        fig.savefig(str(out_prefix) + f".{fmt}", dpi=dpi)


def top_categories(series: pd.Series, n: int) -> List[str]:
    return series.dropna().value_counts().head(n).index.astype(str).tolist()


def categorical_counts_with_other(df: pd.DataFrame, group_col: str, cat_col: str, top_cats: List[str]) -> pd.DataFrame:
    tmp = df[[group_col, cat_col]].dropna().copy()
    tmp[cat_col + "_collapsed"] = np.where(tmp[cat_col].isin(top_cats), tmp[cat_col], "Other")
    tab = pd.crosstab(tmp[group_col], tmp[cat_col + "_collapsed"])
    return tab
