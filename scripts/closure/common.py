#!/usr/bin/env python3
from __future__ import annotations

import os
import re
import glob
import yaml
import math
import random
import warnings
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


def load_config(path: str | Path) -> dict:
    with open(path, "r") as fh:
        return yaml.safe_load(fh)


def ensure_dir(path: str | Path) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def read_tsv(path: str | Path, **kwargs) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=[], **kwargs)


def write_tsv(df: pd.DataFrame, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def is_missing_series(s: pd.Series) -> pd.Series:
    return s.isna() | s.astype(str).str.strip().isin(["", "NA", "NaN", "nan", "None", "UNASSIGNED", "-"])


def load_master(path: str | Path, columns: dict) -> pd.DataFrame:
    df = read_tsv(path)
    required = [columns["genome_id"], columns["ST"], columns["ABUW0143_allele"], columns["FhuE_allele"]]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns in master table: {missing}")
    if columns.get("combined_profile") not in df.columns:
        df[columns["combined_profile"]] = df[columns["ABUW0143_allele"]].astype(str) + "|" + df[columns["FhuE_allele"]].astype(str)
    return df


def clean_complete_cases(df: pd.DataFrame, columns: dict, include_combined: bool = True) -> pd.DataFrame:
    cols = [columns["genome_id"], columns["ST"], columns["ABUW0143_allele"], columns["FhuE_allele"]]
    if include_combined and columns.get("combined_profile") in df.columns:
        cols.append(columns["combined_profile"])
    mask = pd.Series(True, index=df.index)
    for c in cols:
        mask &= ~is_missing_series(df[c])
    return df.loc[mask].copy()


def normalize_genome_id_from_path(path: str) -> str:
    base = os.path.basename(str(path))
    for ext in [".fna.gz", ".fa.gz", ".fasta.gz", ".fna", ".fa", ".fasta", ".gbk", ".gbff"]:
        if base.endswith(ext):
            return base[:-len(ext)]
    return os.path.splitext(base)[0]


def normalize_header_to_genome_id(header: str) -> str:
    h = header.strip()
    if h.startswith(">"):
        h = h[1:]
    h = h.split()[0]
    h = h.split("|")[0]
    # remove possible suffixes from downstream scripts
    h = re.sub(r"\.(fna|fa|fasta|faa|ffn)$", "", h)
    return h


def index_genome_paths(genomes_dir: str | Path, genome_glob: str = "**/*.fna") -> Dict[str, str]:
    pattern = str(Path(genomes_dir) / genome_glob)
    paths = glob.glob(pattern, recursive=True)
    idx: Dict[str, str] = {}
    duplicates = []
    for p in paths:
        gid = normalize_genome_id_from_path(p)
        if gid in idx and idx[gid] != p:
            duplicates.append((gid, idx[gid], p))
        else:
            idx[gid] = p
    if duplicates:
        warnings.warn(f"Found {len(duplicates)} duplicated genome basenames. First occurrence retained.")
    return idx


def detect_pair_columns(df: pd.DataFrame) -> Tuple[str, str]:
    abuw_candidates = [
        "ABUW0143_allele", "abuw0143_allele", "ABUW0143", "allele_ABUW0143",
        "allele_A", "gene1_allele", "allele1", "left_allele"
    ]
    fhue_candidates = [
        "FhuE_allele", "fhue_allele", "FhuE", "allele_FhuE",
        "allele_B", "gene2_allele", "allele2", "right_allele"
    ]
    abuw = next((c for c in abuw_candidates if c in df.columns), None)
    fhue = next((c for c in fhue_candidates if c in df.columns), None)
    if abuw is None or fhue is None:
        # Try parsing a combined pair column
        pair_cols = [c for c in df.columns if "pair" in c.lower() or "profile" in c.lower()]
        for c in pair_cols:
            vals = df[c].astype(str)
            if vals.str.contains(r"\|").any():
                tmp = vals.str.split("|", n=1, expand=True)
                df["ABUW0143_allele"] = tmp[0]
                df["FhuE_allele"] = tmp[1]
                return "ABUW0143_allele", "FhuE_allele"
        raise ValueError("Could not detect ABUW0143/FhuE allele columns in pair table.")
    return abuw, fhue


def load_pairs(path: Optional[str | Path], max_pairs: Optional[int] = None) -> pd.DataFrame:
    if path is None or str(path).lower() in ["", "none", "null"] or not Path(path).exists():
        return pd.DataFrame(columns=["ABUW0143_allele", "FhuE_allele"])
    df = read_tsv(path)
    abuw, fhue = detect_pair_columns(df)
    out = df.copy()
    if abuw != "ABUW0143_allele":
        out["ABUW0143_allele"] = out[abuw]
    if fhue != "FhuE_allele":
        out["FhuE_allele"] = out[fhue]
    out["pair"] = out["ABUW0143_allele"].astype(str) + "|" + out["FhuE_allele"].astype(str)
    out = out.drop_duplicates("pair")
    if max_pairs is not None:
        # Prefer pairs with high support if support column exists
        support_cols = [c for c in ["both_count_a", "support", "pair_support", "n_pair"] if c in out.columns]
        if support_cols:
            c = support_cols[0]
            out["__support"] = pd.to_numeric(out[c], errors="coerce").fillna(0)
            out = out.sort_values("__support", ascending=False).drop(columns="__support")
        out = out.head(max_pairs)
    return out


def add_pair_column(df: pd.DataFrame, columns: dict) -> pd.DataFrame:
    df = df.copy()
    df["pair"] = df[columns["ABUW0143_allele"]].astype(str) + "|" + df[columns["FhuE_allele"]].astype(str)
    return df


def sem_ci(values: Sequence[float]) -> Tuple[float, float, float, float]:
    arr = np.array([v for v in values if pd.notna(v)], dtype=float)
    if len(arr) == 0:
        return np.nan, np.nan, np.nan, np.nan
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
    lo = float(np.quantile(arr, 0.025)) if len(arr) > 1 else mean
    hi = float(np.quantile(arr, 0.975)) if len(arr) > 1 else mean
    return mean, sd, lo, hi


def safe_float(x):
    try:
        if x in ["", None]:
            return np.nan
        return float(x)
    except Exception:
        return np.nan


def first_existing_column(df: pd.DataFrame, candidates: Sequence[str]) -> Optional[str]:
    for c in candidates:
        if c in df.columns:
            return c
    return None
