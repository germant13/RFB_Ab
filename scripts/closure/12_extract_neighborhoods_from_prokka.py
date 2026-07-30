#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.SeqRecord import SeqRecord

from common import ensure_dir, write_tsv


def safe_sample(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", s)


def parse_attrs(attr: str) -> Dict[str, str]:
    out = {}
    for part in attr.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


def read_gff_features(gff_path: Path) -> pd.DataFrame:
    rows = []
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, attrs = parts
            if ftype != "CDS":
                continue
            a = parse_attrs(attrs)
            fid = a.get("ID") or a.get("locus_tag") or a.get("protein_id")
            rows.append({
                "seqid": seqid,
                "start": int(start),
                "end": int(end),
                "strand": strand,
                "feature_id": fid,
                "locus_tag": a.get("locus_tag", fid),
                "product": a.get("product", "hypothetical protein"),
                "attributes": attrs,
            })
    df = pd.DataFrame(rows)
    if len(df):
        df = df.sort_values(["seqid", "start", "end"]).reset_index(drop=True)
        df["rank_on_contig"] = df.groupby("seqid").cumcount()
    return df


def read_fasta_lengths(fna_path: Path) -> Dict[str, int]:
    return {rec.id: len(rec.seq) for rec in SeqIO.parse(fna_path, "fasta")}


def read_contigs(fna_path: Path) -> Dict[str, object]:
    return SeqIO.to_dict(SeqIO.parse(fna_path, "fasta"))


def run_blastp(query_faa: Path, subject_faa: Path, out_tsv: Path, evalue: str):
    cmd = [
        "blastp", "-query", str(query_faa), "-subject", str(subject_faa),
        "-evalue", str(evalue),
        "-outfmt", "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore",
        "-max_target_seqs", "5", "-out", str(out_tsv)
    ]
    subprocess.run(cmd, check=True)


def best_blast_hit(blast_tsv: Path, min_identity: float, min_qcov: float):
    if not blast_tsv.exists() or blast_tsv.stat().st_size == 0:
        return None
    cols = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
    df = pd.read_csv(blast_tsv, sep="\t", names=cols)
    if df.empty:
        return None
    df["qcov"] = 100 * df["length"] / df["qlen"]
    df = df[(df["pident"] >= min_identity) & (df["qcov"] >= min_qcov)]
    if df.empty:
        return None
    df = df.sort_values(["bitscore", "qcov", "pident"], ascending=False)
    return df.iloc[0].to_dict()


def write_region_genbank(sample: str, gene: str, contig_rec, window_df: pd.DataFrame, target_id: str, out_gbk: Path):
    start0 = int(window_df["start"].min()) - 1
    end = int(window_df["end"].max())
    seq = contig_rec.seq[start0:end]
    rec = SeqRecord(seq, id=f"{sample}_{gene}_region", name=f"{sample}_{gene}", description=f"{gene} neighborhood from {sample}")
    rec.annotations["molecule_type"] = "DNA"
    features = []
    for _, r in window_df.iterrows():
        loc = FeatureLocation(int(r["start"]) - 1 - start0, int(r["end"]) - start0, strand=1 if r["strand"] == "+" else -1)
        qualifiers = {
            "locus_tag": [str(r.get("locus_tag", r["feature_id"]))],
            "product": [str(r.get("product", "hypothetical protein"))],
            "gene": [str(r["feature_id"])],
        }
        if r["feature_id"] == target_id:
            qualifiers["note"] = [f"TARGET_{gene}"]
        features.append(SeqFeature(loc, type="CDS", qualifiers=qualifiers))
    rec.features = features
    SeqIO.write(rec, out_gbk, "genbank")


def process_sample(sample, prokka_dir, genes, flank, blast_evalue, min_id, min_qcov, outdir):
    s = safe_sample(sample)
    pdir = Path(prokka_dir) / s
    faa = pdir / f"{s}.faa"
    gff = pdir / f"{s}.gff"
    fna = pdir / f"{s}.fna"
    results = []
    if not faa.exists() or not gff.exists() or not fna.exists():
        return [{"sample": sample, "status": "missing_prokka_outputs", "prokka_dir": str(pdir)}]
    features = read_gff_features(gff)
    contigs = read_contigs(fna)
    if features.empty:
        return [{"sample": sample, "status": "no_CDS_features", "prokka_dir": str(pdir)}]
    for gene, query in genes.items():
        gene_dir = ensure_dir(Path(outdir) / gene)
        blast_dir = ensure_dir(gene_dir / "blast")
        gbk_dir = ensure_dir(gene_dir / "genbanks")
        blast_out = blast_dir / f"{s}.{gene}.blastp.tsv"
        try:
            run_blastp(Path(query), faa, blast_out, blast_evalue)
            hit = best_blast_hit(blast_out, min_id, min_qcov)
        except Exception as e:
            results.append({"sample": sample, "gene": gene, "status": f"blast_error:{e}"})
            continue
        if hit is None:
            results.append({"sample": sample, "gene": gene, "status": "no_blast_hit"})
            continue
        target_id = hit["sseqid"]
        row = features[features["feature_id"].eq(target_id)]
        if row.empty:
            # Sometimes fasta header ID differs before whitespace; try startswith
            row = features[features["feature_id"].astype(str).str.startswith(str(target_id))]
        if row.empty:
            results.append({"sample": sample, "gene": gene, "status": "hit_not_in_gff", "target_id": target_id})
            continue
        tr = row.iloc[0]
        contig = tr["seqid"]
        rank = int(tr["rank_on_contig"])
        sub = features[features["seqid"].eq(contig)].copy()
        win = sub[(sub["rank_on_contig"] >= rank - flank) & (sub["rank_on_contig"] <= rank + flank)].copy()
        out_gbk = gbk_dir / f"{s}.{gene}.neighborhood.gbk"
        write_region_genbank(s, gene, contigs[contig], win, target_id, out_gbk)
        # write gene order rows
        for _, wr in win.iterrows():
            results.append({
                "sample": sample, "sample_clean": s, "gene": gene, "status": "ok",
                "target_id": target_id, "contig": contig,
                "target_rank": rank, "feature_id": wr["feature_id"],
                "relative_gene_position": int(wr["rank_on_contig"]) - rank,
                "start": int(wr["start"]), "end": int(wr["end"]), "strand": wr["strand"],
                "product": wr.get("product", "hypothetical protein"),
                "genbank": str(out_gbk),
                "blast_pident": hit.get("pident"), "blast_qcov": hit.get("qcov"), "blast_bitscore": hit.get("bitscore"),
            })
    return results


def main():
    ap = argparse.ArgumentParser(description="Extract ABUW0143/FhuE gene neighborhoods from Prokka annotations and write GenBank regions for clinker.")
    ap.add_argument("--selection", required=True, help="synteny_selection_with_paths.tsv")
    ap.add_argument("--prokka-dir", required=True)
    ap.add_argument("--ABUW0143-query", required=True)
    ap.add_argument("--FhuE-query", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--flank-genes", type=int, default=10)
    ap.add_argument("--blastp-evalue", default="1e-20")
    ap.add_argument("--min-identity", type=float, default=30.0)
    ap.add_argument("--min-qcov", type=float, default=50.0)
    args = ap.parse_args()

    outdir = ensure_dir(args.outdir)
    sel = pd.read_csv(args.selection, sep="\t", dtype=str).fillna("")
    if "genome_id" not in sel.columns:
        raise ValueError("selection file must contain genome_id")
    samples = sorted(sel["genome_id"].unique())
    genes = {"ABUW0143": args.ABUW0143_query, "FhuE": args.FhuE_query}
    all_rows = []
    for sample in samples:
        all_rows.extend(process_sample(sample, args.prokka_dir, genes, args.flank_genes, args.blastp_evalue, args.min_identity, args.min_qcov, outdir))
    df = pd.DataFrame(all_rows)
    write_tsv(df, outdir / "neighborhood_gene_order.tsv")
    # Merge sample roles for easy interpretation.
    meta_cols = [c for c in ["genome_id", "ST", "ABUW0143_allele", "FhuE_allele", "pair", "target_pair", "synteny_role"] if c in sel.columns]
    roles = sel[meta_cols].drop_duplicates()
    if "sample" in df.columns:
        merged = df.merge(roles, left_on="sample", right_on="genome_id", how="left")
        write_tsv(merged, outdir / "neighborhood_gene_order_with_metadata.tsv")
    print(f"[OK] Neighborhood extraction complete. Output: {outdir}")


if __name__ == "__main__":
    main()
