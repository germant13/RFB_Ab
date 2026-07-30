#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd
from Bio import SeqIO

from common import normalize_header_to_genome_id, ensure_dir, write_tsv


def main():
    ap = argparse.ArgumentParser(description="Filter protein/CDS multifasta to genomes selected for phylogenomic analyses.")
    ap.add_argument("--metadata", required=True, help="selected_metadata_with_paths.tsv")
    ap.add_argument("--fasta", required=True, help="Input FASTA with headers containing genome_id before first |.")
    ap.add_argument("--gene", required=True, help="Gene label, e.g. ABUW0143 or FhuE")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--genome-column", default="genome_id")
    ap.add_argument("--deduplicate", choices=["first", "longest"], default="longest")
    args = ap.parse_args()

    outdir = ensure_dir(args.outdir)
    meta = pd.read_csv(args.metadata, sep="\t", dtype=str).fillna("")
    wanted = set(meta[args.genome_column].astype(str))

    records_by_gid = {}
    all_hits = []
    for rec in SeqIO.parse(args.fasta, "fasta"):
        gid = normalize_header_to_genome_id(rec.description)
        if gid not in wanted:
            continue
        all_hits.append({"genome_id": gid, "seq_id": rec.id, "length": len(rec.seq), "description": rec.description})
        if gid not in records_by_gid:
            records_by_gid[gid] = rec
        elif args.deduplicate == "longest" and len(rec.seq) > len(records_by_gid[gid].seq):
            records_by_gid[gid] = rec

    out_records = []
    for gid in sorted(records_by_gid):
        rec = records_by_gid[gid]
        rec.id = gid
        rec.name = gid
        rec.description = gid
        out_records.append(rec)

    out_fasta = outdir / f"{args.gene}_selected.fasta"
    SeqIO.write(out_records, out_fasta, "fasta")

    write_tsv(pd.DataFrame(all_hits), outdir / f"{args.gene}_selected_sequence_hits.tsv")
    missing = sorted(wanted - set(records_by_gid))
    write_tsv(pd.DataFrame({"genome_id": missing}), outdir / f"{args.gene}_missing_selected_genomes.tsv")

    print(f"[OK] {args.gene}: wrote {len(out_records)} sequences to {out_fasta}; missing {len(missing)} selected genomes.")


if __name__ == "__main__":
    main()
