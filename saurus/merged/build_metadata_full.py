#!/usr/bin/env python3
"""
build_metadata_full.py — write the shared extended-metadata JSON.

Every module page lazy-loads this file when the user toggles an
extended metadata column on. Contains per-accession extended fields
that would otherwise bloat every HTML page by ~24MB.

Reads:   metadata.tsv
Writes:  data/metadata_full.json
         data/metadata_full.json.gz  (with --gzip)

Author: Brown Beckley
"""
import csv
import gzip
import json
import argparse
from pathlib import Path

FIELDS = [
    "region",
    "assembly_level",
    "bioproject",
    "biosample",
    "seq_rel_date",
    "submitter",
    "refseq_category",
]

SENTINELS = {"", "—", "NA", "N/A", "nan", "None", "Not Assigned"}


def _strip(a):
    a = (a or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if a.endswith(ext):
            return a[: -len(ext)]
    return a


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default="metadata.tsv")
    ap.add_argument("--output", default="data/metadata_full.json")
    ap.add_argument("--gzip", action="store_true",
                    help="Also write .json.gz (GitHub Pages serves gzipped)")
    args = ap.parse_args()

    inp = Path(args.input)
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)

    if not inp.exists():
        print(f"❌ Missing {inp}")
        return 1

    print(f"📖 Reading {inp}")
    payload = {}
    kept = dropped = 0

    with open(inp, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = _strip(row.get("accession", ""))
            if not acc:
                dropped += 1
                continue
            rec = {}
            for field in FIELDS:
                v = (row.get(field) or "").strip()
                if v and v not in SENTINELS:
                    rec[field] = v
            if rec:
                payload[acc] = rec
                kept += 1
            else:
                dropped += 1

    print(f"   {kept:,} accessions with extended metadata")
    print(f"   {dropped:,} dropped (empty or no extended fields)")

    out.write_text(json.dumps(payload, ensure_ascii=False, separators=(",", ":")))
    size_mb = out.stat().st_size / 1024 / 1024
    print(f"✅ {out}  ({size_mb:.1f} MB)")

    if args.gzip:
        gz_path = out.with_suffix(out.suffix + ".gz")
        with gzip.open(gz_path, "wb", compresslevel=6) as gz:
            gz.write(out.read_bytes())
        gz_mb = gz_path.stat().st_size / 1024 / 1024
        print(f"✅ {gz_path}  ({gz_mb:.1f} MB  ·  compression ratio {size_mb/gz_mb:.1f}x)")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
