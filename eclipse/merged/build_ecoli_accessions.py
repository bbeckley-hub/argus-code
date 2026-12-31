#!/usr/bin/env python3
"""
build_ecoli_accessions.py — generate ecoli_accessions.txt for the ECLIPSE downloads page.

Sources:
  • Typed TSVs (default):  union of GCA accessions across mlst / phylogroup /
                            serotype / chtyper. Matches what appears on the pages.
  • --full:                also include every accession from eclipse_metadata.tsv
                            (usually GCF), giving the full ECLIPSE collection.
  • --prefer-gca:          translate GCF → GCA via ncbi_dataset.tsv where a pair
                            exists (only useful with --full).

Writes:
  ecoli_accessions.txt     one accession per line, sorted, deduplicated.
                           Ready for:
                             datasets download genome accession \\
                               --inputfile ecoli_accessions.txt
"""

import argparse
import csv
from pathlib import Path

TYPED_FILES   = [
    "mlst_all.tsv",
    "phylogroup_all.tsv",
    "serotype_all.tsv",
    "chtyper_all.tsv",
]
METADATA_FILE = "eclipse_metadata.tsv"
NCBI_MAP_FILE = "ncbi_dataset.tsv"
OUTPUT_FILE   = "ecoli_accessions.txt"

EXTENSIONS = (".fna", ".fasta", ".fa")


def normalize(acc: str) -> str:
    s = (acc or "").strip()
    for ext in EXTENSIONS:
        if s.endswith(ext):
            return s[:-len(ext)]
    return s


def read_accessions_from(path: Path) -> set:
    out = set()
    if not path.exists():
        print(f"   ⚠️  {path.name} not found — skipping")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize(row.get("accession", ""))
            if acc:
                out.add(acc)
    return out


def load_gca_gcf_map(path: Path) -> dict:
    """Bidirectional {GCA_xxx: GCF_xxx, GCF_xxx: GCA_xxx}."""
    m = {}
    if not path.exists():
        print(f"   ⚠️  {path.name} not found — GCF→GCA translation disabled")
        return m
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            a  = (row.get("Assembly Accession") or "").strip()
            pa = (row.get("Assembly Paired Assembly Accession") or "").strip()
            if a.startswith("GCA_") and pa.startswith("GCF_"):
                m[a]  = pa
                m[pa] = a
            elif a.startswith("GCF_") and pa.startswith("GCA_"):
                m[pa] = a
                m[a]  = pa
    return m


def prefer_gca(accessions: set, mapping: dict) -> set:
    out = set()
    converted = 0
    for acc in accessions:
        if acc.startswith("GCF_") and acc in mapping:
            out.add(mapping[acc])
            converted += 1
        else:
            out.add(acc)
    if converted:
        print(f"   Translated {converted:,} GCF → GCA")
    return out


def main():
    ap = argparse.ArgumentParser(description="Build ecoli_accessions.txt for ECLIPSE downloads")
    ap.add_argument("--dir", "-d", default=".", help="Merged TSV directory")
    ap.add_argument("--full", action="store_true",
                    help="Include every metadata accession (full collection, ~431K)")
    ap.add_argument("--prefer-gca", action="store_true",
                    help="Translate GCF→GCA via ncbi_dataset.tsv (only useful with --full)")
    ap.add_argument("-o", "--output", default=OUTPUT_FILE,
                    help=f"Output filename (default: {OUTPUT_FILE})")
    args = ap.parse_args()

    merged = Path(args.dir).resolve()
    print("=" * 60)
    print("ECLIPSE ACCESSION LIST BUILDER")
    print("=" * 60)

    # 1. Typed accessions (GCA) — the base
    typed = set()
    for name in TYPED_FILES:
        got = read_accessions_from(merged / name)
        print(f"   {name:<25} {len(got):>7,} accessions")
        typed |= got
    print(f"   {'UNION (typed)':<25} {len(typed):>7,} unique")

    # 2. Full collection (--full)
    if args.full:
        meta = read_accessions_from(merged / METADATA_FILE)
        print(f"   {METADATA_FILE:<25} {len(meta):>7,} accessions")
        typed |= meta
        print(f"   {'UNION (typed+meta)':<25} {len(typed):>7,} unique")

    # 3. GCF → GCA translation (--prefer-gca)
    if args.prefer_gca:
        mapping = load_gca_gcf_map(merged / NCBI_MAP_FILE)
        print(f"   {NCBI_MAP_FILE:<25} {len(mapping):>7,} GCA↔GCF pairs")
        typed = prefer_gca(typed, mapping)

    # 4. Sort + write
    accessions = sorted(typed)
    out_path = merged / args.output
    out_path.write_text("\n".join(accessions) + "\n", encoding="utf-8")

    size_kb = out_path.stat().st_size / 1024
    print(f"\n✅ Written: {out_path}")
    print(f"   {len(accessions):,} accessions · {size_kb:.1f} KB")
    print()
    print("To download all listed genomes with NCBI datasets:")
    print(f"   datasets download genome accession \\")
    print(f"     --inputfile {out_path.name} \\")
    print(f"     --filename eclipse_genomes.zip")
    print()
    print("Next: re-run generate_downloads.py to gzip + list it on the page.")


if __name__ == "__main__":
    main()
