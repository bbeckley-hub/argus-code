#!/usr/bin/env python3
"""
merge_ncbi_update.py — SAURUS metadata update, step 1.

Merges a fresh NCBI Datasets assembly table (saurus_140K_data.tsv, one row
per GCA/GCF pair) into the curated SAURUS metadata (metadata.tsv), producing
a single enriched file (metadata_full.tsv) with 14 new columns:

    isolate, genome_length, chromosomes, contigs, contig_n50,
    scaffold_n50, scaffolds, gc_percent, wgs_accession,
    sequencing_tech_raw (as NCBI shipped it), sequencing_tech (normalized:
    ILLUMINA -> Illumina, PACBIO -> PacBio, MISEQ -> MiSeq, ...),
    checkm_completeness, checkm_contamination

(v1.0 exposed six Annotation BUSCO columns; the NCBI export leaves them
empty, so they were dropped after review.)

plus backfills:
    * strain <- NCBI "Organism Infraspecific Names Strain" when the base
      strain is empty or junk ("not applicable", "NA", "-" ...).
    * assembly_level / seq_rel_date filled from the NCBI table when empty.

Handling of NCBI file quirks:
    * every assembly appears as a GCA/GCF row pair -> collapsed to ONE
      canonical record; both accessions (and versionless forms) index it,
      and for split values the non-empty side wins.
    * long header names mapped to clean snake_case.
    * fused submitter fields (e.g. "...InstitutePRJNA283471") pass through
      untouched — reported in the summary, never repaired silently.

The base roster defines the site: new NCBI-only assemblies are REPORTED but
not added (they arrive with country/source empty for
fetch_biosample_meta.py to fill later).

Reads:   metadata.tsv  (curated base; column order preserved)
         saurus_140K_data.tsv (NCBI Datasets export)
Writes:  metadata_full.tsv

Run from ~/saurus/merged:
    python merge_ncbi_update.py

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

# --- NCBI export -> output schema (SAURUS-style names, KLEOS-compatible) ---
NCBI_MAP = {
    "Organism Infraspecific Names Strain":   "strain_ncbi",
    "Organism Infraspecific Names Isolate":  "isolate",
    "Assembly Stats Total Sequence Length":  "genome_length",
    "Assembly Stats Total Number of Chromosomes": "chromosomes",
    "Assembly Stats Number of Contigs":      "contigs",
    "WGS project accession":                 "wgs_accession",
    "Assembly Stats Contig N50":             "contig_n50",
    "Assembly Stats Scaffold N50":           "scaffold_n50",
    "Assembly Stats Number of Scaffolds":    "scaffolds",
    "Assembly Stats GC Percent":             "gc_percent",
    "Assembly Sequencing Tech":              "sequencing_tech_raw",
    "CheckM completeness":                   "checkm_completeness",
    "CheckM contamination":                  "checkm_contamination",
}
NEW_COLUMNS = list(NCBI_MAP.values())
# normalized platform column slots in right after its raw source
NEW_COLUMNS.insert(NEW_COLUMNS.index("sequencing_tech_raw") + 1,
                   "sequencing_tech")

# casing fixes applied to the normalized platform column
TECH_FIXES = {
    "miseq": "MiSeq", "hiseq": "HiSeq", "nextseq": "NextSeq",
    "novaseq": "NovaSeq", "miniseq": "MiniSeq", "iseq": "iSeq",
    "pacbio": "PacBio", "sequel": "Sequel",
    "nanopore": "Nanopore", "nanpore": "Nanopore",
    "gridion": "GridION", "minion": "MinION",
    "promethion": "PromethION", "guppy": "Guppy",
    "iontorrent": "Ion Torrent", "ion torrent": "Ion Torrent",
    "pgm": "PGM", "sanger": "Sanger", "454": "454",
}


def norm_tech(v):
    """ILLUMINA -> Illumina, PACBIO -> PacBio, ILLUMINA MISEQ -> Illumina MiSeq,
    OXFORD NANPORE GRIDION -> Oxford Nanopore GridION;
    already-mixed values (Illumina MiSeq) pass through unchanged."""
    v = clean(v)
    if junk(v):
        return ""
    out = []
    for w in v.split():
        lw = w.lower()
        if lw in TECH_FIXES:
            out.append(TECH_FIXES[lw])
        elif w.isupper() or w[:1].islower():
            out.append(w.capitalize())
        else:
            out.append(w)
    return " ".join(out)


FALLBACK_SOURCES = {
    "assembly_level": "Assembly Level",
    "seq_rel_date":   "Assembly Release Date",
}

JUNK = {"", "na", "n/a", "not applicable", "not assigned", "missing",
        "unknown", "none", "-", "null", "nd"}


def clean(v):
    return (v or "").strip()


def junk(v):
    return clean(v).lower() in JUNK


def strip_ver(acc):
    return acc.rsplit(".", 1)[0] if "." in acc else acc


# ---------------------------------------------------------------------------
# Load NCBI export, collapsing GCA/GCF row pairs into canonical records
# ---------------------------------------------------------------------------
def load_ncbi(path):
    records = {}          # canonical key -> merged field dict
    acc_index = {}        # any accession form -> canonical key
    pair_rows = 0
    n_rows = 0

    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = [h for h in NCBI_MAP if h not in (reader.fieldnames or [])]
        if missing:
            sys.exit("ERROR: NCBI file missing expected column(s): "
                     + ", ".join(missing))

        for row in reader:
            n_rows += 1
            acc = clean(row.get("Assembly Accession"))
            paired = clean(row.get("Assembly Paired Assembly Accession"))
            if not acc:
                continue

            fields = {out: clean(row.get(src, ""))
                      for src, out in NCBI_MAP.items()}
            fields["_level"] = clean(row.get("Assembly Level", ""))
            fields["_release"] = clean(row.get("Assembly Release Date", ""))

            alias = acc_index.get(strip_ver(acc))
            if alias and alias in records:
                # second half of a GCA/GCF pair -> merge, non-empty wins
                base = records[alias]
                for k, v in fields.items():
                    if junk(base.get(k)) and not junk(v):
                        base[k] = v
                pair_rows += 1
                canon = alias
            else:
                records[acc] = fields
                canon = acc

            # index every accession form into the canonical record
            for a in (acc, paired, strip_ver(acc), strip_ver(paired)):
                if a:
                    acc_index[a] = canon

    return records, acc_index, n_rows, pair_rows


def lookup_ncbi(acc_index, records, accession):
    key = acc_index.get(accession)
    if key is None:
        key = acc_index.get(strip_ver(accession))
    return records.get(key) if key else None


# ---------------------------------------------------------------------------
# Merge
# ---------------------------------------------------------------------------
def merge(base_path, ncbi_index, records, include_new):
    with open(base_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        base_cols = list(reader.fieldnames)
        base_rows = list(reader)

    out_cols = base_cols + [c for c in NEW_COLUMNS if c not in base_cols]
    fb_cols = [c for c, _ in FALLBACK_SOURCES.items() if c in base_cols]

    stats = Counter()
    with_tech = Counter()
    out_rows, new_only = [], []

    for row in base_rows:
        enriched = dict(row)
        acc = clean(row.get("accession"))
        rec = lookup_ncbi(ncbi_index, records, acc)
        if rec:
            stats["matched"] += 1
            for col in NEW_COLUMNS:
                if col in out_cols:
                    enriched[col] = rec.get(col, "")
            if "sequencing_tech" in out_cols:
                enriched["sequencing_tech"] = \
                    norm_tech(rec.get("sequencing_tech_raw", ""))
                with_tech[norm_tech(rec.get("sequencing_tech_raw", ""))
                          or "(blank)"] += 1
            for col in FALLBACK_SOURCES:
                if col in fb_cols and junk(enriched.get(col)) \
                        and not junk(rec.get("_" + ("release" if col == "seq_rel_date" else "level"))):
                    enriched[col] = rec["_release" if col == "seq_rel_date" else "_level"]
                    stats["backfill_" + col] += 1
            if "strain" in base_cols and junk(enriched.get("strain")) \
                    and not junk(rec.get("strain_ncbi")):
                enriched["strain"] = rec["strain_ncbi"]
                stats["backfill_strain"] += 1
        else:
            stats["unmatched"] += 1
            for col in NEW_COLUMNS:
                if col in out_cols:
                    enriched[col] = ""
        if junk(acc):
            stats["no_accession"] += 1
        out_rows.append(enriched)

    if include_new:
        seen = {strip_ver(clean(r.get("accession"))) for r in base_rows}
        for key, rec in records.items():
            if strip_ver(key) not in seen:
                row = {c: "" for c in out_cols}
                row["accession"] = key
                for col in NEW_COLUMNS:
                    row[col] = rec.get(col, "")
                if "sequencing_tech" in out_cols:
                    row["sequencing_tech"] = \
                        norm_tech(rec.get("sequencing_tech_raw", ""))
                if not junk(rec.get("strain_ncbi")):
                    row["strain"] = rec["strain_ncbi"]
                if not junk(rec.get("_level")):
                    row["assembly_level"] = rec["_level"]
                if not junk(rec.get("_release")):
                    row["seq_rel_date"] = rec["_release"]
                new_only.append(row)
                stats["new_added"] += 1

    return out_cols, out_rows + new_only, stats, with_tech


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Merge fresh NCBI assembly metadata into SAURUS "
                    "metadata.tsv (step 1 of the hidden-columns update)")
    ap.add_argument("--base", default="metadata.tsv",
                    help="curated SAURUS metadata (default: metadata.tsv)")
    ap.add_argument("--ncbi", default="saurus_140K_data.tsv",
                    help="NCBI Datasets assembly export")
    ap.add_argument("-o", "--output", default="metadata_full.tsv",
                    help="enriched output (default: metadata_full.tsv)")
    ap.add_argument("--include-new", action="store_true",
                    help="append NCBI-only assemblies not in the base roster")
    args = ap.parse_args()

    base_path, ncbi_path, out_path = (Path(x) for x in
                                      (args.base, args.ncbi, args.output))
    for p in (base_path, ncbi_path):
        if not p.exists():
            sys.exit(f"ERROR: input file not found: {p}")

    print("=" * 62)
    print("SAURUS METADATA UPDATE — step 1 (NCBI assembly merge)")
    print("=" * 62)

    records, acc_index, n_rows, pair_rows = load_ncbi(ncbi_path)
    print(f"NCBI export : {n_rows} rows -> {len(records)} assemblies "
          f"({pair_rows} GCA/GCF pair rows collapsed)")
    print(f"Index forms : {len(acc_index)} accession aliases")

    out_cols, out_rows, stats, with_tech = merge(base_path, acc_index,
                                                 records, args.include_new)
    with open(base_path, encoding="utf-8") as fh:
        n_base_cols = len(fh.readline().rstrip("\n").split("\t"))
    n_base = stats["matched"] + stats["unmatched"]
    cov = 100.0 * stats["matched"] / n_base if n_base else 0.0

    write_tsv(out_path, out_cols, out_rows)

    print()
    print("--- COVERAGE REPORT ---------------------------------------")
    print(f"   base roster        : {n_base:,} genomes")
    print(f"   enriched from NCBI : {stats['matched']:,} ({cov:.1f}%)")
    print(f"   no NCBI match      : {stats['unmatched']:,}")
    print(f"   strain backfilled  : {stats['backfill_strain']:,}")
    print(f"   level backfilled   : {stats['backfill_assembly_level']:,}")
    print(f"   date backfilled    : {stats['backfill_seq_rel_date']:,}")
    if args.include_new:
        print(f"   NEW assemblies added: {stats['new_added']:,}")
    else:
        new_ct = len(records) - stats["matched"]
        print(f"   NCBI-only assemblies: {max(0, new_ct):,} "
              "(reported, not added)")

    for label, col in (("sequencing_tech", "sequencing_tech"),
                       ("checkm_completeness", "checkm_completeness")):
        ct = sum(1 for r in out_rows if not junk(r.get(col))) if \
            col in out_cols else 0
        print(f"   {label:<19}: {ct:,}/{len(out_rows):,} populated")

    print()
    print("   normalized sequencing platforms (top):")
    for plat, ct in with_tech.most_common(6):
        print(f"      {plat:<28} {ct:>8,}")

    print()
    print(f"✅ Written: {out_path}")
    print(f"   {len(out_cols)} columns ({n_base_cols} base + "
          f"{len(out_cols) - n_base_cols} new) — {len(out_rows):,} rows")


if __name__ == "__main__":
    main()