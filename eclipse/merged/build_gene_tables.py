#!/usr/bin/env python3
"""
build_gene_tables.py — Aggregate ECLIPSE raw gene TSVs into presence tables.

Reads:   amrfinder_all.tsv     (AMRFinderPlus: genes + point mutations)
         mutation_all.tsv      (AMRFinderPlus: point mutations extracted)
         vfdb_all.tsv          (ABRicate + VFDB)
         plasmidfinder_all.tsv (ABRicate + PlasmidFinder)

Writes:  amr_all.tsv,     amr_gene_freq.tsv
         vfdb_all.tsv,    vfdb_gene_freq.tsv
         plasmid_all.tsv, plasmid_gene_freq.tsv
"""

import csv
import re
import sys
import argparse
from pathlib import Path
from collections import Counter, defaultdict

# =========================================================================
# Helpers
# =========================================================================
def normalize_acc(raw):
    s = (raw or "").strip()
    for ext in (".fna", ".fasta", ".fa", ".gz"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


def to_float(raw):
    if raw is None:
        return 0.0
    s = str(raw).strip().replace("%", "").replace(",", ".")
    if not s or s in ("NA", "ND", "-", "."):
        return 0.0
    try:
        return float(s)
    except ValueError:
        return 0.0


def clean_gene_name(raw):
    """Normalize gene names: strip trailing null junk, whitespace."""
    s = (raw or "").strip()
    if not s or s in (".", "-", "NA", "ND"):
        return None
    return s


# =========================================================================
# ABRicate product parsing
# =========================================================================
# VFDB product strings look like:
#   "(espX1) Type III secretion system effector EspX1
#    [TTSS secreted effectors (VF1110) - Effector delivery system (VFC0086)]
#    [Escherichia coli O157:H7 str. EDL933]"
VFC_RE = re.compile(r"\[([^\]]+?)\s*\((VF\d+)\)\s*-\s*([^\]]+?)\s*\((VFC\d+)\)\]")
STRAIN_RE = re.compile(r"\[([^\]]+)\]\s*$")

def parse_vfdb_product(product):
    """Return (vfc_class, vf_category, vf_code, vfc_code, reference_strain, product_short)."""
    if not product:
        return ("", "", "", "", "", "")
    s = str(product)

    vf_category, vf_code, vfc_class, vfc_code = "", "", "", ""
    m = VFC_RE.search(s)
    if m:
        vf_category = m.group(1).strip()      # e.g., "TTSS secreted effectors"
        vf_code = m.group(2).strip()          # e.g., "VF1110"
        vfc_class = m.group(3).strip()        # e.g., "Effector delivery system"
        vfc_code = m.group(4).strip()         # e.g., "VFC0086"

    strain = ""
    sm = STRAIN_RE.search(s)
    if sm:
        strain = sm.group(1).strip()

    # product_short = text between "(gene) " and the first "["
    short = s
    if short.startswith("("):
        close = short.find(")")
        if close > 0:
            short = short[close+1:].strip()
    if "[" in short:
        short = short[: short.index("[")].strip()

    return (vfc_class, vf_category, vf_code, vfc_code, strain, short)


# =========================================================================
# Readers
# =========================================================================
def read_amrfinder(path):
    """Read AMRFinderPlus TSV. Returns list of raw hit dicts."""
    hits = []
    if not path.exists():
        return hits
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("Genome") or row.get("accession") or "")
            gene = clean_gene_name(row.get("Element symbol"))
            if not acc or not gene:
                continue
            hits.append({
                "accession": acc,
                "gene": gene,
                "gene_type": (row.get("Type") or "AMR").strip() or "AMR",
                "class": (row.get("Class") or "").strip(),
                "subclass": (row.get("Subclass") or "").strip(),
                "scope": (row.get("Scope") or "").strip(),
                "element_name": (row.get("Element name") or "").strip(),
                "identity": to_float(row.get("% Identity to reference")),
                "coverage": to_float(row.get("% Coverage of reference")),
            })
    return hits


def read_mutations(path):
    """Read mutation_summary.tsv. Returns hits with gene_type='POINT'."""
    hits = []
    if not path.exists():
        return hits
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("genome") or row.get("accession") or "")
            gene = clean_gene_name(row.get("gene_symbol"))
            if not acc or not gene:
                continue
            hits.append({
                "accession": acc,
                "gene": gene,
                "gene_type": "POINT",
                "class": (row.get("class") or "").strip(),
                "subclass": (row.get("subclass") or "").strip(),
                "scope": "core",  # AMRFinderPlus mutation_summary is core by default
                "element_name": (row.get("element_name") or "").strip(),
                "identity": to_float(row.get("identity")),
                "coverage": to_float(row.get("coverage")),
            })
    return hits


def read_abricate(path):
    """Read ABRicate TSV. Returns list of hits."""
    hits = []
    if not path.exists():
        return hits
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            # Prefer 'genome' (base accession, e.g. GCA_964206195.1).
            # Fall back to 'file' (needs .fna stripped), then 'accession'.
            acc = normalize_acc(
                row.get("genome") or row.get("file") or row.get("accession") or ""
            )
            gene = clean_gene_name(row.get("gene"))
            if not acc or not gene:
                continue
            hits.append({
                "accession": acc,
                "gene": gene,
                "identity": to_float(row.get("identity_percent")),
                "coverage": to_float(row.get("coverage_percent")),
                "ref_accession": (row.get("accession") or "").strip(),
                "product": (row.get("product") or "").strip(),
            })
    return hits


# =========================================================================
# Aggregation
# =========================================================================
def aggregate(hits, key_fields):
    """Collapse list of hits to dict[(acc, gene)] = merged record."""
    collapsed = {}
    for h in hits:
        key = (h["accession"], h["gene"])
        if key not in collapsed:
            # Initialize with first-seen metadata
            collapsed[key] = {
                "accession": h["accession"],
                "gene": h["gene"],
                "num_hits": 0,
                "best_identity": 0.0,
                "best_coverage": 0.0,
                "identities_all": [],
            }
            for f in key_fields:
                if f in h:
                    collapsed[key][f] = h[f]

        rec = collapsed[key]
        rec["num_hits"] += 1
        rec["best_identity"] = max(rec["best_identity"], h["identity"])
        rec["best_coverage"] = max(rec["best_coverage"], h["coverage"])
        if h["identity"]:
            rec["identities_all"].append(f"{h['identity']:.2f}")
        # Keep the longest non-empty class if we missed it
        for f in key_fields:
            if not rec.get(f) and h.get(f):
                rec[f] = h[f]

    return list(collapsed.values())


def write_all_tsv(path, records, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in records:
            out = dict(r)
            # Only the best identity; the full list is discarded for file size.
            out["identities"] = f"{r['best_identity']:.2f}" if r["best_identity"] else ""
            w.writerow(out)


def write_freq_tsv(path, records, total_genomes, extra_fields=None):
    """Compute per-gene frequency table."""
    gene_genomes = defaultdict(set)
    gene_occurrences = Counter()
    gene_meta = {}

    for r in records:
        gene = r["gene"]
        gene_genomes[gene].add(r["accession"])
        gene_occurrences[gene] += r["num_hits"]
        if gene not in gene_meta:
            gene_meta[gene] = {f: r.get(f, "") for f in (extra_fields or [])}

    rows = []
    for gene, accs in gene_genomes.items():
        n = len(accs)
        pct = round(n / total_genomes * 100, 2) if total_genomes else 0.0
        row = {
            "gene": gene,
            "num_genomes": n,
            "prevalence_pct": pct,
            "num_occurrences": gene_occurrences[gene],
        }
        for f in (extra_fields or []):
            row[f] = gene_meta[gene].get(f, "")
        rows.append(row)

    rows.sort(key=lambda x: (-x["num_genomes"], x["gene"]))

    fieldnames = ["gene"] + (extra_fields or []) + [
        "num_genomes", "prevalence_pct", "num_occurrences"
    ]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    return rows


# =========================================================================
# Per-module builders
# =========================================================================
def build_amr(in_dir, out_dir):
    print("\n▶ AMR (AMRFinderPlus)")
    amr_hits = read_amrfinder(in_dir / "amrfinder_all.tsv")
    mut_hits = read_mutations(in_dir / "mutation_all.tsv")
    print(f"   AMRFinderPlus hits: {len(amr_hits):,}")
    print(f"   Mutation hits:      {len(mut_hits):,}")

    # Dedupe: mutation_summary is a subset of what's already in the main file.
    # We key by (accession, gene) so they collapse cleanly in aggregate().
    all_hits = amr_hits + mut_hits
    print(f"   Total raw hits:     {len(all_hits):,}")

    records = aggregate(all_hits, key_fields=[
        "gene_type", "class", "subclass", "scope", "element_name"
    ])
    total_genomes = len(set(r["accession"] for r in records))
    print(f"   Unique accessions:  {total_genomes:,}")
    print(f"   Unique genes:       {len(set(r['gene'] for r in records)):,}")
    print(f"   Presence records:   {len(records):,}")

    write_all_tsv(
        out_dir / "amr_all.tsv",
        records,
        fieldnames=[
            "accession", "gene", "num_hits", "identities", "database",
            "gene_type", "class", "subclass", "scope", "element_name",
        ],
    )

    freq = write_freq_tsv(
        out_dir / "amr_gene_freq.tsv",
        records,
        total_genomes,
        extra_fields=["gene_type", "class", "subclass"],
    )
    # Add database column for SAURUS compat
    _add_database_column(out_dir / "amr_gene_freq.tsv", "AMRFinderPlus")

    print(f"   ✓ amr_all.tsv + amr_gene_freq.tsv")
    print(f"   Top 5 genes:")
    for r in freq[:5]:
        print(f"      {r['gene']:<30} {r['num_genomes']:>6,} genomes ({r['prevalence_pct']:>5.1f}%)")


def build_vfdb(in_dir, out_dir):
    print("\n▶ VFDB (ABRicate)")
    hits = read_abricate(in_dir / "vfdb_all.tsv")
    print(f"   Raw hits:           {len(hits):,}")

    # Parse the VFDB product field to extract categories
    for h in hits:
        vfc_class, vf_cat, vf_code, vfc_code, strain, short = parse_vfdb_product(h.get("product", ""))
        h["vfc_class"]    = vfc_class
        h["vf_category"]  = vf_cat
        h["vf_code"]      = vf_code
        h["vfc_code"]     = vfc_code
        h["product_short"] = short
        h["reference_strain"] = strain

    records = aggregate(hits, key_fields=[
        "vfc_class", "vf_category", "vf_code", "vfc_code",
        "product_short", "reference_strain",
    ])
    total_genomes = len(set(r["accession"] for r in records))
    print(f"   Unique accessions:  {total_genomes:,}")
    print(f"   Unique genes:       {len(set(r['gene'] for r in records)):,}")
    print(f"   Presence records:   {len(records):,}")

    write_all_tsv(
        out_dir / "vfdb_all.tsv",
        records,
        fieldnames=[
            "accession", "gene", "num_hits", "identities", "database",
            "vfc_class", "vf_category", "vf_code", "vfc_code",
            "product_short", "reference_strain",
        ],
    )

    freq = write_freq_tsv(
        out_dir / "vfdb_gene_freq.tsv",
        records,
        total_genomes,
        extra_fields=["vfc_class", "vf_category"],
    )
    _add_database_column(out_dir / "vfdb_gene_freq.tsv", "VFDB")

    print(f"   ✓ vfdb_all.tsv + vfdb_gene_freq.tsv")
    print(f"   Top 5 genes:")
    for r in freq[:5]:
        print(f"      {r['gene']:<20} {r['num_genomes']:>6,} genomes ({r['prevalence_pct']:>5.1f}%)")


def build_plasmid(in_dir, out_dir):
    print("\n▶ Plasmid (ABRicate + PlasmidFinder)")
    hits = read_abricate(in_dir / "plasmidfinder_all.tsv")
    print(f"   Raw hits:           {len(hits):,}")

    records = aggregate(hits, key_fields=["ref_accession"])
    total_genomes = len(set(r["accession"] for r in records))
    print(f"   Unique accessions:  {total_genomes:,}")
    print(f"   Unique replicons:   {len(set(r['gene'] for r in records)):,}")
    print(f"   Presence records:   {len(records):,}")

    write_all_tsv(
        out_dir / "plasmid_all.tsv",
        records,
        fieldnames=[
            "accession", "gene", "num_hits", "identities", "database",
            "ref_accession",
        ],
    )

    freq = write_freq_tsv(
        out_dir / "plasmid_gene_freq.tsv",
        records,
        total_genomes,
        extra_fields=[],
    )
    _add_database_column(out_dir / "plasmid_gene_freq.tsv", "PlasmidFinder")

    print(f"   ✓ plasmid_all.tsv + plasmid_gene_freq.tsv")
    print(f"   Top 5 replicons:")
    for r in freq[:5]:
        print(f"      {r['gene']:<30} {r['num_genomes']:>6,} genomes ({r['prevalence_pct']:>5.1f}%)")


def _add_database_column(path, db_name):
    """Rewrite freq TSV to include a 'database' column after 'gene'."""
    tmp = path.with_suffix(".tmp")
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fieldnames = reader.fieldnames[:]
        rows = list(reader)

    if "database" not in fieldnames:
        idx = fieldnames.index("gene") + 1
        fieldnames.insert(idx, "database")

    for r in rows:
        r["database"] = db_name

    with open(tmp, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    tmp.replace(path)


# =========================================================================
# Main
# =========================================================================
def main():
    ap = argparse.ArgumentParser(description="Build ECLIPSE gene presence tables")
    ap.add_argument("-i", "--input",  default=".", help="Directory with merged raw TSVs")
    ap.add_argument("-o", "--output", default=".", help="Output directory")
    ap.add_argument("--db", default="all",
                    choices=["all", "amr", "vfdb", "plasmid"])
    args = ap.parse_args()

    in_dir = Path(args.input).resolve()
    out_dir = Path(args.output).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 64)
    print("ECLIPSE GENE TABLE AGGREGATOR")
    print("=" * 64)
    print(f"Input:  {in_dir}")
    print(f"Output: {out_dir}")

    if args.db in ("all", "amr"):
        build_amr(in_dir, out_dir)
    if args.db in ("all", "vfdb"):
        build_vfdb(in_dir, out_dir)
    if args.db in ("all", "plasmid"):
        build_plasmid(in_dir, out_dir)

    print("\n" + "=" * 64)
    print("✅ Done")
    print("=" * 64)


if __name__ == "__main__":
    main()
