#!/usr/bin/env python3
"""
merge_mlst.py — ABYSS MLST merge (pre-generator).

Combines AcinetoScope sample typing + allele reference + IC summary +
BioSample metadata into a single per-accession TSV ready for the page
generator. NO capsule / K-locus columns in this file — that's a separate
module.

Output: merged/mlst_all.tsv

Author: Brown Beckley
"""

import csv
import re
from pathlib import Path
from collections import Counter

HERE      = Path(__file__).parent
ACINETO   = HERE.parent / "batches" / "AcinetoScope"
MANIFEST  = HERE.parent / "AB_59160.tsv"
METADATA  = HERE / "abyss_metadata.tsv"
SAMPLES   = ACINETO / "acinetobacter_samples.tsv"
ALLELES   = ACINETO / "abaumannii_2.txt"
SUMMARY   = ACINETO / "table_summary.txt"
OUT       = HERE / "mlst_all.tsv"

NA = "—"


# ─── helpers ─────────────────────────────────────────────────────────
def clean_header(h):
    """Strip non-ASCII (mojibake) + leading '#' from a header cell."""
    h = re.sub(r"[^\x20-\x7E]+", "", str(h or ""))
    return h.lstrip("#").strip()


def normalize_acc(raw):
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa", ".gz"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    m = re.match(r"^(GC[AF]_\d+\.\d+)", s)
    return m.group(1) if m else s


def st_norm(s):
    """'ST19' → '19'; 'ND' → ''; '19' → '19'."""
    s = str(s or "").strip().upper()
    if not s or s in ("ND", "NA", "N/A", "-"):
        return ""
    m = re.match(r"^ST(\d+)$", s)
    return m.group(1) if m else (s if s.isdigit() else "")


def st_display(s):
    """'19' → 'ST19'; '' → 'Not Assigned'."""
    n = st_norm(s)
    return f"ST{n}" if n else "Not Assigned"


def load_gca_gcf(path):
    gca2gcf, gcf2gca = {}, {}
    if not path.exists():
        return gca2gcf, gcf2gca
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            a  = (r.get("Assembly Accession") or "").strip()
            pa = (r.get("Assembly Paired Assembly Accession") or "").strip()
            if a.startswith("GCA_") and pa.startswith("GCF_"):
                gca2gcf[a] = pa
            elif a.startswith("GCF_") and pa.startswith("GCA_"):
                gcf2gca[a] = pa
    return gca2gcf, gcf2gca


def load_metadata(path):
    out = {}
    if not path.exists():
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = (r.get("accession") or "").strip()
            if not acc:
                continue
            out[acc] = {
                "country": (r.get("country") or "").strip() or NA,
                "source":  (r.get("source")  or "").strip() or NA,
                "year":    (r.get("year")    or "").strip() or NA,
                "host":    (r.get("host")    or "").strip() or NA,
            }
    return out


def load_allele_lookup(path):
    """ST → {profile, ic}."""
    lookup = {}
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = [clean_header(x) for x in next(reader)]
        st_idx = header.index("ST") if "ST" in header else 0
        cc_idx = header.index("clonal_complex") if "clonal_complex" in header else None
        gene_names = ["cpn60", "fusA", "gltA", "pyrG", "recA", "rplB", "rpoB"]
        allele_idxs = []
        for gene in gene_names:
            for i, h in enumerate(header):
                if h.endswith(gene):
                    allele_idxs.append((gene, i))
                    break
        for row in reader:
            if len(row) <= st_idx:
                continue
            st = st_norm(row[st_idx])
            if not st:
                continue
            parts = []
            for gene, i in allele_idxs:
                if i < len(row):
                    v = row[i].strip()
                    if v:
                        parts.append(f"{gene}({v})")
            ic = ""
            if cc_idx is not None and cc_idx < len(row):
                ic = row[cc_idx].strip()
            lookup[st] = {"profile": "-".join(parts), "ic": ic}
    return lookup


def load_ic_summary(path):
    """accession → {ic, oxa51}. Tolerates both AcinetoScope and Shelenkov
    summary formats."""
    out = {}
    if not path.exists():
        return out
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = [clean_header(x) for x in next(reader)]
        acc_idx = 0
        ic_idx  = next((i for i, h in enumerate(header)
                        if h.upper() == "IC" or "International" in h), None)
        oxa_idx = next((i for i, h in enumerate(header) if "OXA-51" in h), None)
        for row in reader:
            if not row or not row[acc_idx].strip():
                continue
            acc = normalize_acc(row[acc_idx])
            if not acc:
                continue
            out[acc] = {
                "ic":    row[ic_idx].strip()  if ic_idx  is not None and ic_idx  < len(row) else "",
                "oxa51": row[oxa_idx].strip() if oxa_idx is not None and oxa_idx < len(row) else "",
            }
    return out


# ─── main ────────────────────────────────────────────────────────────
def main():
    print("=" * 64)
    print("ABYSS MLST MERGE")
    print("=" * 64)

    # ── [1] Diagnostic: headers ──
    print("\n[1] Header diagnostics")
    for label, path in [("samples.tsv", SAMPLES),
                        ("abaumannii_2", ALLELES),
                        ("summary.tsv", SUMMARY)]:
        if not path.exists():
            print(f"  ❌ {label}: NOT FOUND at {path}")
            continue
        with open(path, encoding="utf-8", errors="replace") as f:
            h = f.readline().rstrip("\n").split("\t")
            print(f"  {label:14s} → {[clean_header(x) for x in h]}")

    # ── [2] Load references ──
    print("\n[2] Loading references")
    allele_lookup = load_allele_lookup(ALLELES)
    print(f"  Allele lookup (ST → profile): {len(allele_lookup):,} STs")

    ic_summary = load_ic_summary(SUMMARY)
    print(f"  IC summary (by accession):    {len(ic_summary):,}")

    gca2gcf, gcf2gca = load_gca_gcf(MANIFEST)
    print(f"  GCA↔GCF pairs:                {len(gca2gcf):,} + {len(gcf2gca):,}")

    meta = load_metadata(METADATA)
    print(f"  Metadata:                     {len(meta):,} accessions")

    # ── [3] Merge samples ──
    print("\n[3] Merging samples")
    rows = []
    pasteur_hit = oxford_hit = neither = 0
    with open(SAMPLES, encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f, delimiter="\t")
        header = [clean_header(x) for x in next(reader)]
        acc_idx = 0
        pas_idx = next((i for i, h in enumerate(header) if "Pasteur" in h), None)
        oxf_idx = next((i for i, h in enumerate(header) if "Oxford"  in h), None)
        for row in reader:
            if not row or not row[acc_idx].strip():
                continue
            acc = normalize_acc(row[acc_idx])
            pas = st_norm(row[pas_idx]) if pas_idx is not None and pas_idx < len(row) else ""
            oxf = st_norm(row[oxf_idx]) if oxf_idx is not None and oxf_idx < len(row) else ""

            profile = ""
            if pas and pas in allele_lookup:
                profile = allele_lookup[pas]["profile"]
                pasteur_hit += 1
            elif oxf and oxf in allele_lookup:
                profile = allele_lookup[oxf]["profile"]
                oxford_hit += 1
            else:
                neither += 1

            info = ic_summary.get(acc, {})
            ic = info.get("ic", "")
            if not ic and pas and pas in allele_lookup:
                ic = allele_lookup[pas]["ic"]
            if not ic and oxf and oxf in allele_lookup:
                ic = allele_lookup[oxf]["ic"]

            m = (meta.get(acc)
                 or meta.get(gca2gcf.get(acc, ""))
                 or meta.get(gcf2gca.get(acc, ""))
                 or {})

            rows.append({
                "accession":      acc,
                "Pasteur_ST":     st_display(pas),
                "Oxford_ST":      st_display(oxf),
                "IC":             ic or "NOIC",
                "OXA51_variant":  info.get("oxa51") or NA,
                "Allele_Profile": profile or NA,
                "country":        m.get("country", NA),
                "source":         m.get("source",  NA),
                "year":           m.get("year",    NA),
                "host":           m.get("host",    NA),
            })

    print(f"  Total rows:                         {len(rows):,}")
    print(f"  Allele profile from Pasteur ST:     {pasteur_hit:,}")
    print(f"  Allele profile from Oxford ST:      {oxford_hit:,}")
    print(f"  No allele match:                    {neither:,}")

    # ── [4] Write ──
    print("\n[4] Writing output")
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "accession", "Pasteur_ST", "Oxford_ST", "IC", "OXA51_variant",
                "Allele_Profile", "country", "source", "year", "host",
            ],
            delimiter="\t",
        )
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"  ✅ {OUT.name} ({OUT.stat().st_size / 1024:.0f} KB)")

    # ── [5] Sanity stats ──
    print("\n[5] Sanity stats")
    pas_counter = Counter(r["Pasteur_ST"] for r in rows)
    oxf_counter = Counter(r["Oxford_ST"] for r in rows)
    ic_counter  = Counter(r["IC"] for r in rows)
    print("  Top 10 Pasteur STs:")
    for st, n in pas_counter.most_common(10):
        print(f"    {st:14s}  {n:>6,}")
    print("  Top 10 Oxford STs:")
    for st, n in oxf_counter.most_common(10):
        print(f"    {st:14s}  {n:>6,}")
    print("  IC distribution:")
    for ic, n in ic_counter.most_common(12):
        print(f"    {ic:14s}  {n:>6,}")


if __name__ == "__main__":
    main()
