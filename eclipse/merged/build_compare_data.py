#!/usr/bin/env python3
"""
build_compare_data.py — Pre-compute aggregation JSON for compare.html (v0.1.0).

Reads:   mlst_all.tsv, phylogroup_all.tsv, serotype_all.tsv, chtyper_all.tsv,
         eclipse_metadata.tsv, ncbi_dataset.tsv
Writes:  ../docs/data/compare_data.json  (default)

Entirely new for ECLIPSE (E. coli), modelled on the SAURUS compare data
builder but with E. coli dimensions:

  Modes:  Phylogroup - Serotype - CH type - ST - Country - Source - Year
  Profile per group: N, ST-typed count, 4-scheme typing-complete count/pct,
  year range, and top-N shares for every typing layer + geography.

Determinism law: NO wall-clock time anywhere in the JSON.
"""

import csv
import json
import re
import argparse
from pathlib import Path
from collections import Counter, defaultdict

# =========================================================================
# CONFIG
# =========================================================================
METADATA_FILE = "eclipse_metadata.tsv"
NCBI_MAP_FILE = "ncbi_dataset.tsv"
MLST_FILE     = "mlst_all.tsv"
PHYLO_FILE    = "phylogroup_all.tsv"
SEROTYPE_FILE = "serotype_all.tsv"
CHTYPER_FILE  = "chtyper_all.tsv"

OUTPUT_DEFAULT = "../docs/data/compare_data.json"

MIN_YEAR     = 2000
MAX_YEAR_CAP = 2100

TOP_VALUES        = 60   # dropdown entries per mode
TOP_SOURCE_VALUES = 40
TOP_SHARES        = 8    # top-N entries per profile layer

PHYLOGROUP_VALID          = {"A", "B1", "B2", "C", "D", "E", "F", "G"}
COMMENSAL_PHYLOGROUPS     = {"A", "B1", "C"}
NON_COMMENSAL_PHYLOGROUPS = {"B2", "D", "E", "F", "G"}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def normalize_acc(raw):
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            return s[: -len(ext)]
    return s


def clean_st(raw):
    s = (raw or "").strip()
    if not s or s in ("-", "ND", "Not Assigned", "None", "nan"):
        return ""
    m = re.match(r"^ST\s*(\d+)$", s, re.I)
    if m:
        return f"ST{m.group(1)}"
    if re.match(r"^\d+$", s):
        return f"ST{s}"
    return s


def clean_allele(raw):
    s = (raw or "").strip()
    if not s or s.lower() in ("unknown", "-", "nd", "na", "n/a", "none", "nan"):
        return "Unknown"
    return s


def _allele_num(raw, prefix):
    s = (raw or "").strip()
    if not s or s == "Unknown":
        return "?"
    if s.lower().startswith(prefix.lower()):
        s = s[len(prefix):].strip()
    return s or "?"


def build_ch_type(fumc, fimh):
    if fumc == "Unknown" and fimh == "Unknown":
        return "Unknown"
    return f"CH{_allele_num(fumc, 'fumC')}-{_allele_num(fimh, 'fimH')}"


def clean_component(raw):
    s = (raw or "").strip()
    if not s or s.lower() in ("unknown", "not assigned", "-", "nd", "na", "n/a", "none", "nan"):
        return "Unknown"
    return s


def clean_year(raw):
    m = re.match(r"(\d{4})", str(raw or "").strip())
    if not m:
        return ""
    yi = int(m.group(1))
    return str(yi) if MIN_YEAR <= yi <= MAX_YEAR_CAP else ""


def classify_ecotype(phylo):
    if phylo in COMMENSAL_PHYLOGROUPS:
        return "Commensal"
    if phylo in NON_COMMENSAL_PHYLOGROUPS:
        return "Non-commensal"
    return "Unknown"


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------
def load_gca_gcf_map(path):
    m = {}
    if not path.exists():
        print(f"   ⚠️  {path.name} not found — GCA↔GCF join disabled")
        return m
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            a  = (row.get("Assembly Accession") or "").strip()
            pa = (row.get("Assembly Paired Assembly Accession") or "").strip()
            if a.startswith("GCA_") and pa.startswith("GCF_"):
                m[a] = pa
            elif a.startswith("GCF_") and pa.startswith("GCA_"):
                m[pa] = a
    print(f"   GCA↔GCF pairs loaded: {len(m):,}")
    return m


def load_metadata(path):
    if not path.exists():
        print(f"   ⚠️  {path.name} not found")
        return {}
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            out[acc] = {
                "country": (row.get("country") or "").strip(),
                "region":  (row.get("region")  or "").strip(),
                "source":  (row.get("source")  or "").strip(),
                "year":    clean_year(row.get("year", "")),
            }
    return out


def load_all_accessions(path):
    """Read ALL accessions from a TSV (no cleaning filters).

    Used as the canonical base set for compare — every genome that appears
    in mlst_all.tsv gets a row, regardless of whether its ST survived cleaning.
    """
    if not path.exists():
        return set()
    out = set()
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if acc:
                out.add(acc)
    return out


def load_lookup(path, cleaner):
    """acc -> cleaned value; rows whose cleaner yields '' are skipped."""
    if not path.exists():
        print(f"   ⚠️  {path.name} not found")
        return {}
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            v = cleaner(row)
            if v:
                out[acc] = v
    return out


def k_st(row):
    return clean_st(row.get("ST", ""))


def k_phylo(row):
    ct = (row.get("Clermont_Type") or "").strip().upper()
    return ct if ct in PHYLOGROUP_VALID else ""


def k_sero(row):
    o = clean_component(row.get("O_Type", ""))
    h = clean_component(row.get("H_Type", ""))
    sero = clean_component(row.get("Serotype", ""))
    if sero == "Unknown" and (o != "Unknown" or h != "Unknown"):
        sero = f"{o}:{h}"
    return "" if sero == "Unknown" else sero


def k_ch(row):
    ch = build_ch_type(clean_allele(row.get("FumC_Type", "")),
                       clean_allele(row.get("FimH_Type", "")))
    return "" if ch == "Unknown" else ch


# ---------------------------------------------------------------------------
# Build the master row list
# ---------------------------------------------------------------------------
def build_rows(meta, gca2gcf, mlst, phylo, sero, cht, base_accessions):
    """Join everything into one list of dicts, one row per accession."""

    def get2(d, acc):
        """GCA<->GCF fallback (typing TSVs may use GCA_, metadata GCF_)."""
        v = d.get(acc)
        if v is None:
            alt = gca2gcf.get(acc)
            if alt:
                v = d.get(alt)
        return v or ""

    rows = []
    for acc in base_accessions:
        m = meta.get(acc, {})
        st  = get2(mlst, acc)
        phy = get2(phylo, acc)
        sr  = get2(sero, acc)
        ch  = get2(cht, acc)
        rows.append({
            "accession": acc,
            "country":   m.get("country", ""),
            "region":    m.get("region", "") or "Other/Unknown",
            "source":    m.get("source", "") or "Unknown",
            "year":      m.get("year", ""),
            "st":        st,
            "phylo":     phy,
            "sero":      sr,
            "ch":        ch,
            "full":      bool(st and phy and sr and ch),
        })
    return rows


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------
def profile(rows):
    """Summarise a subset of rows into a comparison profile."""
    n = len(rows)
    if n == 0:
        return {"n": 0}

    typed_st = sum(1 for r in rows if r["st"])
    n_full   = sum(1 for r in rows if r["full"])

    def counts(key):
        c = Counter()
        for r in rows:
            v = r.get(key, "")
            if v:
                c[v] += 1
        return c

    c_st      = counts("st")
    c_phylo   = counts("phylo")
    c_sero    = counts("sero")
    c_ch      = counts("ch")
    c_country = counts("country")
    c_region  = counts("region")
    c_source  = counts("source")

    years = [int(r["year"]) for r in rows if r["year"]]
    year_min = min(years) if years else None
    year_max = max(years) if years else None

    def shares(counter, k=TOP_SHARES):
        if not counter:
            return []
        total = sum(counter.values())
        return [{"value": key, "count": v, "pct": round(v / total * 100, 1)}
                for key, v in counter.most_common(k)]

    return {
        "n": n,
        "typed_st": typed_st,
        "n_full": n_full,
        "full_pct": round(n_full / n * 100, 1) if n else 0,
        "st_pct":   round(typed_st / n * 100, 1) if n else 0,
        "year_min": year_min,
        "year_max": year_max,
        "top_st":      shares(c_st),
        "top_phylo":   shares(c_phylo),
        "top_sero":    shares(c_sero),
        "top_ch":      shares(c_ch),
        "top_country": shares(c_country),
        "top_region":  shares(c_region),
        "top_source":  shares(c_source),
    }


# ---------------------------------------------------------------------------
# Build the JSON structure
# ---------------------------------------------------------------------------
def build_json(rows):
    print(f"   {len(rows):,} rows loaded for comparison")

    def top_values(key, n):
        c = Counter(r[key] for r in rows if r[key])
        return [k for k, _ in c.most_common(n)]

    countries = Counter(r["country"] for r in rows if r["country"])
    sources   = Counter(r["source"] for r in rows if r["source"])
    years     = Counter(int(r["year"]) for r in rows if r["year"])

    modes = {
        "phylo":   {"label": "Phylogroup",      "values": top_values("phylo", TOP_VALUES)},
        "sero":    {"label": "Serotype",        "values": top_values("sero", TOP_VALUES)},
        "ch":      {"label": "CH Type",         "values": top_values("ch", TOP_VALUES)},
        "st":      {"label": "Sequence Type",   "values": top_values("st", TOP_VALUES)},
        "country": {"label": "Country",         "values": top_values("country", TOP_VALUES)},
        "source":  {"label": "Intake Source",   "values": top_values("source", TOP_SOURCE_VALUES)},
        "year":    {"label": "Collection Year", "values": [str(y) for y in sorted(years.keys(), reverse=True)]},
    }

    profiles = {}
    for mode, m in modes.items():
        profiles[mode] = {}
        buckets = defaultdict(list)
        for r in rows:
            buckets[r[mode]].append(r)
        for v in m["values"]:
            profiles[mode][v] = profile(buckets.get(v, []))

    return {
        "modes": modes,
        "profiles": profiles,
        "total_rows": len(rows),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Build the ECLIPSE compare data JSON")
    ap.add_argument("--metadata",   default=METADATA_FILE)
    ap.add_argument("--ncbi-map",   default=NCBI_MAP_FILE)
    ap.add_argument("--mlst",       default=MLST_FILE)
    ap.add_argument("--phylogroup", default=PHYLO_FILE)
    ap.add_argument("--serotype",   default=SEROTYPE_FILE)
    ap.add_argument("--chtyper",    default=CHTYPER_FILE)
    ap.add_argument("-o", "--output", default=OUTPUT_DEFAULT)
    args = ap.parse_args()

    print("=" * 60)
    print("ECLIPSE COMPARE DATA BUILDER (v0.1.0)")
    print("=" * 60)

    print("📖 Loading GCA↔GCF map...")
    gca2gcf = load_gca_gcf_map(Path(args.ncbi_map))

    print("📖 Loading metadata...")
    meta = load_metadata(Path(args.metadata))
    print(f"   {len(meta):,} metadata records")

    print("📖 Loading typing lookups...")
    mlst  = load_lookup(Path(args.mlst), k_st)
    phylo = load_lookup(Path(args.phylogroup), k_phylo)
    sero  = load_lookup(Path(args.serotype), k_sero)
    cht   = load_lookup(Path(args.chtyper), k_ch)
    print(f"   MLST {len(mlst):,} · phylogroup {len(phylo):,} · "
          f"serotype {len(sero):,} · CH {len(cht):,}")

    print("📖 Building base accession set (mlst_all.tsv)...")
    base_accessions = load_all_accessions(Path(args.mlst))
    print(f"   {len(base_accessions):,} accessions in base set")

    print("🔗 Joining rows...")
    rows = build_rows(meta, gca2gcf, mlst, phylo, sero, cht, base_accessions)

    print("📊 Building comparison profiles...")
    data = build_json(rows)

    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, separators=(",", ":"))

    size_kb = out_path.stat().st_size / 1024
    print(f"✅ Written: {out_path} ({size_kb:.0f} KB)")


if __name__ == "__main__":
    main()
