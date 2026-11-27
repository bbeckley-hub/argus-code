#!/usr/bin/env python3
"""
build_compare_data.py — Pre-compute aggregation JSON for compare.html.

Reads:   mlst_all.tsv, spa_all.tsv, sccmec_cge_all.tsv,
         capsule_all.tsv, agr_all.tsv, metadata.tsv, cc.txt
Writes:  docs/data/compare_data.json

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import re
import sys
from pathlib import Path
from collections import Counter, defaultdict

# =========================================================================
# CONFIG
# =========================================================================
METADATA_FILE = "metadata.tsv"
MLST_FILE     = "mlst_all.tsv"
SPA_FILE      = "spa_all.tsv"
CGE_FILE      = "sccmec_cge_all.tsv"
CAPSULE_FILE  = "capsule_all.tsv"
AGR_FILE      = "agr_all.tsv"
CC_FILE       = "cc.txt"

OUTPUT_FILE   = "compare_data.json"
# =========================================================================


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------
def normalize_acc(raw):
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            return s[: -len(ext)]
    return s


def load_all_accessions(path):
    """Read ALL accessions from a TSV (no cleaner filtering).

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


def load_metadata(path):
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return {}
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            out[acc] = {
                "country": (row.get("country") or "").strip(),
                "source":  (row.get("source")  or "").strip(),
                "year":    (row.get("year")    or "").strip(),
            }
    return out


def load_lookup(path, column, cleaner):
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return {}
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            v = cleaner(row.get(column, ""))
            if v:
                out[acc] = v
    return out


def c_st(raw):
    s = str(raw or "").strip()
    if not s or s in ("ND", "Not Assigned", "-", "NA"):
        return ""
    return s if s.startswith("ST") else f"ST{s}"

def c_spa(raw):
    s = str(raw or "").strip().lower()
    return s if s and s != "not assigned" else ""

def c_sccmec(raw):
    s = str(raw or "").strip()
    if s in ("", "Not Assigned", "ND", "—", "NA"):
        return ""
    return re.sub(r"^SCCmec_type_", "", s)

def c_mrsa(raw):
    s = str(raw or "").strip().upper()
    return s if s in ("MRSA", "MSSA") else ""

def c_capsule(raw):
    s = str(raw or "").strip()
    sl = s.lower().replace("type", "").strip()
    if sl == "5": return "Type 5"
    if sl == "8": return "Type 8"
    return ""

def c_agr(raw):
    s = str(raw or "").strip().upper()
    return s if s in ("I", "II", "III", "IV") else ""


def load_st_to_cc(path):
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return {}
    votes = defaultdict(Counter)
    with open(path, encoding="utf-8") as f:
        first = f.readline()
        if not first.startswith("#"):
            f.seek(0)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            cc, st = parts[1].strip(), parts[2].strip()
            if not cc or not st or cc == "NA":
                continue
            if not st.startswith("ST"):
                st = f"ST{st}"
            votes[st][cc] += 1
    return {st: c.most_common(1)[0][0] for st, c in votes.items()}


# ---------------------------------------------------------------------------
# Build the master row list
# ---------------------------------------------------------------------------
def build_rows(meta, mlst, spa, cge_mrsa, cge_sccmec, capsule, agr, st_cc, base_accessions):
    """Join everything into a single list of dicts, one row per accession."""
    all_acc = base_accessions if base_accessions else (set(mlst) | set(spa) | set(cge_mrsa))
    rows = []
    for acc in all_acc:
        m = meta.get(acc, {})
        st = mlst.get(acc, "")
        cc = st_cc.get(st, "") if st else ""
        rows.append({
            "accession": acc,
            "country":   m.get("country", ""),
            "source":    m.get("source", ""),
            "year":      m.get("year", ""),
            "st":        st,
            "cc":        cc,
            "spa":       spa.get(acc, ""),
            "mrsa":      cge_mrsa.get(acc, ""),
            "sccmec":    cge_sccmec.get(acc, ""),
            "capsule":   capsule.get(acc, ""),
            "agr":       agr.get(acc, ""),
        })
    return rows


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------
def top_n(counter, n):
    return [k for k, _ in counter.most_common(n) if k]


def profile(rows):
    """Summarise a set of rows into a comparison profile."""
    n = len(rows)
    if n == 0:
        return {"n": 0}

    mrsa = sum(1 for r in rows if r["mrsa"] == "MRSA")
    mssa = sum(1 for r in rows if r["mrsa"] == "MSSA")
    typed = mrsa + mssa
    mrsa_pct = round(mrsa / typed * 100, 1) if typed else 0

    def counts(key, exclude_empty=True):
        c = Counter()
        for r in rows:
            v = r.get(key, "")
            if exclude_empty and not v:
                continue
            c[v] += 1
        return c

    c_cc      = counts("cc")
    c_st      = counts("st")
    c_spa     = counts("spa")
    c_sccmec  = counts("sccmec")
    c_capsule = counts("capsule")
    c_agr     = counts("agr")
    c_country = counts("country")
    c_source  = counts("source")

    years = [int(r["year"]) for r in rows if r["year"].isdigit()]
    year_min = min(years) if years else None
    year_max = max(years) if years else None

    def shares(counter, n=8):
        """Return [{value, count, pct}] for top N + Other."""
        if not counter:
            return []
        total = sum(counter.values())
        out = []
        for k, v in counter.most_common(n):
            out.append({"value": k, "count": v, "pct": round(v / total * 100, 1)})
        return out

    return {
        "n": n,
        "mrsa": mrsa,
        "mssa": mssa,
        "typed": typed,
        "mrsa_pct": mrsa_pct,
        "year_min": year_min,
        "year_max": year_max,
        "top_cc":      shares(c_cc, 8),
        "top_st":      shares(c_st, 8),
        "top_spa":     shares(c_spa, 8),
        "top_sccmec":  shares(c_sccmec, 8),
        "top_capsule": shares(c_capsule, 4),
        "top_agr":     shares(c_agr, 4),
        "top_country": shares(c_country, 8),
        "top_source":  shares(c_source, 8),
    }


# ---------------------------------------------------------------------------
# Build the JSON structure
# ---------------------------------------------------------------------------
def build_json(rows):
    print(f"   {len(rows):,} rows loaded for comparison")

    # Distinct values for each mode's dropdown
    ccs      = Counter(r["cc"] for r in rows if r["cc"])
    countries = Counter(r["country"] for r in rows if r["country"])
    sources  = Counter(r["source"] for r in rows if r["source"])
    years    = Counter(int(r["year"]) for r in rows if r["year"].isdigit())

    # Modes: each mode lists {label, values: [...]}
    modes = {
        "cc": {
            "label": "Clonal Complex",
            "values": top_n(ccs, 60),
        },
        "country": {
            "label": "Country",
            "values": top_n(countries, 60),
        },
        "source": {
            "label": "Intake Source",
            "values": top_n(sources, 40),
        },
        "year": {
            "label": "Collection Year Range",
            "values": [str(y) for y in sorted(years.keys(), reverse=True)],
        },
    }

    # Pre-compute profiles for every value in every mode
    profiles = {}
    for mode, meta in modes.items():
        profiles[mode] = {}
        for v in meta["values"]:
            if mode == "year":
                yi = int(v)
                subset = [r for r in rows if r["year"] == v]
            else:
                subset = [r for r in rows if r.get(mode) == v]
            profiles[mode][v] = profile(subset)
            if mode == "cc":
                print(f"   CC {v}: {profiles[mode][v]['n']:,} genomes")
            elif mode == "country":
                # too many to print
                pass

    return {
        "modes": modes,
        "profiles": profiles,
        "total_rows": len(rows),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    merged = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
    out_path = Path(sys.argv[2] if len(sys.argv) > 2 else "compare_data.json").resolve()

    print("=" * 60)
    print("SAURUS COMPARE DATA BUILDER")
    print("=" * 60)

    print("📖 Loading metadata...")
    meta = load_metadata(merged / METADATA_FILE)
    print(f"   {len(meta):,} accessions")

    print("📖 Loading typing lookups...")
    mlst = load_lookup(merged / MLST_FILE, "ST", c_st)
    spa  = load_lookup(merged / SPA_FILE, "spa_Type", c_spa)
    cge_mrsa = load_lookup(merged / CGE_FILE, "MRSA_Status", c_mrsa)
    cge_sccmec = load_lookup(merged / CGE_FILE, "SCCmec_Type", c_sccmec)
    capsule = load_lookup(merged / CAPSULE_FILE, "cap_type", c_capsule)
    agr  = load_lookup(merged / AGR_FILE, "agr_Type", c_agr)

    print("📖 Building ST→CC lookup...")
    st_cc = load_st_to_cc(merged / CC_FILE)
    print(f"   {len(st_cc)} STs mapped")

    print("🔗 Joining rows...")
    base_accessions = load_all_accessions(merged / MLST_FILE)
    print(f"   {len(base_accessions):,} accessions in base set (mlst_all.tsv)")
    rows = build_rows(meta, mlst, spa, cge_mrsa, cge_sccmec, capsule, agr, st_cc, base_accessions)

    print("📊 Building comparison profiles...")
    data = build_json(rows)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, separators=(",", ":"))

    size_kb = out_path.stat().st_size / 1024
    print(f"✅ Written: {out_path} ({size_kb:.0f} KB)")


if __name__ == "__main__":
    main()
