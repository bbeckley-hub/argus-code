#!/usr/bin/env python3
"""
build_compare_data.py — Pre-compute aggregation JSON for compare.html.

Reads:   abyss_metadata.tsv, mlst_all.tsv, kaptive_all.tsv, amr_all.tsv
Writes:  compare_data.json   (copy/move to docs/data/compare_data.json)

Modes (each value becomes a comparable group):
  ic       — international clone (Pasteur MLST)
  st       — Pasteur sequence type
  kl       — KL locus (Kaptive 3)
  country  — country of origin
  source   — isolation source
  year     — collection year

Profile per group: n, year range, AMR carriage %, carbapenemase carriage
per family, top STs / ICs / KLs / OCLs / OXA variants / countries / sources.

Adapted from the SAURUS compare architecture (Brown Beckley).
Typing: Pasteur MLST (PubMLST), Kaptive 3 (Stanton et al., Microb Genom 2025),
gene layer Shelenkov et al. Data 2024 / AcinetoScope (Sci Rep 2026,
doi:10.1038/s41598-026-70189-y).

Usage (from ~/abyss/merged):
      python3 build_compare_data.py . ../docs/data/compare_data.json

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
METADATA_FILE = "abyss_metadata.tsv"
MLST_FILE     = "mlst_all.tsv"
KAPTIVE_FILE  = "kaptive_all.tsv"
CAPSULE_FILE  = "kaptive_all.tsv"   # legacy fallback
AMR_FILE      = "amr_all.tsv"

MIN_YEAR = 1950
MAX_YEAR = 2100

TOP_VALUES = {"ic": 30, "st": 60, "kl": 60, "country": 60, "source": 40}
TOP_SHARES = 8          # top-N entries inside each profile list

# =========================================================================

NA_SET = {"", "—", "-", "?", "na", "nd", "n/a", "none", "nan", "null",
          "not assigned", "not determined", "not collected", "not provided",
          "not applicable", "not known", "not available", "unknown", "missing"}

CARBA_FAMILIES = [
    ("OXA-23-like",    re.compile(r"oxa[-_]?23(?![0-9])", re.I)),
    ("OXA-24/40-like", re.compile(r"oxa[-_]?(24|40)(?![0-9])", re.I)),
    ("OXA-58-like",    re.compile(r"oxa[-_]?58(?![0-9])", re.I)),
    ("OXA-143-like",   re.compile(r"oxa[-_]?143(?![0-9])", re.I)),
    ("NDM",            re.compile(r"ndm[-_]?\d", re.I)),
    ("IMP",            re.compile(r"imp[-_]?\d", re.I)),
    ("VIM",            re.compile(r"vim[-_]?\d", re.I)),
    ("KPC",            re.compile(r"kpc[-_]?\d", re.I)),
]


def normalize_acc(raw):
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa", ".gz"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    m = re.match(r"^(GC[AF]_\d+\.\d+)", s)
    return m.group(1) if m else s


def _col(row, *names):
    for n in names:
        v = row.get(n)
        if v is not None and str(v).strip() != "":
            return str(v).strip()
    return ""


def _find_col(fields, *cands):
    low = {str(f).strip().lower(): f for f in (fields or [])}
    for c in cands:
        cl = c.lower()
        if cl in low:
            return low[cl]
    return None


def clean_st(raw):
    s = str(raw or "").strip()
    if not s or s.lower() in NA_SET:
        return ""
    m = re.match(r"^ST\s*(\d+)$", s, re.I)
    if m:
        return f"ST{m.group(1)}"
    if re.match(r"^\d+$", s):
        return f"ST{s}"
    return s


def clean_ic(raw):
    s = str(raw or "").strip().upper()
    if not s or s in ("—", "-", "?", "NA", "ND", "NOIC", "NONE"):
        return ""
    s = s.rstrip("?-").strip()
    m = re.match(r"^IC(\d+)$", s)
    return f"IC{m.group(1)}" if m else s


def _typed(raw):
    s = str(raw or "").strip().rstrip("-?").strip()
    if not s or s.lower() in NA_SET or s in ("KL", "OCL"):
        return ""
    return s


def load_metadata(path):
    out = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(_col(r, "accession", "Accession"))
            if not acc:
                continue
            out[acc] = {
                "country": _col(r, "country"),
                "region":  _col(r, "region"),
                "source":  _col(r, "source"),
                "host":    _col(r, "host"),
                "year":    _col(r, "year"),
            }
    return out


def load_mlst(path):
    out = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        rd = csv.DictReader(f, delimiter="\t")
        c_acc = _find_col(rd.fieldnames, "accession", "Accession")
        c_st  = _find_col(rd.fieldnames, "ST_pasteur", "Pasteur_ST", "ST")
        c_ic  = _find_col(rd.fieldnames, "IC", "ic")
        c_oxa = _find_col(rd.fieldnames, "OXA_variant", "OXA51_variant")
        for r in rd:
            acc = normalize_acc(r.get(c_acc) or "")
            if not acc:
                continue
            oxa = _col(r, c_oxa) if c_oxa else ""
            if oxa.lower() in NA_SET:
                oxa = ""
            out[acc] = {
                "st":  clean_st(r.get(c_st) or ""),
                "ic":  clean_ic(r.get(c_ic) or ""),
                "oxa": oxa,
            }
    return out


def load_kaptive(path):
    out = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        rd = csv.DictReader(f, delimiter="\t")
        c_acc = _find_col(rd.fieldnames, "accession", "Accession")
        c_kl  = _find_col(rd.fieldnames, "KL_locus", "KL_type")
        c_ocl = _find_col(rd.fieldnames, "OCL_locus", "OCL_type")
        for r in rd:
            acc = normalize_acc(r.get(c_acc) or "")
            if not acc:
                continue
            out[acc] = {
                "kl":  _typed(r.get(c_kl) or ""),
                "ocl": _typed(r.get(c_ocl) or ""),
            }
    return out


def load_carriage(path):
    """{acc: (families_set, has_any_amr)}"""
    out = {}
    n_rows = 0
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return out, n_rows
    with open(path, newline="", encoding="utf-8") as f:
        rd = csv.DictReader(f, delimiter="\t")
        c_acc = _find_col(rd.fieldnames, "accession", "Accession")
        c_g   = _find_col(rd.fieldnames, "gene", "Gene", "gene_name")
        if not c_acc or not c_g:
            print(f"⚠️  {path.name}: no accession/gene columns — skipping")
            return out, n_rows
        for r in rd:
            n_rows += 1
            acc = normalize_acc(r.get(c_acc) or "")
            g = str(r.get(c_g) or "").strip()
            if not acc or not g or g.lower() in NA_SET:
                continue
            fams = out.setdefault(acc, set())
            fams.add("__ANY__")
            for fam, rx in CARBA_FAMILIES:
                if rx.search(g):
                    fams.add(fam)
    return out, n_rows


# ---------------------------------------------------------------------------
# Master rows
# ---------------------------------------------------------------------------
def build_rows(meta, mlst, kap, carra):
    rows = []
    for acc, m in meta.items():
        t = mlst.get(acc, {})
        k = kap.get(acc, {})
        y = m.get("year", "")
        yi = int(y) if y.isdigit() and MIN_YEAR <= int(y) <= MAX_YEAR else None
        fams = carra.get(acc, set())
        carba = sorted(f for f in fams if f != "__ANY__")
        rows.append({
            "acc":     acc,
            "country": m.get("country", ""),
            "source":  m.get("source", ""),
            "year":    yi,
            "st":      t.get("st", ""),
            "ic":      t.get("ic", ""),
            "oxa":     t.get("oxa", ""),
            "kl":      k.get("kl", ""),
            "ocl":     k.get("ocl", ""),
            "carba":   carba,
            "amr_any": bool(fams),
        })
    return rows


# ---------------------------------------------------------------------------
# Profile
# ---------------------------------------------------------------------------
def shares(counter, n=TOP_SHARES):
    total = sum(counter.values())
    if not total:
        return []
    return [{"value": k, "count": v, "pct": round(v / total * 100, 1)}
            for k, v in counter.most_common(n)]


def profile(subset):
    n = len(subset)
    if n == 0:
        return {"n": 0}

    def counts(key):
        c = Counter()
        for r in subset:
            v = r[key]
            if v:
                c[v] += 1
        return c

    years = [r["year"] for r in subset if r["year"] is not None]

    # carbapenemase carriage (% of group)
    carba_count = Counter()
    carba_any = 0
    for r in subset:
        if r["carba"]:
            carba_any += 1
            for fam in r["carba"]:
                carba_count[fam] += 1
    amr_any = sum(1 for r in subset if r["amr_any"])

    carba = {fam: round(cnt / n * 100, 1)
             for fam, cnt in carba_count.most_common(TOP_SHARES)}
    carba = dict(sorted(carba.items(), key=lambda kv: -kv[1]))

    return {
        "n": n,
        "year_min": min(years) if years else None,
        "year_max": max(years) if years else None,
        "amr_any_pct": round(amr_any / n * 100, 1),
        "carba_any_pct": round(carba_any / n * 100, 1),
        "carba": carba,
        "top_st":      shares(counts("st")),
        "top_ic":      shares(counts("ic")),
        "top_kl":      shares(counts("kl")),
        "top_ocl":     shares(counts("ocl")),
        "top_oxa":     shares(counts("oxa")),
        "top_country": shares(counts("country")),
        "top_source":  shares(counts("source")),
    }


# ---------------------------------------------------------------------------
# JSON
# ---------------------------------------------------------------------------
def top_n(counter, n):
    return [k for k, _ in counter.most_common(n) if k]


def build_json(rows):
    print(f"   {len(rows):,} rows loaded for comparison")

    counters = {k: Counter(r[k] for r in rows if r[k])
                for k in ("ic", "st", "kl", "country", "source")}
    year_counter = Counter(r["year"] for r in rows if r["year"] is not None)

    modes = {
        "ic":      {"label": "International Clone",        "values": top_n(counters["ic"], TOP_VALUES["ic"])},
        "st":      {"label": "Pasteur ST",                 "values": top_n(counters["st"], TOP_VALUES["st"])},
        "kl":      {"label": "KL type (Kaptive 3)",        "values": top_n(counters["kl"], TOP_VALUES["kl"])},
        "country": {"label": "Country",                    "values": top_n(counters["country"], TOP_VALUES["country"])},
        "source":  {"label": "Isolation Source",           "values": top_n(counters["source"], TOP_VALUES["source"])},
        "year":    {"label": "Collection Year",            "values": [str(y) for y in sorted(year_counter)]},
    }

    # pre-bucket rows per mode value (single pass per mode)
    profiles = {}
    for mode, m in modes.items():
        buckets = defaultdict(list)
        key = mode if mode != "year" else "year"
        for r in rows:
            v = r[key]
            if v == "" or v is None:
                continue
            buckets[str(v)].append(r)
        profiles[mode] = {}
        for v in m["values"]:
            profiles[mode][v] = profile(buckets.get(v, []))
        nz = sum(1 for v in m["values"] if profiles[mode][v]["n"] > 0)
        print(f"   mode {mode:8s}: {len(m['values'])} values ({nz} non-empty)")

    return {"modes": modes, "profiles": profiles, "total_rows": len(rows)}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    merged = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
    out_path = Path(sys.argv[2] if len(sys.argv) > 2 else "compare_data.json").resolve()

    print("=" * 60)
    print("ABYSS COMPARE DATA BUILDER")
    print("=" * 60)

    print("📖 Loading metadata...")
    meta = load_metadata(merged / METADATA_FILE)
    print(f"   {len(meta):,} accessions")

    print("📖 Loading typing lookups...")
    mlst = load_mlst(merged / MLST_FILE)
    print(f"   MLST (ST + IC + OXA): {len(mlst):,}")
    kap_path = merged / KAPTIVE_FILE
    if not kap_path.exists():
        kap_path = merged / CAPSULE_FILE
    kap = load_kaptive(kap_path)
    print(f"   Kaptive 3 (KL + OCL): {len(kap):,}")

    print("📖 Scanning AMR gene layer for carbapenemase families...")
    carra, n_rows = load_carriage(merged / AMR_FILE)
    print(f"   {n_rows:,} AMR rows scanned · {len(carra):,} genomes with any AMR gene")

    print("🔗 Building master rows...")
    rows = build_rows(meta, mlst, kap, carra)

    print("📊 Building comparison profiles...")
    data = build_json(rows)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, separators=(",", ":"))

    size_kb = out_path.stat().st_size / 1024
    print(f"✅ Written: {out_path} ({size_kb:.0f} KB)")


if __name__ == "__main__":
    main()
