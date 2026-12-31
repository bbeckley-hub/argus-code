#!/usr/bin/env python3
"""
generate_master.py -- ECLIPSE master table page (v0.4).

One row per accession, every typing side-by-side:
  MLST · Phylogroup · Serotype · CHTyper · Metadata

v0.4 changes (house-consistency pass, MLST/serotype/CHTyper/phylogroup
v0.4 alignment):
  . Self-contained nav: the 17-link ARGUS-family NAV is embedded here --
    no more `from eclipse_nav import nav_html`.  NEW user order (Home,
    MLST, Serotype, CH Typer, Phylogroup, Master, AMR, Virulence,
    Plasmids, Statistics, Trends, Compare, Geography, Lineages,
    Downloads, CLI Manual, About), Master active.  ROOT-page variant:
    master.html lives at docs/ level, so nav links carry NO ../ prefix.
  . SAURUS/PSEUDA-style chunking: DATA no longer ships as one
    master.json.  The row store is written as
    data/master_rows_001.json ... (12,800 rows per chunk) +
    data/master_manifest.json
    ({"count":N,"chunk_size":12800,"chunks":[...]}) next to the page
    (docs/data/).  The page fetches the manifest, then chunks
    sequentially with a live progress counter, and renders exactly once
    after the last chunk lands.  Stale chunks and the legacy
    master.json are deleted on each run.
  . NCBI click-through links: accession, BioSample and BioProject cells
    link to their NCBI records (new tab).
  . BioProject + BioSample export buttons (unique, sorted lists).
  . Columns panel: Show all / Reset buttons plus 12 new optional
    assembly/QC columns from eclipse_metadata.tsv.  Column storage key
    eclipse_master_cols_v4 (column set changed; stale saved states must
    not collide).
  . Country/Source filters are type-to-search datalists (house style).
  . "How to read this page" note-block with live coverage percentages.
  . Canonical sf-* footer (violet reskin) with client-side #generated-at
    stamp.
  . Clear-all button: one click resets the search box and every filter.
  . Determinism: datetime.now() removed -- the footer date is stamped
    client-side (determinism law).
  . Responsive pass matching MLST v0.4 (1100/900/700/600 breakpoints).
  . Accent unified to the house violet #7c3aed (COLORFIX decision --
    the v0.3 amber is retired).

v0.3 behaviour retained:
  . One row per accession across mlst_all/phylogroup_all/serotype_all/
    chtyper_all; honest Coverage n/4 (Unknown:H5 does NOT count as
    fully serotyped); CH11-? / CH?-24 partial forms; Ecotype =
    Commensal (A, B1, C) / Non-commensal (B2, D, E, F, G); ST /
    Phylogroup / BioProject datalist filters; per-row lowercase search
    blob; accessibility (aria-sort, aria-live, :focus-visible,
    prefers-reduced-motion).

Reads:   mlst_all.tsv, phylogroup_all.tsv, serotype_all.tsv,
         chtyper_all.tsv, eclipse_metadata.tsv,
         ncbi_dataset.tsv (GCA<->GCF pairing, optional)
Writes:  ../docs/master.html
         ../docs/data/master_manifest.json
         ../docs/data/master_rows_NNN.json

Run from ~/eclipse/merged:
    python3 generate_master.py

Author: Brown Beckley <brownbeckley94@gmail.com>
"""


import csv
import json
import re
import sys
import argparse
from pathlib import Path
from collections import Counter

# =========================================================================
# CONFIG
# =========================================================================
MODULE_KEY      = "master"
MODULE_TITLE    = "Master Table"
MODULE_SUBTITLE = "Every typing, every metadata field &#xB7; one row per accession"
MODULE_ACCENT   = "#7c3aed"
MODULE_ACCENT_D = "#6d28d9"

METADATA_FILE   = "eclipse_metadata.tsv"
NCBI_MAP_FILE   = "ncbi_dataset.tsv"

INPUTS = {
    "mlst":       "mlst_all.tsv",
    "phylogroup": "phylogroup_all.tsv",
    "serotype":   "serotype_all.tsv",
    "chtyper":    "chtyper_all.tsv",
}

CHUNK_SIZE      = 12800     # rows per JSON chunk (SAURUS-style ~1-2 MB)

NCBI_DATASETS   = "https://www.ncbi.nlm.nih.gov/datasets/genome/"
NCBI_BIOSAMPLE  = "https://www.ncbi.nlm.nih.gov/biosample/"
NCBI_BIOPROJECT = "https://www.ncbi.nlm.nih.gov/bioproject/"

# (key, label, type, default_visible)
DISPLAY_COLUMNS = [
    ("accession",            "Accession",      "string", True),
    ("ST_display",           "ST",             "string", True),
    ("Phylogroup",           "Phylogroup",     "string", True),
    ("Ecotype",              "Ecotype",        "string", True),
    ("Serotype_disp",        "Serotype",       "string", True),
    ("CH_Type",              "CH Type",        "string", True),
    ("Coverage",             "Coverage",       "string", True),
    ("country",              "Country",        "string", True),
    ("source",               "Source",         "string", True),
    ("year",                 "Year",           "string", True),
    ("Allele_Profile",       "Allele Profile", "string", False),
    ("O_Type_disp",          "O Type",         "string", False),
    ("H_Type_disp",          "H Type",         "string", False),
    ("FumC_Type",            "fumC",           "string", False),
    ("FimH_Type",            "fimH",           "string", False),
    ("host",                 "Host",           "string", False),
    ("strain",               "Strain",         "string", False),
    ("biosample",            "BioSample",      "string", False),
    ("bioproject",           "BioProject",     "string", False),
    ("assembly_level",       "Assembly",       "string", False),
    ("total_length",         "Genome length",  "number", False),
    ("n_chromosomes",        "Chromosomes",    "number", False),
    ("n_contigs",            "Contigs",        "number", False),
    ("n_scaffolds",          "Scaffolds",      "number", False),
    ("contig_n50",           "Contig N50",     "number", False),
    ("scaffold_n50",         "Scaffold N50",   "number", False),
    ("gc_percent",           "GC %",           "number", False),
    ("sequencing_tech",      "Platform",       "string", False),
    ("checkm_completeness",  "CheckM %",       "number", False),
    ("checkm_contamination", "Contam %",       "number", False),
    ("wgs_accession",        "WGS accession",  "string", False),
]

# (key, label, widget, sort_mode)
FILTER_COLUMNS = [
    ("ST_display",  "ST",              "datalist", "st_numeric"),
    ("Phylogroup",  "Phylogroup",      "datalist", "phylo"),
    ("Ecotype",     "Ecotype",         "select",   "ecotype"),
    ("Coverage",    "Coverage",        "select",   "coverage"),
    ("Serotype_disp", "Serotype",      "datalist", "alpha"),
    ("CH_Type",     "CH Type",         "datalist", "alpha"),
    ("country",     "Country",         "datalist", "alpha"),
    ("source",      "Source",          "datalist", "alpha"),
    ("year",        "Collection Year", "select",   "year_numeric"),
    ("bioproject",  "BioProject",      "datalist", "alpha"),
]

EXACT_COLUMN      = "ST_display"
EXACT_REGEX_JS    = r"^st\d+$"   # bare ST token, e.g. st131
NA                = "\u2014"

# --- Clermont phylogroup set & canonical order -------------------------
PHYLO_VALID = {"A", "B1", "B2", "C", "D", "E", "F", "G"}
PHYLO_ORDER = {p: i for i, p in enumerate(
    ["A", "B1", "B2", "C", "D", "E", "F", "G"])}
COMMENSAL_PHYLOGROUPS     = {"A", "B1", "C"}
NON_COMMENSAL_PHYLOGROUPS = {"B2", "D", "E", "F", "G"}
ECOTYPE_ORDER = {"Commensal": 0, "Non-commensal": 1, "Unknown": 2}


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def esc(s: str) -> str:
    return (str(s).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


def sort_filter_values(values, mode: str):
    if mode == "year_numeric":
        def key(v):
            try:   return (0, int(v))
            except ValueError: return (1, str(v))
        return sorted(values, key=key)
    if mode == "st_numeric":
        def key(v):
            m = re.match(r"^ST(\d+)$", v, re.I)
            return (0, int(m.group(1))) if m else (1, v)
        return sorted(values, key=key)
    if mode == "phylo":
        return sorted(values, key=lambda v: (PHYLO_ORDER.get(v, 999), v))
    if mode == "ecotype":
        return sorted(values, key=lambda v: (ECOTYPE_ORDER.get(v, 999), v))
    if mode == "coverage":
        def key(v):
            try:   return (0, int(str(v).split("/")[0]))
            except (ValueError, IndexError): return (1, str(v))
        return sorted(values, key=key)
    if mode == "alpha":
        return sorted(values, key=lambda v: v.lower())
    return sorted(values)


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------
def load_gca_gcf_map(path: Path) -> dict:
    m = {}
    if not path.exists():
        print(f"   WARNING: {path.name} not found -- GCA<->GCF join disabled")
        return m
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            a  = (row.get("Assembly Accession") or "").strip()
            pa = (row.get("Assembly Paired Assembly Accession") or "").strip()
            if a.startswith("GCA_") and pa.startswith("GCF_"):
                m[a] = pa
            elif a.startswith("GCF_") and pa.startswith("GCA_"):
                m[pa] = a
    print(f"   GCA<->GCF pairs loaded: {len(m):,}")
    return m


def load_metadata(path: Path) -> dict:
    out = {}
    if not path.exists():
        print(f"   WARNING: {path.name} not found -- metadata columns will be empty")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            if not acc:
                continue
            out[acc] = {
                "country":    (row.get("country")    or "").strip(),
                "source":     (row.get("source")     or "").strip(),
                "year":       (row.get("year")       or "").strip(),
                "host":       (row.get("host")       or "").strip(),
                "strain":     (row.get("strain")     or "").strip(),
                "biosample":  (row.get("biosample")  or "").strip(),
                "bioproject": (row.get("bioproject") or "").strip(),
                "assembly_level":      (row.get("assembly_level")      or "").strip(),
                "total_length":        (row.get("total_length")        or "").strip(),
                "n_chromosomes":       (row.get("n_chromosomes")       or "").strip(),
                "n_contigs":           (row.get("n_contigs")           or "").strip(),
                "n_scaffolds":         (row.get("n_scaffolds")         or "").strip(),
                "contig_n50":          (row.get("contig_n50")          or "").strip(),
                "scaffold_n50":        (row.get("scaffold_n50")        or "").strip(),
                "gc_percent":          (row.get("gc_percent")          or "").strip(),
                "sequencing_tech":     (row.get("sequencing_tech")     or "").strip(),
                "checkm_completeness": (row.get("checkm_completeness") or "").strip(),
                "checkm_contamination": (row.get("checkm_contamination") or "").strip(),
                "wgs_accession":       (row.get("wgs_accession")       or "").strip(),
            }
    return out


def lookup_metadata(acc, meta, gca2gcf):
    hit = meta.get(acc)
    if hit:
        return hit
    alt = gca2gcf.get(acc)
    return meta.get(alt) or {} if alt else {}


def normalize_acc(raw: str) -> str:
    s = (raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


def clean_st(raw: str) -> str:
    s = (raw or "").strip()
    if not s or s in ("-", "ND", "Not Assigned", "None", "nan"):
        return "Not Assigned"
    m = re.match(r"^ST\s*(\d+)$", s, re.I)
    if m:
        return f"ST{m.group(1)}"
    if re.match(r"^\d+$", s):
        return f"ST{s}"
    return s


def clean_component(raw: str) -> str:
    s = (raw or "").strip()
    if not s or s.lower() in ("unknown", "not assigned", "-", "nd", "na",
                              "n/a", "none", "nan"):
        return "Unknown"
    return s


def clean_serotype(raw: str) -> str:
    s = (raw or "").strip()
    if not s or s.lower() in ("unknown", "not assigned", "-", "nd", "na",
                              "n/a", "none", "nan"):
        return "Unknown"
    return s


def clean_allele(raw: str) -> str:
    s = (raw or "").strip()
    if not s or s.lower() in ("unknown", "-", "nd", "na", "n/a", "none", "nan"):
        return "Unknown"
    return s


def classify_ecotype(phylo: str) -> str:
    if phylo in COMMENSAL_PHYLOGROUPS:
        return "Commensal"
    if phylo in NON_COMMENSAL_PHYLOGROUPS:
        return "Non-commensal"
    return "Unknown"


def _allele_num(raw: str, prefix: str) -> str:
    """Extract trailing number from 'fumC11' / 'fimH24'. Returns '?' if unknown."""
    s = (raw or "").strip()
    if not s or s == "Unknown":
        return "?"
    if s.lower().startswith(prefix.lower()):
        s = s[len(prefix):].strip()
    return s or "?"


def build_ch_type(fumc: str, fimh: str) -> str:
    """CH11-24 / CH11-? / CH?-24 / Unknown -- matches CHTyper module."""
    if fumc == "Unknown" and fimh == "Unknown":
        return "Unknown"
    return f"CH{_allele_num(fumc, 'fumC')}-{_allele_num(fimh, 'fimH')}"


def _sero_fully_typed(sero: str) -> bool:
    """True only when both O and H are known (e.g. 'O157:H7')."""
    s = (sero or "").strip()
    if not s or s == "Unknown" or s == "Unknown:Unknown":
        return False
    if ":" not in s:
        return False
    o, h = s.split(":", 1)
    return o != "Unknown" and h != "Unknown"


# ---------------------------------------------------------------------------
# Loaders (per-module maps)
# ---------------------------------------------------------------------------
def load_mlst_map(path: Path) -> dict:
    out = {}
    if not path.exists():
        print(f"   WARNING: {path.name} not found -- MLST columns empty")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            out[acc] = {
                "ST_display":     clean_st(row.get("ST", "")),
                "Allele_Profile": (row.get("Allele_Profile") or "").strip() or NA,
            }
    return out


def load_phylo_map(path: Path) -> dict:
    out = {}
    if not path.exists():
        print(f"   WARNING: {path.name} not found -- Phylogroup column empty")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            ct = (row.get("Clermont_Type") or "").strip().upper()
            out[acc] = ct if ct in PHYLO_VALID else "Not Assigned"
    return out


def load_serotype_map(path: Path) -> dict:
    out = {}
    if not path.exists():
        print(f"   WARNING: {path.name} not found -- Serotype columns empty")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            o = clean_component(row.get("O_Type", ""))
            h = clean_component(row.get("H_Type", ""))
            sero = clean_serotype(row.get("Serotype", ""))
            if sero == "Unknown" and o != "Unknown" and h != "Unknown":
                sero = f"{o}:{h}"
            elif sero == "Unknown" and (o != "Unknown" or h != "Unknown"):
                sero = f"{o}:{h}" if o != "Unknown" else f"Unknown:{h}"
            out[acc] = {"Serotype_disp": sero, "O_Type_disp": o, "H_Type_disp": h}
    return out


def load_chtyper_map(path: Path) -> dict:
    out = {}
    if not path.exists():
        print(f"   WARNING: {path.name} not found -- CHTyper columns empty")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            out[acc] = {
                "FumC_Type": clean_allele(row.get("FumC_Type", "")),
                "FimH_Type": clean_allele(row.get("FimH_Type", "")),
            }
    return out


# ---------------------------------------------------------------------------
# Merge
# ---------------------------------------------------------------------------
def merge_all(mlst, phylo, sero, cht, meta, gca2gcf) -> list:
    all_accs = sorted(set(mlst) | set(phylo) | set(sero) | set(cht))
    rows = []

    for acc in all_accs:
        r = {"accession": acc}

        # MLST
        m = mlst.get(acc, {})
        r["ST_display"]     = m.get("ST_display", "Not Assigned")
        r["Allele_Profile"] = m.get("Allele_Profile", NA)

        # Phylogroup + Ecotype
        ph = phylo.get(acc, "Not Assigned")
        r["Phylogroup"] = ph
        r["Ecotype"]    = classify_ecotype(ph)

        # Serotype
        s = sero.get(acc, {})
        r["Serotype_disp"] = s.get("Serotype_disp", "Unknown")
        r["O_Type_disp"]   = s.get("O_Type_disp", "Unknown")
        r["H_Type_disp"]   = s.get("H_Type_disp", "Unknown")

        # CHTyper
        c = cht.get(acc, {})
        r["FumC_Type"] = c.get("FumC_Type", "Unknown")
        r["FimH_Type"] = c.get("FimH_Type", "Unknown")
        r["CH_Type"]   = build_ch_type(r["FumC_Type"], r["FimH_Type"])

        # Coverage: how many of 4 typings are present
        n = 0
        if r["ST_display"] != "Not Assigned":     n += 1
        if r["Phylogroup"] != "Not Assigned":     n += 1
        if _sero_fully_typed(r["Serotype_disp"]): n += 1
        if r["CH_Type"] != "Unknown":             n += 1
        r["Coverage"] = f"{n}/4"

        # Metadata
        md = lookup_metadata(acc, meta, gca2gcf)
        r["country"]    = md.get("country")    or NA
        r["source"]     = md.get("source")     or NA
        r["year"]       = md.get("year")       or NA
        r["host"]       = md.get("host")       or NA
        r["strain"]     = md.get("strain")     or NA
        r["biosample"]  = md.get("biosample")  or NA
        r["bioproject"] = md.get("bioproject") or NA
        r["assembly_level"]       = md.get("assembly_level")       or NA
        r["total_length"]         = md.get("total_length")         or NA
        r["n_chromosomes"]        = md.get("n_chromosomes")        or NA
        r["n_contigs"]            = md.get("n_contigs")            or NA
        r["n_scaffolds"]          = md.get("n_scaffolds")          or NA
        r["contig_n50"]           = md.get("contig_n50")           or NA
        r["scaffold_n50"]         = md.get("scaffold_n50")         or NA
        r["gc_percent"]           = md.get("gc_percent")           or NA
        r["sequencing_tech"]      = md.get("sequencing_tech")      or NA
        r["checkm_completeness"]  = md.get("checkm_completeness")  or NA
        r["checkm_contamination"] = md.get("checkm_contamination") or NA
        r["wgs_accession"]        = md.get("wgs_accession")        or NA

        rows.append(r)
    return rows


# ---------------------------------------------------------------------------
# Stats
# ---------------------------------------------------------------------------
def compute_stats(rows: list) -> dict:
    total = len(rows)

    cov_counter = Counter(r["Coverage"] for r in rows)
    phy_counter = Counter(r["Phylogroup"] for r in rows
                          if r["Phylogroup"] != "Not Assigned")
    eco_counter = Counter(r["Ecotype"] for r in rows if r["Ecotype"] != "Unknown")
    st_counter  = Counter(r["ST_display"] for r in rows
                          if r["ST_display"] != "Not Assigned")

    full_typed  = cov_counter.get("4/4", 0)
    st131_count = sum(1 for r in rows if r["ST_display"] == "ST131")
    top_st      = st_counter.most_common(1)[0] if st_counter else ("--", 0)

    filter_values = {}
    for key, _label, _widget, sort_mode in FILTER_COLUMNS:
        vals  = Counter(r.get(key, "") for r in rows)
        clean = [v for v in vals if v and v not in (NA, "Unknown", "")]
        filter_values[key] = sort_filter_values(clean, sort_mode)

    n_country = sum(1 for r in rows if r.get("country") and r["country"] != NA)
    n_source  = sum(1 for r in rows if r.get("source")  and r["source"]  != NA)
    n_year    = sum(1 for r in rows if r.get("year")    and r["year"]    != NA)

    commensal    = eco_counter.get("Commensal", 0)
    noncommensal = eco_counter.get("Non-commensal", 0)

    return {
        "total":         total,
        "full_typed":    full_typed,
        "full_pct":      round(full_typed / total * 100, 1) if total else 0,
        "unique_st":     len(st_counter),
        "unique_phy":    len(phy_counter),
        "st131_count":   st131_count,
        "st131_pct":     round(st131_count / total * 100, 1) if total else 0,
        "top_st":        top_st[0],
        "top_st_count":  top_st[1],
        "commensal":     commensal,
        "commensal_pct": round(commensal / total * 100, 1) if total else 0,
        "non_commensal": noncommensal,
        "non_commensal_pct": round(noncommensal / total * 100, 1) if total else 0,
        "coverage_dist": cov_counter.most_common(),
        "country_pct":   round(n_country / total * 100, 1) if total else 0,
        "source_pct":    round(n_source  / total * 100, 1) if total else 0,
        "year_pct":      round(n_year    / total * 100, 1) if total else 0,
        "filter_values": filter_values,
    }


# =========================================================================
# CHUNKED ROW STORE (SAURUS/PSEUDA house style)
# =========================================================================
def write_data_chunks(rows: list, data_dir: Path, chunk_size: int = CHUNK_SIZE) -> None:
    """Write rows as chunked JSON + manifest so no single file explodes.

    data_dir/master_manifest.json is the MANIFEST:
        {"count": N, "chunk_size": S, "chunks": ["master_rows_001.json", ...]}
    Each chunk is a plain JSON array; the page fetches chunks sequentially
    and renders once after the last lands.  Stale chunks from previous runs
    AND the legacy monolithic master.json are deleted first.
    """
    data_dir.mkdir(parents=True, exist_ok=True)
    for stale in data_dir.glob("master_rows_*.json"):
        stale.unlink()
    legacy = data_dir / "master.json"
    if legacy.exists():
        legacy.unlink()
        print(f"   removed legacy {legacy.name} (replaced by manifest + chunks)")

    keys = [k for k, _l, _t, _v in DISPLAY_COLUMNS]
    slim = [{k: r.get(k, "") for k in keys} for r in rows]

    chunks = []
    total = len(slim)
    for i in range(0, total, chunk_size):
        name = "master_rows_{:03d}.json".format(i // chunk_size + 1)
        p = data_dir / name
        p.write_text(
            json.dumps(slim[i:i + chunk_size], ensure_ascii=False,
                       separators=(",", ":")),
            encoding="utf-8")
        chunks.append(name)
        print(f"   OK {name}  ({p.stat().st_size / 1024:.0f} KB, "
              f"{min(i + chunk_size, total) - i} rows)")
    manifest = {"count": total, "chunk_size": chunk_size, "chunks": chunks}
    mp = data_dir / "master_manifest.json"
    mp.write_text(
        json.dumps(manifest, ensure_ascii=False, separators=(",", ":")),
        encoding="utf-8")
    print(f"   OK {mp.name}  (manifest: {total:,} rows in "
          f"{len(chunks)} chunks of {chunk_size:,})")


# =========================================================================
# PAGE TEMPLATES (plain strings + __PLACEHOLDER__ swaps; no f-string braces)
# =========================================================================
CSS = """
:root {
    --gold: #d4af37;
    --navy: #0a1628;
    --accent: __ACCENT__;
    --accent-dark: __ACCENT_D__;
    --accent-light: #ede9fe;
    --bg: #f8fafc;
    --card: #ffffff;
    --text: #1e293b;
    --muted: #64748b;
    --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.5;
    -webkit-font-smoothing: antialiased;
}
:focus-visible { outline: 3px solid __ACCENT__88; outline-offset: 2px; }
@media (prefers-reduced-motion: reduce) {
    *, *::before, *::after { transition: none !important; animation: none !important; }
}

/* ---- nav (same as geography page) ---- */
.argus-nav {
    background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 100;
    border-bottom: 2px solid __ACCENT__44;
}
.argus-nav .brand {
    display: flex; align-items: center; gap: 16px;
    text-decoration: none; flex-shrink: 0;
}
.argus-nav .brand-emoji {
    font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px __ACCENT__aa); flex-shrink: 0;
}
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 2px; }
.argus-nav .brand-name {
    font-weight: 900; font-size: 3.45em; letter-spacing: 2px;
    color: var(--gold); line-height: 1;
}
.argus-nav .brand-tagline {
    font-size: 1.0em; font-weight: 400; color: #94a3b8;
    line-height: 1.15; max-width: 520px;
}
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a {
    color: #cbd5e1; text-decoration: none; padding: 7px 12px;
    border-radius: 6px; font-size: 0.84em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap;
}
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active {
    background: var(--accent); color: white; font-weight: 700;
    box-shadow: 0 3px 10px __ACCENT__66;
}

/* ---- hero ---- */
.page-header {
    background:
        radial-gradient(circle at 15% 30%, __ACCENT__1f 0%, transparent 55%),
        radial-gradient(circle at 85% 70%, #a78bfa14 0%, transparent 45%),
        linear-gradient(135deg, #0a1628 0%, #2e1065 55%, #1e1b4b 100%);
    color: white; padding: 44px 32px 36px;
    position: relative; overflow: hidden;
}
.page-header::before {
    content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 36px 36px; opacity: 0.6; pointer-events: none;
}
.page-header .inner { position: relative; z-index: 1; max-width: 1400px; }
.page-header .module-eyebrow {
    display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.78em; font-weight: 800; letter-spacing: 1.5px;
    text-transform: uppercase; color: #c4b5fd;
    padding: 5px 14px; border-radius: 20px;
    background: __ACCENT__22; border: 1px solid __ACCENT__44; margin-bottom: 12px;
}
.page-header h1 {
    font-size: 2.6em; margin-bottom: 6px; font-weight: 900;
    letter-spacing: -0.5px; line-height: 1.1;
}
.page-header .subtitle { color: #cbd5e1; font-size: 1.05em; margin-bottom: 26px; }
.stat-row {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(150px, 1fr));
    gap: 12px; max-width: 1400px;
}
.stat-card {
    background: rgba(255,255,255,0.055);
    border: 1px solid rgba(255,255,255,0.1);
    border-radius: 10px; padding: 14px 16px; backdrop-filter: blur(8px);
    transition: all 0.2s;
}
.stat-card:hover {
    background: rgba(255,255,255,0.09);
    border-color: __ACCENT__66; transform: translateY(-2px);
}
.stat-card.primary { background: __ACCENT__18; border-color: __ACCENT__55; }
.stat-card .value {
    font-size: 1.65em; font-weight: 900; color: #c4b5fd;
    line-height: 1.1; letter-spacing: -0.5px;
}
.stat-card.primary .value { color: #f5f3ff; }
.stat-card.st131 { background: #dc262618; border-color: #dc262655; }
.stat-card.st131 .value { color: #fca5a5; }
.stat-card.commensal { background: #0ea5e918; border-color: #0ea5e955; }
.stat-card.commensal .value { color: #7dd3fc; }
.stat-card .label {
    font-size: 0.74em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.6px;
    margin-top: 4px; font-weight: 600;
}

main { max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }

/* ---- controls ---- */
.controls {
    background: var(--card); border-radius: 12px;
    padding: 14px 18px; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border); margin-bottom: 18px;
    display: flex; flex-wrap: wrap; gap: 10px; align-items: center;
}
.search-wrapper { position: relative; flex: 1; min-width: 260px; }
.search-wrapper input {
    width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none;
    transition: border 0.15s, box-shadow 0.15s;
}
.search-wrapper input:focus {
    border-color: var(--accent);
    box-shadow: 0 0 0 3px __ACCENT__22;
}
.search-wrapper::before {
    content: '\\1F50D'; position: absolute; left: 14px; top: 50%;
    transform: translateY(-50%); font-size: 14px; opacity: 0.6;
}
.search-hint {
    font-size: 0.72em; color: var(--muted);
    margin-top: 4px; padding-left: 4px;
}
.search-hint code {
    background: #f1f5f9; padding: 1px 5px;
    border-radius: 3px; font-size: 0.95em;
}

.filter-label {
    display: flex; flex-direction: column; gap: 4px;
    font-size: 0.72em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.4px;
}
.filter-select {
    padding: 9px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.9em; font-family: inherit;
    color: var(--text); min-width: 130px; cursor: pointer; outline: none;
    transition: border 0.15s;
}
.filter-select:focus { border-color: var(--accent); }
.filter-datalist::placeholder { color: #94a3b8; font-style: italic; }

.clear-btn {
    padding: 9px 14px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-family: inherit; font-size: 0.85em; font-weight: 700;
    color: var(--muted); cursor: pointer; transition: all 0.15s;
}
.clear-btn:hover { border-color: var(--accent); color: var(--accent); }

/* ---- column toggle ---- */
.col-toggle-wrap { position: relative; }
.col-toggle-btn {
    padding: 9px 14px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-family: inherit; font-size: 0.88em; font-weight: 700;
    color: var(--muted); cursor: pointer; transition: all 0.15s;
}
.col-toggle-btn:hover { border-color: var(--accent); color: var(--accent); }
.col-panel {
    position: absolute; right: 0; top: calc(100% + 6px);
    background: white; border: 1px solid var(--border); border-radius: 10px;
    box-shadow: 0 10px 30px rgba(0,0,0,0.12);
    padding: 10px 14px; min-width: 220px; max-width: 92vw;
    max-height: 340px; overflow-y: auto;
    z-index: 50; display: none;
}
.col-panel.open { display: block; }
.col-panel label {
    display: flex; align-items: center; gap: 8px;
    padding: 6px 4px; font-size: 0.88em; cursor: pointer; border-radius: 4px;
}
.col-panel label:hover { background: #f8fafc; }
.col-panel-actions {
    display: flex; gap: 8px; margin-bottom: 8px;
    padding-bottom: 8px; border-bottom: 1px solid var(--border);
}
.col-panel-actions button {
    flex: 1; padding: 6px 10px; border: 1px solid var(--border);
    border-radius: 6px; background: white; font-family: inherit;
    font-size: 0.8em; font-weight: 700; color: var(--muted);
    cursor: pointer; transition: all 0.15s; white-space: nowrap;
}
.col-panel-actions button:hover {
    border-color: var(--accent); color: var(--accent);
    background: var(--accent-light);
}

/* ---- export ---- */
.export-bar {
    display: flex; gap: 6px; align-items: center;
    flex-wrap: wrap; margin-left: auto;
}
.scope-select {
    padding: 8px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.85em; font-family: inherit;
    cursor: pointer; font-weight: 600; color: var(--muted);
}
.export-btn {
    padding: 9px 14px; border: none; border-radius: 8px;
    font-size: 0.85em; font-weight: 700; cursor: pointer;
    transition: all 0.15s; color: white;
    background: var(--accent); font-family: inherit;
}
.export-btn:hover { transform: translateY(-1px); box-shadow: 0 4px 12px __ACCENT__66; }
.export-btn.secondary { background: #64748b; }
.sel-counter {
    padding: 6px 12px; background: var(--accent-light); color: var(--accent-dark);
    border-radius: 20px; font-size: 0.78em; font-weight: 800; white-space: nowrap;
}

/* ---- table ---- */
.table-wrap {
    background: var(--card); border-radius: 12px;
    border: 1px solid var(--border); overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
}
.table-scroll { max-height: 72vh; overflow: auto; -webkit-overflow-scrolling: touch; }
table { width: 100%; border-collapse: collapse; font-size: 0.88em; }
thead th {
    background: #f1f5f9; padding: 0; text-align: left;
    font-weight: 800; color: #334155; font-size: 0.78em;
    text-transform: uppercase; letter-spacing: 0.5px;
    position: sticky; top: 0; z-index: 5;
    user-select: none; border-bottom: 2px solid var(--border);
    white-space: nowrap;
}
thead th:hover { background: #e2e8f0; }
.th-sort-btn {
    all: unset; padding: 11px 13px; cursor: pointer;
    font: inherit; text-transform: inherit; letter-spacing: inherit;
    color: inherit; width: 100%; display: block; text-align: left;
}
.th-sort-btn::after { content: ' \\21C5'; opacity: 0.35; font-size: 0.85em; }
thead th[aria-sort="ascending"]  .th-sort-btn::after { content: ' \\25B2'; opacity: 1; color: var(--accent); }
thead th[aria-sort="descending"] .th-sort-btn::after { content: ' \\25BC'; opacity: 1; color: var(--accent); }
thead th.checkbox-col, tbody td.checkbox-col {
    width: 38px; text-align: center; padding: 8px;
}
tbody td {
    padding: 10px 13px; border-bottom: 1px solid #f1f5f9; vertical-align: middle;
}
tbody tr:hover td { background: #fafafa; }
tbody tr.selected td { background: var(--accent-light) !important; }

/* ---- cells ---- */
.acc-link {
    color: var(--navy); text-decoration: none;
    border-bottom: 1px dotted #94a3b8; font-weight: 700;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.88em;
}
.acc-link:hover { color: var(--accent); border-bottom-color: var(--accent); }
.ext-link {
    color: var(--accent-dark); text-decoration: none;
    border-bottom: 1px dotted #a78bfa;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em;
}
.ext-link:hover { color: var(--accent); border-bottom-color: var(--accent); }
.st-pill {
    display: inline-block; padding: 3px 12px; border-radius: 12px;
    font-weight: 900; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
    letter-spacing: 0.3px;
    background: __ACCENT__22; color: __ACCENT__;
}
.st-NA { color: #94a3b8; font-style: italic; font-weight: 600; font-size: 0.9em; }
.phylo-pill {
    display: inline-block; padding: 3px 12px; border-radius: 12px;
    font-weight: 900; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
    letter-spacing: 0.3px;
}
.phylo-A, .phylo-B1 { background: #dbeafe; color: #1e40af; }
.phylo-B2, .phylo-D { background: #fee2e2; color: #991b1b; }
.phylo-C, .phylo-E, .phylo-F, .phylo-G { background: #fef3c7; color: #92400e; }
.phylo-NA { color: #94a3b8; font-style: italic; font-weight: 600; font-size: 0.9em; }
.eco-pill {
    display: inline-block; padding: 3px 12px; border-radius: 12px;
    font-weight: 800; font-size: 0.8em; letter-spacing: 0.2px;
}
.eco-commensal    { background: #e0f2fe; color: #0369a1; }
.eco-noncommensal { background: #ffedd5; color: #9a3412; }
.eco-unknown      { background: #f1f5f9; color: #94a3b8; font-style: italic; font-weight: 600; }
.sero-pill {
    display: inline-block; padding: 3px 12px; border-radius: 12px;
    font-weight: 900; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
    letter-spacing: 0.3px;
    background: __ACCENT__22; color: __ACCENT__;
}
.sero-NA { color: #94a3b8; font-style: italic; font-weight: 600; font-size: 0.9em; }
.ch-pill {
    display: inline-block; padding: 3px 12px; border-radius: 12px;
    font-weight: 900; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
    letter-spacing: 0.3px;
    background: #f3e8ff; color: #6b21a8;
}
.ch-partial { background: #fef3c7; color: #92400e; }
.cov-pill {
    display: inline-block; padding: 3px 12px; border-radius: 12px;
    font-weight: 900; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
}
.cov-4 { background: #d1fae5; color: #065f46; }
.cov-3 { background: #fef3c7; color: #92400e; }
.cov-2 { background: #fed7aa; color: #9a3412; }
.cov-1, .cov-0 { background: #fee2e2; color: #991b1b; }
.allele-pill {
    display: inline-block; padding: 2px 10px; border-radius: 10px;
    font-weight: 700; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
    background: #f3e8ff; color: #6b21a8;
}
.mono-field { font-family: 'SF Mono', Monaco, monospace; font-size: 0.82em; color: #475569; }
.comp-NA { color: #cbd5e1; font-style: italic; }

.conf-low  { color: #b91c1c; font-weight: 700; }
.muted-dash { color: #cbd5e1; }
.num-cell { font-variant-numeric: tabular-nums; }

/* ---- pagination ---- */
.pagination {
    display: flex; gap: 12px; align-items: center; justify-content: center;
    padding: 14px 18px; background: #f8fafc;
    border-top: 1px solid var(--border); font-size: 0.88em; flex-wrap: wrap;
}
.pagination button {
    padding: 7px 14px; border: 1px solid var(--border); background: white;
    border-radius: 6px; cursor: pointer; font-weight: 600;
    color: var(--text); font-family: inherit;
}
.pagination button:hover:not(:disabled) {
    background: var(--accent); color: white; border-color: var(--accent);
}
.pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.pagination .page-info { color: var(--muted); font-weight: 600; }
.page-size-label {
    display: flex; align-items: center; gap: 6px;
    font-size: 0.85em; color: var(--muted); font-weight: 700;
    margin-left: auto; white-space: nowrap;
}
.page-size-label select {
    padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px;
    background: white; font-family: inherit; font-size: 1em;
    cursor: pointer; font-weight: 700; color: var(--text);
}

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted); }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }
.load-progress { color: var(--accent-dark); font-weight: 700; }

/* ---- note block (How to read this page) ---- */
.note-block { background: var(--card); border: 1px solid var(--border);
    border-left: 5px solid var(--gold); border-radius: 12px;
    padding: 18px 22px; margin: 36px 0 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.note-block h3 { font-size: 1.0em; color: var(--navy);
    font-weight: 800; margin-bottom: 8px; }
.note-block p { font-size: 0.92em; color: #475569; }
.note-block code { background: #f1f5f9; padding: 1px 6px; border-radius: 4px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; }

/* ---- canonical sf-* footer (violet; gold ONLY via var(--gold)) ---- */
.argus-footer { background: var(--navy); color: #94a3b8;
    margin-top: 40px; padding: 0; text-align: left; font-size: 0.88em;
    line-height: 1.6; border-top: 2px solid __ACCENT__33; }
.sf-wrap { max-width: 1180px; margin: 0 auto; padding: 0 32px; }
.sf-grid { display: grid; grid-template-columns: 1.35fr 1fr 1.1fr 1fr;
    gap: 32px; padding: 46px 0 38px; }
.sf-logo { font-size: 1.55em; font-weight: 900; color: var(--accent);
    letter-spacing: 1.5px; margin-bottom: 10px; }
.sf-fullname { color: #cbd5e1; font-weight: 600; line-height: 1.5;
    margin-bottom: 12px; }
.sf-mission { color: #94a3b8; margin-bottom: 12px; }
.sf-affil { color: #64748b; font-size: 0.92em; margin-bottom: 14px; }
.sf-star { display: inline-block; background: rgba(124,58,237,0.18);
    border: 1px solid rgba(196,181,252,0.35); color: #c4b5fd;
    padding: 7px 14px; border-radius: 8px; text-decoration: none;
    font-weight: 700; font-size: 0.9em; transition: background 0.15s; }
.sf-star:hover { background: rgba(124,58,237,0.35); }
.sf-argus { margin-top: 12px; color: var(--gold); font-weight: 700;
    font-size: 0.92em; }
.sf-head { color: #c4b5fd; font-weight: 800; font-size: 0.78em;
    text-transform: uppercase; letter-spacing: 1.2px; margin-bottom: 13px;
    padding-bottom: 8px; border-bottom: 1px solid rgba(196,181,252,0.2); }
.sf-col ul { list-style: none; margin: 0; padding: 0; }
.sf-col li { margin-bottom: 9px; }
.sf-col a { color: #cbd5e1; text-decoration: none; font-weight: 500;
    border-bottom: 1px dotted rgba(203,213,225,0.3); transition: color 0.15s; }
.sf-col a:hover { color: #c4b5fd; border-bottom-color: #c4b5fd; }
.sf-note { color: #64748b; font-size: 0.88em; margin-top: 10px; }
.sf-band { background: rgba(255,255,255,0.03);
    border-top: 1px solid rgba(196,181,252,0.12); padding: 15px 0; }
.sf-band strong { color: #c4b5fd; font-weight: 800; }
.sf-band a { color: #c4b5fd; text-decoration: none; font-weight: 600; }
.sf-band a:hover { text-decoration: underline; }
.sf-bottom { border-top: 1px solid rgba(196,181,252,0.15); margin-top: 2px;
    padding: 18px 0 26px; display: flex; justify-content: space-between;
    flex-wrap: wrap; gap: 8px 20px; align-items: baseline; }
.sf-legal { color: #64748b; font-size: 0.9em; }
.sf-legal a { color: #94a3b8; text-decoration: none; }
.sf-legal a:hover { color: #c4b5fd; }

.sr-only {
    position: absolute; width: 1px; height: 1px;
    padding: 0; margin: -1px; overflow: hidden;
    clip: rect(0,0,0,0); white-space: nowrap; border: 0;
}

/* ---- responsive ---- */
@media (max-width: 1100px) {
    .argus-nav .brand-emoji { font-size: 3.4em; }
    .argus-nav .brand-name { font-size: 2.2em; }
}
@media (max-width: 900px) {
    .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .argus-nav .brand-tagline { max-width: 100%; }
    .argus-nav .brand-emoji { font-size: 2.4em; }
    .argus-nav .brand-name { font-size: 1.3em; }
    .sf-grid { grid-template-columns: 1fr 1fr; }
    .stat-card .value { font-size: 1.35em; }
}
@media (max-width: 700px) {
    .controls { flex-direction: column; align-items: stretch; }
    .search-wrapper { min-width: 0; }
    .export-bar { margin-left: 0; }
    .filter-label { min-width: 0; }
    .filter-select { min-width: 0; width: 100%; }
    .page-header { padding: 28px 20px 24px; }
    .page-header h1 { font-size: 1.8em; }
    main { padding: 20px 16px 40px; }
    .argus-nav { padding: 14px 16px; }
    .page-size-label { margin-left: 0; }
    table { font-size: 0.8em; }
    .note-block { padding: 14px 16px; }
}
@media (max-width: 600px) {
    .sf-grid { grid-template-columns: 1fr; }
    .sf-bottom { flex-direction: column; text-align: center; }
}
"""

HTML_T = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>__TITLE__ &#x2014; ECLIPSE</title>
<meta name="description" content="Combined master table &#x2014; every E. coli typing layer and metadata field in one searchable view of the ECLIPSE resource.">
<style>
__CSS__
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">&#x1F311;</span>
        <span class="brand-text">
            <span class="brand-name">__BRAND_NAME__</span>
            <span class="brand-tagline">E. coli Library for Integrated Pathogen Surveillance and Epidemiology</span>
        </span>
    </a>
    <div class="links">__NAV__</div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="module-eyebrow">&#x1F4CB; MASTER VIEW</div>
        <h1>__TITLE__</h1>
        <div class="subtitle">__SUBTITLE__</div>
        <div class="stat-row" id="stat-row"></div>
    </div>
</header>

<main>
    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="search" placeholder="Search accession, ST, phylogroup, serotype, CH type, country..."
                       aria-label="Search across all columns">
            </div>
            <div class="search-hint">
                Tip: <code>ST131</code> for exact ST &#xB7; <code>B2</code> for phylogroup &#xB7; <code>O157</code> for serotype
            </div>
        </div>
        __FILTERS__
        <button class="clear-btn" id="clear-all" aria-label="Clear search and all filters">&#x2715; Clear</button>
        <div class="col-toggle-wrap">
            <button class="col-toggle-btn" id="col-toggle-btn"
                    aria-expanded="false" aria-controls="col-panel">&#x2699; Columns</button>
            <div class="col-panel" id="col-panel" role="region" aria-label="Column visibility"></div>
        </div>
        <div class="export-bar">
            <span class="sel-counter" id="sel-counter" aria-live="polite">0 selected</span>
            <select class="scope-select" id="export-scope" aria-label="Export scope">
                <option value="filtered">Filtered rows</option>
                <option value="selected">Selected rows</option>
            </select>
            <button class="export-btn" data-fmt="tsv">&#x2B07; TSV</button>
            <button class="export-btn" data-fmt="csv">&#x2B07; CSV</button>
            <button class="export-btn" data-fmt="json">&#x2B07; JSON</button>
            <button class="export-btn secondary" data-fmt="accessions">&#x1F9EC; Accessions</button>
            <button class="export-btn secondary" data-fmt="bioproject">&#x1F9EC; BioProject</button>
            <button class="export-btn secondary" data-fmt="biosample">&#x1F9EC; BioSample</button>
        </div>
    </div>

    <div class="table-wrap">
        <div class="table-scroll">
            <table id="data-table">
                <caption class="sr-only">Master typing results</caption>
                <thead id="table-head"></thead>
                <tbody id="table-body"></tbody>
            </table>
        </div>
        <div class="pagination" id="pagination"></div>
    </div>

    <div class="note-block">
        <h3>&#x1F4D6; How to read and navigate this page</h3>
        <p>
            Every row is one <em>E. coli</em> genome that passed through all
            four ECLIPSE typing layers. <strong>ST</strong> is the MLST
            sequence type, <strong>Phylogroup</strong> the Clermont group
            (A, B1, B2, C, D, E, F, G) and <strong>Ecotype</strong> its
            Commensal/Non-commensal split. <strong>Serotype</strong> is the
            full O:H call, <strong>CH Type</strong> the fumC-fimH
            combination, and <strong>Coverage</strong> counts how many of
            the four typings resolved for that genome (4/4 = fully typed).
            Of __TOTAL__ genomes,
            <strong>__ASSIGNED__ (__ASSIGN_RATE__%)</strong> are fully typed,
            and metadata coverage is <strong>__COUNTRY_PCT__%</strong> for country,
            <strong>__SOURCE_PCT__%</strong> for isolation source and
            <strong>__YEAR_PCT__%</strong> for collection year.
        </p>
        <p style="margin-top:10px;">
            <strong>Navigating:</strong> click any <em>Accession</em> to open the
            genome at NCBI, or a <em>BioSample</em>/<em>BioProject</em> value to
            open its NCBI record &#8212; all open in a new tab. Click a column
            header to sort (numeric-aware, so ST131 sorts before ST583 and groups sort A, B1, B2 &#8230; G). Type in the
            search box for substring matches across all columns; a token like
            <code>st131</code> matches that ST exactly. The long filters
            (ST, Phylogroup, Serotype, CH Type, Country, Source, BioProject) are
            type-to-search: start typing and pick a suggestion.
            <strong>&#x2699; Columns</strong> toggles hidden columns (allele profile,
            O/H and fumC/fimH types, host, strain, assembly/QC metrics) and remembers your choice. Tick rows to hand-pick a subset, switch the
            export scope to <em>selected</em>, and use the export buttons &#x2014;
            TSV/CSV/JSON for full tables, <em>Accessions</em> for a one-per-line
            list, and <em>BioProject</em>/<em>BioSample</em> for the unique,
            sorted accession lists of the current scope (ready to paste into NCBI
            batch queries). <strong>&#x2715; Clear</strong> resets every filter at once.
        </p>
    </div>
</main>

<footer class="argus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">ECLIPSE</div>
        <div class="sf-fullname">E. coli Library for Integrated Pathogen Surveillance and Epidemiology</div>
        <p class="sf-mission">Publicly sequenced <em>Escherichia coli</em> genomes &#x2014; MLST, serotype,
        phylogroup, AMR, virulence and plasmid typing layers, queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley &#xB7; University of Ghana Medical School<br>
        Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/eclipse">&#x2B50; Star the ECLIPSE repo</a>
        <div class="sf-argus">Part of the ARGUS family of bacterial surveillance databases</div>
      </div>
      <div class="sf-col">
        <div class="sf-head">Tools &amp; Pipelines</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/EcoliTyper">EcoliTyper</a> &#x2014; <em>E. coli</em> typing pipeline</li>
          <li><a href="https://github.com/bbeckley-hub/argus-cli">ARGUS-CLI</a> &#x2014; ESKAPEE-wide accessions</li>
          <li><a href="https://github.com/bbeckley-hub/staphscope-typing-tool">StaphScope</a> &#x2014; <em>S. aureus</em> typing</li>
          <li><a href="https://github.com/bbeckley-hub/acinetoscope">AcinetoScope</a> &#x2014; <em>A. baumannii</em> typing</li>
          <li><a href="https://github.com/bbeckley-hub/pseudoscope">PseudoScope</a> &#x2014; HPC typing pipeline</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Data Sources &amp; Schema</div>
        <ul>
          <li><a href="https://www.ncbi.nlm.nih.gov/genbank/">NCBI GenBank/RefSeq</a> &#x2014; assemblies &amp; metadata</li>
          <li><a href="https://pubmlst.org/">PubMLST</a> &#x2014; MLST schemes</li>
          <li><a href="https://github.com/bbeckley-hub/argus-data">argus-data</a> &#x2014; data bundle</li>
          <li><a href="https://github.com/bbeckley-hub/argus-code">argus-code</a> &#x2014; pipeline &amp; site generators</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Cite &amp; Contact</div>
        <ul>
          <li><a href="mailto:brownbeckley94@gmail.com">brownbeckley94@gmail.com</a></li>
          <li><a href="https://github.com/bbeckley-hub/eclipse/issues">Report an issue</a></li>
          <li><a href="cli.html">CLI manual</a> &#xB7; <a href="about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> &#x2014; The authors wish to acknowledge the
    University of Ghana for providing the computing resource for this work. Typing was performed on the
    <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP
    High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were
    retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> &#x2014; ECLIPSE is an independent, unfunded project,
    developed and maintained by a single author.</div>
    <div class="sf-bottom">
      <span class="sf-legal">&#xA9; 2026 Brown Beckley &#xB7;
      <a href="https://github.com/bbeckley-hub/eclipse/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Updated <span id="generated-at"></span></span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script>
__JS__
</script>
</body>
</html>
"""

JS = """const STATS       = __STATS__;
const COLUMNS     = __COLUMNS__;
const ACCENT      = "__ACCENT__";
const MANIFEST_URL = "__MANIFEST_URL__";
const EXACT_COL   = "__EXACT_COL__";
const EXACT_REGEX = /^st\\d+$/i;
const NCBI_URLS = {
    accession:  "__NCBI_DATASETS__",
    biosample:  "__NCBI_BIOSAMPLE__",
    bioproject: "__NCBI_BIOPROJECT__"
};
const PHYLO_ORDER   = __PHYLO_ORDER__;
const ECOTYPE_ORDER = __ECOTYPE_ORDER__;

let DATA = [];
let filtered = [];
let currentPage = 1;
let pageSize = 100;
let sortKey = null;
let sortAsc = true;
const selected = new Set();

const tbody         = document.getElementById('table-body');
const thead         = document.getElementById('table-head');
const searchInput   = document.getElementById('search');
const paginationEl  = document.getElementById('pagination');
const selCounter    = document.getElementById('sel-counter');
const statRow       = document.getElementById('stat-row');
const colPanel      = document.getElementById('col-panel');
const colToggleBtn  = document.getElementById('col-toggle-btn');

function escHtml(s) {
    return String(s == null ? '' : s)
        .replace(/&/g,'&amp;').replace(/</g,'&lt;')
        .replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}

function renderStats() {
    const cards = [
        { value: STATS.total.toLocaleString(),       label: 'Accessions',      cls: '' },
        { value: STATS.full_typed.toLocaleString(),  label: 'Fully Typed 4/4', cls: 'primary' },
        { value: STATS.full_pct + '%',               label: 'Full Coverage',   cls: '' },
        { value: STATS.unique_st.toLocaleString(),   label: 'Unique STs',      cls: '' },
        { value: STATS.unique_phy.toLocaleString(),  label: 'Phylogroups',     cls: '' },
        { value: STATS.st131_count.toLocaleString(), label: 'ST131',           cls: 'st131' },
        { value: STATS.st131_pct + '%',              label: 'ST131 %',         cls: 'st131' },
        { value: STATS.commensal.toLocaleString(),   label: 'Commensal',       cls: 'commensal' },

    ];
    statRow.innerHTML = cards.map(c =>
        '<div class="stat-card ' + c.cls + '"><div class="value">' + c.value +
        '</div><div class="label">' + c.label + '</div></div>'
    ).join('');
    // determinism law: the date is stamped in the browser, never baked in
    const stampEl = document.getElementById('generated-at');
    if (stampEl) stampEl.textContent = new Date().toISOString().slice(0, 10);
}

// ---------- column state ----------
const COL_KEY = 'eclipse_master_cols_v4';
function getColumnState() {
    const saved = localStorage.getItem(COL_KEY);
    if (saved) {
        try {
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === COLUMNS.length) return arr;
        } catch (e) {}
    }
    return COLUMNS.map(c => c.default_visible);
}
function saveColumnState(state) {
    localStorage.setItem(COL_KEY, JSON.stringify(state));
}
function getVisibleColumns() {
    const st = getColumnState();
    return COLUMNS.filter((c, i) => st[i]);
}

// ---------- head ----------
function renderHead() {
    const cols = getVisibleColumns();
    let html = '<tr><th class="checkbox-col">'
        + '<input type="checkbox" id="select-all" aria-label="Select all rows on this page">'
        + '</th>';
    for (const c of cols) {
        html += '<th data-key="' + c.key + '" data-type="' + c.type + '" aria-sort="none">'
             +  '<button type="button" class="th-sort-btn">' + escHtml(c.label) + '</button></th>';
    }
    html += '</tr>';
    thead.innerHTML = html;

    thead.querySelectorAll('th[data-key]').forEach(th => {
        th.querySelector('.th-sort-btn').addEventListener('click', () => {
            const k = th.dataset.key;
            if (sortKey === k) sortAsc = !sortAsc;
            else { sortKey = k; sortAsc = true; }
            applySort(); renderBody(); updateAriaSort();
        });
    });

    document.getElementById('select-all').addEventListener('change', e => {
        const pageRows = getVisibleRows();
        if (e.target.checked) pageRows.forEach(r => selected.add(r.accession));
        else pageRows.forEach(r => selected.delete(r.accession));
        renderBody(); updateSelectAll();
    });
}

function updateAriaSort() {
    thead.querySelectorAll('th[data-key]').forEach(th => {
        if (th.dataset.key === sortKey) {
            th.setAttribute('aria-sort', sortAsc ? 'ascending' : 'descending');
        } else {
            th.setAttribute('aria-sort', 'none');
        }
    });
}

// ---------- filtering ----------
function rowMatches(row, term) {
    if (!term) return true;
    const tokens = term.toLowerCase().trim().split(/\\s+/).filter(Boolean);
    for (const tok of tokens) {
        if (EXACT_REGEX.test(tok)) {
            if (String(row[EXACT_COL] ?? '').toLowerCase() !== tok) return false;
            continue;
        }
        if (!row._blob.includes(tok)) return false;
    }
    return true;
}

function applyFilters() {
    const term = searchInput.value.trim();
    const active = {};
    document.querySelectorAll('.filter-select').forEach(sel => {
        const key = sel.dataset.filterKey;
        const raw = (sel.value || '').trim();
        if (!raw) return;
        // Datalist -> substring on that column. Select -> exact match.
        if (sel.classList.contains('filter-datalist')) {
            active[key] = { type: 'contains', value: raw.toLowerCase() };
        } else {
            active[key] = { type: 'exact', value: raw };
        }
    });
    filtered = DATA.filter(row => {
        if (!rowMatches(row, term)) return false;
        for (const k in active) {
            const f = active[k];
            const rv = String(row[k] ?? '');
            if (f.type === 'exact') {
                if (rv !== f.value) return false;
            } else {
                if (!rv.toLowerCase().includes(f.value)) return false;
            }
        }
        return true;
    });
    applySort();
    currentPage = 1;
    renderBody(); renderPagination();
}

function masterSortKey(key, val) {
    const s = String(val ?? '');
    if (key === 'ST_display') {
        const m = s.match(/^st(\\d+)$/i);
        if (m) return parseInt(m[1], 10);
    }
    if (key === 'Phylogroup') {
        const p = PHYLO_ORDER[s];
        return p !== undefined ? p : null;
    }
    if (key === 'Ecotype') {
        const e = ECOTYPE_ORDER[s];
        return e !== undefined ? e : null;
    }
    if (key === 'Coverage') {
        const m = s.match(/^(\\d+)\\//);
        if (m) return parseInt(m[1], 10);
    }
    if (key === 'CH_Type') {
        const m = s.match(/^ch(\\d+|\\?)-(\\d+|\\?)$/i);
        if (m) {
            const f = m[1] === '?' ? 999999 : parseInt(m[1], 10);
            const h = m[2] === '?' ? 999999 : parseInt(m[2], 10);
            return f * 1000000 + h;
        }
    }
    if (key === 'FumC_Type' || key === 'FimH_Type') {
        const prefix = key === 'FumC_Type' ? 'fumc' : 'fimh';
        if (s.toLowerCase().indexOf(prefix) === 0) {
            const n = parseInt(s.slice(prefix.length), 10);
            if (!isNaN(n)) return n;
        }
    }
    if (key === 'year') {
        const n = parseInt(s, 10);
        if (!isNaN(n)) return n;
    }
    return null;
}

function applySort() {
    if (!sortKey) return;
    filtered.sort((a, b) => {
        const av = a[sortKey] ?? '';
        const bv = b[sortKey] ?? '';
        const an = masterSortKey(sortKey, av);
        const bn = masterSortKey(sortKey, bv);
        if (an !== null && bn !== null) return sortAsc ? an - bn : bn - an;
        return sortAsc
            ? String(av).localeCompare(String(bv))
            : String(bv).localeCompare(String(av));
    });
}

// ---------- body ----------
function getVisibleRows() {
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}

function renderBody() {
    const cols = getVisibleColumns();
    const rows = getVisibleRows();
    if (rows.length === 0) {
        tbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '"><div class="empty-state">'
            + '<div class="icon">\U0001F50D</div><div>No matching rows</div></div></td></tr>';
        updateSelCounter(); updateSelectAll(); return;
    }
    tbody.innerHTML = rows.map(row => {
        const isSel = selected.has(row.accession);
        let cells = '<td class="checkbox-col">'
            + '<input type="checkbox" class="row-check" data-acc="' + escHtml(row.accession) + '" '
            + 'aria-label="Select ' + escHtml(row.accession) + '" ' + (isSel ? 'checked' : '') + '></td>';
        for (const c of cols) cells += '<td>' + formatCell(c.key, row[c.key]) + '</td>';
        return '<tr class="' + (isSel ? 'selected' : '') + '" data-acc="' + escHtml(row.accession) + '">' + cells + '</tr>';
    }).join('');

    tbody.querySelectorAll('.row-check').forEach(cb => {
        cb.addEventListener('change', e => {
            const a = e.target.dataset.acc;
            if (e.target.checked) selected.add(a);
            else selected.delete(a);
            e.target.closest('tr').classList.toggle('selected', e.target.checked);
            updateSelCounter(); updateSelectAll();
        });
    });
    updateSelCounter(); updateSelectAll();
}

function updateSelectAll() {
    const cb = document.getElementById('select-all');
    if (!cb) return;
    const pageRows = getVisibleRows();
    const allSel = pageRows.length > 0 && pageRows.every(r => selected.has(r.accession));
    const anySel = pageRows.some(r => selected.has(r.accession));
    cb.checked = allSel;
    cb.indeterminate = anySel && !allSel;
}

function ncbiLink(kind, v) {
    if (!v || v === '\u2014') return '<span class="muted-dash">\u2014</span>';
    return '<a class="ext-link" target="_blank" rel="noopener" href="'
        + NCBI_URLS[kind] + encodeURIComponent(v) + '">' + escHtml(v) + '</a>';
}

const NUMERIC_KEYS = new Set(['total_length', 'n_chromosomes', 'n_contigs',
    'n_scaffolds', 'contig_n50', 'scaffold_n50', 'gc_percent',
    'checkm_completeness', 'checkm_contamination']);

function formatCell(key, val) {
    const v = val == null ? '' : String(val);
    if (key === 'accession') {
        if (!v || v === '\u2014') return '<span class="muted-dash">\u2014</span>';
        return '<a class="acc-link" target="_blank" rel="noopener" href="'
            + NCBI_URLS.accession + encodeURIComponent(v) + '">' + escHtml(v) + '</a>';
    }
    if (key === 'biosample')  return ncbiLink('biosample', v);
    if (key === 'bioproject') return ncbiLink('bioproject', v);
    if (key === 'ST_display') {
        if (!v || v === 'Not Assigned') return '<span class="st-NA">Not Assigned</span>';
        return '<span class="st-pill">' + escHtml(v) + '</span>';
    }
    if (key === 'Phylogroup') {
        if (!v || v === 'Not Assigned') return '<span class="phylo-NA">Not Assigned</span>';
        return '<span class="phylo-pill phylo-' + v.replace(/\\W/g, '') + '">'
            + escHtml(v) + '</span>';
    }
    if (key === 'Ecotype') {
        if (!v || v === 'Unknown') return '<span class="eco-pill eco-unknown">Unknown</span>';
        const cls = v === 'Commensal' ? 'eco-commensal' : 'eco-noncommensal';
        return '<span class="eco-pill ' + cls + '">' + escHtml(v) + '</span>';
    }
    if (key === 'Serotype_disp') {
        if (!v || v === 'Unknown' || v === 'Unknown:Unknown') {
            return '<span class="sero-NA">Unknown</span>';
        }
        return '<span class="sero-pill">' + escHtml(v) + '</span>';
    }
    if (key === 'CH_Type') {
        if (!v || v === 'Unknown') return '<span class="comp-NA">\u2014</span>';
        const cls = v.indexOf('?') !== -1 ? 'ch-pill ch-partial' : 'ch-pill';
        return '<span class="' + cls + '">' + escHtml(v) + '</span>';
    }
    if (key === 'Coverage') {
        return '<span class="cov-pill cov-' + v.charAt(0) + '">' + escHtml(v) + '</span>';
    }
    if (key === 'FumC_Type' || key === 'FimH_Type' ||
        key === 'O_Type_disp' || key === 'H_Type_disp') {
        if (!v || v === 'Unknown' || v === '\u2014') return '<span class="comp-NA">\u2014</span>';
        return '<span class="allele-pill">' + escHtml(v) + '</span>';
    }
    if (key === 'Allele_Profile') {
        if (!v || v === '\u2014') return '<span class="muted-dash">\u2014</span>';
        return '<span class="mono-field">' + escHtml(v) + '</span>';
    }
    if (NUMERIC_KEYS.has(key)) {
        if (!v || v === '\u2014') return '<span class="muted-dash">\u2014</span>';
        const n = Number(v);
        return isNaN(n) ? escHtml(v)
            : '<span class="num-cell">' + n.toLocaleString('en-US') + '</span>';
    }
    return escHtml(v);
}

// ---------- pagination ----------
function renderPagination() {
    const totalPages = Math.max(1, Math.ceil(filtered.length / pageSize));
    paginationEl.innerHTML =
        '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>\u2190 Prev</button>'
        + '<span class="page-info" aria-live="polite">Page ' + currentPage + ' / ' + totalPages
        + ' \u00B7 ' + filtered.length.toLocaleString() + ' rows</span>'
        + '<button id="next-page"' + (currentPage === totalPages ? ' disabled' : '') + '>Next \u2192</button>'
        + '<label class="page-size-label">Show '
        + '<select id="page-size" aria-label="Rows per page">'
        + '<option value="20"'  + (pageSize === 20  ? ' selected' : '') + '>20</option>'
        + '<option value="50"'  + (pageSize === 50  ? ' selected' : '') + '>50</option>'
        + '<option value="100"' + (pageSize === 100 ? ' selected' : '') + '>100</option>'
        + '<option value="500"' + (pageSize === 500 ? ' selected' : '') + '>500</option>'
        + '</select> per page</label>';
    document.getElementById('prev-page').addEventListener('click', () => {
        if (currentPage > 1) { currentPage--; renderBody(); renderPagination(); }
    });
    document.getElementById('next-page').addEventListener('click', () => {
        if (currentPage < totalPages) { currentPage++; renderBody(); renderPagination(); }
    });
    document.getElementById('page-size').addEventListener('change', e => {
        pageSize = parseInt(e.target.value);
        currentPage = 1;
        renderBody(); renderPagination();
    });
}

function updateSelCounter() {
    selCounter.textContent = selected.size.toLocaleString() + ' selected';
}

// ---------- column panel ----------
function renderColumnPanel() {
    const st = getColumnState();
    colPanel.innerHTML = '<div class="col-panel-actions">'
        + '<button type="button" id="col-show-all">Show all</button>'
        + '<button type="button" id="col-reset">Reset</button>'
        + '</div>'
        + COLUMNS.map((c, i) =>
            '<label><input type="checkbox" data-col-idx="' + i + '"' + (st[i] ? ' checked' : '') +
            '><span>' + escHtml(c.label) + '</span></label>'
        ).join('');
    colPanel.querySelectorAll('input[type=checkbox]').forEach(cb => {
        cb.addEventListener('change', e => {
            const idx = parseInt(e.target.dataset.colIdx);
            const ns = getColumnState();
            ns[idx] = e.target.checked;
            saveColumnState(ns);
            renderHead(); renderBody();
        });
    });
    document.getElementById('col-show-all').addEventListener('click', () => {
        saveColumnState(COLUMNS.map(() => true));
        renderHead(); renderBody(); renderColumnPanel();
    });
    document.getElementById('col-reset').addEventListener('click', () => {
        saveColumnState(COLUMNS.map(c => c.default_visible));
        renderHead(); renderBody(); renderColumnPanel();
    });
}
colToggleBtn.addEventListener('click', e => {
    e.stopPropagation();
    const open = colPanel.classList.toggle('open');
    colToggleBtn.setAttribute('aria-expanded', String(open));
});
document.addEventListener('click', e => {
    if (!colPanel.contains(e.target) && e.target !== colToggleBtn) {
        colPanel.classList.remove('open');
        colToggleBtn.setAttribute('aria-expanded', 'false');
    }
});

// ---------- clear all ----------
document.getElementById('clear-all').addEventListener('click', () => {
    searchInput.value = '';
    document.querySelectorAll('.filter-select').forEach(sel => { sel.value = ''; });
    applyFilters();
});

// ---------- export ----------
function getExportRows() {
    const scope = document.getElementById('export-scope').value;
    if (scope === 'selected') return DATA.filter(r => selected.has(r.accession));
    return filtered;
}
function download(filename, content, mime) {
    const blob = new Blob([content], { type: mime + ';charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    URL.revokeObjectURL(url);
}
function uniqueSorted(rows, key) {
    const seen = new Set();
    for (const r of rows) {
        const v = String(r[key] == null ? '' : r[key]).trim();
        if (v && v !== '\u2014' && v !== 'Not Assigned') seen.add(v);
    }
    return [...seen].sort();
}
document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        const fmt = btn.dataset.fmt;
        const rows = getExportRows();
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'eclipse_master_' + stamp;
        const cols = getVisibleColumns();

        if (fmt === 'tsv' || fmt === 'csv') {
            const sep = fmt === 'tsv' ? '\\t' : ',';
            const quote = fmt === 'csv';
            const hdr = cols.map(c => quote ? '"' + c.label + '"' : c.label).join(sep);
            const lines = [hdr];
            for (const r of rows) {
                const vals = cols.map(c => {
                    const v = String(r[c.key] == null ? '' : r[c.key]);
                    return quote ? '"' + v.replace(/"/g, '""') + '"' : v.replace(/\\t/g, ' ');
                });
                lines.push(vals.join(sep));
            }
            download(base + '.' + fmt, lines.join('\\n'),
                     fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
        } else if (fmt === 'json') {
            const out = rows.map(r => {
                const o = {};
                for (const c of cols) o[c.key] = r[c.key];
                return o;
            });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        } else if (fmt === 'accessions') {
            download(base + '_accessions.txt',
                     rows.map(r => r.accession).join('\\n'), 'text/plain');
        } else if (fmt === 'bioproject' || fmt === 'biosample') {
            download(base + '_' + fmt + '.txt',
                     uniqueSorted(rows, fmt).join('\\n'), 'text/plain');
        }
    });
});

searchInput.addEventListener('input', () => {
    clearTimeout(window._searchTimer);
    window._searchTimer = setTimeout(applyFilters, 180);
});
document.querySelectorAll('.filter-select').forEach(sel => {
    sel.addEventListener('change', applyFilters);
    if (sel.classList.contains('filter-datalist')) {
        sel.addEventListener('input', () => {
            clearTimeout(window._filterTimer);
            window._filterTimer = setTimeout(applyFilters, 180);
        });
    }
});

// ---------- init: manifest + chunked loading, ONE render at the end ----------
async function init() {
    renderStats();
    renderColumnPanel();

    const cols = getVisibleColumns();
    function setProgress(msg) {
        tbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '"><div class="empty-state">'
            + '<div class="icon">\u23F3</div><div class="load-progress">' + msg + '</div></div></td></tr>';
    }
    setProgress('Loading data\u2026');

    try {
        // manifest mode (v0.4): {"count":N,"chunk_size":S,"chunks":[...]}
        const mr = await fetch(MANIFEST_URL);
        if (!mr.ok) throw new Error('manifest HTTP ' + mr.status);
        const manifest = await mr.json();
        if (!Array.isArray(manifest.chunks) || !manifest.chunks.length) {
            throw new Error('manifest has no chunks');
        }
        const base = MANIFEST_URL.replace(/master_manifest\\.json$/, '');
        for (let i = 0; i < manifest.chunks.length; i++) {
            const r = await fetch(base + manifest.chunks[i]);
            if (!r.ok) throw new Error('chunk HTTP ' + r.status);
            DATA = DATA.concat(await r.json());
            setProgress('Loaded ' + DATA.length.toLocaleString() + ' of '
                + manifest.count.toLocaleString() + ' rows\u2026');
        }
    } catch (err) {
        tbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '"><div class="empty-state">'
            + '<div class="icon">\u26A0\uFE0F</div><div>Failed to load data: ' + escHtml(err.message) + '</div>'
            + '<div style="margin-top:8px;font-size:0.85em;">Refresh the page to retry.</div>'
            + '</div></td></tr>';
        return;
    }

    // Precompute lowercase search blob per row (one-time O(n*k))
    const t0 = performance.now();
    for (const row of DATA) {
        row._blob = COLUMNS.map(c => row[c.key] ?? '').join('\\u0001').toLowerCase();
    }
    console.info('ECLIPSE master: ' + DATA.length.toLocaleString() + ' rows loaded, search blob in '
        + (performance.now() - t0).toFixed(0) + ' ms');

    filtered = DATA.slice();
    renderHead();
    applyFilters();
}

init();
"""


# =========================================================================
# NAV + BRAND (self-contained; identical link set to the geography page)
# =========================================================================
# Root-relative hrefs -- master.html lives at docs/ level, so NO ../ prefix
# (the page generators at docs/pages/ prepend ../ in their own render_nav).
# trends/compare/cli remain links-only until those pages exist (user's choice).
NAV = [
    ("index.html",             "Home",       False),
    ("pages/mlst.html",        "MLST",       False),
    ("pages/serotypes.html",   "Serotype",   False),
    ("pages/chtyper.html",     "CH Typer",   False),
    ("pages/phylogroups.html", "Phylogroup", False),
    ("master.html",            "Master",     True),
    ("pages/amr.html",         "AMR",        False),
    ("pages/vfdb.html",        "Virulence",  False),
    ("pages/plasmid.html",     "Plasmids",   False),
    ("statistics.html",        "Statistics", False),
    ("trends.html",            "Trends",     False),
    ("compare.html",           "Compare",    False),
    ("geography.html",         "Geography",  False),
    ("lineages.html",          "Lineages",   False),
    ("downloads.html",         "Downloads",  False),
    ("cli.html",               "CLI Manual", False),
    ("about.html",             "About",      False),
]

BRAND_NAME_HTML = (
    '<span style="color:#6d28d9">E</span>'
    '<span style="color:#7c3aed">C</span>'
    '<span style="color:#8b5cf6">L</span>'
    '<span style="color:#a78bfa">I</span>'
    '<span style="color:#c4b5fd">P</span>'
    '<span style="color:#ddd6fe">S</span>'
    '<span style="color:#ede9fe">E</span>'
)


def render_nav() -> str:
    parts = []
    for href, label, active in NAV:
        full = href
        parts.append('<a href="' + full + '"'
                     + (' class="active"' if active else '')
                     + '>' + label + '</a>')
    return "".join(parts)


# =========================================================================
# BUILD
# =========================================================================
def build_filter_html(stats: dict) -> str:
    html = ""
    for key, label, widget, _sort in FILTER_COLUMNS:
        vals = stats["filter_values"].get(key, [])
        if widget == "datalist":
            opts = "".join(f'<option value="{esc(v)}"></option>' for v in vals)
            html += f'''
        <label class="filter-label">
            <span>{label}</span>
            <input class="filter-select filter-datalist" type="text"
                   list="dl-{key}" data-filter-key="{key}"
                   placeholder="All \u2014 type to search" autocomplete="off"
                   aria-label="Filter by {label}">
            <datalist id="dl-{key}">{opts}</datalist>
        </label>'''
        else:
            opts = "".join(
                f'<option value="{esc(v)}">{esc(v)}</option>' for v in vals
            )
            html += f'''
        <label class="filter-label">
            <span>{label}</span>
            <select class="filter-select" data-filter-key="{key}"
                    aria-label="Filter by {label}">
                <option value="">All</option>
                {opts}
            </select>
        </label>'''
    return html


def build_html(rows: list, stats: dict, out_path: Path) -> None:
    data_dir = out_path.parent / "data"
    write_data_chunks(rows, data_dir)

    columns_json = json.dumps(
        [{"key": k, "label": l, "type": t, "default_visible": v}
         for k, l, t, v in DISPLAY_COLUMNS],
        ensure_ascii=False).replace("</", "<\\/")
    stats_json = json.dumps(stats, ensure_ascii=False).replace("</", "<\\/")

    phylo_order_json = json.dumps(PHYLO_ORDER, ensure_ascii=False)
    eco_order_json = json.dumps(ECOTYPE_ORDER, ensure_ascii=False)

    css = (CSS
           .replace("__ACCENT__", MODULE_ACCENT)
           .replace("__ACCENT_D__", MODULE_ACCENT_D))

    js = (JS
          .replace("__STATS__", stats_json)
          .replace("__COLUMNS__", columns_json)
          .replace("__ACCENT__", MODULE_ACCENT)
          .replace("__MANIFEST_URL__", "data/master_manifest.json")
          .replace("__EXACT_COL__", EXACT_COLUMN)
          .replace("__NCBI_DATASETS__", NCBI_DATASETS)
          .replace("__NCBI_BIOSAMPLE__", NCBI_BIOSAMPLE)
          .replace("__NCBI_BIOPROJECT__", NCBI_BIOPROJECT)
          .replace("__PHYLO_ORDER__", phylo_order_json)
          .replace("__ECOTYPE_ORDER__", eco_order_json))

    html = (HTML_T
            .replace("__TITLE__", MODULE_TITLE)
            .replace("__SUBTITLE__", MODULE_SUBTITLE)
            .replace("__CSS__", css)
            .replace("__BRAND_NAME__", BRAND_NAME_HTML)
            .replace("__NAV__", render_nav())
            .replace("__FILTERS__", build_filter_html(stats))
            .replace("__JS__", js)
            .replace("__TOTAL__", f"{stats['total']:,}")
            .replace("__ASSIGNED__", f"{stats['full_typed']:,}")
            .replace("__ASSIGN_RATE__", str(stats["full_pct"]))
            .replace("__COUNTRY_PCT__", str(stats["country_pct"]))
            .replace("__SOURCE_PCT__", str(stats["source_pct"]))
            .replace("__YEAR_PCT__", str(stats["year_pct"])))

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    print(f"   Shell written: {out_path} ({out_path.stat().st_size / 1024:.1f} KB)")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Generate the ECLIPSE master table page")
    ap.add_argument("--mlst",       default=INPUTS["mlst"])
    ap.add_argument("--phylogroup", default=INPUTS["phylogroup"])
    ap.add_argument("--serotype",   default=INPUTS["serotype"])
    ap.add_argument("--chtyper",    default=INPUTS["chtyper"])
    ap.add_argument("--metadata",   default=METADATA_FILE)
    ap.add_argument("--ncbi-map",   default=NCBI_MAP_FILE)
    ap.add_argument("-o", "--output", default="../docs/master.html")
    args = ap.parse_args()

    missing = [p for p in INPUTS.values() if not Path(p).exists()]
    if missing:
        print("Input(s) not found: " + ", ".join(missing), file=sys.stderr)
        print("   Run ./merge_batches.sh first.", file=sys.stderr)
        sys.exit(1)

    print("=" * 60)
    print("ECLIPSE MASTER TABLE GENERATOR (v0.4)")
    print("=" * 60)

    print(f"[read] GCA<->GCF map from {args.ncbi_map}")
    gca2gcf = load_gca_gcf_map(Path(args.ncbi_map))

    print(f"[read] metadata from {args.metadata}")
    meta = load_metadata(Path(args.metadata))
    print(f"   {len(meta):,} metadata records")

    print(f"[read] MLST from {args.mlst}")
    mlst = load_mlst_map(Path(args.mlst))
    print(f"   {len(mlst):,} ST calls")

    print(f"[read] phylogroups from {args.phylogroup}")
    phylo = load_phylo_map(Path(args.phylogroup))
    print(f"   {len(phylo):,} phylogroup calls")

    print(f"[read] serotypes from {args.serotype}")
    sero = load_serotype_map(Path(args.serotype))
    print(f"   {len(sero):,} serotype calls")

    print(f"[read] CHTyper from {args.chtyper}")
    cht = load_chtyper_map(Path(args.chtyper))
    print(f"   {len(cht):,} CHTyper calls")

    print("[merge] one row per accession across all four typing layers...")
    rows = merge_all(mlst, phylo, sero, cht, meta, gca2gcf)
    print(f"   {len(rows):,} unique accessions")

    print("[aggregate]")
    stats = compute_stats(rows)
    print(f"   Fully typed:   {stats['full_typed']:,} ({stats['full_pct']}%)")
    print(f"   Unique STs:    {stats['unique_st']:,}")
    print(f"   ST131:         {stats['st131_count']:,} ({stats['st131_pct']}%)")
    print(f"   Top ST:        {stats['top_st']} ({stats['top_st_count']:,})")
    print(f"   Commensal:     {stats['commensal']:,} ({stats['commensal_pct']}%)")
    print(f"   Non-commensal: {stats['non_commensal']:,} ({stats['non_commensal_pct']}%)")
    print("   Coverage distribution:")
    for cov, n in stats["coverage_dist"]:
        pct = round(n / stats["total"] * 100, 1) if stats["total"] else 0
        print(f"      {cov:<6} {n:>8,}  ({pct}%)")

    print("[write] chunked row store (SAURUS/PSEUDA style)...")
    out_path = Path(args.output).resolve()
    build_html(rows, stats, out_path)

    print(f"[nav] {len(NAV)} links set -- verify hrefs with: ls ../docs/*.html")
    print("      trends/compare/cli are links-only until those pages exist")
    print("Done.")


if __name__ == "__main__":
    main()
