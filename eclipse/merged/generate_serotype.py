#!/usr/bin/env python3
"""
generate_serotype.py -- ECLIPSE serotype typing page (v0.4).

v0.4 changes (house-consistency pass, geography/MLST v0.4.2 alignment):
  . Self-contained nav: the 17-link ARGUS-family NAV (Home ... About, with
    Trends/Compare/CLI Manual links-only until those pages exist) is
    embedded here -- no more `from eclipse_nav import nav_html`.  Same
    brand, same links, Serotype active; hrefs carry the ../ prefix because
    this page lives at docs/pages/serotypes.html.
  . SAURUS/PSEUDA-style chunking: DATA no longer ships as one
    serotype.json.  The row store is written as data/serotype_rows_001.json
    ... (12,800 rows per chunk) + data/serotype_manifest.json
    ({"count":N,"chunk_size":12800,"chunks":[...]}).  The page fetches the
    manifest, then chunks sequentially with a live progress counter, and
    renders exactly once after the last chunk lands.  Stale chunks and the
    legacy serotype.json are deleted on each run.
  . NCBI click-through links, geography style: accession cells link to
    ncbi.nlm.nih.gov/datasets/genome/<ACC>; BioSample cells link to
    ncbi.nlm.nih.gov/biosample/<ACC>; BioProject cells link to
    ncbi.nlm.nih.gov/bioproject/<ACC>.  All open in a new tab.
  . New exports: BioProject and BioSample buttons download the unique,
    sorted accession lists for the current export scope.
  . Columns panel: Show all / Reset buttons (geography parity) plus 12 new
    optional assembly/QC columns from eclipse_metadata.tsv (Assembly,
    Genome length, Chromosomes, Contigs, Scaffolds, Contig N50,
    Scaffold N50, GC %, Platform, CheckM %, Contam %, WGS accession) --
    numeric ones rendered with thousands separators.  Column storage key
    bumped to eclipse_sero_cols_v4 (column set changed; stale saved states
    must not collide).
  . Country and Source filters are now type-to-search datalists (MLST v0.4
    parity; long value lists in a plain select were unusable).
  . "How to read this page" note-block (geography style, gold rule) with
    live coverage percentages baked in at build time.
  . Canonical sf-* footer (cyan reskin, gold ONLY via var(--gold) on the
    ARGUS line): 4-column grid, star button, Tools & Pipelines, Data
    Sources, Cite & Contact, Acknowledgements + Funding bands, sf-bottom
    with client-side #generated-at stamp.
  . Clear-all button: one click resets the search box and every filter
    widget (incl. datalists) and re-renders.
  . Determinism: no datetime.now() anywhere -- stats are stamp-free and
    the footer date is stamped client-side (determinism law).
  . Responsive pass matching MLST v0.4 (1100/900/700/600 px breakpoints).

v0.3 changes (retained):
  . Serogroup column/filter and STEC/ExPEC classification removed.
  . BioSample + BioProject columns (default hidden); BioProject datalist
    filter.  Serotype/O/H filters are datalists; O/H sorted numerically;
    year sorted numerically ascending.  Exact-match token requires the
    colon (O157:H7) so bare O157 falls through to substring search.
  . Per-row lowercase search blob for O(1) token lookups; accessibility
    (aria-sort, labeled checkboxes, aria-live counts, :focus-visible,
    prefers-reduced-motion).

Reads:   serotype_all.tsv, eclipse_metadata.tsv,
         ncbi_dataset.tsv (GCA<->GCF pairing, optional)
Writes:  ../docs/pages/serotypes.html
         ../docs/data/serotype_manifest.json
         ../docs/data/serotype_rows_NNN.json

Run from ~/eclipse/merged:
    python3 generate_serotype.py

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
MODULE_KEY      = "serotype"
MODULE_TITLE    = "Serotype Typing"
MODULE_SUBTITLE = "O:H serotyping &#xB7; ectyper &#xB7; O-antigen and H-flagellar types"
MODULE_ACCENT   = "#7c3aed"
MODULE_ACCENT_D = "#6d28d9"

METADATA_FILE   = "eclipse_metadata.tsv"
NCBI_MAP_FILE   = "ncbi_dataset.tsv"

CHUNK_SIZE      = 12800     # rows per JSON chunk (SAURUS-style ~1-2 MB)

NCBI_DATASETS   = "https://www.ncbi.nlm.nih.gov/datasets/genome/"
NCBI_BIOSAMPLE  = "https://www.ncbi.nlm.nih.gov/biosample/"
NCBI_BIOPROJECT = "https://www.ncbi.nlm.nih.gov/bioproject/"

# (key, label, type, default_visible)
DISPLAY_COLUMNS = [
    ("accession",       "Accession",       "string", True),
    ("Serotype_disp",   "Serotype",      "string", True),
    ("O_Type_disp",     "O Type",        "string", True),
    ("H_Type_disp",     "H Type",        "string", True),
    ("Confidence",      "Confidence",    "string", True),
    ("Status",          "Status",        "string", True),
    ("Genes_Found",     "Genes",         "string", False),
    ("country",         "Country",         "string", True),
    ("source",          "Source",          "string", True),
    ("year",            "Year",            "string", True),
    ("host",            "Host",            "string", False),
    ("strain",          "Strain",          "string", False),
    ("biosample",       "BioSample",       "string", False),
    ("bioproject",      "BioProject",      "string", False),
    ("assembly_level",      "Assembly",      "string", False),
    ("total_length",        "Genome length", "number", False),
    ("n_chromosomes",       "Chromosomes",   "number", False),
    ("n_contigs",           "Contigs",       "number", False),
    ("n_scaffolds",         "Scaffolds",     "number", False),
    ("contig_n50",          "Contig N50",    "number", False),
    ("scaffold_n50",        "Scaffold N50",  "number", False),
    ("gc_percent",          "GC %",          "number", False),
    ("sequencing_tech",     "Platform",      "string", False),
    ("checkm_completeness", "CheckM %",      "number", False),
    ("checkm_contamination", "Contam %",     "number", False),
    ("wgs_accession",       "WGS accession", "string", False),
]

# (key, label, widget, sort_mode)
FILTER_COLUMNS = [
    ("Serotype_disp", "Serotype",      "datalist", "natural"),
    ("O_Type_disp",   "O Type",        "datalist", "o_numeric"),
    ("H_Type_disp",   "H Type",        "datalist", "h_numeric"),
    ("Confidence",    "Confidence",    "select",   "natural"),
    ("Status",        "Status",        "select",   "natural"),
    ("country",    "Country",         "datalist", "alpha"),
    ("source",     "Source",          "datalist", "alpha"),
    ("year",       "Collection Year", "select",   "year_numeric"),
    ("bioproject", "BioProject",      "datalist", "alpha"),
]

EXACT_COLUMN      = "Serotype_disp"
EXACT_REGEX_JS    = r"^o\d+:h\d+$"   # require the colon -- bare O157
                                     # falls through to substring search
NA                = "\u2014"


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
    if mode == "o_numeric":
        def key(v):
            m = re.match(r"^O(\d+)", v, re.I)
            return (0, int(m.group(1)), v) if m else (1, 0, v)
        return sorted(values, key=key)
    if mode == "h_numeric":
        def key(v):
            m = re.match(r"^H(\d+)", v, re.I)
            return (0, int(m.group(1)), v) if m else (1, 0, v)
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


def compute_status(o_type: str, h_type: str) -> str:
    o_ok = o_type != "Unknown"
    h_ok = h_type != "Unknown"
    if o_ok and h_ok:
        return "Assigned"
    if o_ok or h_ok:
        return "Partial"
    return "Not Assigned"


def load_serotypes(path: Path, meta: dict, gca2gcf: dict) -> list:
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue

            o_type = clean_component(row.get("O_Type", ""))
            h_type = clean_component(row.get("H_Type", ""))
            sero   = clean_serotype(row.get("Serotype", ""))
            if sero == "Unknown" and (o_type != "Unknown" or h_type != "Unknown"):
                sero = f"{o_type}:{h_type}"

            row["accession"]     = acc
            row["Serotype_disp"] = sero
            row["O_Type_disp"]   = o_type
            row["H_Type_disp"]   = h_type
            row["Status"]        = compute_status(o_type, h_type)
            row["Confidence"]    = (row.get("Confidence") or "").strip() or NA
            row["Genes_Found"]   = (row.get("Genes_Found") or "").strip()

            m = lookup_metadata(acc, meta, gca2gcf)
            row["country"]    = m.get("country")    or NA
            row["source"]     = m.get("source")     or NA
            row["year"]       = m.get("year")       or NA
            row["host"]       = m.get("host")       or NA
            row["strain"]     = m.get("strain")     or NA
            row["biosample"]  = m.get("biosample")  or NA
            row["bioproject"] = m.get("bioproject") or NA
            row["assembly_level"]      = m.get("assembly_level")      or NA
            row["total_length"]        = m.get("total_length")        or NA
            row["n_chromosomes"]       = m.get("n_chromosomes")       or NA
            row["n_contigs"]           = m.get("n_contigs")           or NA
            row["n_scaffolds"]         = m.get("n_scaffolds")         or NA
            row["contig_n50"]          = m.get("contig_n50")          or NA
            row["scaffold_n50"]        = m.get("scaffold_n50")        or NA
            row["gc_percent"]          = m.get("gc_percent")          or NA
            row["sequencing_tech"]     = m.get("sequencing_tech")     or NA
            row["checkm_completeness"] = m.get("checkm_completeness") or NA
            row["checkm_contamination"] = m.get("checkm_contamination") or NA
            row["wgs_accession"]       = m.get("wgs_accession")       or NA

            rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Stats
# ---------------------------------------------------------------------------
def compute_stats(rows: list) -> dict:
    total    = len(rows)
    assigned = sum(1 for r in rows if r["Status"] == "Assigned")
    partial  = sum(1 for r in rows if r["Status"] == "Partial")

    sero_c = Counter(
        r["Serotype_disp"] for r in rows
        if r["Serotype_disp"] not in ("Unknown", "Unknown:Unknown")
    )
    o_c = Counter(r["O_Type_disp"] for r in rows if r["O_Type_disp"] != "Unknown")
    h_c = Counter(r["H_Type_disp"] for r in rows if r["H_Type_disp"] != "Unknown")

    top_sero = sero_c.most_common(1)[0] if sero_c else ("--", 0)
    top_o    = o_c.most_common(1)[0]    if o_c    else ("--", 0)

    filter_values = {}
    for key, _label, _widget, sort_mode in FILTER_COLUMNS:
        vals  = Counter(r.get(key, "") for r in rows)
        clean = [v for v in vals if v and v not in (NA, "Unknown", "")]
        filter_values[key] = sort_filter_values(clean, sort_mode)

    n_country = sum(1 for r in rows if r.get("country") and r["country"] != NA)
    n_source  = sum(1 for r in rows if r.get("source")  and r["source"]  != NA)
    n_year    = sum(1 for r in rows if r.get("year")    and r["year"]    != NA)

    return {
        "total":         total,
        "assigned":      assigned,
        "partial":       partial,
        "assign_rate":   round(assigned / total * 100, 1) if total else 0,
        "unique_serotypes": len(sero_c),
        "unique_o":      len(o_c),
        "unique_h":      len(h_c),
        "top_serotype":  top_sero[0],
        "top_serotype_count": top_sero[1],
        "top_o":         top_o[0],
        "top_o_count":   top_o[1],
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

    data_dir/serotype_manifest.json is the MANIFEST:
        {"count": N, "chunk_size": S, "chunks": ["serotype_rows_001.json", ...]}
    Each chunk is a plain JSON array; the page fetches chunks sequentially
    and renders once after the last lands.  Stale chunks from previous runs
    AND the legacy monolithic serotype.json are deleted first.
    """
    data_dir.mkdir(parents=True, exist_ok=True)
    for stale in data_dir.glob("serotype_rows_*.json"):
        stale.unlink()
    legacy = data_dir / "serotype.json"
    if legacy.exists():
        legacy.unlink()
        print(f"   removed legacy {legacy.name} (replaced by manifest + chunks)")

    keys = [k for k, _l, _t, _v in DISPLAY_COLUMNS]
    slim = [{k: r.get(k, "") for k in keys} for r in rows]

    chunks = []
    total = len(slim)
    for i in range(0, total, chunk_size):
        name = "serotype_rows_{:03d}.json".format(i // chunk_size + 1)
        p = data_dir / name
        p.write_text(
            json.dumps(slim[i:i + chunk_size], ensure_ascii=False,
                       separators=(",", ":")),
            encoding="utf-8")
        chunks.append(name)
        print(f"   OK {name}  ({p.stat().st_size / 1024:.0f} KB, "
              f"{min(i + chunk_size, total) - i} rows)")
    manifest = {"count": total, "chunk_size": chunk_size, "chunks": chunks}
    mp = data_dir / "serotype_manifest.json"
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
.sero-pill {
    display: inline-block; padding: 3px 12px; border-radius: 12px;
    font-weight: 900; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
    letter-spacing: 0.3px;
    background: __ACCENT__22; color: __ACCENT__;
}
.sero-NA { color: #94a3b8; font-style: italic; font-weight: 600; font-size: 0.9em; }
.o-pill, .h-pill {
    display: inline-block; padding: 2px 10px; border-radius: 10px;
    font-weight: 700; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
}
.o-pill { background: #ede9fe; color: #6d28d9; }
.h-pill { background: #fef3c7; color: #92400e; }
.comp-NA { color: #cbd5e1; font-style: italic; }
.status-assigned { color: #15803d; font-weight: 700; }
.status-partial  { color: #b45309; font-weight: 700; }
.status-missing  { color: #b91c1c; font-weight: 700; }
.conf-high { color: #15803d; font-weight: 700; }
.conf-low  { color: #b91c1c; font-weight: 700; }
.genes-expander { font-size: 0.85em; }
.genes-expander summary {
    cursor: pointer; color: var(--accent); font-weight: 700;
    padding: 2px 10px; background: var(--accent-light); border-radius: 6px;
    display: inline-block; list-style: none;
}
.genes-expander summary::-webkit-details-marker { display: none; }
.genes-expander summary::before { content: '\\25B8 '; }
.genes-expander[open] summary::before { content: '\\25BE '; }
.genes-expander .gene-tags {
    margin-top: 6px;
    display: flex; flex-wrap: wrap; gap: 4px;
    max-width: 500px; max-height: 240px; overflow: auto;
    padding: 8px;
    background: #f8fafc; border-radius: 6px;
    border: 1px solid #e2e8f0;
}
.gene-tag {
    display: inline-block;
    background: #ede9fe; color: #6d28d9;
    padding: 2px 8px; border-radius: 10px;
    font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
}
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
<meta name="description" content="Interactive O:H serotype typing for E. coli genomes in the ECLIPSE resource.">
<style>
__CSS__
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="../index.html">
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
        <div class="module-eyebrow">&#x1F9EC; TYPING MODULE</div>
        <h1>__TITLE__</h1>
        <div class="subtitle">__SUBTITLE__</div>
        <div class="stat-row" id="stat-row"></div>
    </div>
</header>

<main>
    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="search" placeholder="Search accession, serotype, O type, H type, country..."
                       aria-label="Search across all columns">
            </div>
            <div class="search-hint">
                Tip: <code>O157:H7</code> for exact serotype &#xB7; <code>O157</code> for all O157 &#xB7; <code>blood</code> for source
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
                <caption class="sr-only">Serotype typing results</caption>
                <thead id="table-head"></thead>
                <tbody id="table-body"></tbody>
            </table>
        </div>
        <div class="pagination" id="pagination"></div>
    </div>

    <div class="note-block">
        <h3>&#x1F4D6; How to read and navigate this page</h3>
        <p>
            Every row is one <em>E. coli</em> genome typed with ectyper
            (O-antigen and H-flagellar gene detection). <strong>Serotype</strong>
            is the full O:H combination (e.g. <code>O157:H7</code>);
            <strong>Partial</strong> means only one of O/H resolved, and
            <strong>Not Assigned</strong> means neither did.
            <strong>Confidence</strong> is ectyper&#8217;s call quality for the
            O antigen, and the <strong>Genes</strong> column lists the typing
            genes detected per genome. Of __TOTAL__ genomes,
            <strong>__ASSIGNED__ (__ASSIGN_RATE__%)</strong> are fully typed,
            <strong>__PARTIAL__</strong> are partial, and coverage is <strong>__COUNTRY_PCT__%</strong> for country,
            <strong>__SOURCE_PCT__%</strong> for isolation source and
            <strong>__YEAR_PCT__%</strong> for collection year.
        </p>
        <p style="margin-top:10px;">
            <strong>Navigating:</strong> click any <em>Accession</em> to open the
            genome at NCBI, or a <em>BioSample</em>/<em>BioProject</em> value to
            open its NCBI record &#8212; all open in a new tab. Click a column
            header to sort (numeric-aware, so O111 sorts after O26). Type in the
            search box for substring matches across all columns; a token like
            <code>o157:h7</code> matches that serotype exactly. The long filters
            (Serotype, O Type, H Type, Country, Source, BioProject) are
            type-to-search: start typing and pick a suggestion.
            <strong>&#x2699; Columns</strong> toggles hidden columns (genes,
            host, strain, assembly/QC metrics) and remembers your choice. Tick rows to hand-pick a subset, switch the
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
          <li><a href="../cli.html">CLI manual</a> &#xB7; <a href="../about.html">About</a></li>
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
const EXACT_REGEX = /^o\\d+:h\\d+$/i;
const NCBI_URLS = {
    accession:  "__NCBI_DATASETS__",
    biosample:  "__NCBI_BIOSAMPLE__",
    bioproject: "__NCBI_BIOPROJECT__"
};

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
        { value: STATS.total.toLocaleString(),            label: 'Total Samples', cls: '' },
        { value: STATS.assigned.toLocaleString(),         label: 'Fully Typed',   cls: '' },
        { value: STATS.partial.toLocaleString(),          label: 'Partial',       cls: '' },
        { value: STATS.assign_rate + '%',                 label: 'Assign Rate',   cls: '' },
        { value: STATS.unique_serotypes.toLocaleString(), label: 'Serotypes',     cls: '' },
        { value: STATS.unique_o.toLocaleString(),         label: 'O Types',       cls: 'primary' },
        { value: STATS.unique_h.toLocaleString(),         label: 'H Types',       cls: '' },
        { value: STATS.top_serotype,                      label: 'Top Serotype',  cls: '' },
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
const COL_KEY = 'eclipse_sero_cols_v4';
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

function applySort() {
    if (!sortKey) return;
    filtered.sort((a, b) => {
        const av = a[sortKey] ?? '';
        const bv = b[sortKey] ?? '';
        const an = parseFloat(String(av).replace(/^[oh]/i, ''));
        const bn = parseFloat(String(bv).replace(/^[oh]/i, ''));
        if (!isNaN(an) && !isNaN(bn)) return sortAsc ? an - bn : bn - an;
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
    if (key === 'Serotype_disp') {
        if (!v || v === 'Unknown' || v === 'Unknown:Unknown') {
            return '<span class="sero-NA">Not Assigned</span>';
        }
        return '<span class="sero-pill">' + escHtml(v) + '</span>';
    }
    if (key === 'O_Type_disp') {
        if (!v || v === 'Unknown') return '<span class="comp-NA">\u2014</span>';
        return '<span class="o-pill">' + escHtml(v) + '</span>';
    }
    if (key === 'H_Type_disp') {
        if (!v || v === 'Unknown') return '<span class="comp-NA">\u2014</span>';
        return '<span class="h-pill">' + escHtml(v) + '</span>';
    }
    if (key === 'Status') {
        const cls = v === 'Assigned' ? 'status-assigned' :
                    v === 'Partial'  ? 'status-partial'  : 'status-missing';
        return '<span class="' + cls + '">' + escHtml(v) + '</span>';
    }
    if (key === 'Confidence') {
        const lc = v.toLowerCase();
        const cls = lc.indexOf('high') !== -1 ? 'conf-high' :
                    lc.indexOf('low')  !== -1 ? 'conf-low' : '';
        return cls ? '<span class="' + cls + '">' + escHtml(v) + '</span>' : escHtml(v);
    }
    if (key === 'Genes_Found') {
        if (!v) return '<span class="comp-NA">\u2014</span>';
        const genes = v.split(',').map(x => x.trim()).filter(Boolean);
        const tags = genes.map(g => '<span class="gene-tag">' + escHtml(g) + '</span>').join('');
        return '<details class="genes-expander">'
            + '<summary>' + genes.length + ' gene' + (genes.length === 1 ? '' : 's') + '</summary>'
            + '<div class="gene-tags">' + tags + '</div>'
            + '</details>';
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
        const base = 'eclipse_serotype_' + stamp;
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
        const base = MANIFEST_URL.replace(/serotype_manifest\\.json$/, '');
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
    console.info('ECLIPSE serotype: ' + DATA.length.toLocaleString() + ' rows loaded, search blob in '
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
# Root-relative hrefs; the ../ prefix is applied at render time because this
# page lives at docs/pages/serotypes.html.  trends/compare/cli remain links-only
# until those pages exist (user's explicit choice).
NAV = [
    ("index.html",            "Home",       False),
    ("pages/mlst.html",       "MLST",       False),
    ("pages/serotypes.html",  "Serotype",   True),
    ("pages/chtyper.html",    "CH Typer",   False),
    ("pages/phylogroups.html", "Phylogroup", False),
    ("master.html",           "Master",     False),
    ("pages/amr.html",        "AMR",        False),
    ("pages/vfdb.html",       "Virulence",  False),
    ("pages/plasmid.html",    "Plasmids",   False),
    ("statistics.html",       "Statistics", False),
    ("trends.html",           "Trends",     False),
    ("compare.html",          "Compare",    False),
    ("geography.html",        "Geography",  False),
    ("lineages.html",         "Lineages",   False),
    ("downloads.html",        "Downloads",  False),
    ("cli.html",              "CLI Manual", False),
    ("about.html",            "About",      False),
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
        full = "../" + href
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

    css = (CSS
           .replace("__ACCENT__", MODULE_ACCENT)
           .replace("__ACCENT_D__", MODULE_ACCENT_D))

    js = (JS
          .replace("__STATS__", stats_json)
          .replace("__COLUMNS__", columns_json)
          .replace("__ACCENT__", MODULE_ACCENT)
          .replace("__MANIFEST_URL__", "data/serotype_manifest.json")
          .replace("__EXACT_COL__", EXACT_COLUMN)
          .replace("__NCBI_DATASETS__", NCBI_DATASETS)
          .replace("__NCBI_BIOSAMPLE__", NCBI_BIOSAMPLE)
          .replace("__NCBI_BIOPROJECT__", NCBI_BIOPROJECT))

    html = (HTML_T
            .replace("__TITLE__", MODULE_TITLE)
            .replace("__SUBTITLE__", MODULE_SUBTITLE)
            .replace("__CSS__", css)
            .replace("__BRAND_NAME__", BRAND_NAME_HTML)
            .replace("__NAV__", render_nav())
            .replace("__FILTERS__", build_filter_html(stats))
            .replace("__JS__", js)
            .replace("__TOTAL__", f"{stats['total']:,}")
            .replace("__ASSIGNED__", f"{stats['assigned']:,}")
            .replace("__ASSIGN_RATE__", str(stats["assign_rate"]))
            .replace("__PARTIAL__", f"{stats['partial']:,}")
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
    ap = argparse.ArgumentParser(description="Generate the ECLIPSE serotype page")
    ap.add_argument("-i", "--input",    default="serotype_all.tsv")
    ap.add_argument("--metadata",       default=METADATA_FILE)
    ap.add_argument("--ncbi-map",       default=NCBI_MAP_FILE)
    ap.add_argument("-o", "--output",   default="../docs/pages/serotypes.html")
    args = ap.parse_args()

    in_path = Path(args.input)
    if not in_path.exists():
        print(f"Input not found: {in_path}", file=sys.stderr)
        print("   Run ./merge_batches.sh first.", file=sys.stderr)
        sys.exit(1)

    print("=" * 60)
    print("ECLIPSE SEROTYPE PAGE GENERATOR (v0.4)")
    print("=" * 60)

    print(f"[read] GCA<->GCF map from {args.ncbi_map}")
    gca2gcf = load_gca_gcf_map(Path(args.ncbi_map))

    print(f"[read] metadata from {args.metadata}")
    meta = load_metadata(Path(args.metadata))
    print(f"   {len(meta):,} metadata records")

    print(f"[read] serotypes from {in_path}")
    rows = load_serotypes(in_path, meta, gca2gcf)
    print(f"   {len(rows):,} rows")

    print("[aggregate]")
    stats = compute_stats(rows)
    print(f"   Unique serotypes: {stats['unique_serotypes']:,}")
    print(f"   O types:          {stats['unique_o']:,}")
    print(f"   H types:          {stats['unique_h']:,}")
    print(f"   Fully typed:      {stats['assigned']:,} ({stats['assign_rate']}%)")
    print(f"   Partial:          {stats['partial']:,}")
    print(f"   Top serotype:     {stats['top_serotype']} ({stats['top_serotype_count']:,})")
    print(f"   Top O type:       {stats['top_o']} ({stats['top_o_count']:,})")

    print("[write] chunked row store (SAURUS/PSEUDA style)...")
    out_path = Path(args.output).resolve()
    build_html(rows, stats, out_path)

    print(f"[nav] {len(NAV)} links set -- verify hrefs with: ls ../docs/pages/*.html")
    print("      trends/compare/cli are links-only until those pages exist")
    print("Done.")


if __name__ == "__main__":
    main()
