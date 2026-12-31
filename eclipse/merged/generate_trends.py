#!/usr/bin/env python3
"""
generate_trends.py — ECLIPSE temporal trends page (v0.1.0).

Reads:   mlst_all.tsv, phylogroup_all.tsv, serotype_all.tsv, chtyper_all.tsv
         eclipse_metadata.tsv, ncbi_dataset.tsv
Writes:  ../docs/trends.html

Entirely new for ECLIPSE (E. coli), modelled on the SAURUS trends page but
rebuilt on the canonical ECLIPSE house style:

  - House violet everywhere (--accent: #7c3aed, --accent-dark: #5b21b6,
    --accent-light: #ede9fe) -- identical to statistics.html / mlst.html.
  - Canonical 17-link ARGUS nav (root variant, basename active matching).
  - Canonical sf-* 4-column footer + client-side #generated-at stamp.
  - Determinism law: NO wall-clock time in page output -- the footer date is
    stamped by the browser; year bounds come from the data (2000-2100 gate).

Dimensions (E. coli, not S. aureus):
  - Region share of sequencing output (metadata `region` column).
  - ST131 share of typed genomes (red epidemic-signal line).
  - Year x Phylogroup stacked area (Clermont A-G + Unknown).
  - Ecotype composition (Commensal / Non-commensal / Unknown).
  - Top 10 sequence types over time.
  - Top 8 serotypes and top 8 CH types (fumC + fimH) over time.
  - Source composition over time.
  - 4-scheme typing-completeness (ST + phylogroup + serotype + CH).
  - Genomes-per-year totals.

Interactive year-range dual sliders with URL sync (?from=&to=).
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
MODULE_TITLE    = "Temporal Trends"
MODULE_SUBTITLE = "How the collection, lineages and typing signals change over time"
MODULE_ACCENT   = "#7c3aed"

METADATA_FILE   = "eclipse_metadata.tsv"
NCBI_MAP_FILE   = "ncbi_dataset.tsv"
ASSETS_JS       = "assets/chart.min.js"

INPUTS = {
    "mlst":       "mlst_all.tsv",
    "phylogroup": "phylogroup_all.tsv",
    "serotype":   "serotype_all.tsv",
    "chtyper":    "chtyper_all.tsv",
}

MIN_YEAR     = 2000
MAX_YEAR_CAP = 2100

TOP_STS     = 10
TOP_SEROS   = 8
TOP_CHS     = 8
TOP_SOURCES = 8
TOP_REGIONS = 6

PHYLOS = ["A", "B1", "B2", "C", "D", "E", "F", "G"]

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
            s = s[: -len(ext)]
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


def clean_serotype(raw):
    s = (raw or "").strip()
    if not s or s.lower() in ("unknown", "not assigned", "-", "nd", "na", "n/a", "none", "nan"):
        return "Unknown"
    return s


def clean_component(raw):
    s = (raw or "").strip()
    if not s or s.lower() in ("unknown", "not assigned", "-", "nd", "na", "n/a", "none", "nan"):
        return "Unknown"
    return s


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
    out = {}
    if not path.exists():
        print(f"   ⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            out[acc] = {
                "region": (row.get("region") or "").strip(),
                "source": (row.get("source") or "").strip(),
                "year":   (row.get("year")   or "").strip(),
            }
    return out


def load_mlst_map(path):
    out = {}
    if not path.exists():
        print(f"   ⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            st = clean_st(row.get("ST", ""))
            if st:
                out[acc] = st
    return out


def load_phylo_map(path):
    out = {}
    if not path.exists():
        print(f"   ⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            ct = (row.get("Clermont_Type") or "").strip().upper()
            if ct in PHYLOGROUP_VALID:
                out[acc] = ct
    return out


def load_serotype_map(path):
    out = {}
    if not path.exists():
        print(f"   ⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            o = clean_component(row.get("O_Type", ""))
            h = clean_component(row.get("H_Type", ""))
            sero = clean_serotype(row.get("Serotype", ""))
            if sero == "Unknown" and (o != "Unknown" or h != "Unknown"):
                sero = f"{o}:{h}"
            if sero != "Unknown":
                out[acc] = sero
    return out


def load_chtyper_map(path):
    out = {}
    if not path.exists():
        print(f"   ⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            fumc = clean_allele(row.get("FumC_Type", ""))
            fimh = clean_allele(row.get("FimH_Type", ""))
            ch = build_ch_type(fumc, fimh)
            if ch != "Unknown":
                out[acc] = ch
    return out


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------
def build_by_year(meta, gca2gcf, mlst, phylo, sero, cht):
    by_year = defaultdict(lambda: {
        "total": 0, "typed_st": 0, "st131": 0, "full": 0,
        "ph": Counter(), "eco": Counter(), "st": Counter(),
        "sero": Counter(), "ch": Counter(),
        "source": Counter(), "region": Counter(),
    })

    def get2(d, acc):
        """Lookup with GCA<->GCF fallback (typing TSVs may use GCA_, metadata GCF_)."""
        v = d.get(acc)
        if v is None:
            alt = gca2gcf.get(acc)
            if alt:
                v = d.get(alt)
        return v

    for acc, m in meta.items():
        ym = re.match(r"(\d{4})", str(m.get("year", "")))
        if not ym:
            continue
        yi = int(ym.group(1))
        if not (MIN_YEAR <= yi <= MAX_YEAR_CAP):
            continue

        slot = by_year[yi]
        slot["total"] += 1
        slot["source"][(m.get("source") or "").strip() or "Unknown"] += 1
        slot["region"][(m.get("region") or "").strip() or "Other/Unknown"] += 1

        st = get2(mlst, acc)
        ph = get2(phylo, acc)
        sr = get2(sero, acc)
        ch = get2(cht, acc)

        st_ok   = bool(st)
        ph_ok   = bool(ph) and ph in PHYLOGROUP_VALID
        sero_ok = bool(sr)
        ch_ok   = bool(ch)

        if st_ok:
            slot["typed_st"] += 1
            slot["st"][st] += 1
            if st == "ST131":
                slot["st131"] += 1

        if ph_ok:
            slot["ph"][ph] += 1
            slot["eco"][classify_ecotype(ph)] += 1
        else:
            slot["ph"]["Unknown"] += 1
            slot["eco"]["Unknown"] += 1

        if sero_ok:
            slot["sero"][sr] += 1
        if ch_ok:
            slot["ch"][ch] += 1

        if st_ok and ph_ok and sero_ok and ch_ok:
            slot["full"] += 1

    return by_year


def compute_stats(by_year, n_meta):
    years = sorted(by_year.keys())
    if not years:
        return {"error": "no genomes with a valid year in the metadata "
                         "(need a 4-digit year between 2000 and 2100)"}

    def totals_of(key):
        c = Counter()
        for slot in by_year.values():
            c.update(slot[key])
        return c

    def top_of(key, n):
        return [k for k, _ in totals_of(key).most_common(n)]

    # regions: top N, Other/Unknown always last
    regions = [r for r in top_of("region", TOP_REGIONS) if r != "Other/Unknown"]
    if totals_of("region").get("Other/Unknown"):
        regions.append("Other/Unknown")

    # phylogroups: fixed Clermont order + Unknown bucket
    ph_tot = totals_of("ph")
    phylos = [p for p in PHYLOS if ph_tot.get(p, 0) > 0]
    if ph_tot.get("Unknown", 0) > 0:
        phylos = phylos + ["Unknown"]

    eco_tot  = totals_of("eco")
    eco_keys = [e for e in ("Commensal", "Non-commensal", "Unknown") if eco_tot.get(e)]

    top_sts     = top_of("st", TOP_STS)
    top_seros   = top_of("sero", TOP_SEROS)
    top_chs     = top_of("ch", TOP_CHS)
    top_sources = top_of("source", TOP_SOURCES)

    def stacked(key, top_keys, with_other=True):
        rows = []
        for y in years:
            entry = {"year": y}
            for k in top_keys:
                entry[k] = by_year[y][key].get(k, 0)
            if with_other:
                entry["Other"] = sum(
                    n for k, n in by_year[y][key].items() if k not in top_keys
                )
            rows.append(entry)
        return rows

    def share(key, keys):
        rows = []
        for y in years:
            tot = sum(by_year[y][key].values()) or 1
            entry = {"year": y}
            for k in keys:
                entry[k] = round(by_year[y][key].get(k, 0) / tot * 100, 2)
            rows.append(entry)
        return rows

    st131_trend = [{
        "year": y,
        "n":   by_year[y]["st131"],
        "pct": round(by_year[y]["st131"] / by_year[y]["typed_st"] * 100, 1)
               if by_year[y]["typed_st"] else 0,
    } for y in years]

    full_trend = [{
        "year": y,
        "n":   by_year[y]["full"],
        "pct": round(by_year[y]["full"] / by_year[y]["total"] * 100, 1)
               if by_year[y]["total"] else 0,
    } for y in years]

    totals = [{"year": y, "n": by_year[y]["total"]} for y in years]

    return {
        "total_with_year": sum(by_year[y]["total"] for y in years),
        "total_all":       n_meta,
        "n_typed_st":      sum(by_year[y]["typed_st"] for y in years),
        "n_full":          sum(by_year[y]["full"] for y in years),
        "year_min":        years[0],
        "year_max":        years[-1],
        "years":           years,
        "totals":          totals,
        "regions":         regions,
        "region_share":    share("region", regions),
        "phylos":          phylos,
        "ph_trend":        stacked("ph", phylos, with_other=False),
        "eco_keys":        eco_keys,
        "eco_share":       share("eco", eco_keys),
        "top_sts":         top_sts,
        "st_trend":        stacked("st", top_sts, with_other=False),
        "top_seros":       top_seros,
        "sero_trend":      stacked("sero", top_seros),
        "top_chs":         top_chs,
        "ch_trend":        stacked("ch", top_chs),
        "top_sources":     top_sources,
        "source_trend":    stacked("source", top_sources),
        "st131_trend":     st131_trend,
        "full_trend":      full_trend,
    }


# ---------------------------------------------------------------------------
# Nav (canonical 17-link ARGUS nav, root variant, basename active match)
# ---------------------------------------------------------------------------
NAV_LINKS = [
    ("index.html",             "Home"),
    ("pages/mlst.html",        "MLST"),
    ("pages/serotypes.html",   "Serotype"),
    ("pages/chtyper.html",     "CH Typer"),
    ("pages/phylogroups.html", "Phylogroup"),
    ("master.html",            "Master"),
    ("pages/amr.html",         "AMR"),
    ("pages/vfdb.html",        "Virulence"),
    ("pages/plasmid.html",     "Plasmids"),
    ("statistics.html",        "Statistics"),
    ("trends.html",            "Trends"),
    ("compare.html",           "Compare"),
    ("geography.html",         "Geography"),
    ("lineages.html",          "Lineages"),
    ("downloads.html",         "Downloads"),
    ("cli.html",               "CLI Manual"),
    ("about.html",             "About"),
]


def render_nav(active="trends.html"):
    parts = []
    for href, label in NAV_LINKS:
        cls = ' class="active"' if href.split("/")[-1] == active else ""
        parts.append(f'<a href="{href}"{cls}>{label}</a>')
    return "\n        ".join(parts)


# ---------------------------------------------------------------------------
# CSS + JS (plain strings -- no brace escaping needed)
# ---------------------------------------------------------------------------
CSS = """
:root {
    --gold: #d4af37; --navy: #0a1628;
    --accent: __ACCENT__; --accent-dark: #5b21b6; --accent-light: #ede9fe;
    --bg: #f8fafc; --card: #ffffff; --text: #1e293b;
    --muted: #64748b; --border: #e2e8f0;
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

.argus-nav {
    background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 100;
    border-bottom: 2px solid __ACCENT__44;
}
.argus-nav .brand { display: flex; align-items: center; gap: 20px; text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji { font-size: 5.6em; line-height: 1; filter: drop-shadow(0 0 14px __ACCENT__aa); flex-shrink: 0; }
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name { font-weight: 900; font-size: 3.45em; letter-spacing: 2px; line-height: 1; color: var(--accent); }
.argus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a { color: #cbd5e1; text-decoration: none; padding: 7px 12px; border-radius: 6px; font-size: 0.84em; font-weight: 500; transition: all 0.15s; white-space: nowrap; }
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active { background: #7c3aed; color: white; font-weight: 700; box-shadow: 0 3px 10px #7c3aed66; }

.page-header {
    background:
        radial-gradient(circle at 15% 30%, #7c3aed1f 0%, transparent 55%),
        radial-gradient(circle at 85% 70%, #7c3aed14 0%, transparent 45%),
        linear-gradient(135deg, #0a1628 0%, #1e1b4b 55%, #2e1065 100%);
    color: white; padding: 44px 32px 36px;
    position: relative; overflow: hidden;
}
.page-header::before {
    content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 36px 36px; opacity: 0.6; pointer-events: none;
}
.page-header .inner { position: relative; z-index: 1; max-width: 1500px; }
.page-header .module-eyebrow {
    display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.78em; font-weight: 800; letter-spacing: 1.5px;
    text-transform: uppercase; color: #7c3aed;
    padding: 5px 14px; border-radius: 20px;
    background: #7c3aed22; border: 1px solid #7c3aed44; margin-bottom: 12px;
}
.page-header h1 { font-size: 2.6em; margin-bottom: 6px; font-weight: 900; letter-spacing: -0.5px; line-height: 1.1; }
.page-header .subtitle { color: #cbd5e1; font-size: 1.05em; margin-bottom: 26px; }
.stat-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 12px; max-width: 1500px; }
.stat-card {
    background: rgba(255,255,255,0.055); border: 1px solid rgba(255,255,255,0.1);
    border-radius: 10px; padding: 14px 16px; backdrop-filter: blur(8px); transition: all 0.2s;
}
.stat-card:hover { background: rgba(255,255,255,0.09); border-color: #7c3aed66; transform: translateY(-2px); }
.stat-card .value { font-size: 1.65em; font-weight: 900; color: #7c3aed; line-height: 1.1; letter-spacing: -0.5px; }
.stat-card .label { font-size: 0.74em; color: #cbd5e1; text-transform: uppercase; letter-spacing: 0.6px; margin-top: 4px; font-weight: 600; }

main { max-width: 1500px; margin: 0 auto; padding: 28px 32px 60px; }

.controls {
    background: var(--card); border-radius: 14px; padding: 16px 20px;
    border: 2px solid __ACCENT__33; box-shadow: 0 2px 12px rgba(0,0,0,0.06);
    margin-bottom: 24px; display: flex; flex-wrap: wrap; gap: 16px; align-items: center;
}
.range-wrap { display: flex; align-items: center; gap: 10px; font-size: 0.88em;
    color: var(--muted); font-weight: 600; }
.range-wrap input[type=range] { width: 220px; accent-color: var(--accent); }
.range-wrap .year-label { font-family: 'SF Mono', Monaco, monospace; font-weight: 700;
    color: var(--text); font-size: 0.95em; min-width: 100px; }
.reset-btn { padding: 9px 16px; border: none; border-radius: 8px; background: #64748b;
    color: white; font-weight: 600; cursor: pointer; font-family: inherit; margin-left: auto; }
.reset-btn:hover { background: #475569; }

.section-title { font-size: 1.35em; font-weight: 800; color: var(--navy); margin: 34px 0 4px; }
.section-desc { font-size: 0.9em; color: var(--muted); margin-bottom: 16px; }

.chart-grid { display: grid; gap: 22px; margin-bottom: 24px; }
.chart-grid.two { grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); }
.chart-grid.full { grid-template-columns: 1fr; }
.chart-card { background: var(--card); border-radius: 14px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); padding: 20px 22px; }
.chart-card h3 { font-size: 1.05em; color: var(--navy); font-weight: 800; margin-bottom: 4px; }
.chart-card .chart-sub { font-size: 0.82em; color: var(--muted); margin-bottom: 16px; }
.chart-canvas-wrap { position: relative; height: 340px; }
.chart-canvas-wrap.tall { height: 460px; }
.chart-canvas-wrap.short { height: 260px; }

.note-block {
    background: var(--card); border: 1px solid var(--border);
    border-left: 5px solid var(--accent);
    border-radius: 12px; padding: 18px 22px; margin: 26px 0;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    font-size: 0.92em; color: var(--text); line-height: 1.65;
}
.note-block strong { color: var(--accent-dark); }
.note-block a { color: var(--accent-dark); font-weight: 700; }

.eclipse-footer { background: var(--navy); color: #94a3b8; margin-top: 40px; padding: 0; text-align: left; font-size: 0.88em; line-height: 1.6; }
.sf-wrap { max-width: 1180px; margin: 0 auto; padding: 0 32px; }
.sf-grid { display: grid; grid-template-columns: 1.35fr 1fr 1.1fr 1fr; gap: 32px; padding: 46px 0 38px; }
.sf-logo { font-size: 1.55em; font-weight: 900; color: #7c3aed; letter-spacing: 1.5px; margin-bottom: 10px; }
.sf-fullname { color: #cbd5e1; font-weight: 600; line-height: 1.5; margin-bottom: 12px; }
.sf-argus { color: #94a3b8; margin-bottom: 12px; }
.sf-argus strong { color: #d4af37; }
.sf-mission { color: #94a3b8; margin-bottom: 12px; }
.sf-affil { color: #64748b; font-size: 0.92em; margin-bottom: 14px; }
.sf-star { display: inline-block; background: rgba(124,58,237,0.12); border: 1px solid rgba(124,58,237,0.35); color: #c4b5fd; padding: 7px 14px; border-radius: 8px; text-decoration: none; font-weight: 700; font-size: 0.9em; transition: background 0.15s; }
.sf-star:hover { background: rgba(124,58,237,0.25); }
.sf-head { color: #7c3aed; font-weight: 800; font-size: 0.78em; text-transform: uppercase; letter-spacing: 1.2px; margin-bottom: 13px; padding-bottom: 8px; border-bottom: 1px solid rgba(124,58,237,0.2); }
.sf-col ul { list-style: none; margin: 0; padding: 0; }
.sf-col li { margin-bottom: 9px; }
.sf-col a { color: #cbd5e1; text-decoration: none; font-weight: 500; border-bottom: 1px dotted rgba(203,213,225,0.3); transition: color 0.15s; }
.sf-col a:hover { color: #c4b5fd; border-bottom-color: #c4b5fd; }
.sf-note { color: #64748b; font-size: 0.88em; margin-top: 10px; }
.sf-band { background: rgba(255,255,255,0.03); border-top: 1px solid rgba(124,58,237,0.12); padding: 15px 0; }
.sf-band strong { color: #7c3aed; font-weight: 800; }
.sf-band a { color: #c4b5fd; text-decoration: none; font-weight: 600; }
.sf-band a:hover { text-decoration: underline; }
.sf-bottom { border-top: 1px solid rgba(124,58,237,0.15); margin-top: 2px; padding: 18px 0 26px; display: flex; justify-content: space-between; flex-wrap: wrap; gap: 8px 20px; align-items: baseline; }
.sf-legal { color: #64748b; font-size: 0.9em; }
.sf-legal a { color: #94a3b8; text-decoration: none; }
.sf-legal a:hover { color: #c4b5fd; }
@media (max-width: 1100px) { .sf-grid { grid-template-columns: 1fr 1fr; } }
@media (max-width: 900px) {
    .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .argus-nav .brand-tagline { max-width: 100%; }
    .argus-nav .brand-emoji { font-size: 3.6em; }
    .argus-nav .brand-name { font-size: 2.2em; }
    .chart-grid.two { grid-template-columns: 1fr; }
}
@media (max-width: 700px) {
    .page-header { padding: 28px 20px 24px; }
    main { padding: 20px 16px 40px; }
    .argus-nav { padding: 14px 16px; }
    .range-wrap input[type=range] { width: 140px; }
}
@media (max-width: 600px) {
    .sf-grid { grid-template-columns: 1fr; }
    .sf-bottom { flex-direction: column; text-align: center; }
}
"""

JS = """
const DATA = __DATA__;

const PALETTE = ['#7c3aed','#3b82f6','#06b6d4','#f59e0b','#dc2626','#ec4899',
                 '#14b8a6','#8b5cf6','#f97316','#0ea5e9','#84cc16','#a855f7'];
const PHYLO_COLORS = {
    'A':'#3b82f6','B1':'#60a5fa','B2':'#dc2626','D':'#ef4444',
    'C':'#f59e0b','E':'#fbbf24','F':'#f59e0b','G':'#fcd34d','Unknown':'#cbd5e1'
};
const ECO_COLORS = { 'Commensal':'#0ea5e9', 'Non-commensal':'#f97316', 'Unknown':'#cbd5e1' };

Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';
Chart.defaults.plugins.legend.labels.boxWidth = 12;
Chart.defaults.plugins.legend.labels.padding = 10;

let yearMin = DATA.year_min;
let yearMax = DATA.year_max;
const charts = {};

function inRange(y) { return y >= yearMin && y <= yearMax; }
function filterSeries(s) { return s.filter(r => inRange(r.year)); }
function shortLabel(s, n) { n = n || 22; s = String(s); return s.length <= n ? s : s.slice(0, n - 1) + '…'; }
function hexA(hex, a) {
    const n = parseInt(hex.slice(1), 16);
    return 'rgba(' + (n >> 16) + ',' + ((n >> 8) & 255) + ',' + (n & 255) + ',' + a + ')';
}

// ---- generic line/area chart ----
function lineChart(id, rows, keys, colors, opts) {
    opts = opts || {};
    const labels = rows.map(r => r.year);
    const datasets = keys.map(function(k, i) {
        const c = colors[k] || (k === 'Other' ? '#cbd5e1' : PALETTE[i % PALETTE.length]);
        return {
            label: k,
            data: rows.map(r => r[k] || 0),
            backgroundColor: opts.fill ? hexA(c, 0.55) : 'transparent',
            borderColor: opts.fill ? '#fff' : c,
            stack: 'a', fill: !!opts.fill,
            borderWidth: opts.fill ? 1 : 2, tension: 0.3,
            pointRadius: opts.fill ? 0 : 2, pointHoverRadius: 5,
        };
    });
    charts[id]?.destroy();
    charts[id] = new Chart(document.getElementById(id), {
        type: 'line',
        data: { labels: labels, datasets: datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            interaction: { mode: 'index', intersect: false },
            plugins: {
                legend: { position: 'top' },
                tooltip: opts.pct ? { callbacks: {
                    label: ctx => ctx.dataset.label + ': ' + ctx.parsed.y.toFixed(1) + '%',
                } } : {},
            },
            scales: {
                x: { grid: { display: false } },
                y: opts.pct
                    ? { stacked: !!opts.stack, beginAtZero: true, max: 100,
                        ticks: { callback: v => v + '%' }, grid: { color: '#f1f5f9' } }
                    : { stacked: !!opts.stack, beginAtZero: true, grid: { color: '#f1f5f9' } },
            },
            elements: { point: { radius: opts.fill ? 0 : 2, hoverRadius: 5 } },
        },
    });
}

// ---- stat cards ----
function renderStats() {
    const row = document.getElementById('stat-row');
    const withYear = DATA.total_with_year.toLocaleString();
    const pct = (DATA.total_with_year / DATA.total_all * 100).toFixed(0);
    const st131 = DATA.st131_trend.reduce((a, r) => a + r.n, 0).toLocaleString();
    const fullPct = DATA.total_with_year
        ? (DATA.n_full / DATA.total_with_year * 100).toFixed(1) + '%'
        : '—';
    const cards = [
        { v: withYear, l: 'Genomes with year' },
        { v: pct + '%', l: 'Year coverage' },
        { v: DATA.year_min + '–' + DATA.year_max, l: 'Year range' },
        { v: DATA.top_sts.length.toString(), l: 'Top STs tracked' },
        { v: DATA.n_full.toLocaleString(), l: 'Typing-complete (' + fullPct + ')' },
        { v: st131, l: 'ST131 genomes' },
    ];
    row.innerHTML = cards.map(c =>
        '<div class="stat-card"><div class="value">' + c.v + '</div><div class="label">' + escLabel(c.l) + '</div></div>'
    ).join('');
}

function escLabel(s) {
    return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
}

// ---- section 1: geography & epidemic signal ----
const REGION_COLORS = {};
DATA.regions.forEach((r, i) => { REGION_COLORS[r] = PALETTE[i % PALETTE.length]; });

function renderRegion() {
    lineChart('chartRegion', filterSeries(DATA.region_share), DATA.regions, REGION_COLORS,
              { fill: true, stack: true, pct: true });
}

function renderSt131() {
    const rows = filterSeries(DATA.st131_trend);
    charts.chartSt131?.destroy();
    charts.chartSt131 = new Chart(document.getElementById('chartSt131'), {
        type: 'line',
        data: {
            labels: rows.map(r => r.year),
            datasets: [{
                label: 'ST131 % of typed genomes',
                data: rows.map(r => r.pct),
                borderColor: '#dc2626',
                backgroundColor: 'rgba(220,38,38,0.15)',
                borderWidth: 2.5, pointRadius: 3, pointHoverRadius: 6,
                tension: 0.3, fill: true,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { display: false } },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, max: 100,
                     ticks: { callback: v => v + '%' }, grid: { color: '#f1f5f9' } },
            },
        },
    });
}

// ---- section 2: lineage composition ----
function renderPhylo() {
    lineChart('chartPhylo', filterSeries(DATA.ph_trend), DATA.phylos, PHYLO_COLORS,
              { fill: true, stack: true });
}

function renderEco() {
    lineChart('chartEco', filterSeries(DATA.eco_share), DATA.eco_keys, ECO_COLORS,
              { fill: true, stack: true, pct: true });
}

function renderSt() {
    lineChart('chartSt', filterSeries(DATA.st_trend), DATA.top_sts, {},
              { fill: false });
}

function renderSero() {
    const keys = DATA.top_seros.concat(['Other']);
    lineChart('chartSero', filterSeries(DATA.sero_trend), keys, {},
              { fill: true, stack: true });
}

function renderCh() {
    const keys = DATA.top_chs.concat(['Other']);
    lineChart('chartCh', filterSeries(DATA.ch_trend), keys, {},
              { fill: true, stack: true });
}

// ---- section 3: sources & data quality ----
function renderSource() {
    const keys = DATA.top_sources.concat(['Other']);
    lineChart('chartSource', filterSeries(DATA.source_trend), keys, {},
              { fill: true, stack: true });
}

function renderFull() {
    const rows = filterSeries(DATA.full_trend);
    charts.chartFull?.destroy();
    charts.chartFull = new Chart(document.getElementById('chartFull'), {
        type: 'line',
        data: {
            labels: rows.map(r => r.year),
            datasets: [{
                label: 'Typing-complete % of genomes',
                data: rows.map(r => r.pct),
                borderColor: '#7c3aed',
                backgroundColor: 'rgba(124,58,237,0.15)',
                borderWidth: 2.5, pointRadius: 3, pointHoverRadius: 6,
                tension: 0.3, fill: true,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { display: false } },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, max: 100,
                     ticks: { callback: v => v + '%' }, grid: { color: '#f1f5f9' } },
            },
        },
    });
}

function renderTotals() {
    const rows = filterSeries(DATA.totals);
    charts.chartTotals?.destroy();
    charts.chartTotals = new Chart(document.getElementById('chartTotals'), {
        type: 'bar',
        data: {
            labels: rows.map(r => r.year),
            datasets: [{
                label: 'Genomes',
                data: rows.map(r => r.n),
                backgroundColor: 'rgba(124,58,237,0.75)',
                hoverBackgroundColor: '#7c3aed',
                borderRadius: 4,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { display: false } },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
            },
        },
    });
}

function renderAll() {
    renderRegion();
    renderSt131();
    renderPhylo();
    renderEco();
    renderSt();
    renderSero();
    renderCh();
    renderSource();
    renderFull();
    renderTotals();
}

// ---- year controls ----
const yMinEl = document.getElementById('year-min');
const yMaxEl = document.getElementById('year-max');
const yLabel = document.getElementById('year-label');

function updateLabel() { yLabel.textContent = yearMin + ' – ' + yearMax; }

function onSlider() {
    let a = parseInt(yMinEl.value);
    let b = parseInt(yMaxEl.value);
    if (a > b) { const t = a; a = b; b = t; }
    yearMin = a; yearMax = b;
    updateLabel();
    renderAll();
    pushUrl();
}

yMinEl.addEventListener('input', onSlider);
yMaxEl.addEventListener('input', onSlider);

// ---- URL sync (?from=&to=) ----
function pushUrl() {
    const p = new URLSearchParams();
    if (yearMin !== DATA.year_min) p.set('from', yearMin);
    if (yearMax !== DATA.year_max) p.set('to', yearMax);
    const qs = p.toString();
    history.replaceState(null, '', qs ? '?' + qs : location.pathname);
}

function readUrl() {
    const p = new URLSearchParams(location.search);
    const f = parseInt(p.get('from') || '');
    const t = parseInt(p.get('to') || '');
    if (!isNaN(f)) yMinEl.value = f;
    if (!isNaN(t)) yMaxEl.value = t;
    if (!isNaN(f) && !isNaN(t) && f <= t) {
        yearMin = f; yearMax = t;
    }
}

document.getElementById('reset-filters').addEventListener('click', () => {
    yMinEl.value = DATA.year_min;
    yMaxEl.value = DATA.year_max;
    yearMin = DATA.year_min;
    yearMax = DATA.year_max;
    updateLabel();
    renderAll();
    pushUrl();
});

// ---- init ----
renderStats();
readUrl();
updateLabel();
renderAll();

// ---- footer date stamp (client-side -- determinism law) ----
(function () {
    var el = document.getElementById('generated-at');
    if (el) el.textContent = 'Updated ' + new Date().toISOString().slice(0, 10);
})();
"""


# ---------------------------------------------------------------------------
# HTML
# ---------------------------------------------------------------------------
def build_html(stats, out_path):
    accent     = MODULE_ACCENT
    stats_json = json.dumps(stats, ensure_ascii=False)
    css = CSS.replace("__ACCENT__", accent)
    js  = JS.replace("__DATA__", stats_json)

    ymin   = stats["year_min"]
    ymax   = stats["year_max"]
    n_meta = stats["total_all"]
    nav_html = render_nav(active="trends.html")

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Trends — ECLIPSE</title>
<meta name="description" content="Temporal trends across the ECLIPSE E. coli genomic surveillance resource: sequencing output, lineage composition, ST131 signal, and typing completeness over time.">
<style>
{css}
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">&#x1F311;</span>
        <span class="brand-text">
            <span class="brand-name"><span style="color:#6d28d9">E</span><span style="color:#7c3aed">C</span><span style="color:#8b5cf6">L</span><span style="color:#a78bfa">I</span><span style="color:#c4b5fd">P</span><span style="color:#ddd6fe">S</span><span style="color:#ede9fe">E</span></span>
            <span class="brand-tagline">E. coli Library for Integrated Pathogen Surveillance and Epidemiology</span>
        </span>
    </a>
    <div class="links">
        {nav_html}
    </div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="module-eyebrow">📈 TEMPORAL TRENDS</div>
        <h1>📈 Temporal Trends</h1>
        <div class="subtitle">{MODULE_SUBTITLE}</div>
        <div class="stat-row" id="stat-row"></div>
    </div>
</header>

<main>

    <div class="controls">
        <div class="range-wrap">
            <label for="year-min">Year range</label>
            <input type="range" id="year-min" min="{ymin}" max="{ymax}" value="{ymin}">
            <input type="range" id="year-max" min="{ymin}" max="{ymax}" value="{ymax}">
            <span class="year-label" id="year-label">{ymin} – {ymax}</span>
        </div>
        <button class="reset-btn" id="reset-filters">↺ Reset range</button>
    </div>

    <h2 class="section-title">🌍 Geography &amp; epidemic signal</h2>
    <p class="section-desc">Where sequencing output came from, and the rise and fall of the dominant extraintestinal lineage.</p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🌍 Region share of sequencing output</h3>
            <div class="chart-sub">Percent of genomes deposited per year, by region</div>
            <div class="chart-canvas-wrap"><canvas id="chartRegion"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🚨 ST131 share of typed genomes</h3>
            <div class="chart-sub">Dominant extraintestinal pathogenic lineage · % of ST-typed genomes</div>
            <div class="chart-canvas-wrap"><canvas id="chartSt131"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">🧬 Lineage composition</h2>
    <p class="section-desc">How the population structure of the collection changed year over year.</p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🧬 Year × Phylogroup</h3>
            <div class="chart-sub">Stacked area — Clermont A–G plus Unknown (lineage drift over time)</div>
            <div class="chart-canvas-wrap"><canvas id="chartPhylo"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🧬 Ecotype composition</h3>
            <div class="chart-sub">Commensal (A, B1, C) vs Non-commensal (B2, D, E, F, G) · % of genomes</div>
            <div class="chart-canvas-wrap"><canvas id="chartEco"></canvas></div>
        </div>
    </div>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>🏆 Top {len(stats['top_sts'])} sequence types over time</h3>
            <div class="chart-sub">Multi-line view of the most common STs across the whole collection</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSt"></canvas></div>
        </div>
    </div>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🧫 Top {len(stats['top_seros'])} serotypes over time</h3>
            <div class="chart-sub">Stacked area — O:H combinations plus Other</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSero"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🧬 Top {len(stats['top_chs'])} CH types over time</h3>
            <div class="chart-sub">Stacked area — fumC + fimH combinations plus Other</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartCh"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">💉 Sources &amp; data quality</h2>
    <p class="section-desc">Isolation sources, and how much of the collection carries all four typing schemes.</p>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>💉 Source composition over time</h3>
            <div class="chart-sub">Stacked area — top {len(stats['top_sources'])} source categories plus Other</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSource"></canvas></div>
        </div>
    </div>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>✅ 4-scheme typing completeness</h3>
            <div class="chart-sub">Genomes with ST + phylogroup + serotype + CH all assigned · % of genomes</div>
            <div class="chart-canvas-wrap short"><canvas id="chartFull"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>📦 Genomes per year</h3>
            <div class="chart-sub">Sequencing output — sparse years reflect sparse submission</div>
            <div class="chart-canvas-wrap short"><canvas id="chartTotals"></canvas></div>
        </div>
    </div>

    <div class="note-block">
        <strong>📊 Reading these trends</strong>
        <p>Charts use the collection-year field from NCBI BioSample; only genomes with a plausible
        year ({MIN_YEAR}–{MAX_YEAR_CAP} gate, actual range {ymin}–{ymax}) are shown. Sequencing output reflects real
        epidemiology plus deposition behaviour — a spike can mean a large study was published, not that
        infections surged. ST131 share is computed over ST-typed genomes only; typing completeness counts
        genomes with all four schemes (MLST, Clermont phylogroup, serotype, CH type) assigned.
        Per-genome interactive exploration lives on the <a href="statistics.html">Statistics</a> dashboard.</p>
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

<script src="{ASSETS_JS}"></script>
<script>
{js}
</script>
<style>
.argus-nav .brand {{
    display: flex; align-items: center; gap: 16px;
    text-decoration: none; flex-shrink: 0;
}}
.argus-nav .brand-emoji {{
    font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px #7c3aedaa); flex-shrink: 0;
}}
.argus-nav .brand-text {{ display: flex; flex-direction: column; gap: 2px; }}
.argus-nav .brand-name {{
    font-weight: 900; font-size: 3.45em; letter-spacing: 2px;
    color: var(--gold); line-height: 1;
}}
.argus-nav .brand-tagline {{
    font-size: 1.0em; font-weight: 400; color: #94a3b8;
    line-height: 1.15; max-width: 520px;
}}
@media (max-width: 900px){{.argus-nav .brand-tagline {{ max-width: 100%; }}
.argus-nav .brand-emoji {{ font-size: 2.4em; }}
.argus-nav .brand-name {{ font-size: 1.3em; }}}}

/* ---- canonical sf-* footer (violet; gold ONLY via var(--gold)) ---- */
.argus-footer {{ background: var(--navy); color: #94a3b8;
    margin-top: 40px; padding: 0; text-align: left; font-size: 0.88em;
    line-height: 1.6; border-top: 2px solid #7c3aed33; }}
.sf-wrap {{ max-width: 1180px; margin: 0 auto; padding: 0 32px; }}
.sf-grid {{ display: grid; grid-template-columns: 1.35fr 1fr 1.1fr 1fr;
    gap: 32px; padding: 46px 0 38px; }}
.sf-logo {{ font-size: 1.55em; font-weight: 900; color: var(--accent);
    letter-spacing: 1.5px; margin-bottom: 10px; }}
.sf-fullname {{ color: #cbd5e1; font-weight: 600; line-height: 1.5;
    margin-bottom: 12px; }}
.sf-mission {{ color: #94a3b8; margin-bottom: 12px; }}
.sf-affil {{ color: #64748b; font-size: 0.92em; margin-bottom: 14px; }}
.sf-star {{ display: inline-block; background: rgba(124,58,237,0.18);
    border: 1px solid rgba(196,181,252,0.35); color: #c4b5fd;
    padding: 7px 14px; border-radius: 8px; text-decoration: none;
    font-weight: 700; font-size: 0.9em; transition: background 0.15s; }}
.sf-star:hover {{ background: rgba(124,58,237,0.35); }}
.sf-argus {{ margin-top: 12px; color: var(--gold); font-weight: 700;
    font-size: 0.92em; }}
.sf-head {{ color: #c4b5fd; font-weight: 800; font-size: 0.78em;
    text-transform: uppercase; letter-spacing: 1.2px; margin-bottom: 13px;
    padding-bottom: 8px; border-bottom: 1px solid rgba(196,181,252,0.2); }}
.sf-col ul {{ list-style: none; margin: 0; padding: 0; }}
.sf-col li {{ margin-bottom: 9px; }}
.sf-col a {{ color: #cbd5e1; text-decoration: none; font-weight: 500;
    border-bottom: 1px dotted rgba(203,213,225,0.3); transition: color 0.15s; }}
.sf-col a:hover {{ color: #c4b5fd; border-bottom-color: #c4b5fd; }}
.sf-note {{ color: #64748b; font-size: 0.88em; margin-top: 10px; }}
.sf-band {{ background: rgba(255,255,255,0.03);
    border-top: 1px solid rgba(196,181,252,0.12); padding: 15px 0; }}
.sf-band strong {{ color: #c4b5fd; font-weight: 800; }}
.sf-band a {{ color: #c4b5fd; text-decoration: none; font-weight: 600; }}
.sf-band a:hover {{ text-decoration: underline; }}
.sf-bottom {{ border-top: 1px solid rgba(196,181,252,0.15); margin-top: 2px;
    padding: 18px 0 26px; display: flex; justify-content: space-between;
    flex-wrap: wrap; gap: 8px 20px; align-items: baseline; }}
.sf-legal {{ color: #64748b; font-size: 0.9em; }}
.sf-legal a {{ color: #94a3b8; text-decoration: none; }}
.sf-legal a:hover {{ color: #c4b5fd; }}
@media (max-width: 900px){{.sf-grid {{ grid-template-columns: 1fr 1fr; }}}}
@media (max-width: 600px){{.sf-grid {{ grid-template-columns: 1fr; }}
.sf-bottom {{ flex-direction: column; text-align: center; }}}}
</style>
</body>
</html>'''

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    return out_path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Generate the ECLIPSE temporal trends page")
    ap.add_argument("--mlst",       default=INPUTS["mlst"])
    ap.add_argument("--phylogroup", default=INPUTS["phylogroup"])
    ap.add_argument("--serotype",   default=INPUTS["serotype"])
    ap.add_argument("--chtyper",    default=INPUTS["chtyper"])
    ap.add_argument("--metadata",   default=METADATA_FILE)
    ap.add_argument("--ncbi-map",   default=NCBI_MAP_FILE)
    ap.add_argument("-o", "--output", default="../docs/trends.html")
    args = ap.parse_args()

    print("=" * 60)
    print("ECLIPSE TEMPORAL TRENDS GENERATOR (v0.1.0)")
    print("=" * 60)

    print(f"📖 Loading GCA↔GCF map from {args.ncbi_map}")
    gca2gcf = load_gca_gcf_map(Path(args.ncbi_map))

    print(f"📖 Loading metadata from {args.metadata}")
    meta = load_metadata(Path(args.metadata))
    print(f"   {len(meta):,} metadata records")

    print(f"📖 Loading MLST from {args.mlst}")
    mlst = load_mlst_map(Path(args.mlst))
    print(f"   {len(mlst):,} ST calls")

    print(f"📖 Loading phylogroups from {args.phylogroup}")
    phylo = load_phylo_map(Path(args.phylogroup))
    print(f"   {len(phylo):,} phylogroup calls")

    print(f"📖 Loading serotypes from {args.serotype}")
    sero = load_serotype_map(Path(args.serotype))
    print(f"   {len(sero):,} serotype calls")

    print(f"📖 Loading CHTyper from {args.chtyper}")
    cht = load_chtyper_map(Path(args.chtyper))
    print(f"   {len(cht):,} CH calls")

    print("📊 Aggregating by year...")
    by_year = build_by_year(meta, gca2gcf, mlst, phylo, sero, cht)

    print("📊 Computing trends...")
    stats = compute_stats(by_year, len(meta))
    if "error" in stats:
        print(f"❌ {stats['error']}")
        return
    cov = f" ({stats['total_with_year'] / stats['total_all'] * 100:.0f}% of {stats['total_all']:,})" if stats["total_all"] else ""
    print(f"   {stats['total_with_year']:,} genomes with valid year{cov}")
    print(f"   Year range: {stats['year_min']} – {stats['year_max']}")
    print(f"   Typing-complete (4/4): {stats['n_full']:,}")
    print(f"   Regions: {len(stats['regions'])} · "
          f"Top STs: {len(stats['top_sts'])} · "
          f"Top serotypes: {len(stats['top_seros'])} · "
          f"Top CH types: {len(stats['top_chs'])}")

    print("🎨 Building HTML...")
    out_path = Path(args.output).resolve()
    build_html(stats, out_path)
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    print("   Regenerate: python3 generate_trends.py")
    print("   Then hard-refresh trends.html (Ctrl+Shift+R).")


if __name__ == "__main__":
    main()

# BRAND-FIX-v1: ECLIPSE brand name is plain text + var(--accent)

# SF-HARMONY-v1: brand/footer transplanted verbatim from generate_mlst.py
