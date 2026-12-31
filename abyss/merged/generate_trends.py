#!/usr/bin/env python3
"""
generate_trends.py — ABYSS temporal trends page.

Reads:   abyss_metadata.tsv, mlst_all.tsv, kaptive_all.tsv, amr_all.tsv
Writes:  trends.html  (default: ../docs/trends.html)

Charts (all year-filterable, URL-synced):
  1. Genomes sequenced per year
  2. Continent share of sequencing output (stacked)
  3. International clone share over time (top 8 ICs + Other, stacked)
  4. IC2 share over time (3-year rolling average)
  5. Top Pasteur STs over time
  6. Top KL (Kaptive 3) types over time
  7. Carbapenemase carriage over time (OXA-23/24-40/58/143, NDM, IMP, VIM, KPC)
  8. Source composition over time (top 8 + Other, stacked)

Adapted from the SAURUS trends architecture (Brown Beckley).
Typing: Pasteur MLST + IC (PubMLST), Kaptive 3 KL/OCL (Stanton et al.,
Microb Genom 2025), gene layer Shelenkov et al. Data 2024 / AcinetoScope
(Sci Rep 2026, doi:10.1038/s41598-026-70189-y).

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import argparse
import re
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

_GENERATED_AT = datetime.now().strftime('%Y-%m-%d %H:%M')

# =========================================================================
# CONFIG
# =========================================================================
MODULE_ACCENT = "#0d9488"

METADATA_FILE = "abyss_metadata.tsv"
MLST_FILE     = "mlst_all.tsv"
KAPTIVE_FILE  = "kaptive_all.tsv"
CAPSULE_FILE  = "kaptive_all.tsv"   # legacy fallback
AMR_FILE      = "amr_all.tsv"

MIN_YEAR = 1950
MAX_YEAR = datetime.now().year

TOP_ICS  = 8
TOP_STS  = 8
TOP_KLS  = 8
TOP_SOURCES = 8

CONTINENTS = ["Africa", "Asia", "Europe", "North America",
              "South America", "Oceania", "Other/Unknown"]

CONTINENT_MAP = {
    "usa": "North America", "united states": "North America",
    "uk": "Europe", "united kingdom": "Europe", "england": "Europe",
    "russian federation": "Europe", "viet nam": "Asia",
    "czech republic": "Europe", "south korea": "Asia",
    "republic of korea": "Asia", "turkey": "Asia",
}
# =========================================================================

NA_SET = {"", "—", "-", "?", "na", "nd", "n/a", "none", "nan", "null",
          "not assigned", "not determined", "not collected", "not provided",
          "not applicable", "not known", "not available", "unknown", "missing"}

# Carbapenemase families — matched case-insensitively against the gene string.
# Intrinsic OXA-51-like and ADC cephalosporinases are NOT carbapenemases.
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


def continent(country, region):
    if region and region not in NA_SET:
        return region
    return CONTINENT_MAP.get(str(country or "").strip().lower(), "Other/Unknown")


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------
def load_metadata(path):
    """{acc: {country, region, source, host, year}}"""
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
    """{acc: {"st": …, "ic": …}}"""
    out = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        rd = csv.DictReader(f, delimiter="\t")
        c_acc = _find_col(rd.fieldnames, "accession", "Accession")
        c_st  = _find_col(rd.fieldnames, "ST_pasteur", "Pasteur_ST", "ST")
        c_ic  = _find_col(rd.fieldnames, "IC", "ic")
        for r in rd:
            acc = normalize_acc(r.get(c_acc) or "")
            if not acc:
                continue
            out[acc] = {"st": clean_st(r.get(c_st) or ""), "ic": clean_ic(r.get(c_ic) or "")}
    return out


def load_kl(path):
    """{acc: KL} — Kaptive 3 with legacy fallback."""
    out = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        rd = csv.DictReader(f, delimiter="\t")
        c_acc = _find_col(rd.fieldnames, "accession", "Accession")
        c_kl  = _find_col(rd.fieldnames, "KL_locus", "KL_type")
        for r in rd:
            acc = normalize_acc(r.get(c_acc) or "")
            if not acc:
                continue
            kl = _typed(r.get(c_kl) or "")
            if kl:
                out[acc] = kl
    return out


def load_carriage(path):
    """{acc: set(family)} for carbapenemase families + has-AMR flag."""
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
            entry = out.setdefault(acc, set())
            entry.add("__ANY__")
            for fam, rx in CARBA_FAMILIES:
                if rx.search(g):
                    entry.add(fam)
    return out, n_rows


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------
def build_by_year(meta, mlst, kl, carra):
    by_year = defaultdict(lambda: {
        "total": 0, "ic": Counter(), "st": Counter(), "kl": Counter(),
        "source": Counter(), "continent": Counter(), "carba": Counter(),
        "amr_any": 0,
    })
    for acc, m in meta.items():
        y = m.get("year", "")
        if not y.isdigit():
            continue
        yi = int(y)
        if not (MIN_YEAR <= yi <= MAX_YEAR):
            continue
        slot = by_year[yi]
        slot["total"] += 1
        slot["source"][m.get("source") or "Unknown"] += 1
        slot["continent"][continent(m.get("country", ""), m.get("region", ""))] += 1

        t = mlst.get(acc, {})
        if t.get("ic"):
            slot["ic"][t["ic"]] += 1
        if t.get("st"):
            slot["st"][t["st"]] += 1
        if acc in kl:
            slot["kl"][kl[acc]] += 1

        fams = carra.get(acc)
        if fams:
            slot["amr_any"] += 1
            for fam in fams:
                if fam != "__ANY__":
                    slot["carba"][fam] += 1
    return by_year


def compute_stats(by_year, meta):
    years = sorted(by_year.keys())
    if not years:
        return {"error": "no genomes with a valid collection year"}

    total_with_year = sum(by_year[y]["total"] for y in years)

    # ---- genomes per year ----
    genomes_per_year = [{"year": y, "n": by_year[y]["total"]} for y in years]

    # ---- continent share (%) ----
    cont_share = []
    for y in years:
        total = sum(by_year[y]["continent"].values()) or 1
        entry = {"year": y}
        for c in CONTINENTS:
            entry[c] = round(by_year[y]["continent"].get(c, 0) / total * 100, 2)
        cont_share.append(entry)

    # ---- IC2 share (3-year rolling) ----
    ic2_trend = []
    for y in years:
        window = [by_year[yy] for yy in range(y - 1, y + 2) if yy in by_year]
        ic2 = sum(s["ic"].get("IC2", 0) for s in window)
        typed = sum(sum(s["ic"].values()) for s in window)
        ic2_trend.append({"year": y, "ic2_pct": round(ic2 / typed * 100, 1) if typed else 0,
                          "n": typed})

    # ---- IC share stacked (top N + Other) ----
    def top_of(key, n):
        c = Counter()
        for slot in by_year.values():
            c.update(slot[key])
        return [k for k, _ in c.most_common(n)]

    top_ics = top_of("ic", TOP_ICS)
    top_sts = top_of("st", TOP_STS)
    top_kls = top_of("kl", TOP_KLS)
    top_src = top_of("source", TOP_SOURCES)

    def stacked(key, top_keys):
        out = []
        for y in years:
            entry = {"year": y}
            for k in top_keys:
                entry[k] = by_year[y][key].get(k, 0)
            entry["Other"] = sum(n for k, n in by_year[y][key].items() if k not in top_keys)
            out.append(entry)
        return out

    ic_trend     = stacked("ic", top_ics)
    source_trend = stacked("source", top_src)

    # ---- line series ----
    def line(key, top_keys):
        out = []
        for y in years:
            entry = {"year": y}
            for k in top_keys:
                entry[k] = by_year[y][key].get(k, 0)
            out.append(entry)
        return out

    st_trend = line("st", top_sts)
    kl_trend = line("kl", top_kls)

    # ---- carbapenemase carriage (% of that year's genomes) ----
    fams_present = Counter()
    for slot in by_year.values():
        fams_present.update(slot["carba"])
    carba_fams = [f for f, _ in fams_present.most_common()] or \
                 [f for f, _ in CARBA_FAMILIES]
    carba_trend = []
    for y in years:
        total = by_year[y]["total"] or 1
        entry = {"year": y}
        for fam in carba_fams:
            entry[fam] = round(by_year[y]["carba"].get(fam, 0) / total * 100, 2)
        entry["_any"] = round(by_year[y]["amr_any"] / total * 100, 2)
        carba_trend.append(entry)

    return {
        "total_with_year": total_with_year,
        "total_all": len(meta),
        "year_min": years[0],
        "year_max": years[-1],
        "years": years,
        "genomes_per_year": genomes_per_year,
        "continents": CONTINENTS,
        "cont_share": cont_share,
        "top_ics": top_ics,
        "ic_trend": ic_trend,
        "ic2_trend": ic2_trend,
        "top_sts": top_sts,
        "st_trend": st_trend,
        "top_kls": top_kls,
        "kl_trend": kl_trend,
        "carba_fams": carba_fams,
        "carba_trend": carba_trend,
        "top_sources": top_src,
        "source_trend": source_trend,
    }


# ---------------------------------------------------------------------------
# CSS
# ---------------------------------------------------------------------------
CSS = r"""
:root { --gold:#d4af37; --navy:#0a1628; --navy-2:#1e293b; --accent:__ACCENT__;
        --bg:#f8fafc; --card:#fff; --text:#1e293b; --muted:#64748b; --border:#e2e8f0; }
* { margin:0; padding:0; box-sizing:border-box; }
body { font-family:'Inter',-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;
       background:var(--bg); color:var(--text); line-height:1.5; }

.argus-nav { background:var(--navy); color:white; padding:20px 32px;
    display:flex; align-items:center; justify-content:space-between; gap:24px;
    box-shadow:0 2px 12px rgba(0,0,0,0.15); position:sticky; top:0; z-index:100;
    border-bottom:2px solid #0d948844; }
.argus-nav .brand { display:flex; align-items:center; gap:20px; text-decoration:none; flex-shrink:0; }
.argus-nav .brand-emoji { font-size:5.6em; line-height:1;
    filter:drop-shadow(0 0 14px #0d9488aa); flex-shrink:0; }
.argus-nav .brand-text { display:flex; flex-direction:column; gap:3px; }
.argus-nav .brand-name { font-weight:900; font-size:3.45em; letter-spacing:2px;
    color:var(--gold); line-height:1; }
.argus-nav .brand-tagline { font-size:1em; font-weight:400; color:#94a3b8;
    line-height:1.15; max-width:520px; }
.argus-nav .links { display:flex; gap:3px; align-items:center; flex-wrap:wrap; }
.argus-nav .links a { color:#cbd5e1; text-decoration:none;
    padding:7px 12px; border-radius:6px; font-size:0.84em; font-weight:500;
    transition:all 0.15s; white-space:nowrap; }
.argus-nav .links a:hover { background:rgba(255,255,255,0.08); color:white; }
.argus-nav .links a.active { background:var(--accent); color:white; font-weight:700;
    box-shadow:0 3px 10px #0d948866; }

.page-header {
    background:
        radial-gradient(circle at 20% 30%, #0d948826 0%, transparent 55%),
        radial-gradient(circle at 80% 70%, #06b6d41a 0%, transparent 45%),
        linear-gradient(135deg, #0a1628 0%, #042f2e 55%, #134e4a 100%);
    color:white; padding:44px 32px 36px;
    position:relative; overflow:hidden; }
.page-header::before { content:''; position:absolute; inset:0;
    background-image:radial-gradient(circle,rgba(255,255,255,0.08) 1px,transparent 1px);
    background-size:36px 36px; opacity:0.6; pointer-events:none; }
.page-header h1 { font-size:2.6em; margin-bottom:6px; font-weight:900;
    letter-spacing:-0.5px; line-height:1.1; position:relative; z-index:1; }
.page-header .subtitle { color:#cbd5e1; font-size:1.05em; margin-bottom:26px;
    max-width:900px; position:relative; z-index:1; }
.stat-row { display:grid;
    grid-template-columns:repeat(auto-fit,minmax(150px,1fr));
    gap:12px; max-width:1500px; position:relative; z-index:1; }
.stat-card { background:rgba(255,255,255,0.055);
    border:1px solid rgba(255,255,255,0.1);
    border-radius:10px; padding:14px 16px;
    backdrop-filter:blur(8px); }
.stat-card .value { font-size:1.65em; font-weight:900; color:white;
    line-height:1.1; letter-spacing:-0.5px; }
.stat-card .label { font-size:0.74em; color:#cbd5e1;
    text-transform:uppercase; letter-spacing:0.6px;
    margin-top:4px; font-weight:600; }

main { max-width:1500px; margin:0 auto; padding:28px 32px 60px; }

.controls { background:var(--card); border-radius:12px; padding:16px 20px;
    border:1px solid var(--border); box-shadow:0 2px 8px rgba(0,0,0,0.04);
    margin-bottom:24px; display:flex; flex-wrap:wrap; gap:16px; align-items:center; }
.range-wrap { display:flex; align-items:center; gap:10px; font-size:0.88em;
    color:var(--muted); font-weight:600; }
.range-wrap input[type=range] { width:220px; accent-color:var(--accent); }
.range-wrap .year-label { font-family:'SF Mono',Monaco,monospace; font-weight:700;
    color:var(--text); font-size:0.95em; min-width:100px; }
.reset-btn { padding:9px 16px; border:none; border-radius:8px; background:#64748b;
    color:white; font-weight:600; cursor:pointer; font-family:inherit; margin-left:auto; }
.reset-btn:hover { background:#475569; }

.chart-grid { display:grid; gap:22px; margin-bottom:24px; }
.chart-grid.two { grid-template-columns:repeat(auto-fit,minmax(440px,1fr)); }
.chart-grid.full { grid-template-columns:1fr; }
.chart-card { background:var(--card); border-radius:14px; border:1px solid var(--border);
    box-shadow:0 2px 8px rgba(0,0,0,0.04); padding:20px 22px; }
.chart-card h3 { font-size:1.05em; color:var(--navy); font-weight:800; margin-bottom:4px; }
.chart-card .chart-sub { font-size:0.82em; color:var(--muted); margin-bottom:16px; }
.chart-canvas-wrap { position:relative; height:340px; }
.chart-canvas-wrap.tall { height:460px; }

.note-block { background:linear-gradient(135deg,#f0fdfa 0%,#ccfbf1 100%);
    border-left:6px solid var(--accent); border-radius:12px; padding:18px 22px;
    margin:24px 0; color:#134e4a; font-size:0.92em; line-height:1.6; }
.note-block strong { color:#115e59; }
.note-block a { color:#0f766e; font-weight:700; }

.argus-footer { background:var(--navy); color:#94a3b8; padding:40px 32px;
    text-align:center; font-size:0.88em; border-top:2px solid #0d948833; }
.argus-footer .footer-line { margin:8px 0; }
.argus-footer a { color:var(--gold); text-decoration:none; font-weight:600; }
.argus-footer a:hover { text-decoration:underline; }
.argus-footer .full-name { color:#cbd5e1; font-size:1em;
    letter-spacing:0.2px; margin-bottom:14px; }
.argus-footer .full-name strong { color:var(--gold); }

@media (max-width:900px) {
    .argus-nav { flex-direction:column; align-items:flex-start; gap:12px; }
    .argus-nav .brand-tagline { max-width:100%; }
    .argus-nav .brand-emoji { font-size:3.6em; }
    .argus-nav .brand-name { font-size:2.2em; }
    .chart-grid.two { grid-template-columns:1fr; }
}
@media (max-width:700px) {
    .page-header { padding:28px 20px 24px; }
    main { padding:20px 16px 40px; }
    .argus-nav { padding:14px 16px; }
    .range-wrap input[type=range] { width:140px; }
}
"""

# ---------------------------------------------------------------------------
# NAV — canonical 15 links, root mode (Trends active)
# ---------------------------------------------------------------------------
NAV = [
    ("index.html",         "Home",       False),
    ("pages/mlst.html",    "MLST",       False),
    ("pages/capsule.html", "Capsule",    False),
    ("master.html",        "Master",     False),
    ("pages/amr.html",     "AMR",        False),
    ("pages/vfdb.html",    "Virulence",  False),
    ("pages/plasmid.html", "Plasmid",    False),
    ("statistics.html",    "Statistics", False),
    ("geography.html",     "Geography",  False),
    ("trends.html",        "Trends",     True),
    ("compare.html",       "Compare",    False),
    ("lineages.html",      "Lineages",   False),
    ("downloads.html",     "Downloads",  False),
    ("manual.html",        "CLI Manual", False),
    ("about.html",         "About",      False),
]

BRAND_NAME_HTML = (
    '<span style="color:#0d9488">A</span>'
    '<span style="color:#14b8a6">B</span>'
    '<span style="color:#06b6d4">Y</span>'
    '<span style="color:#0891b2">S</span>'
    '<span style="color:#155e75">S</span>'
)

# ---------------------------------------------------------------------------
# JS
# ---------------------------------------------------------------------------
JS = r"""
const DATA = __STATS_JSON__;

const PALETTE = ['#3b82f6','#10b981','#f59e0b','#dc2626','#8b5cf6','#14b8a6',
                 '#ec4899','#6366f1','#f97316','#06b6d4','#84cc16','#a855f7'];
const CONT_COLORS = {
    'Africa':'#f59e0b','Asia':'#dc2626','Europe':'#3b82f6',
    'North America':'#10b981','South America':'#8b5cf6',
    'Oceania':'#14b8a6','Other/Unknown':'#94a3b8'
};
const CARBA_COLORS = {
    'OXA-23-like':'#dc2626','OXA-24/40-like':'#f59e0b','OXA-58-like':'#8b5cf6',
    'OXA-143-like':'#ec4899','NDM':'#3b82f6','IMP':'#10b981',
    'VIM':'#06b6d4','KPC':'#f97316'
};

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

function renderStats() {
    const row = document.getElementById('stat-row');
    const withYear = DATA.total_with_year.toLocaleString();
    const pct = (DATA.total_with_year / DATA.total_all * 100).toFixed(0);
    const lastIc2 = DATA.ic2_trend.length ? DATA.ic2_trend[DATA.ic2_trend.length - 1].ic2_pct : 0;
    const cards = [
        { v: withYear, l: 'Genomes with year' },
        { v: pct + '%', l: 'Coverage' },
        { v: DATA.year_min + '–' + DATA.year_max, l: 'Year range' },
        { v: DATA.top_ics.length.toString(), l: 'ICs tracked' },
        { v: DATA.top_sts.length.toString(), l: 'Top STs tracked' },
        { v: DATA.carba_fams.length.toString(), l: 'Carbapenemase families' },
    ];
    row.innerHTML = cards.map(c =>
        '<div class="stat-card"><div class="value">' + c.v + '</div><div class="label">' + c.l + '</div></div>'
    ).join('');
}

function renderGenomesPerYear() {
    const rows = filterSeries(DATA.genomes_per_year);
    charts.gpy?.destroy();
    charts.gpy = new Chart(document.getElementById('chartGpy'), {
        type: 'bar',
        data: {
            labels: rows.map(r => r.year),
            datasets: [{
                label: 'Genomes',
                data: rows.map(r => r.n),
                backgroundColor: 'rgba(13,148,136,0.55)',
                hoverBackgroundColor: '#0d9488',
                borderWidth: 0,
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

function renderContinentShare() {
    const rows = filterSeries(DATA.cont_share);
    const labels = rows.map(r => r.year);
    const datasets = DATA.continents.map(c => ({
        label: c,
        data: rows.map(r => r[c] || 0),
        backgroundColor: CONT_COLORS[c] || '#94a3b8',
        stack: 'cont', fill: true, borderWidth: 1, borderColor: '#fff',
    }));
    charts.cont?.destroy();
    charts.cont = new Chart(document.getElementById('chartContinentShare'), {
        type: 'line',
        data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: {
                legend: { position: 'top' },
                tooltip: { callbacks: { label: ctx => ctx.dataset.label + ': ' + ctx.parsed.y.toFixed(1) + '%' } },
            },
            scales: {
                x: { grid: { display: false } },
                y: { stacked: true, beginAtZero: true, max: 100,
                      ticks: { callback: v => v + '%' }, grid: { color: '#f1f5f9' } },
            },
            elements: { point: { radius: 0, hoverRadius: 5 } },
        },
    });
}

function renderIc() {
    const rows = filterSeries(DATA.ic_trend);
    const labels = rows.map(r => r.year);
    const datasets = DATA.top_ics.map((ic, i) => ({
        label: ic,
        data: rows.map(r => r[ic] || 0),
        backgroundColor: PALETTE[i % PALETTE.length],
        stack: 'ic', fill: true, borderWidth: 1, borderColor: '#fff',
    }));
    datasets.push({
        label: 'Other / untyped',
        data: rows.map(r => r.Other || 0),
        backgroundColor: '#cbd5e1',
        stack: 'ic', fill: true, borderWidth: 1, borderColor: '#fff',
    });
    charts.ic?.destroy();
    charts.ic = new Chart(document.getElementById('chartIc'), {
        type: 'line',
        data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { position: 'top' } },
            scales: {
                x: { grid: { display: false } },
                y: { stacked: true, beginAtZero: true, grid: { color: '#f1f5f9' } },
            },
            elements: { point: { radius: 0, hoverRadius: 5 } },
        },
    });
}

function renderIc2() {
    const rows = filterSeries(DATA.ic2_trend);
    charts.ic2?.destroy();
    charts.ic2 = new Chart(document.getElementById('chartIc2'), {
        type: 'line',
        data: {
            labels: rows.map(r => r.year),
            datasets: [{
                label: 'IC2 % (3-year avg)',
                data: rows.map(r => r.ic2_pct),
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
                y: { beginAtZero: true, max: 100,
                      ticks: { callback: v => v + '%' }, grid: { color: '#f1f5f9' } },
                x: { grid: { display: false } },
            },
        },
    });
}

function renderSt() {
    const rows = filterSeries(DATA.st_trend);
    const labels = rows.map(r => r.year);
    const datasets = DATA.top_sts.map((st, i) => ({
        label: st,
        data: rows.map(r => r[st] || 0),
        borderColor: PALETTE[i % PALETTE.length],
        backgroundColor: 'transparent',
        borderWidth: 2, tension: 0.3, pointRadius: 2, pointHoverRadius: 5,
    }));
    charts.st?.destroy();
    charts.st = new Chart(document.getElementById('chartSt'), {
        type: 'line',
        data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { position: 'top' } },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
            },
        },
    });
}

function renderKl() {
    const rows = filterSeries(DATA.kl_trend);
    const labels = rows.map(r => r.year);
    const datasets = DATA.top_kls.map((kl, i) => ({
        label: shortLabel(kl, 18),
        data: rows.map(r => r[kl] || 0),
        borderColor: PALETTE[i % PALETTE.length],
        backgroundColor: 'transparent',
        borderWidth: 2, tension: 0.3, pointRadius: 2, pointHoverRadius: 5,
    }));
    charts.kl?.destroy();
    charts.kl = new Chart(document.getElementById('chartKl'), {
        type: 'line',
        data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { position: 'top' } },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
            },
        },
    });
}

function renderCarba() {
    const rows = filterSeries(DATA.carba_trend);
    const labels = rows.map(r => r.year);
    const datasets = DATA.carba_fams.map((fam, i) => ({
        label: fam,
        data: rows.map(r => r[fam] || 0),
        borderColor: CARBA_COLORS[fam] || PALETTE[i % PALETTE.length],
        backgroundColor: 'transparent',
        borderWidth: 2, tension: 0.3, pointRadius: 2, pointHoverRadius: 5,
    }));
    charts.carba?.destroy();
    charts.carba = new Chart(document.getElementById('chartCarba'), {
        type: 'line',
        data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: {
                legend: { position: 'top' },
                tooltip: { callbacks: { label: ctx => ctx.dataset.label + ': ' + ctx.parsed.y.toFixed(1) + '% of genomes' } },
            },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, ticks: { callback: v => v + '%' }, grid: { color: '#f1f5f9' } },
            },
        },
    });
}

function renderSource() {
    const rows = filterSeries(DATA.source_trend);
    const labels = rows.map(r => r.year);
    const datasets = DATA.top_sources.map((s, i) => ({
        label: shortLabel(s, 18),
        data: rows.map(r => r[s] || 0),
        backgroundColor: PALETTE[i % PALETTE.length],
        stack: 'src', fill: true, borderWidth: 1, borderColor: '#fff',
    }));
    datasets.push({
        label: 'Other',
        data: rows.map(r => r.Other || 0),
        backgroundColor: '#cbd5e1',
        stack: 'src', fill: true, borderWidth: 1, borderColor: '#fff',
    });
    charts.src?.destroy();
    charts.src = new Chart(document.getElementById('chartSource'), {
        type: 'line',
        data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { position: 'top' } },
            scales: {
                x: { grid: { display: false } },
                y: { stacked: true, beginAtZero: true, grid: { color: '#f1f5f9' } },
            },
            elements: { point: { radius: 0, hoverRadius: 5 } },
        },
    });
}

function renderAll() {
    renderGenomesPerYear();
    renderContinentShare();
    renderIc();
    renderIc2();
    renderSt();
    renderKl();
    renderCarba();
    renderSource();
}

// ---------- year controls ----------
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

// ---------- URL sync ----------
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

// ---------- init ----------
renderStats();
readUrl();
updateLabel();
renderAll();
"""

# ---------------------------------------------------------------------------
# HTML TEMPLATE
# ---------------------------------------------------------------------------
HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Trends — ABYSS</title>
<style>
__CSS__
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">🌊</span>
        <span class="brand-text">
            <span class="brand-name">__BRAND__</span>
            <span class="brand-tagline">Acinetobacter baumannii Yielding Surveillance System</span>
        </span>
    </a>
    <div class="links">__NAV__</div>
</nav>

<header class="page-header">
    <h1>📈 Temporal Trends</h1>
    <div class="subtitle">How the collection, international clones, and carbapenemase carriage change over time</div>
    <div class="stat-row" id="stat-row"></div>
</header>

<main>

    <div class="controls">
        <div class="range-wrap">
            <label for="year-min">Year range</label>
            <input type="range" id="year-min" min="__YMIN__" max="__YMAX__" value="__YMIN__">
            <input type="range" id="year-max" min="__YMIN__" max="__YMAX__" value="__YMAX__">
            <span class="year-label" id="year-label">__YMIN__ – __YMAX__</span>
        </div>
        <button class="reset-btn" id="reset-filters">↺ Reset range</button>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🧬 Genomes sequenced per year</h3>
            <div class="chart-sub">Collection year from NCBI BioSample</div>
            <div class="chart-canvas-wrap"><canvas id="chartGpy"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🌍 Continent share of sequencing output</h3>
            <div class="chart-sub">Percent of genomes deposited per year, by continent</div>
            <div class="chart-canvas-wrap"><canvas id="chartContinentShare"></canvas></div>
        </div>
    </div>

    <div class="chart-grid full">
        <div class="chart-card">
            <h3>👑 International clone share over time</h3>
            <div class="chart-sub">Stacked area — top 8 ICs plus Other/untyped (Pasteur MLST)</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartIc"></canvas></div>
        </div>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🦠 IC2 share over time</h3>
            <div class="chart-sub">3-year rolling average — the global clone</div>
            <div class="chart-canvas-wrap"><canvas id="chartIc2"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>💊 Carbapenemase carriage over time</h3>
            <div class="chart-sub">% of that year's genomes carrying each family — OXA-51 intrinsic excluded</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartCarba"></canvas></div>
        </div>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🧬 Top Pasteur STs over time</h3>
            <div class="chart-sub">Top 8 sequence types by total count</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSt"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🛡️ Top KL types over time</h3>
            <div class="chart-sub">Kaptive 3 K-locus — top 8 by total count</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartKl"></canvas></div>
        </div>
    </div>

    <div class="chart-grid full">
        <div class="chart-card">
            <h3>💉 Source composition over time</h3>
            <div class="chart-sub">Stacked area — top 8 isolation sources plus Other</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSource"></canvas></div>
        </div>
    </div>

    <div class="note-block">
        <strong>📊 Reading these trends</strong>
        <p>Charts use the collection year from NCBI BioSample; only genomes with a plausible year
        (1950–present) are shown. IC assignment follows Pasteur MLST; KL typing uses
        <strong>Kaptive 3</strong> (Stanton TD, Holt KE, Wyres KL et al. <em>Microb Genom</em> 2025;11(6):001428).
        Carbapenemase families are detected from the AMR gene layer — intrinsic
        <em>bla<sub>OXA-51-like</sub></em> is excluded. Sequencing output reflects real epidemiology
        plus deposition behaviour: a spike can mean a large study was published, not that infections
        surged. The 3-year rolling average smooths submitter noise on IC2 share.</p>
    </div>

</main>

<style>
/* ── Comprehensive footer v1 (SAURUS layout, teal/white) ── */
.argus-footer{background:linear-gradient(160deg,#042f2e 0%,#0a1628 100%);color:#a7f3d0;margin-top:40px;padding:0;text-align:left;font-size:0.88em;line-height:1.6;}
.argus-footer a{color:#cbd5e1;text-decoration:none;}
.argus-footer .sf-star{display:inline-block;background:rgba(13,148,136,0.15);border:1px solid rgba(94,234,212,0.35);color:#5eead4;padding:7px 14px;border-radius:8px;text-decoration:none;font-weight:700;font-size:0.9em;transition:background 0.15s;}
.argus-footer .sf-star:hover{background:rgba(13,148,136,0.3);}
.sf-wrap{max-width:1180px;margin:0 auto;padding:0 32px;}
.sf-grid{display:grid;grid-template-columns:1.35fr 1fr 1.1fr 1fr;gap:32px;padding:46px 0 38px;}
.sf-logo{font-size:1.55em;font-weight:900;color:#5eead4;letter-spacing:1.5px;margin-bottom:10px;}
.sf-fullname{color:#e2e8f0;font-weight:600;line-height:1.5;margin-bottom:12px;}
.sf-mission{color:#94a3b8;margin-bottom:12px;}
.sf-mission em{color:#cbd5e1;font-style:italic;}
.sf-affil{color:#64748b;font-size:0.92em;margin-bottom:14px;}
.sf-head{color:#5eead4;font-weight:800;font-size:0.78em;text-transform:uppercase;letter-spacing:1.2px;margin-bottom:13px;padding-bottom:8px;border-bottom:1px solid rgba(94,234,212,0.2);}
.sf-col ul{list-style:none;margin:0;padding:0;}
.sf-col li{margin-bottom:9px;}
.sf-col a{color:#cbd5e1;text-decoration:none;font-weight:500;border-bottom:1px dotted rgba(203,213,225,0.3);transition:color 0.15s;}
.sf-col a:hover{color:#5eead4;border-bottom-color:#5eead4;}
.sf-band{background:rgba(255,255,255,0.03);border-top:1px solid rgba(94,234,212,0.12);padding:15px 0;}
.sf-band strong{color:#5eead4;font-weight:800;}
.sf-band a{color:#5eead4;text-decoration:none;font-weight:600;}
.sf-band a:hover{text-decoration:underline;}
.sf-bottom{border-top:1px solid rgba(94,234,212,0.15);margin-top:2px;padding:18px 0 26px;display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px 20px;align-items:baseline;}
.sf-legal{color:#64748b;font-size:0.9em;}
.sf-legal a{color:#94a3b8;text-decoration:none;}
.sf-legal a:hover{color:#5eead4;}
.sf-argus{color:var(--gold);font-weight:800;}
@media (max-width:900px){.sf-grid{grid-template-columns:1fr 1fr;}}
@media (max-width:600px){.sf-grid{grid-template-columns:1fr;}.sf-bottom{flex-direction:column;text-align:center;}}
</style>
<footer class="argus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">ABYSS</div>
        <div class="sf-fullname">Acinetobacter baumannii Yielding Surveillance System</div>
        <p class="sf-mission">Over 59,000 publicly sequenced <em>A. baumannii</em> genomes —
        Pasteur MLST, Kaptive&nbsp;3 K-locus/OCL capsule typing, and a curated AMR gene layer,
        queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley · University of Ghana Medical School<br>Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/abyss">⭐ Star the ABYSS repo</a>
      </div>
      <div class="sf-col">
        <div class="sf-head">🛠️ Tools &amp; Pipelines</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/argus-cli">ARGUS-CLI</a> — ESKAPEE-wide accession access</li>
          <li><a href="https://github.com/bbeckley-hub/argus-fsspec">ARGUS-fsspec</a> — stream data bundles from anywhere</li>
          <li><a href="https://github.com/bbeckley-hub/acinetoscope">AcinetoScope</a> — HPC typing pipeline</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">📚 Data Sources &amp; Schema</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/argus-data">argus-data</a> — data bundle</li>
          <li><a href="https://pubmlst.org/organisms/acinetobacter-baumannii">PubMLST</a> — Pasteur &amp; Oxford MLST</li>
          <li><a href="https://github.com/klebgenomics/Kaptive">Kaptive 3</a> — KL/OCL · <em>Microb Genom</em> 2025;11(6):001428</li>
          <li><a href="https://www.mgc.ac.cn/cgi-bin/VFs/v5main.cgi">VFDB</a> — virulence factors</li>
          <li><a href="https://cge.food.dtu.dk/services/PlasmidFinder/">PlasmidFinder (CGE)</a> — plasmid replicons</li>
          <li>Gene annotations: Shelenkov et al. (2024)</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">✉️ Cite &amp; Contact</div>
        <ul>
          <li><a href="mailto:brownbeckley94@gmail.com">brownbeckley94@gmail.com</a></li>
          <li><a href="https://github.com/bbeckley-hub/abyss/issues">Report an issue</a></li>
          <li><a href="manual.html">CLI manual</a> · <a href="about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> — The authors wish to acknowledge the University of Ghana for providing the computing resource for this work. Typing was performed on the <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> — ABYSS is an independent, unfunded project, developed and maintained by a single author. Part of the <span class="sf-argus">ARGUS</span> family.</div>
    <div class="sf-bottom">
      <span class="sf-legal">© 2026 Brown Beckley · <a href="https://github.com/bbeckley-hub/abyss/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Data updated 2026-12-04</span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script src="assets/chart.min.js"></script>
<script>
if (typeof Chart === 'undefined') {
    document.write('<script src="https://cdn.jsdelivr.net/npm/chart.js@4.4.1/dist/chart.umd.min.js"><\/script>');
}
</script>
<script>
__JS__
</script>
</body>
</html>
"""


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------
def build_html(stats, out_path):
    nav_html = "\n".join(
        f'<a href="{href}"' + (' class="active"' if active else '') + f'>{label}</a>'
        for href, label, active in NAV
    )

    css = CSS.replace("__ACCENT__", MODULE_ACCENT)
    js = JS.replace("__STATS_JSON__",
                    json.dumps(stats, ensure_ascii=True).replace("<", "\\u003c"))

    html = (HTML_TEMPLATE
            .replace("__CSS__", css)
            .replace("__JS__", js)
            .replace("__BRAND__", BRAND_NAME_HTML)
            .replace("__NAV__", nav_html)
            .replace("__YMIN__", str(stats["year_min"]))
            .replace("__YMAX__", str(stats["year_max"]))
            .replace("__GENERATED__", _GENERATED_AT))

    out_path.write_text(html, encoding="utf-8")
    return out_path


def main():
    ap = argparse.ArgumentParser(description="Generate the ABYSS trends page")
    ap.add_argument("--dir", default=".", help="Directory with merged TSVs")
    ap.add_argument("-o", "--output", default="../docs/trends.html")
    args = ap.parse_args()

    merged = Path(args.dir).resolve()
    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("ABYSS TEMPORAL TRENDS GENERATOR")
    print("=" * 60)

    print("📖 Loading metadata...")
    meta = load_metadata(merged / METADATA_FILE)
    print(f"   {len(meta):,} accessions")

    print("📖 Loading typing lookups...")
    mlst = load_mlst(merged / MLST_FILE)
    print(f"   MLST (Pasteur ST + IC): {len(mlst):,}")
    kl_path = merged / KAPTIVE_FILE
    if not kl_path.exists():
        kl_path = merged / CAPSULE_FILE
    kl = load_kl(kl_path)
    print(f"   KL (Kaptive 3):         {len(kl):,}")

    print("📖 Scanning AMR gene layer for carbapenemase families...")
    carra, n_rows = load_carriage(merged / AMR_FILE)
    print(f"   {n_rows:,} AMR rows scanned · {len(carra):,} genomes with any AMR gene")

    print("📊 Aggregating by year...")
    by_year = build_by_year(meta, mlst, kl, carra)

    print("📊 Computing stats...")
    stats = compute_stats(by_year, meta)
    if "error" in stats:
        print(f"❌ {stats['error']}")
        return
    print(f"   {stats['total_with_year']:,} genomes with valid year "
          f"({stats['total_with_year'] / max(1, stats['total_all']) * 100:.1f}% of {stats['total_all']:,})")
    print(f"   Year range: {stats['year_min']} – {stats['year_max']}")
    print(f"   Top ICs:  {', '.join(stats['top_ics'])}")
    print(f"   Top STs:  {', '.join(stats['top_sts'])}")
    print(f"   Top KLs:  {', '.join(stats['top_kls'][:5])} …")
    print(f"   Carbapenemase families: {', '.join(stats['carba_fams'])}")

    print("🎨 Building HTML...")
    build_html(stats, out_path)
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
