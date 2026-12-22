#!/usr/bin/env python3
"""
generate_trends.py — SAURUS temporal trends page.

Reads:   mlst_all.tsv, spa_all.tsv, sccmec_cge_all.tsv,
         capsule_all.tsv, agr_all.tsv, metadata.tsv, cc.txt
Writes:  trends.html

All typing fields use the CGE caller where applicable (MRSA consensus,
SCCmec type). Consistent with pages/mrsa.html.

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
MODULE_KEY      = "trends"
MODULE_TITLE    = "Temporal Trends"
MODULE_SUBTITLE = "How the collection, lineages, and resistance change over time"
MODULE_ACCENT   = "#0ea5e9"

METADATA_FILE = "metadata.tsv"
MLST_FILE     = "mlst_all.tsv"
SPA_FILE      = "spa_all.tsv"
CGE_FILE      = "sccmec_cge_all.tsv"
CAPSULE_FILE  = "capsule_all.tsv"
AGR_FILE      = "agr_all.tsv"
CC_FILE       = "cc.txt"

MIN_YEAR = 2000
MAX_YEAR = datetime.now().year

TOP_CCS = 8
TOP_SPA = 10
TOP_SCCMEC = 8
TOP_SOURCES = 8

CONTINENTS = ["Africa", "Asia", "Europe", "North America",
              "South America", "Oceania", "Other/Unknown"]

CONTINENT_MAP = {
    # Africa
    "Ghana":"Africa","Nigeria":"Africa","Kenya":"Africa","South Africa":"Africa",
    "Egypt":"Africa","Morocco":"Africa","Tunisia":"Africa","Ethiopia":"Africa",
    "Tanzania":"Africa","Uganda":"Africa","Cameroon":"Africa","Senegal":"Africa",
    "Mali":"Africa","Gabon":"Africa","Algeria":"Africa","Zimbabwe":"Africa",
    "Zambia":"Africa","Botswana":"Africa","Mozambique":"Africa","Madagascar":"Africa",
    "Burkina Faso":"Africa","Benin":"Africa","Togo":"Africa","Ivory Coast":"Africa",
    "Côte d'Ivoire":"Africa","Niger":"Africa","Chad":"Africa","Sudan":"Africa",
    "Rwanda":"Africa","Burundi":"Africa","Malawi":"Africa","Namibia":"Africa",
    # Asia
    "China":"Asia","Japan":"Asia","India":"Asia","South Korea":"Asia","Taiwan":"Asia",
    "Thailand":"Asia","Vietnam":"Asia","Singapore":"Asia","Malaysia":"Asia",
    "Indonesia":"Asia","Philippines":"Asia","Pakistan":"Asia","Bangladesh":"Asia",
    "Sri Lanka":"Asia","Nepal":"Asia","Saudi Arabia":"Asia","Israel":"Asia",
    "Iran":"Asia","Iraq":"Asia","United Arab Emirates":"Asia","Qatar":"Asia",
    "Kuwait":"Asia","Turkey":"Asia","Hong Kong":"Asia","Macau":"Asia",
    "Kazakhstan":"Asia","Mongolia":"Asia","Cambodia":"Asia","Laos":"Asia",
    "Myanmar":"Asia","Brunei":"Asia","Oman":"Asia","Yemen":"Asia",
    "Jordan":"Asia","Lebanon":"Asia","Syria":"Asia","Afghanistan":"Asia",
    "Bhutan":"Asia","Maldives":"Asia",
    # Europe
    "United Kingdom":"Europe","Germany":"Europe","France":"Europe","Italy":"Europe",
    "Spain":"Europe","Netherlands":"Europe","Belgium":"Europe","Denmark":"Europe",
    "Sweden":"Europe","Norway":"Europe","Finland":"Europe","Ireland":"Europe",
    "Poland":"Europe","Portugal":"Europe","Greece":"Europe","Switzerland":"Europe",
    "Austria":"Europe","Czechia":"Europe","Hungary":"Europe","Romania":"Europe",
    "Bulgaria":"Europe","Croatia":"Europe","Serbia":"Europe","Slovenia":"Europe",
    "Slovakia":"Europe","Estonia":"Europe","Latvia":"Europe","Lithuania":"Europe",
    "Iceland":"Europe","Luxembourg":"Europe","Malta":"Europe","Cyprus":"Europe",
    "Russia":"Europe","Russian Federation":"Europe","Ukraine":"Europe",
    "Belarus":"Europe","Georgia":"Europe","Armenia":"Europe","Moldova":"Europe",
    "Bosnia and Herzegovina":"Europe","North Macedonia":"Europe","Albania":"Europe",
    "Montenegro":"Europe",
    # North America
    "United States":"North America","Canada":"North America","Mexico":"North America",
    "Cuba":"North America","Dominican Republic":"North America","Jamaica":"North America",
    "Puerto Rico":"North America","Guatemala":"North America","Honduras":"North America",
    "Costa Rica":"North America","Panama":"North America","Haiti":"North America",
    "El Salvador":"North America","Nicaragua":"North America",
    # South America
    "Brazil":"South America","Argentina":"South America","Chile":"South America",
    "Colombia":"South America","Peru":"South America","Venezuela":"South America",
    "Ecuador":"South America","Uruguay":"South America","Bolivia":"South America",
    "Paraguay":"South America",
    # Oceania
    "Australia":"Oceania","New Zealand":"Oceania","Fiji":"Oceania",
    "Papua New Guinea":"Oceania",
}


def continent(country):
    return CONTINENT_MAP.get(country, "Other/Unknown")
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


def load_metadata(path):
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return {}
    meta = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            meta[acc] = {
                "country": (row.get("country") or "").strip(),
                "source":  (row.get("source")  or "").strip(),
                "year":    (row.get("year")    or "").strip(),
            }
    return meta


def load_lookup(path, column, cleaner):
    """Generic {accession: cleaned_value} lookup."""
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


# ---- cleaners ----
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
# Aggregation
# ---------------------------------------------------------------------------
def build_by_year(meta, mlst, spa, cge_mrsa, cge_sccmec, capsule, agr, st_cc):
    by_year = defaultdict(lambda: {
        "total": 0, "MRSA": 0, "MSSA": 0,
        "cc": Counter(), "spa": Counter(), "sccmec": Counter(),
        "source": Counter(), "continent": Counter(),
        "capsule": Counter(), "agr": Counter(),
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
        slot["continent"][continent(m.get("country", ""))] += 1

        mrsa = cge_mrsa.get(acc, "")
        if mrsa == "MRSA":
            slot["MRSA"] += 1
        elif mrsa == "MSSA":
            slot["MSSA"] += 1

        st = mlst.get(acc, "")
        if st:
            cc = st_cc.get(st, "")
            if cc:
                slot["cc"][cc] += 1

        if spa.get(acc):       slot["spa"][spa[acc]] += 1
        if cge_sccmec.get(acc): slot["sccmec"][cge_sccmec[acc]] += 1
        if capsule.get(acc):   slot["capsule"][capsule[acc]] += 1
        if agr.get(acc):       slot["agr"][agr[acc]] += 1

    return by_year


def compute_stats(by_year, meta):
    years = sorted(by_year.keys())
    if not years:
        return {"error": "no valid years"}

    total_with_year = sum(by_year[y]["total"] for y in years)
    total_all = len(meta)

    # ---- MRSA 3-year rolling average ----
    mrsa_trend = []
    for y in years:
        window = [by_year[yy] for yy in range(y - 1, y + 2) if yy in by_year]
        m = sum(s["MRSA"] for s in window)
        t = sum(s["MRSA"] + s["MSSA"] for s in window)
        pct = round(m / t * 100, 1) if t else 0
        mrsa_trend.append({"year": y, "mrsa_pct": pct, "n": t})

    # ---- Continent share (%) ----
    cont_share = []
    for y in years:
        total = sum(by_year[y]["continent"].values()) or 1
        entry = {"year": y}
        for c in CONTINENTS:
            entry[c] = round(by_year[y]["continent"].get(c, 0) / total * 100, 2)
        cont_share.append(entry)

    # ---- Top-N selection ----
    def top_of(key, n):
        c = Counter()
        for slot in by_year.values():
            c.update(slot[key])
        return [k for k, _ in c.most_common(n)]

    top_ccs    = top_of("cc", TOP_CCS)
    top_spa    = top_of("spa", TOP_SPA)
    top_sccmec = top_of("sccmec", TOP_SCCMEC)
    top_src    = top_of("source", TOP_SOURCES)

    # ---- Stacked series builders ----
    def stacked(key, top_keys):
        out = []
        for y in years:
            entry = {"year": y}
            for k in top_keys:
                entry[k] = by_year[y][key].get(k, 0)
            entry["Other"] = sum(
                n for k, n in by_year[y][key].items() if k not in top_keys
            )
            out.append(entry)
        return out

    cc_trend     = stacked("cc", top_ccs)
    source_trend = stacked("source", top_src)

    # ---- Line series ----
    def line(key, top_keys):
        out = []
        for y in years:
            entry = {"year": y}
            for k in top_keys:
                entry[k] = by_year[y][key].get(k, 0)
            out.append(entry)
        return out

    spa_trend    = line("spa", top_spa)
    sccmec_trend = line("sccmec", top_sccmec)

    # ---- Capsule 5 vs 8 ----
    capsule_trend = [{
        "year": y,
        "Type 5": by_year[y]["capsule"].get("Type 5", 0),
        "Type 8": by_year[y]["capsule"].get("Type 8", 0),
    } for y in years]

    # ---- agr I–IV ----
    agr_trend = []
    for y in years:
        entry = {"year": y}
        for ag in ("I", "II", "III", "IV"):
            entry[ag] = by_year[y]["agr"].get(ag, 0)
        agr_trend.append(entry)

    return {
        "total_with_year": total_with_year,
        "total_all": total_all,
        "year_min": years[0],
        "year_max": years[-1],
        "years": years,
        "mrsa_trend": mrsa_trend,
        "continents": CONTINENTS,
        "cont_share": cont_share,
        "top_ccs": top_ccs,
        "cc_trend": cc_trend,
        "top_spa": top_spa,
        "spa_trend": spa_trend,
        "top_sccmec": top_sccmec,
        "sccmec_trend": sccmec_trend,
        "top_sources": top_src,
        "source_trend": source_trend,
        "capsule_trend": capsule_trend,
        "agr_trend": agr_trend,
    }


# ---------------------------------------------------------------------------
# HTML
# ---------------------------------------------------------------------------
CSS = """
:root { --gold:#d4af37; --navy:#0a1628; --accent:__ACCENT__;
        --bg:#f8fafc; --card:#fff; --text:#1e293b; --muted:#64748b; --border:#e2e8f0; }
* { margin:0; padding:0; box-sizing:border-box; }
body { font-family:'Inter',-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;
       background:var(--bg); color:var(--text); line-height:1.5; }

.saurus-nav { background:var(--navy); color:#fff; padding:20px 32px;
    display:flex; align-items:center; justify-content:space-between; gap:24px;
    box-shadow:0 2px 12px rgba(0,0,0,0.1); position:sticky; top:0; z-index:100; }
.saurus-nav .brand { display:flex; align-items:center; gap:20px; text-decoration:none; flex-shrink:0; }
.saurus-nav .brand-emoji { font-size:5.6em; line-height:1; flex-shrink:0; }
.saurus-nav .brand-text { display:flex; flex-direction:column; gap:3px; }
.saurus-nav .brand-name { font-weight:800; font-size:3.45em; letter-spacing:1px; color:var(--gold); line-height:1; }
.saurus-nav .brand-tagline { font-size:1.0em; font-weight:400; color:#94a3b8; line-height:1.15; max-width:520px; }
.saurus-nav .links { display:flex; gap:2px; align-items:center; flex-wrap:wrap; }
.saurus-nav .links a { color:#cbd5e1; text-decoration:none; padding:6px 10px; border-radius:6px;
    font-size:0.85em; font-weight:500; transition:all 0.15s; white-space:nowrap; }
.saurus-nav .links a:hover { background:rgba(255,255,255,0.08); color:white; }
.saurus-nav .links a.active { background:var(--gold); color:var(--navy); font-weight:600; }

.page-header { background:linear-gradient(135deg,#0369a1 0%, var(--navy) 100%); color:white; padding:40px 32px 32px; }
.page-header h1 { font-size:2.2em; margin-bottom:6px; font-weight:700; }
.page-header .subtitle { color:#bae6fd; font-size:1.05em; margin-bottom:24px; }
.stat-row { display:grid; grid-template-columns:repeat(auto-fit,minmax(160px,1fr)); gap:14px; max-width:1400px; }
.stat-card { background:rgba(255,255,255,0.06); border:1px solid rgba(255,255,255,0.1);
    border-radius:10px; padding:16px 18px; backdrop-filter:blur(8px); }
.stat-card .value { font-size:1.9em; font-weight:800; color:var(--gold); line-height:1.1; }
.stat-card .label { font-size:0.82em; color:#cbd5e1; text-transform:uppercase; letter-spacing:0.5px; margin-top:4px; }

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

.note-block { background:linear-gradient(135deg,#f0f9ff 0%,#e0f2fe 100%);
    border-left:6px solid var(--accent); border-radius:12px; padding:18px 22px;
    margin:24px 0; color:#0c4a6e; font-size:0.92em; line-height:1.6; }
.note-block strong { color:#075985; }
.note-block a { color:#0369a1; font-weight:700; }

.saurus-footer { background:var(--navy); color:#94a3b8; padding:32px;
    text-align:center; font-size:0.88em; margin-top:60px; }
.saurus-footer a { color:var(--gold); text-decoration:none; }
.saurus-footer .footer-line { margin:6px 0; }
.saurus-footer .full-name { color:#cbd5e1; font-size:0.95em; letter-spacing:0.2px; }

@media (max-width:900px) {
    .saurus-nav { flex-direction:column; align-items:flex-start; gap:12px; }
    .saurus-nav .brand-tagline { max-width:100%; }
    .saurus-nav .brand-emoji { font-size:3.6em; }
    .saurus-nav .brand-name { font-size:2.2em; }
    .chart-grid.two { grid-template-columns:1fr; }
}
@media (max-width:700px) {
    .page-header { padding:28px 20px 24px; }
    main { padding:20px 16px 40px; }
    .saurus-nav { padding:14px 16px; }
    .range-wrap input[type=range] { width:140px; }
}
"""


def build_html(stats, out_path):
    stats_json = json.dumps(stats, ensure_ascii=False)
    css = CSS.replace("__ACCENT__", MODULE_ACCENT)

    nav = [
        ("index.html", "Home", False),
        ("pages/mlst.html", "MLST", False),
        ("pages/spa.html", "spa", False),
        ("pages/sccmec.html", "SCCmec", False),
        ("pages/capsule.html", "Capsule", False),
        ("pages/agr.html", "agr", False),
        ("pages/mrsa.html", "MRSA", False),
        ("pages/amr.html", "AMR", False),
        ("pages/vfdb.html", "Virulence", False),
        ("pages/plasmid.html", "Plasmid", False),
        ("statistics.html", "Statistics", False),
        ("geography.html", "Geography", False),
        ("trends.html", "Trends", True),
        ("lineages.html", "Lineages", False),
        ("downloads.html", "Downloads", False),
        ("about.html", "About", False),
    ]
    nav_html = "".join(
        f'<a href="{href}"{" class=\'active\'" if active else ""}>{label}</a>'
        for href, label, active in nav
    )

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Trends — SAURUS</title>
<style>
{css}
</style>
</head>
<body>

<nav class="saurus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">🦖</span>
        <span class="brand-text">
            <span class="brand-name">SAURUS</span>
            <span class="brand-tagline">Staphylococcus aureus Unified Resource for Universal Surveillance</span>
        </span>
    </a>
    <div class="links">
        <a href="index.html">Home</a>
        <a href="pages/mlst.html">MLST</a>
        <a href="pages/spa.html">spa</a>
        <a href="pages/sccmec.html">SCCmec</a>
        <a href="pages/capsule.html">Capsule</a>
        <a href="pages/agr.html">agr</a>
        <a href="pages/mrsa.html">MRSA</a>
        <a href="pages/amr.html">AMR</a>
        <a href="pages/vfdb.html">Virulence</a>
        <a href="pages/plasmid.html">Plasmid</a>
        <a href="statistics.html">Statistics</a>
        <a href="trends.html" class="active">Trends</a>
        <a href="compare.html">Compare</a>
        <a href="geography.html">Geography</a>
        <a href="lineages.html">Lineages</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <h1>📈 Temporal Trends</h1>
    <div class="subtitle">How the collection, lineages, and resistance change over time</div>
    <div class="stat-row" id="stat-row"></div>
</header>

<main>

    <div class="controls">
        <div class="range-wrap">
            <label for="year-min">Year range</label>
            <input type="range" id="year-min" min="{stats['year_min']}" max="{stats['year_max']}" value="{stats['year_min']}">
            <input type="range" id="year-max" min="{stats['year_min']}" max="{stats['year_max']}" value="{stats['year_max']}">
            <span class="year-label" id="year-label">{stats['year_min']} – {stats['year_max']}</span>
        </div>
        <button class="reset-btn" id="reset-filters">↺ Reset range</button>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🌍 Continent share of sequencing output</h3>
            <div class="chart-sub">Percent of genomes deposited per year, by continent</div>
            <div class="chart-canvas-wrap"><canvas id="chartContinentShare"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>💊 MRSA rate over time</h3>
            <div class="chart-sub">3-year rolling average · CGE caller consensus</div>
            <div class="chart-canvas-wrap"><canvas id="chartMrsa"></canvas></div>
        </div>
    </div>

    <div class="chart-grid full">
        <div class="chart-card">
            <h3>🧬 Top clonal complexes over time</h3>
            <div class="chart-sub">Stacked area — top 8 CCs plus Other</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartCc"></canvas></div>
        </div>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🛡️ SCCmec types over time</h3>
            <div class="chart-sub">CGE caller (SCCmecFinder) — top 8 cassettes</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSccmec"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🧬 Top spa types over time</h3>
            <div class="chart-sub">Top 10 spa types by total count</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSpa"></canvas></div>
        </div>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>💊 Capsule serotype over time</h3>
            <div class="chart-sub">cap5 vs cap8 counts by year</div>
            <div class="chart-canvas-wrap"><canvas id="chartCapsule"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🧬 agr type over time</h3>
            <div class="chart-sub">Quorum-sensing groups I–IV</div>
            <div class="chart-canvas-wrap"><canvas id="chartAgr"></canvas></div>
        </div>
    </div>

    <div class="chart-grid full">
        <div class="chart-card">
            <h3>💉 Source composition over time</h3>
            <div class="chart-sub">Stacked area — top 8 source categories plus Other</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSource"></canvas></div>
        </div>
    </div>

    <div class="note-block">
        <strong>📊 Reading these trends</strong>
        <p>Charts use the collection year field from NCBI BioSample. Only genomes with a plausible year (2000–present) are shown. MRSA consensus and SCCmec both use the CGE caller, matching <a href="pages/mrsa.html">pages/mrsa.html</a>. Sequencing output reflects real epidemiology plus deposition behaviour; a spike can mean a large study was published, not that infections surged. The 3-year rolling average smooths submitter noise on MRSA rate.</p>
    </div>

</main>

<style>

.saurus-footer{{background:var(--navy);color:#94a3b8;margin-top:40px;padding:0;text-align:left;font-size:0.88em;line-height:1.6;}}
.sf-wrap{{max-width:1180px;margin:0 auto;padding:0 32px;}}
.sf-grid{{display:grid;grid-template-columns:1.35fr 1fr 1.1fr 1fr;gap:32px;padding:46px 0 38px;}}
.sf-logo{{font-size:1.55em;font-weight:900;color:var(--gold);letter-spacing:1.5px;margin-bottom:10px;}}
.sf-fullname{{color:#cbd5e1;font-weight:600;line-height:1.5;margin-bottom:12px;}}
.sf-mission{{color:#94a3b8;margin-bottom:12px;}}
.sf-affil{{color:#64748b;font-size:0.92em;margin-bottom:14px;}}
.sf-star{{display:inline-block;background:rgba(212,175,55,0.12);border:1px solid rgba(212,175,55,0.35);color:var(--gold);padding:7px 14px;border-radius:8px;text-decoration:none;font-weight:700;font-size:0.9em;transition:background 0.15s;}}
.sf-star:hover{{background:rgba(212,175,55,0.25);}}
.sf-head{{color:var(--gold);font-weight:800;font-size:0.78em;text-transform:uppercase;letter-spacing:1.2px;margin-bottom:13px;padding-bottom:8px;border-bottom:1px solid rgba(212,175,55,0.2);}}
.sf-col ul{{list-style:none;margin:0;padding:0;}}
.sf-col li{{margin-bottom:9px;}}
.sf-col a{{color:#cbd5e1;text-decoration:none;font-weight:500;border-bottom:1px dotted rgba(203,213,225,0.3);transition:color 0.15s;}}
.sf-col a:hover{{color:var(--gold);border-bottom-color:var(--gold);}}
.sf-emoji{{display:inline-block;width:1.6em;text-align:center;}}
.sf-note{{color:#64748b;font-size:0.88em;margin-top:10px;}}
.sf-band{{background:rgba(255,255,255,0.03);border-top:1px solid rgba(212,175,55,0.12);padding:15px 0;}}
.sf-band strong{{color:var(--gold);font-weight:800;}}
.sf-band a{{color:var(--gold);text-decoration:none;font-weight:600;}}
.sf-band a:hover{{text-decoration:underline;}}
.sf-bottom{{border-top:1px solid rgba(212,175,55,0.15);margin-top:2px;padding:18px 0 26px;display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px 20px;align-items:baseline;}}
.sf-legal{{color:#64748b;font-size:0.9em;}}
.sf-legal a{{color:#94a3b8;text-decoration:none;}}
.sf-legal a:hover{{color:var(--gold);}}
@media (max-width: 900px){{.sf-grid{{grid-template-columns:1fr 1fr;}}}}
@media (max-width: 600px){{.sf-grid{{grid-template-columns:1fr;}}.sf-bottom{{flex-direction:column;text-align:center;}}}}

</style>
<footer class="saurus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">SAURUS</div>
        <div class="sf-fullname">Staphylococcus aureus Unified Resource for Universal Surveillance</div>
        <p class="sf-mission">Over 134,000 publicly sequenced <em>S. aureus</em> genomes — every major typing scheme and a curated gene-annotation layer, queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley · University of Ghana Medical School<br>Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/saurus">⭐ Star the SAURUS repo</a>
      </div>
      <div class="sf-col">
        <div class="sf-head">Tools &amp; Pipelines</div>
        <ul>
          <li><a href="https://saurus-db.org/">SAURUS web resource</a></li>
          <li><a href="https://github.com/bbeckley-hub/saurus-cli">saurus-cli</a> — the command-line interface</li>
          <li><a href="https://github.com/bbeckley-hub/staphscope-typing-tool">StaphScope</a> — HPC typing pipeline</li>
          <li><a href="https://github.com/bbeckley-hub/argus-cli">ARGUS-CLI</a> — ESKAPEE-wide accessions</li>
          <li><a href="https://github.com/bbeckley-hub/EcoliTyper">EcoliTyper</a> · <a href="https://github.com/bbeckley-hub/acinetoscope">AcinetoScope</a></li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Data Sources &amp; Schema</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/argus-data">argus-data</a> — data bundle v1.1.0</li>
          <li><a href="https://github.com/bbeckley-hub/argus-code">argus-code</a> — pipeline &amp; site generators</li>
          <li><a href="https://pubmlst.org/organisms/staphylococcus-aureus">PubMLST</a> — MLST &amp; clonal complexes</li>
          <li><a href="https://spa.ridom.de/">SpaServer (Ridom)</a> — spa types</li>
          <li><a href="https://cge.food.dtu.dk/services/SCCmecFinder/">CGE SCCmecFinder</a> · <a href="https://github.com/rpetit3/sccmec">RPet</a> — SCCmec</li>
          <li><a href="https://github.com/VishnuRaghuram94/AgrVATE">AgrVATE</a> — agr typing</li>
          <li>Gene annotations: Shelenkov et al. (2025)</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Cite &amp; Contact</div>
        <ul>
          <li><a href="https://doi.org/10.5281/zenodo.24599839">saurus-cli on Zenodo</a></li>
          <li><a href="https://doi.org/10.5281/zenodo.24568725">Data bundle v1.1.0 on Zenodo</a></li>
          <li><a href="mailto:brownbeckley94@gmail.com">brownbeckley94@gmail.com</a></li>
          <li><a href="https://github.com/bbeckley-hub/saurus/issues">Report an issue</a></li>
          <li><a href="manual.html">CLI manual</a> · <a href="about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> — The authors wish to acknowledge the University of Ghana for providing the computing resource for this work. Typing was performed on the <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> — SAURUS is an independent, unfunded project, developed and maintained by a single author.</div>
    <div class="sf-bottom">
      <span class="sf-legal">© 2026 Brown Beckley · <a href="https://github.com/bbeckley-hub/saurus/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Data bundle v1.1.0 · Updated Updated {_GENERATED_AT}</span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script src="assets/chart.min.js"></script>
<script>
const DATA = {stats_json};

const PALETTE = ['#3b82f6','#10b981','#f59e0b','#dc2626','#8b5cf6','#14b8a6',
                 '#ec4899','#6366f1','#f97316','#06b6d4','#84cc16','#a855f7'];
const CONT_COLORS = {{
    'Africa':'#f59e0b','Asia':'#dc2626','Europe':'#3b82f6',
    'North America':'#10b981','South America':'#8b5cf6',
    'Oceania':'#14b8a6','Other/Unknown':'#94a3b8'
}};
const AGR_COLORS = {{'I':'#10b981','II':'#3b82f6','III':'#f59e0b','IV':'#dc2626'}};

Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';
Chart.defaults.plugins.legend.labels.boxWidth = 12;
Chart.defaults.plugins.legend.labels.padding = 10;

let yearMin = DATA.year_min;
let yearMax = DATA.year_max;
const charts = {{}};

function inRange(y) {{ return y >= yearMin && y <= yearMax; }}
function filterSeries(s) {{ return s.filter(r => inRange(r.year)); }}
function shortLabel(s, n) {{ n = n || 22; s = String(s); return s.length <= n ? s : s.slice(0, n - 1) + '…'; }}

function renderStats() {{
    const row = document.getElementById('stat-row');
    const withYear = DATA.total_with_year.toLocaleString();
    const pct = (DATA.total_with_year / DATA.total_all * 100).toFixed(0);
    const cards = [
        {{ v: withYear, l: 'Genomes with year' }},
        {{ v: pct + '%', l: 'Coverage' }},
        {{ v: DATA.year_min + '–' + DATA.year_max, l: 'Year range' }},
        {{ v: DATA.top_ccs.length.toString(), l: 'Top CCs tracked' }},
        {{ v: DATA.top_spa.length.toString(), l: 'Top spa tracked' }},
        {{ v: DATA.top_sccmec.length.toString(), l: 'Top SCCmec tracked' }},
    ];
    row.innerHTML = cards.map(c =>
        '<div class="stat-card"><div class="value">' + c.v + '</div><div class="label">' + c.l + '</div></div>'
    ).join('');
}}

function renderContinentShare() {{
    const rows = filterSeries(DATA.cont_share);
    const labels = rows.map(r => r.year);
    const datasets = DATA.continents.map(c => ({{
        label: c,
        data: rows.map(r => r[c] || 0),
        backgroundColor: CONT_COLORS[c] || '#94a3b8',
        stack: 'cont', fill: true, borderWidth: 1, borderColor: '#fff',
    }}));
    charts.cont?.destroy();
    charts.cont = new Chart(document.getElementById('chartContinentShare'), {{
        type: 'line',
        data: {{ labels, datasets }},
        options: {{
            responsive: true, maintainAspectRatio: false,
            plugins: {{
                legend: {{ position: 'top' }},
                tooltip: {{ callbacks: {{ label: ctx => ctx.dataset.label + ': ' + ctx.parsed.y.toFixed(1) + '%' }} }},
            }},
            scales: {{
                x: {{ grid: {{ display: false }} }},
                y: {{ stacked: true, beginAtZero: true, max: 100,
                      ticks: {{ callback: v => v + '%' }}, grid: {{ color: '#f1f5f9' }} }},
            }},
            elements: {{ point: {{ radius: 0, hoverRadius: 5 }} }},
        }},
    }});
}}

function renderMrsa() {{
    const rows = filterSeries(DATA.mrsa_trend);
    charts.mrsa?.destroy();
    charts.mrsa = new Chart(document.getElementById('chartMrsa'), {{
        type: 'line',
        data: {{
            labels: rows.map(r => r.year),
            datasets: [{{
                label: 'MRSA % (3-year avg)',
                data: rows.map(r => r.mrsa_pct),
                borderColor: '#dc2626',
                backgroundColor: 'rgba(220,38,38,0.15)',
                borderWidth: 2.5, pointRadius: 3, pointHoverRadius: 6,
                tension: 0.3, fill: true,
            }}],
        }},
        options: {{
            responsive: true, maintainAspectRatio: false,
            plugins: {{ legend: {{ display: false }} }},
            scales: {{
                y: {{ beginAtZero: true, max: 100,
                      ticks: {{ callback: v => v + '%' }}, grid: {{ color: '#f1f5f9' }} }},
                x: {{ grid: {{ display: false }} }},
            }},
        }},
    }});
}}

function renderCc() {{
    const rows = filterSeries(DATA.cc_trend);
    const labels = rows.map(r => r.year);
    const datasets = DATA.top_ccs.map((cc, i) => ({{
        label: cc,
        data: rows.map(r => r[cc] || 0),
        backgroundColor: PALETTE[i % PALETTE.length],
        stack: 'cc', fill: true, borderWidth: 1, borderColor: '#fff',
    }}));
    datasets.push({{
        label: 'Other',
        data: rows.map(r => r.Other || 0),
        backgroundColor: '#cbd5e1',
        stack: 'cc', fill: true, borderWidth: 1, borderColor: '#fff',
    }});
    charts.cc?.destroy();
    charts.cc = new Chart(document.getElementById('chartCc'), {{
        type: 'line',
        data: {{ labels, datasets }},
        options: {{
            responsive: true, maintainAspectRatio: false,
            plugins: {{ legend: {{ position: 'top' }} }},
            scales: {{
                x: {{ grid: {{ display: false }} }},
                y: {{ stacked: true, beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
            }},
            elements: {{ point: {{ radius: 0, hoverRadius: 5 }} }},
        }},
    }});
}}

function renderSccmec() {{
    const rows = filterSeries(DATA.sccmec_trend);
    const labels = rows.map(r => r.year);
    const datasets = DATA.top_sccmec.map((sc, i) => ({{
        label: shortLabel(sc, 18),
        data: rows.map(r => r[sc] || 0),
        borderColor: PALETTE[i % PALETTE.length],
        backgroundColor: 'transparent',
        borderWidth: 2, tension: 0.3, pointRadius: 2, pointHoverRadius: 5,
    }}));
    charts.sccmec?.destroy();
    charts.sccmec = new Chart(document.getElementById('chartSccmec'), {{
        type: 'line',
        data: {{ labels, datasets }},
        options: {{
            responsive: true, maintainAspectRatio: false,
            plugins: {{ legend: {{ position: 'top' }} }},
            scales: {{
                x: {{ grid: {{ display: false }} }},
                y: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
            }},
        }},
    }});
}}

function renderSpa() {{
    const rows = filterSeries(DATA.spa_trend);
    const labels = rows.map(r => r.year);
    const datasets = DATA.top_spa.map((sp, i) => ({{
        label: sp,
        data: rows.map(r => r[sp] || 0),
        borderColor: PALETTE[i % PALETTE.length],
        backgroundColor: 'transparent',
        borderWidth: 2, tension: 0.3, pointRadius: 2, pointHoverRadius: 5,
    }}));
    charts.spa?.destroy();
    charts.spa = new Chart(document.getElementById('chartSpa'), {{
        type: 'line',
        data: {{ labels, datasets }},
        options: {{
            responsive: true, maintainAspectRatio: false,
            plugins: {{ legend: {{ position: 'top' }} }},
            scales: {{
                x: {{ grid: {{ display: false }} }},
                y: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
            }},
        }},
    }});
}}

function renderCapsule() {{
    const rows = filterSeries(DATA.capsule_trend);
    charts.capsule?.destroy();
    charts.capsule = new Chart(document.getElementById('chartCapsule'), {{
        type: 'line',
        data: {{
            labels: rows.map(r => r.year),
            datasets: [
                {{ label: 'Type 5', data: rows.map(r => r['Type 5']),
                   borderColor: '#10b981', backgroundColor: 'rgba(16,185,129,0.15)',
                   borderWidth: 2, tension: 0.3, fill: true, pointRadius: 2 }},
                {{ label: 'Type 8', data: rows.map(r => r['Type 8']),
                   borderColor: '#dc2626', backgroundColor: 'rgba(220,38,38,0.15)',
                   borderWidth: 2, tension: 0.3, fill: true, pointRadius: 2 }},
            ],
        }},
        options: {{
            responsive: true, maintainAspectRatio: false,
            plugins: {{ legend: {{ position: 'top' }} }},
            scales: {{
                x: {{ grid: {{ display: false }} }},
                y: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
            }},
        }},
    }});
}}

function renderAgr() {{
    const rows = filterSeries(DATA.agr_trend);
    const labels = rows.map(r => r.year);
    const datasets = ['I', 'II', 'III', 'IV'].map(ag => ({{
        label: 'agr ' + ag,
        data: rows.map(r => r[ag] || 0),
        borderColor: AGR_COLORS[ag],
        backgroundColor: 'transparent',
        borderWidth: 2, tension: 0.3, pointRadius: 2, pointHoverRadius: 5,
    }}));
    charts.agr?.destroy();
    charts.agr = new Chart(document.getElementById('chartAgr'), {{
        type: 'line',
        data: {{ labels, datasets }},
        options: {{
            responsive: true, maintainAspectRatio: false,
            plugins: {{ legend: {{ position: 'top' }} }},
            scales: {{
                x: {{ grid: {{ display: false }} }},
                y: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
            }},
        }},
    }});
}}

function renderSource() {{
    const rows = filterSeries(DATA.source_trend);
    const labels = rows.map(r => r.year);
    const datasets = DATA.top_sources.map((s, i) => ({{
        label: shortLabel(s, 18),
        data: rows.map(r => r[s] || 0),
        backgroundColor: PALETTE[i % PALETTE.length],
        stack: 'src', fill: true, borderWidth: 1, borderColor: '#fff',
    }}));
    datasets.push({{
        label: 'Other',
        data: rows.map(r => r.Other || 0),
        backgroundColor: '#cbd5e1',
        stack: 'src', fill: true, borderWidth: 1, borderColor: '#fff',
    }});
    charts.src?.destroy();
    charts.src = new Chart(document.getElementById('chartSource'), {{
        type: 'line',
        data: {{ labels, datasets }},
        options: {{
            responsive: true, maintainAspectRatio: false,
            plugins: {{ legend: {{ position: 'top' }} }},
            scales: {{
                x: {{ grid: {{ display: false }} }},
                y: {{ stacked: true, beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
            }},
            elements: {{ point: {{ radius: 0, hoverRadius: 5 }} }},
        }},
    }});
}}

function renderAll() {{
    renderContinentShare();
    renderMrsa();
    renderCc();
    renderSccmec();
    renderSpa();
    renderCapsule();
    renderAgr();
    renderSource();
}}

// ---------- year controls ----------
const yMinEl = document.getElementById('year-min');
const yMaxEl = document.getElementById('year-max');
const yLabel = document.getElementById('year-label');

function updateLabel() {{ yLabel.textContent = yearMin + ' – ' + yearMax; }}

function onSlider() {{
    let a = parseInt(yMinEl.value);
    let b = parseInt(yMaxEl.value);
    if (a > b) {{ const t = a; a = b; b = t; }}
    yearMin = a; yearMax = b;
    updateLabel();
    renderAll();
    pushUrl();
}}

yMinEl.addEventListener('input', onSlider);
yMaxEl.addEventListener('input', onSlider);

// ---------- URL sync ----------
function pushUrl() {{
    const p = new URLSearchParams();
    if (yearMin !== DATA.year_min) p.set('from', yearMin);
    if (yearMax !== DATA.year_max) p.set('to', yearMax);
    const qs = p.toString();
    history.replaceState(null, '', qs ? '?' + qs : location.pathname);
}}

function readUrl() {{
    const p = new URLSearchParams(location.search);
    const f = parseInt(p.get('from') || '');
    const t = parseInt(p.get('to') || '');
    if (!isNaN(f)) yMinEl.value = f;
    if (!isNaN(t)) yMaxEl.value = t;
    if (!isNaN(f) && !isNaN(t) && f <= t) {{
        yearMin = f; yearMax = t;
    }}
}}

document.getElementById('reset-filters').addEventListener('click', () => {{
    yMinEl.value = DATA.year_min;
    yMaxEl.value = DATA.year_max;
    yearMin = DATA.year_min;
    yearMax = DATA.year_max;
    updateLabel();
    renderAll();
    pushUrl();
}});

// ---------- init ----------
renderStats();
readUrl();
updateLabel();
renderAll();
</script>
</body>
</html>'''

    out_path.write_text(html, encoding="utf-8")
    return out_path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Generate the SAURUS trends page")
    ap.add_argument("--dir", default=".", help="Directory with merged TSVs")
    ap.add_argument("-o", "--output", default="trends.html")
    args = ap.parse_args()

    merged = Path(args.dir).resolve()
    out_path = Path(args.output).resolve()

    print("=" * 60)
    print("SAURUS TRENDS PAGE GENERATOR")
    print("=" * 60)

    print("📖 Loading metadata...")
    meta = load_metadata(merged / METADATA_FILE)
    print(f"   {len(meta):,} accessions")

    print("📖 Loading typing lookups...")
    mlst = load_lookup(merged / MLST_FILE, "ST", c_st)
    print(f"   MLST:         {len(mlst):,}")
    spa = load_lookup(merged / SPA_FILE, "spa_Type", c_spa)
    print(f"   spa:          {len(spa):,}")
    cge_mrsa = load_lookup(merged / CGE_FILE, "MRSA_Status", c_mrsa)
    print(f"   MRSA (CGE):   {len(cge_mrsa):,}")
    cge_sccmec = load_lookup(merged / CGE_FILE, "SCCmec_Type", c_sccmec)
    print(f"   SCCmec (CGE): {len(cge_sccmec):,}")
    capsule = load_lookup(merged / CAPSULE_FILE, "cap_type", c_capsule)
    print(f"   Capsule:      {len(capsule):,}")
    agr = load_lookup(merged / AGR_FILE, "agr_Type", c_agr)
    print(f"   agr:          {len(agr):,}")

    print("📖 Building ST→CC lookup...")
    st_cc = load_st_to_cc(merged / CC_FILE)
    print(f"   {len(st_cc)} STs mapped")

    print("📊 Aggregating by year...")
    by_year = build_by_year(meta, mlst, spa, cge_mrsa, cge_sccmec, capsule, agr, st_cc)

    print("📊 Computing stats...")
    stats = compute_stats(by_year, meta)
    if "error" in stats:
        print(f"❌ {stats['error']}")
        return
    print(f"   {stats['total_with_year']:,} genomes with valid year")
    print(f"   Year range: {stats['year_min']} – {stats['year_max']}")
    print(f"   Top CCs: {len(stats['top_ccs'])} · "
          f"Top spa: {len(stats['top_spa'])} · "
          f"Top SCCmec: {len(stats['top_sccmec'])}")

    print("🎨 Building HTML...")
    build_html(stats, out_path)
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
