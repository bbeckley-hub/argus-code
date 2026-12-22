#!/usr/bin/env python3
"""
generate_statistics.py — SAURUS statistics page with multi-dimensional charts.

Adds:
  • SCCmec CGE distribution alongside RPet
  • RPet ↔ CGE agreement donut
  • SCCmec × agr stacked bar
  • 4-level alluvial: SCCmec → agr → Capsule → MRSA

Reads:   mlst_all.tsv, spa_all.tsv, sccmec_rpet_all.tsv,
         sccmec_cge_all.tsv, capsule_all.tsv, agr_all.tsv, cc.txt
Writes:  statistics.html

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import re
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

ACCENT = "#0ea5e9"


# ---------------------------------------------------------------------------
# Cleaners
# ---------------------------------------------------------------------------
def clean_st(raw):
    s = str(raw or "").strip()
    if not s or s in ("Not Assigned", "ND", "-", "NA"):
        return ""
    m = re.match(r"^ST\s*(\d+)$", s, re.I)
    if m:
        return f"ST{m.group(1)}"
    if re.match(r"^\d+$", s):
        return f"ST{s}"
    return s


def clean_spa(raw):
    s = str(raw or "").strip().lower()
    return s if re.match(r"^t\d+$", s) else ""


def clean_agr(raw):
    s = str(raw or "").strip().upper()
    return s if s in {"I", "II", "III", "IV"} else ""


def clean_cap(raw):
    s = str(raw or "").strip().lower().replace("type", "").strip()
    if s == "5": return "Type 5"
    if s == "8": return "Type 8"
    return ""


def clean_sccmec(raw, shorten=False):
    s = str(raw or "").strip()
    if s in ("", "Not Assigned", "ND", "—", "NA"):
        return ""
    if shorten:
        # SCCmec_type_IV(2B) → IV(2B)
        s = re.sub(r"^SCCmec_type_", "", s)
    return s


def clean_mrsa(raw):
    u = str(raw or "").strip().upper()
    return u if u in ("MRSA", "MSSA") else "Unknown"


def normalize_acc(raw):
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[:-len(ext)]
    return s


def load_st_to_cc(path):
    votes = defaultdict(Counter)
    if not path.exists():
        return {}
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


def load_column(path, col, cleaner, **kwargs):
    out = {}
    if not path.exists():
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(r.get("accession", ""))
            if acc:
                out[acc] = cleaner(r.get(col, ""), **kwargs)
    return out


def load_rpet_mrsa(path):
    out = {}
    if not path.exists():
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(r.get("accession", ""))
            if acc:
                out[acc] = clean_mrsa(r.get("mrsa_status", ""))
    return out


# ---------------------------------------------------------------------------
# Build data
# ---------------------------------------------------------------------------
def build_data(merged_dir):
    print("📖 Loading typing columns...")

    st_cc = load_st_to_cc(merged_dir / "cc.txt")
    print(f"   ST→CC lookup: {len(st_cc)} STs")

    st     = load_column(merged_dir / "mlst_all.tsv",        "ST",          clean_st)
    spa    = load_column(merged_dir / "spa_all.tsv",         "spa_Type",    clean_spa)
    rpet   = load_column(merged_dir / "sccmec_rpet_all.tsv", "sccmec_type", clean_sccmec)
    cge    = load_column(merged_dir / "sccmec_cge_all.tsv",  "SCCmec_Type", clean_sccmec, shorten=True)
    cap    = load_column(merged_dir / "capsule_all.tsv",     "cap_type",    clean_cap)
    agr    = load_column(merged_dir / "agr_all.tsv",         "agr_Type",    clean_agr)
    mrsa   = load_rpet_mrsa(merged_dir / "sccmec_rpet_all.tsv")

    print(f"   MLST:         {len(st):,}")
    print(f"   spa:          {len(spa):,}")
    print(f"   SCCmec RPet:  {len(rpet):,}")
    print(f"   SCCmec CGE:   {len(cge):,}")
    print(f"   Capsule:      {len(cap):,}")
    print(f"   agr:          {len(agr):,}")
    print(f"   MRSA status:  {len(mrsa):,}")

    cc = {acc: st_cc.get(s, "") for acc, s in st.items()}

    # ---------- Basic counters ----------
    st_counter   = Counter(v for v in st.values() if v)
    cc_counter   = Counter(v for v in cc.values() if v)
    spa_counter  = Counter(v for v in spa.values() if v)
    rpet_counter = Counter(v for v in rpet.values() if v)
    cge_counter  = Counter(v for v in cge.values() if v)
    agr_counter  = Counter(v for v in agr.values() if v)
    cap_counter  = Counter(v for v in cap.values() if v)
    mrsa_counter = Counter(v for v in mrsa.values() if v)

    # ---------- MRSA % per top ST ----------
    st_mrsa = defaultdict(lambda: {"MRSA": 0, "MSSA": 0, "Unknown": 0})
    for acc, s in st.items():
        if not s:
            continue
        st_mrsa[s][mrsa.get(acc, "Unknown")] += 1

    # ---------- CC × SCCmec RPet ----------
    cc_scc = defaultdict(Counter)
    for acc in mrsa:
        c, s = cc.get(acc, ""), rpet.get(acc, "")
        if c and s:
            cc_scc[c][s] += 1

    # ---------- CC × Capsule ----------
    cc_cap = defaultdict(Counter)
    for acc in cap:
        c, v = cc.get(acc, ""), cap.get(acc, "")
        if c and v:
            cc_cap[c][v] += 1

    # ---------- RPet ↔ CGE agreement ----------
    def roman(s):
        m = re.search(r"(XIII|XII|XI|VIII|VII|VI|IV|IX|X|V|III|II|I)", s or "")
        return m.group(1) if m else ""

    agreement = Counter()
    for acc in set(rpet) | set(cge):
        rp, cg = rpet.get(acc, ""), cge.get(acc, "")
        if not rp and not cg:
            agreement["Both Missing"] += 1
        elif not rp or not cg:
            agreement["One Missing"] += 1
        elif roman(rp) == roman(cg):
            agreement["Agree"] += 1
        else:
            agreement["Disagree"] += 1

    # ---------- SCCmec RPet × agr ----------
    scc_agr = defaultdict(Counter)
    for acc in set(rpet) | set(agr):
        rp, ag = rpet.get(acc, ""), agr.get(acc, "")
        if rp and ag:
            scc_agr[rp][ag] += 1

    # ---------- Alluvial: SCCmec → agr → Capsule → MRSA ----------
    # Only keep isolates that have all four fields
    alluvial = Counter()
    for acc in set(rpet):
        rp = rpet.get(acc, "")
        ag = agr.get(acc, "")
        cp = cap.get(acc, "")
        mr = mrsa.get(acc, "Unknown")
        if rp and ag and cp and mr != "Unknown":
            alluvial[(rp, ag, cp, mr)] += 1

    # Trim SCCmec types to top N (others → "Other")
    top_rpet = [k for k, _ in rpet_counter.most_common(5)]
    alluvial_clean = Counter()
    for (rp, ag, cp, mr), n in alluvial.items():
        key = (rp if rp in top_rpet else "Other", ag, cp, mr)
        alluvial_clean[key] += n

    # ---------- Serialize ----------
    def counter_to_list(counter, top=None):
        items = counter.most_common(top) if top else counter.most_common()
        return [{"label": k, "count": v} for k, v in items]

    top_sts_data = []
    for label, _ in st_counter.most_common(20):
        entry = st_mrsa[label]
        typed = entry["MRSA"] + entry["MSSA"]
        pct = round(entry["MRSA"] / typed * 100, 1) if typed else 0
        top_sts_data.append({
            "label": label,
            "count": st_counter[label],
            "mrsa_pct": pct,
        })

    # Heatmap: top CCs × top SCCmec RPet
    top_ccs     = [k for k, _ in cc_counter.most_common(12)]
    top_rpet_h  = [k for k, _ in rpet_counter.most_common(8)]
    heatmap = {
        "rows": top_ccs,
        "cols": top_rpet_h,
        "data": [[cc_scc.get(c, {}).get(s, 0) for s in top_rpet_h] for c in top_ccs],
    }

    capsule_by_cc = {
        "rows": top_ccs,
        "series": ["Type 5", "Type 8"],
        "data": [
            [cc_cap.get(c, {}).get("Type 5", 0) for c in top_ccs],
            [cc_cap.get(c, {}).get("Type 8", 0) for c in top_ccs],
        ],
    }

    # SCCmec × agr stacked (rows = SCCmec top 8, series = agr I-IV)
    scc_agr_rows = [k for k, _ in rpet_counter.most_common(8)]
    scc_agr_data = {
        "rows":   scc_agr_rows,
        "series": ["I", "II", "III", "IV"],
        "data":   [
            [scc_agr.get(s, {}).get(a, 0) for s in scc_agr_rows]
            for a in ["I", "II", "III", "IV"]
        ],
    }

    # Alluvial serialized
    alluvial_list = [
        {"sccmec": rp, "agr": ag, "capsule": cp, "mrsa": mr, "count": n}
        for (rp, ag, cp, mr), n in alluvial_clean.items()
    ]

    total = len(mrsa) or len(st)
    stats = {
        "total":         total,
        "mrsa":          mrsa_counter.get("MRSA", 0),
        "mssa":          mrsa_counter.get("MSSA", 0),
        "unknown":       mrsa_counter.get("Unknown", 0),
        "mrsa_pct":      round(mrsa_counter.get("MRSA", 0) / total * 100, 1) if total else 0,
        "unique_sts":    len(st_counter),
        "unique_ccs":    len(cc_counter),
        "unique_spa":    len(spa_counter),
        "unique_rpet":   len(rpet_counter),
        "unique_cge":    len(cge_counter),
        "agree_pct":     round(agreement.get("Agree", 0) /
                               max(1, agreement.get("Agree", 0) + agreement.get("Disagree", 0)) * 100, 1),
        "generated":     datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }

    return stats, {
        "top_sts":       top_sts_data,
        "cc_dist":       counter_to_list(cc_counter, 15),
        "spa_top":       counter_to_list(spa_counter, 20),
        "rpet_dist":     counter_to_list(rpet_counter, 12),
        "cge_dist":      counter_to_list(cge_counter, 12),
        "agr_dist":      counter_to_list(agr_counter, 10),
        "cap_dist":      counter_to_list(cap_counter, 5),
        "mrsa_dist":     counter_to_list(mrsa_counter),
        "agreement":     counter_to_list(agreement),
        "heatmap":       heatmap,
        "cap_by_cc":     capsule_by_cc,
        "scc_agr":       scc_agr_data,
        "alluvial":      alluvial_list,
    }


# ---------------------------------------------------------------------------
# CSS
# ---------------------------------------------------------------------------
CSS = """
:root {
    --gold: #d4af37; --navy: #0a1628; --accent: __ACCENT__;
    --bg: #f8fafc; --card: #fff; --text: #1e293b;
    --muted: #64748b; --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
body { font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.5; }

.saurus-nav {
    background: var(--navy); color: #fff; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.1);
    position: sticky; top: 0; z-index: 100;
}
.saurus-nav .brand { display: flex; align-items: center; gap: 20px; text-decoration: none; flex-shrink: 0; }
.saurus-nav .brand-emoji { font-size: 5.6em; line-height: 1; }
.saurus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.saurus-nav .brand-name { font-weight: 800; font-size: 3.45em; letter-spacing: 1px; color: var(--gold); line-height: 1; }
.saurus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.saurus-nav .links { display: flex; gap: 2px; align-items: center; flex-wrap: wrap; }
.saurus-nav .links a { color: #cbd5e1; text-decoration: none; padding: 6px 10px; border-radius: 6px; font-size: 0.85em; font-weight: 500; transition: all 0.15s; }
.saurus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.saurus-nav .links a.active { background: var(--gold); color: var(--navy); font-weight: 600; }

.page-header { background: linear-gradient(135deg, #0f766e 0%, var(--navy) 100%); color: white; padding: 40px 32px 32px; }
.page-header h1 { font-size: 2.2em; margin-bottom: 6px; font-weight: 700; }
.page-header .subtitle { color: #99f6e4; font-size: 1.05em; margin-bottom: 20px; }
.stat-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 14px; max-width: 1400px; }
.stat-card { background: rgba(255,255,255,0.06); border: 1px solid rgba(255,255,255,0.1); border-radius: 10px; padding: 14px 16px; }
.stat-card .value { font-size: 1.7em; font-weight: 800; color: var(--gold); line-height: 1.1; }
.stat-card .label { font-size: 0.78em; color: #cbd5e1; text-transform: uppercase; letter-spacing: 0.5px; margin-top: 4px; }

main { max-width: 1500px; margin: 0 auto; padding: 28px 32px 60px; }

.section-title { font-size: 1.3em; color: var(--navy); margin: 24px 0 16px; font-weight: 800;
    padding-bottom: 8px; border-bottom: 3px solid var(--accent); display: inline-block; }
.section-desc { color: var(--muted); font-size: 0.94em; margin-bottom: 20px; max-width: 800px; }

.chart-grid { display: grid; gap: 22px; margin-bottom: 28px; }
.chart-grid.two { grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); }
.chart-grid.three { grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); }
.chart-grid.full { grid-template-columns: 1fr; }

.chart-card {
    background: var(--card); border-radius: 14px;
    border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    padding: 20px 22px;
    transition: all 0.2s;
}
.chart-card:hover { box-shadow: 0 8px 24px rgba(0,0,0,0.08); }
.chart-card h3 { font-size: 1.05em; color: var(--navy); font-weight: 800; margin-bottom: 4px; }
.chart-card .chart-sub { font-size: 0.82em; color: var(--muted); margin-bottom: 16px; }
.chart-canvas-wrap { position: relative; height: 340px; }
.chart-canvas-wrap.tall { height: 520px; }
.chart-canvas-wrap.short { height: 260px; }

/* Heatmap */
.heatmap-wrap { overflow-x: auto; margin-top: 10px; }
.heatmap-table { border-collapse: separate; border-spacing: 3px; font-size: 0.82em; }
.heatmap-table th {
    font-weight: 700; color: #475569; padding: 6px 8px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.78em;
    text-align: center; white-space: nowrap;
}
.heatmap-table th.row-header { text-align: right; padding-right: 10px; }
.heatmap-table td {
    width: 46px; height: 34px; text-align: center; vertical-align: middle;
    font-weight: 700; border-radius: 5px; color: white; font-size: 0.78em;
    font-family: 'SF Mono', Monaco, monospace; transition: transform 0.12s; cursor: default;
}
.heatmap-table td:hover { transform: scale(1.12); z-index: 2; box-shadow: 0 2px 8px rgba(0,0,0,0.2); }
.heatmap-legend { display: flex; align-items: center; gap: 8px; margin-top: 12px; font-size: 0.82em; color: var(--muted); font-weight: 600; }
.heatmap-legend .scale { display: flex; height: 12px; border-radius: 6px; overflow: hidden; width: 180px; }
.heatmap-legend .scale span { flex: 1; }

/* Alluvial */
.alluvial-wrap {
    position: relative;
    background: linear-gradient(135deg, #f8fafc 0%, #ffffff 100%);
    border-radius: 10px;
    padding: 8px;
    overflow-x: auto;
}
.alluvial-svg { display: block; min-width: 1000px; }
.alluvial-node rect {
    transition: opacity 0.15s;
    cursor: pointer;
}
.alluvial-node:hover rect { opacity: 1; }
.alluvial-flow { transition: opacity 0.15s; }

.note-block {
    background: linear-gradient(135deg, #fef3c7 0%, #fffbeb 100%);
    border-left: 6px solid var(--gold);
    border-radius: 12px; padding: 18px 22px; margin: 24px 0;
    color: #78350f; font-size: 0.92em; line-height: 1.6;
}
.note-block strong { color: #92400e; }

.saurus-footer { background: var(--navy); color: #94a3b8; padding: 32px; text-align: center; font-size: 0.88em; margin-top: 60px; }
.saurus-footer a { color: var(--gold); text-decoration: none; }
.saurus-footer .footer-line { margin: 6px 0; }
.saurus-footer .full-name { color: #cbd5e1; font-size: 0.95em; letter-spacing: 0.2px; }

@media (max-width: 900px) {
    .saurus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .saurus-nav .brand-tagline { max-width: 100%; }
    .saurus-nav .brand-emoji { font-size: 3.6em; }
    .saurus-nav .brand-name { font-size: 2.2em; }
    .chart-grid.two, .chart-grid.three { grid-template-columns: 1fr; }
}
@media (max-width: 700px) {
    .page-header { padding: 28px 20px 24px; }
    main { padding: 20px 16px 40px; }
    .saurus-nav { padding: 14px 16px; }
}
"""


# ---------------------------------------------------------------------------
# HTML builder
# ---------------------------------------------------------------------------
def build_html(stats, data, out_path):
    generated = stats["generated"]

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
        ("statistics.html", "Statistics", True),
        ("lineages.html", "Lineages", False),
        ("downloads.html", "Downloads", False),
        ("about.html", "About", False),
    ]
    nav_html = "".join(
        f'<a href="{href}"{" class=\'active\'" if active else ""}>{label}</a>'
        for href, label, active in nav
    )

    data_json = json.dumps(data, ensure_ascii=False)

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Statistics — SAURUS</title>
<style>
{CSS.replace("__ACCENT__", ACCENT)}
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
        <a href="statistics.html" class="active">Statistics</a>
        <a href="trends.html">Trends</a>
        <a href="compare.html">Compare</a>
        <a href="geography.html">Geography</a>
        <a href="lineages.html">Lineages</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <h1>📊 Statistics</h1>
    <div class="subtitle">Distribution and prevalence of every typing scheme across the collection</div>
    <div class="stat-row">
        <div class="stat-card"><div class="value">{stats['total']:,}</div><div class="label">Genomes</div></div>
        <div class="stat-card"><div class="value">{stats['unique_sts']:,}</div><div class="label">Unique STs</div></div>
        <div class="stat-card"><div class="value">{stats['unique_ccs']}</div><div class="label">Clonal Complexes</div></div>
        <div class="stat-card"><div class="value">{stats['unique_spa']:,}</div><div class="label">spa Types</div></div>
        <div class="stat-card"><div class="value">{stats['unique_rpet']:,}</div><div class="label">SCCmec RPet</div></div>
        <div class="stat-card"><div class="value">{stats['unique_cge']:,}</div><div class="label">SCCmec CGE</div></div>
        <div class="stat-card"><div class="value">{stats['mrsa_pct']}%</div><div class="label">MRSA</div></div>
    </div>
</header>

<main>

    <!-- ============ MRSA overview ============ -->
    <h2 class="section-title">🔬 MRSA vs MSSA</h2>
    <p class="section-desc">Proportion of methicillin-resistant and methicillin-susceptible isolates across the entire dataset.</p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>MRSA / MSSA composition</h3>
            <div class="chart-sub">N = {stats['total']:,} genomes</div>
            <div class="chart-canvas-wrap short"><canvas id="mrsaChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Capsule type distribution</h3>
            <div class="chart-sub">cap5 vs cap8 serotypes</div>
            <div class="chart-canvas-wrap short"><canvas id="capChart"></canvas></div>
        </div>
    </div>

    <!-- ============ MLST / CC ============ -->
    <h2 class="section-title">🧬 MLST &amp; Clonal Complexes</h2>
    <p class="section-desc">Top sequence types with MRSA rate overlay — bars show genome count, the red percentage shows how methicillin-resistant each lineage is.</p>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>Top 20 sequence types — with MRSA %</h3>
            <div class="chart-sub">Blue bars = genome count (left axis). Red % = MRSA rate (right axis).</div>
            <div class="chart-canvas-wrap tall"><canvas id="stChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Clonal complex distribution</h3>
            <div class="chart-sub">Top 15 CCs by genome count</div>
            <div class="chart-canvas-wrap"><canvas id="ccChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>spa type distribution</h3>
            <div class="chart-sub">Top 20 spa types</div>
            <div class="chart-canvas-wrap tall"><canvas id="spaChart"></canvas></div>
        </div>
    </div>

    <!-- ============ SCCmec (RPet + CGE) ============ -->
    <h2 class="section-title">🛡️ SCCmec — RPet vs CGE callers</h2>
    <p class="section-desc">
        Cassette chromosome <em>mec</em> type, computed by two independent callers.
        RPet reports subtype-level (IVa, IVc, IVg) while CGE reports coarser types.
    </p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>SCCmec — RPet caller</h3>
            <div class="chart-sub">Top 12 types · subtype resolution</div>
            <div class="chart-canvas-wrap"><canvas id="rpetChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>SCCmec — CGE caller</h3>
            <div class="chart-sub">Top 12 types · SCCmecFinder</div>
            <div class="chart-canvas-wrap"><canvas id="cgeChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>RPet ↔ CGE agreement</h3>
            <div class="chart-sub">Concordance between the two callers ({stats['agree_pct']}% agree)</div>
            <div class="chart-canvas-wrap short"><canvas id="agreeChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>agr type distribution</h3>
            <div class="chart-sub">Accessory gene regulator groups I–IV</div>
            <div class="chart-canvas-wrap short"><canvas id="agrChart"></canvas></div>
        </div>
    </div>

    <!-- ============ SCCmec × agr stacked ============ -->
    <h2 class="section-title">🔀 SCCmec × agr — lineage-cassette association</h2>
    <p class="section-desc">
        Each bar shows the composition of quorum-sensing types within a given SCCmec type.
        Reveals which agr groups preferentially co-occur with which cassettes.
    </p>
    <div class="chart-card">
        <h3>SCCmec type (RPet) × agr group</h3>
        <div class="chart-sub">Stacked bar — one segment per agr type</div>
        <div class="chart-canvas-wrap tall"><canvas id="sccAgrChart"></canvas></div>
    </div>

    <!-- ============ ALLUVIAL ============ -->
    <h2 class="section-title">🌈 Multi-dimensional flow</h2>
    <p class="section-desc">
        A four-level alluvial showing how each isolate partitions through
        <strong>SCCmec → agr → Capsule → MRSA status</strong>.
        Wider ribbons = more genomes. Hover a ribbon to see exact counts.
    </p>
    <div class="chart-card">
        <h3>Lineage flow — SCCmec → agr → Capsule → MRSA</h3>
        <div class="chart-sub">Only isolates with all four fields assigned are shown</div>
        <div class="alluvial-wrap">
            <svg class="alluvial-svg" id="alluvial" viewBox="0 0 1100 700" preserveAspectRatio="xMidYMid meet"></svg>
        </div>
    </div>

    <!-- ============ CC × SCCmec heatmap ============ -->
    <h2 class="section-title">🌡️ Clonal complex × SCCmec</h2>
    <p class="section-desc">The classic lineage–cassette association table. Darker = more genomes.</p>
    <div class="chart-card">
        <h3>Lineage–cassette heatmap</h3>
        <div class="chart-sub">Counts of genomes in each CC × SCCmec (RPet) combination</div>
        <div class="heatmap-wrap"><table class="heatmap-table" id="heatmap"></table></div>
        <div class="heatmap-legend">
            <span>Low</span>
            <div class="scale">
                <span style="background:#f0fdfa;"></span>
                <span style="background:#99f6e4;"></span>
                <span style="background:#5eead4;"></span>
                <span style="background:#14b8a6;"></span>
                <span style="background:#0f766e;"></span>
                <span style="background:#134e4a;"></span>
            </div>
            <span>High</span>
        </div>
    </div>

    <!-- ============ Capsule by CC ============ -->
    <h2 class="section-title">💊 Capsule type by clonal complex</h2>
    <p class="section-desc">Stacked distribution of cap5 vs cap8 across the top clonal complexes.</p>
    <div class="chart-card">
        <h3>Capsule type by CC</h3>
        <div class="chart-sub">Stacked bar: Type 5 (green) vs Type 8 (red)</div>
        <div class="chart-canvas-wrap tall"><canvas id="capCcChart"></canvas></div>
    </div>

    <div class="note-block">
        <strong>📊 Reading these charts</strong>
        <p>All data reflects the current SAURUS collection of {stats['total']:,}  genomes (updated {generated}). Bar charts show genome counts; donuts show proportional composition; the heatmap shows co-occurrence; the alluvial shows hierarchical flow through four typing layers.</p>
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
      <span class="sf-legal">Data bundle v1.1.0 · Updated Updated {generated}</span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script src="assets/chart.min.js"></script>
<script>
const DATA = {data_json};

const COLORS = {{
    blue: '#3b82f6', green: '#10b981', amber: '#f59e0b', red: '#dc2626',
    purple: '#8b5cf6', teal: '#14b8a6', pink: '#ec4899', indigo: '#6366f1',
}};
const PALETTE = ['#3b82f6','#10b981','#f59e0b','#dc2626','#8b5cf6','#14b8a6',
                 '#ec4899','#6366f1','#f97316','#06b6d4','#84cc16','#a855f7'];
const AGR_COLORS = {{ 'I': '#10b981', 'II': '#3b82f6', 'III': '#f59e0b', 'IV': '#dc2626' }};
const MRSA_COLORS = {{ 'MRSA': '#dc2626', 'MSSA': '#3b82f6', 'Unknown': '#94a3b8' }};

Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';
Chart.defaults.plugins.legend.labels.boxWidth = 12;
Chart.defaults.plugins.legend.labels.padding = 12;

function shortLabel(l) {{ return l.length <= 22 ? l : l.slice(0, 20) + '…'; }}

// ---------- MRSA donut ----------
new Chart(document.getElementById('mrsaChart'), {{
    type: 'doughnut',
    data: {{
        labels: DATA.mrsa_dist.map(x => x.label),
        datasets: [{{
            data: DATA.mrsa_dist.map(x => x.count),
            backgroundColor: DATA.mrsa_dist.map(x => MRSA_COLORS[x.label] || '#94a3b8'),
            borderColor: '#fff', borderWidth: 3,
        }}],
    }},
    options: {{ responsive: true, maintainAspectRatio: false, cutout: '62%',
        plugins: {{ legend: {{ position: 'right' }} }} }},
}});

// ---------- Capsule donut ----------
new Chart(document.getElementById('capChart'), {{
    type: 'doughnut',
    data: {{
        labels: DATA.cap_dist.map(x => x.label),
        datasets: [{{
            data: DATA.cap_dist.map(x => x.count),
            backgroundColor: DATA.cap_dist.map(x =>
                x.label === 'Type 5' ? COLORS.green :
                x.label === 'Type 8' ? COLORS.red : '#94a3b8'),
            borderColor: '#fff', borderWidth: 3,
        }}],
    }},
    options: {{ responsive: true, maintainAspectRatio: false, cutout: '62%',
        plugins: {{ legend: {{ position: 'right' }} }} }},
}});

// ---------- ST bar + MRSA line ----------
new Chart(document.getElementById('stChart'), {{
    type: 'bar',
    data: {{
        labels: DATA.top_sts.map(x => x.label),
        datasets: [
            {{ label: 'Genomes',
               data: DATA.top_sts.map(x => x.count),
               backgroundColor: COLORS.blue, borderRadius: 5,
               yAxisID: 'y', order: 2 }},
            {{ label: 'MRSA %',
               data: DATA.top_sts.map(x => x.mrsa_pct),
               type: 'line', borderColor: COLORS.red, backgroundColor: COLORS.red,
               borderWidth: 2.5, pointRadius: 4, pointHoverRadius: 6,
               tension: 0.3, yAxisID: 'y1', order: 1 }},
        ],
    }},
    options: {{
        responsive: true, maintainAspectRatio: false,
        interaction: {{ mode: 'index', intersect: false }},
        plugins: {{ legend: {{ position: 'top' }} }},
        scales: {{
            y:  {{ beginAtZero: true, position: 'left', title: {{ display: true, text: 'Genome count' }}, grid: {{ color: '#f1f5f9' }} }},
            y1: {{ beginAtZero: true, max: 100, position: 'right', title: {{ display: true, text: 'MRSA %' }}, grid: {{ display: false }}, ticks: {{ callback: v => v + '%' }} }},
            x:  {{ grid: {{ display: false }} }},
        }},
    }},
}});

// ---------- CC bar ----------
new Chart(document.getElementById('ccChart'), {{
    type: 'bar',
    data: {{
        labels: DATA.cc_dist.map(x => x.label),
        datasets: [{{ label: 'Genomes', data: DATA.cc_dist.map(x => x.count),
                       backgroundColor: COLORS.purple, borderRadius: 5 }}],
    }},
    options: {{ responsive: true, maintainAspectRatio: false,
        plugins: {{ legend: {{ display: false }} }},
        scales: {{ y: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }}, x: {{ grid: {{ display: false }} }} }} }},
}});

// ---------- spa horizontal bar ----------
new Chart(document.getElementById('spaChart'), {{
    type: 'bar',
    data: {{
        labels: DATA.spa_top.map(x => x.label),
        datasets: [{{ label: 'Genomes', data: DATA.spa_top.map(x => x.count),
                       backgroundColor: COLORS.green, borderRadius: 5 }}],
    }},
    options: {{ responsive: true, maintainAspectRatio: false, indexAxis: 'y',
        plugins: {{ legend: {{ display: false }} }},
        scales: {{ x: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }}, y: {{ grid: {{ display: false }} }} }} }},
}});

// ---------- SCCmec RPet bar ----------
new Chart(document.getElementById('rpetChart'), {{
    type: 'bar',
    data: {{
        labels: DATA.rpet_dist.map(x => x.label),
        datasets: [{{ label: 'Genomes', data: DATA.rpet_dist.map(x => x.count),
                       backgroundColor: DATA.rpet_dist.map((_, i) => PALETTE[i % PALETTE.length]),
                       borderRadius: 5 }}],
    }},
    options: {{ responsive: true, maintainAspectRatio: false,
        plugins: {{ legend: {{ display: false }} }},
        scales: {{ y: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
                   x: {{ grid: {{ display: false }}, ticks: {{ maxRotation: 30 }} }} }} }},
}});

// ---------- SCCmec CGE bar ----------
new Chart(document.getElementById('cgeChart'), {{
    type: 'bar',
    data: {{
        labels: DATA.cge_dist.map(x => x.label),
        datasets: [{{ label: 'Genomes', data: DATA.cge_dist.map(x => x.count),
                       backgroundColor: DATA.cge_dist.map((_, i) => PALETTE[(i+2) % PALETTE.length]),
                       borderRadius: 5 }}],
    }},
    options: {{ responsive: true, maintainAspectRatio: false,
        plugins: {{ legend: {{ display: false }} }},
        scales: {{ y: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
                   x: {{ grid: {{ display: false }}, ticks: {{ maxRotation: 30 }} }} }} }},
}});

// ---------- Agreement donut ----------
new Chart(document.getElementById('agreeChart'), {{
    type: 'doughnut',
    data: {{
        labels: DATA.agreement.map(x => x.label),
        datasets: [{{
            data: DATA.agreement.map(x => x.count),
            backgroundColor: DATA.agreement.map(x =>
                x.label === 'Agree'         ? COLORS.green :
                x.label === 'Disagree'      ? COLORS.red   :
                x.label === 'One Missing'   ? COLORS.amber : '#94a3b8'),
            borderColor: '#fff', borderWidth: 3,
        }}],
    }},
    options: {{ responsive: true, maintainAspectRatio: false, cutout: '62%',
        plugins: {{ legend: {{ position: 'right' }} }} }},
}});

// ---------- agr donut ----------
new Chart(document.getElementById('agrChart'), {{
    type: 'doughnut',
    data: {{
        labels: DATA.agr_dist.map(x => 'agr ' + x.label),
        datasets: [{{
            data: DATA.agr_dist.map(x => x.count),
            backgroundColor: DATA.agr_dist.map(x => AGR_COLORS[x.label] || '#94a3b8'),
            borderColor: '#fff', borderWidth: 3,
        }}],
    }},
    options: {{ responsive: true, maintainAspectRatio: false, cutout: '62%',
        plugins: {{ legend: {{ position: 'right' }} }} }},
}});

// ---------- SCCmec × agr stacked bar ----------
new Chart(document.getElementById('sccAgrChart'), {{
    type: 'bar',
    data: {{
        labels: DATA.scc_agr.rows,
        datasets: DATA.scc_agr.series.map((agrType, i) => ({{
            label: 'agr ' + agrType,
            data: DATA.scc_agr.data[i],
            backgroundColor: AGR_COLORS[agrType],
            borderRadius: 5,
        }})),
    }},
    options: {{
        responsive: true, maintainAspectRatio: false,
        plugins: {{ legend: {{ position: 'top' }} }},
        scales: {{
            x: {{ stacked: true, grid: {{ display: false }}, ticks: {{ maxRotation: 30 }} }},
            y: {{ stacked: true, beginAtZero: true,
                  title: {{ display: true, text: 'Genomes' }},
                  grid: {{ color: '#f1f5f9' }} }},
        }},
    }},
}});

// ---------- Heatmap (CC × SCCmec RPet) ----------
(function() {{
    const hm = DATA.heatmap;
    const max = Math.max(1, ...hm.data.flat());
    const colorFor = v => {{
        if (v === 0) return '#f8fafc';
        const t = Math.pow(v / max, 0.6);
        const stops = [[240,253,250],[153,246,228],[94,234,212],[20,184,166],[15,118,110],[19,78,74]];
        const [r, g, b] = stops[Math.min(stops.length - 1, Math.floor(t * stops.length))];
        return `rgb(${{r}},${{g}},${{b}})`;
    }};
    const textColor = v => Math.pow(v / max, 0.6) > 0.4 ? '#fff' : '#134e4a';
    const table = document.getElementById('heatmap');
    let html = '<thead><tr><th></th>';
    for (const c of hm.cols) html += '<th>' + shortLabel(c) + '</th>';
    html += '</tr></thead><tbody>';
    for (let i = 0; i < hm.rows.length; i++) {{
        html += '<tr><th class="row-header">' + hm.rows[i] + '</th>';
        for (let j = 0; j < hm.cols.length; j++) {{
            const v = hm.data[i][j];
            html += '<td style="background:' + colorFor(v) + ';color:' + textColor(v) +
                    ';" title="' + hm.rows[i] + ' × ' + hm.cols[j] + ': ' + v + '">' +
                    (v > 0 ? v : '') + '</td>';
        }}
        html += '</tr>';
    }}
    html += '</tbody>';
    table.innerHTML = html;
}})();

// ---------- Capsule by CC stacked ----------
new Chart(document.getElementById('capCcChart'), {{
    type: 'bar',
    data: {{
        labels: DATA.cap_by_cc.rows,
        datasets: [
            {{ label: 'Type 5', data: DATA.cap_by_cc.data[0], backgroundColor: COLORS.green, borderRadius: 5 }},
            {{ label: 'Type 8', data: DATA.cap_by_cc.data[1], backgroundColor: COLORS.red,   borderRadius: 5 }},
        ],
    }},
    options: {{ responsive: true, maintainAspectRatio: false,
        plugins: {{ legend: {{ position: 'top' }} }},
        scales: {{ x: {{ stacked: true, grid: {{ display: false }} }},
                   y: {{ stacked: true, beginAtZero: true, title: {{ display: true, text: 'Genomes' }}, grid: {{ color: '#f1f5f9' }} }} }} }},
}});

// ---------- Alluvial: SCCmec → agr → Capsule → MRSA ----------
(function() {{
    const SVG_NS = 'http://www.w3.org/2000/svg';
    const svg = document.getElementById('alluvial');

    const flows = DATA.alluvial;
    if (!flows.length) {{
        svg.innerHTML = '<text x="550" y="350" text-anchor="middle" fill="#94a3b8" font-size="14">No complete 4-field rows available</text>';
        return;
    }}

    const W = 1100, H = 700;
    const PAD_TOP = 40, PAD_BOT = 40;
    const COL_X = [80, 380, 680, 980];
    const NODE_W = 14;
    const NODE_GAP = 8;

    // Group totals per level
    const LEVELS = ['sccmec', 'agr', 'capsule', 'mrsa'];
    const totals = LEVELS.map(() => new Map());
    for (const f of flows) {{
        LEVELS.forEach((lvl, i) => {{
            const k = f[lvl];
            totals[i].set(k, (totals[i].get(k) || 0) + f.count);
        }});
    }}

    // Sort keys by total desc, but keep agr in I-IV order
    const AGR_ORDER = ['I', 'II', 'III', 'IV'];
    const keysAt = LEVELS.map((lvl, i) => {{
        const entries = [...totals[i].entries()];
        if (lvl === 'agr') {{
            entries.sort((a, b) => AGR_ORDER.indexOf(a[0]) - AGR_ORDER.indexOf(b[0]));
        }} else {{
            entries.sort((a, b) => b[1] - a[1]);
        }}
        return entries.map(e => e[0]);
    }});

    // Total flow count
    const grandTotal = flows.reduce((s, f) => s + f.count, 0);
    const span = H - PAD_TOP - PAD_BOT;

    // Node y-positions per level
    const nodeYs = LEVELS.map((_, i) => {{
        const keys = keysAt[i];
        const totalH = span - NODE_GAP * (keys.length - 1);
        const usedH = [];
        let y = PAD_TOP;
        for (const k of keys) {{
            const h = (totals[i].get(k) / grandTotal) * totalH;
            usedH.push(h);
        }}
        // Column total must equal span; scale proportionally
        const sumH = usedH.reduce((a, b) => a + b, 0);
        const scale = totalH / Math.max(1, sumH);
        const result = [];
        let cur = PAD_TOP;
        for (let j = 0; j < keys.length; j++) {{
            const h = usedH[j] * scale;
            result.push({{ key: keys[j], y: cur, h: h, cursor: cur }});
            cur += h + NODE_GAP;
        }}
        return result;
    }});

    // For each level transition, compute ribbon flows
    const ribbons = [];   // {{fromLevel, fromKey, toKey, count, y0Start, y0End, y1Start, y1End}}
    for (let i = 0; i < LEVELS.length - 1; i++) {{
        const fromLevel = LEVELS[i], toLevel = LEVELS[i + 1];
        const pairCounts = new Map();
        for (const f of flows) {{
            const k = f[fromLevel] + '||' + f[toLevel];
            pairCounts.set(k, (pairCounts.get(k) || 0) + f.count);
        }}

        // Track cursor positions per node
        const cursorsFrom = new Map();
        const cursorsTo   = new Map();
        for (const n of nodeYs[i])     cursorsFrom.set(n.key, n.y);
        for (const n of nodeYs[i + 1]) cursorsTo.set(n.key, n.y);

        // Sort pairs (from asc, then to asc) for tidy stacking
        const sorted = [...pairCounts.entries()].sort((a, b) => {{
            const [fa, ta] = a[0].split('||');
            const [fb, tb] = b[0].split('||');
            const ia = keysAt[i].indexOf(fa), ib = keysAt[i].indexOf(fb);
            if (ia !== ib) return ia - ib;
            return keysAt[i + 1].indexOf(ta) - keysAt[i + 1].indexOf(tb);
        }});

        for (const [key, count] of sorted) {{
            const [fromKey, toKey] = key.split('||');
            const fromNode = nodeYs[i].find(n => n.key === fromKey);
            const toNode   = nodeYs[i + 1].find(n => n.key === toKey);
            if (!fromNode || !toNode) continue;

            const fromColTotal = totals[i].get(fromKey);
            const toColTotal   = totals[i + 1].get(toKey);
            const fromColSpan  = fromNode.h;
            const toColSpan    = toNode.h;

            const hFrom = (count / fromColTotal) * fromColSpan;
            const hTo   = (count / toColTotal)   * toColSpan;

            const y0Start = cursorsFrom.get(fromKey);
            const y0End   = y0Start + hFrom;
            const y1Start = cursorsTo.get(toKey);
            const y1End   = y1Start + hTo;

            cursorsFrom.set(fromKey, y0End);
            cursorsTo.set(toKey, y1End);

            ribbons.push({{
                fromLevel: i,
                fromKey, toKey, count,
                x0: COL_X[i] + NODE_W,
                x1: COL_X[i + 1],
                y0Start, y0End, y1Start, y1End,
            }});
        }}
    }}

    // Color helper per level
    function nodeColor(levelIdx, key) {{
        if (levelIdx === 1) return AGR_COLORS[key] || '#94a3b8';   // agr
        if (levelIdx === 3) return MRSA_COLORS[key] || '#94a3b8';  // MRSA
        if (levelIdx === 2) return key === 'Type 5' ? COLORS.green : key === 'Type 8' ? COLORS.red : '#94a3b8';
        return PALETTE[keysAt[0].indexOf(key) % PALETTE.length];   // SCCmec
    }}

    // Draw ribbons first (behind nodes)
    for (const r of ribbons) {{
        const c = nodeColor(r.fromLevel, r.fromKey);
        const path = document.createElementNS(SVG_NS, 'path');
        const mx0 = (r.x0 + r.x1) / 2;
        path.setAttribute('d',
            `M ${{r.x0}} ${{r.y0Start}} ` +
            `C ${{mx0}} ${{r.y0Start}}, ${{mx0}} ${{r.y1Start}}, ${{r.x1}} ${{r.y1Start}} ` +
            `L ${{r.x1}} ${{r.y1End}} ` +
            `C ${{mx0}} ${{r.y1End}}, ${{mx0}} ${{r.y0End}}, ${{r.x0}} ${{r.y0End}} Z`
        );
        path.setAttribute('fill', c);
        path.setAttribute('fill-opacity', '0.4');
        path.setAttribute('class', 'alluvial-flow');
        const title = document.createElementNS(SVG_NS, 'title');
        title.textContent = `${{r.fromKey}} → ${{r.toKey}}: ${{r.count.toLocaleString()}} genomes`;
        path.appendChild(title);
        svg.appendChild(path);
    }}

    // Draw nodes + labels
    for (let i = 0; i < LEVELS.length; i++) {{
        for (const n of nodeYs[i]) {{
            const c = nodeColor(i, n.key);
            const g = document.createElementNS(SVG_NS, 'g');
            g.setAttribute('class', 'alluvial-node');

            const rect = document.createElementNS(SVG_NS, 'rect');
            rect.setAttribute('x', COL_X[i]);
            rect.setAttribute('y', n.y);
            rect.setAttribute('width', NODE_W);
            rect.setAttribute('height', Math.max(2, n.h));
            rect.setAttribute('rx', 3);
            rect.setAttribute('fill', c);
            g.appendChild(rect);

            const label = document.createElementNS(SVG_NS, 'text');
            const total = totals[i].get(n.key);
            const isRight = i === LEVELS.length - 1;
            const labelX = isRight ? COL_X[i] - 8 : COL_X[i] + NODE_W + 8;
            label.setAttribute('x', labelX);
            label.setAttribute('y', n.y + n.h / 2 + 4);
            label.setAttribute('text-anchor', isRight ? 'end' : 'start');
            label.setAttribute('font-size', '12');
            label.setAttribute('font-weight', '700');
            label.setAttribute('fill', '#334155');
            label.textContent = `${{shortLabel(n.key)}} (${{total.toLocaleString()}})`;
            g.appendChild(label);

            const tooltip = document.createElementNS(SVG_NS, 'title');
            tooltip.textContent = `${{n.key}}: ${{total.toLocaleString()}} genomes`;
            g.appendChild(tooltip);

            svg.appendChild(g);
        }}

        // Column header
        const header = document.createElementNS(SVG_NS, 'text');
        const headers = ['SCCmec', 'agr', 'Capsule', 'MRSA'];
        header.setAttribute('x', COL_X[i] + NODE_W / 2);
        header.setAttribute('y', 20);
        header.setAttribute('text-anchor', 'middle');
        header.setAttribute('font-size', '13');
        header.setAttribute('font-weight', '800');
        header.setAttribute('fill', '#0a1628');
        header.textContent = headers[i];
        svg.appendChild(header);
    }}
}})();
</script>
</body>
</html>'''

    out_path.write_text(html, encoding="utf-8")
    return out_path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Generate SAURUS statistics page")
    ap.add_argument("--dir", default=".", help="Directory with merged TSVs")
    ap.add_argument("-o", "--output", default="statistics.html")
    args = ap.parse_args()

    merged = Path(args.dir).resolve()
    out_path = Path(args.output).resolve()

    print("=" * 60)
    print("SAURUS STATISTICS PAGE GENERATOR")
    print("=" * 60)

    stats, data = build_data(merged)

    print()
    print(f"   Total genomes:    {stats['total']:,}")
    print(f"   MRSA:             {stats['mrsa']:,} ({stats['mrsa_pct']}%)")
    print(f"   Unique STs:       {stats['unique_sts']:,}")
    print(f"   Unique CCs:       {stats['unique_ccs']}")
    print(f"   Unique spa:       {stats['unique_spa']:,}")
    print(f"   Unique SCCmec:    {stats['unique_rpet']:,} (RPet) / {stats['unique_cge']:,} (CGE)")
    print(f"   RPet ↔ CGE agree: {stats['agree_pct']}%")
    print(f"   Alluvial flows:   {len(data['alluvial'])} unique 4-field combinations")

    build_html(stats, data, out_path)
    print(f"\n✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()