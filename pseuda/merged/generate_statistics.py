#!/usr/bin/env python3
"""
generate_statistics.py — PSEUDA statistics page (v3).

Cross-tabulates MLST × O-serotype × source × year across the typed subset,
plus baseline geography/QC charts. No gene content (that lives on the AMR
and Virulence pages).

v3 (ARGUS family chrome + deterministic ordering):
  • Canonical NAV + FOOTER baked verbatim from the gene page (cyan active
    pill, docs-root hrefs) — replaces the duplicated nav CSS and the old
    red #dc2626 active pill.
  • CSS_BASE verbatim from the trends generator; page accent is cyan
    #06b6d4 everywhere (gold reserved for the single ARGUS family mention
    in the footer).
  • Deterministic ordering law: every top-N uses sorted(counter.items(),
    key=lambda kv: (-kv[1], kv[0])) — never most_common().
  • Empty-state guards on every chart; Chart.js defaults themed once.
  • O6 (red) / O11 (orange) vaccine-target highlights kept — semantic
    data colors, not chrome.

Reads:   merged/metadata.tsv, merged/mlst_all.tsv, merged/past_all.tsv
Writes:  docs/statistics.html

Run from ~/pseuda/merged:
    python3 generate_statistics.py
Charts load assets/chart.min.js — serve locally for file:// fallbacks:
    cd ~/pseuda/docs && python3 -m http.server 8000

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import argparse
import sys
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

ROOT      = Path(__file__).resolve().parent.parent
MERGED    = ROOT / "merged"
DOCS      = ROOT / "docs"
PAGE_ACCENT = "#06b6d4"

NULL_SET = {
    "", "—", "–", "NA", "ND", "not collected", "not provided", "missing",
    "unknown", "na", "n/a", "none", "not applicable", "Not Assigned",
}

# Color maps — O6 and O11 highlighted (vaccine targets); semantic data colors
OTYPE_COLORS = {
    "O6":  "#dc2626",
    "O11": "#f97316",
}
OTYPE_FALLBACK = [
    "#06b6d4", "#0891b2", "#14b8a6", "#22d3ee", "#0ea5e9",
    "#3b82f6", "#6366f1", "#8b5cf6", "#a855f7", "#d946ef",
    "#ec4899", "#f43f5e", "#84cc16", "#facc15",
]

SOURCE_COLORS = {
    "respiratory":            "#dc2626",
    "blood":                  "#ef4444",
    "urinary":                "#f97316",
    "skin/wound":             "#f59e0b",
    "environmental":          "#10b981",
    "clinical (unspecified)": "#06b6d4",
    "healthcare setting":     "#0891b2",
    "gastrointestinal":       "#14b8a6",
    "culture/lab":            "#64748b",
    "tissue (unspecified)":   "#8b5cf6",
}

ST_PALETTE = [
    "#dc2626", "#f97316", "#f59e0b", "#84cc16", "#10b981",
    "#14b8a6", "#06b6d4", "#0891b2", "#3b82f6", "#6366f1",
    "#8b5cf6", "#a855f7", "#d946ef", "#ec4899", "#f43f5e",
]

DECADE_COLORS = {
    "1990s": "#64748b",
    "2000s": "#0891b2",
    "2010s": "#06b6d4",
    "2020s": "#f59e0b",
}


# =========================================================================
# HELPERS  (deterministic ordering law: (-count, key) — never most_common)
# =========================================================================
def _top(counter, n):
    return sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))[:n]


def load_csv(path):
    if not path.exists():
        return []
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append(r)
    return rows


def get_clean(row, key):
    v = (row.get(key) or "").strip()
    if v in NULL_SET:
        return None
    return v


def decade_of(year):
    try:
        y = int(year)
        if 1900 <= y <= 2100:
            return f"{(y // 10) * 10}s"
    except (ValueError, TypeError):
        pass
    return None


# =========================================================================
# AGGREGATE
# =========================================================================
def aggregate(meta_rows, mlst_rows, past_rows):
    # Join per-genome
    per_genome = {}
    for r in mlst_rows:
        acc = (r.get("accession") or "").strip()
        st = get_clean(r, "ST")
        if acc and st:
            per_genome.setdefault(acc, {})["st"] = st
    for r in past_rows:
        acc = (r.get("accession") or "").strip()
        ot = get_clean(r, "O_Serotype")
        if acc and ot:
            per_genome.setdefault(acc, {})["otype"] = ot

    for r in meta_rows:
        acc = (r.get("accession") or "").strip()
        if acc not in per_genome:
            continue
        info = per_genome[acc]
        info["source"]  = get_clean(r, "source")
        info["year"]    = get_clean(r, "year")
        info["country"] = get_clean(r, "country")

    # Baseline distributions
    total = len(meta_rows)
    st_c, otype_c = Counter(), Counter()
    country_c, source_c, year_c, asm_c = Counter(), Counter(), Counter(), Counter()
    checkm_vals = []
    n_st = n_ot = n_both = 0
    qc_pass = 0

    for r in meta_rows:
        c = get_clean(r, "country")
        if c:
            country_c[c] += 1
        s = get_clean(r, "source")
        if s:
            source_c[s] += 1
        y = get_clean(r, "year")
        if y and y.isdigit() and 1900 <= int(y) <= datetime.now().year + 1:
            year_c[int(y)] += 1
        a = get_clean(r, "assembly_level")
        if a:
            asm_c[a] += 1
        try:
            v = float(r.get("checkm_completeness") or "")
            if v > 0:
                checkm_vals.append(v)
                if v >= 95:
                    qc_pass += 1
        except (ValueError, TypeError):
            pass

    for acc, info in per_genome.items():
        if "st" in info:
            st_c[info["st"]] += 1
            n_st += 1
        if "otype" in info:
            otype_c[info["otype"]] += 1
            n_ot += 1
        if "st" in info and "otype" in info:
            n_both += 1

    # Cross-tab matrices
    st_otype  = defaultdict(Counter)   # st    -> otype  -> n
    st_source = defaultdict(Counter)   # st    -> source -> n
    st_decade = defaultdict(Counter)   # st    -> decade -> n
    ot_source = defaultdict(Counter)   # otype -> source -> n
    ot_decade = defaultdict(Counter)   # otype -> decade -> n

    for info in per_genome.values():
        st = info.get("st")
        ot = info.get("otype")
        src = info.get("source")
        dec = decade_of(info.get("year"))
        if st and ot:
            st_otype[st][ot] += 1
        if st and src:
            st_source[st][src] += 1
        if st and dec:
            st_decade[st][dec] += 1
        if ot and src:
            ot_source[ot][src] += 1
        if ot and dec:
            ot_decade[ot][dec] += 1

    # Top-N selections (deterministic)
    top15_sts = [s for s, _ in _top(st_c, 15)]
    top10_sts = [s for s, _ in _top(st_c, 10)]
    all_otypes = [o for o, _ in _top(otype_c, len(otype_c))]
    top_sources = [s for s, _ in _top(source_c, 8)]
    all_decades = ["1990s", "2000s", "2010s", "2020s"]

    # ST × O-type datasets
    st_otype_ds = []
    for i, ot in enumerate(all_otypes):
        color = OTYPE_COLORS.get(ot) or OTYPE_FALLBACK[i % len(OTYPE_FALLBACK)]
        st_otype_ds.append({
            "label": ot,
            "data":  [st_otype[st].get(ot, 0) for st in top15_sts],
            "color": color,
        })

    # ST × Source datasets
    st_source_ds = []
    for i, src in enumerate(top_sources):
        color = SOURCE_COLORS.get(src) or OTYPE_FALLBACK[i % len(OTYPE_FALLBACK)]
        st_source_ds.append({
            "label": src,
            "data":  [st_source[st].get(src, 0) for st in top15_sts],
            "color": color,
        })

    # ST × Decade datasets
    st_decade_ds = []
    for i, st in enumerate(top10_sts):
        st_decade_ds.append({
            "label": f"ST{st}",
            "data":  [st_decade[st].get(d, 0) for d in all_decades],
            "color": ST_PALETTE[i % len(ST_PALETTE)],
        })

    # O-type × Source datasets
    ot_source_ds = []
    for i, src in enumerate(top_sources):
        color = SOURCE_COLORS.get(src) or OTYPE_FALLBACK[i % len(OTYPE_FALLBACK)]
        ot_source_ds.append({
            "label": src,
            "data":  [ot_source[ot].get(src, 0) for ot in all_otypes],
            "color": color,
        })

    # O-type × Decade datasets
    ot_decade_ds = []
    for i, dec in enumerate(all_decades):
        ot_decade_ds.append({
            "label": dec,
            "data":  [ot_decade[ot].get(dec, 0) for ot in all_otypes],
            "color": DECADE_COLORS.get(dec) or OTYPE_FALLBACK[i % len(OTYPE_FALLBACK)],
        })

    # CheckM histogram (20 bins of 5%)
    hist = [0] * 20
    for v in checkm_vals:
        hist[min(19, max(0, int(v // 5)))] += 1

    return {
        "total":         total,
        "n_st_typed":    n_st,
        "n_ot_typed":    n_ot,
        "n_both_typed":  n_both,
        "n_countries":   len(country_c),
        "n_sources":     len(source_c),
        "n_qc_pass":     qc_pass,
        "n_checkm":      len(checkm_vals),

        "st_top20":      [{"label": f"ST{s}", "count": c} for s, c in _top(st_c, 20)],
        "otype_dist":    [{"label": o, "count": c} for o, c in _top(otype_c, len(otype_c))],

        "st_otype_labels":  [f"ST{st}" for st in top15_sts],
        "st_otype_ds":      st_otype_ds,

        "st_source_labels": [f"ST{st}" for st in top15_sts],
        "st_source_ds":     st_source_ds,

        "st_decade_labels": all_decades,
        "st_decade_ds":     st_decade_ds,

        "ot_source_labels": all_otypes,
        "ot_source_ds":     ot_source_ds,

        "ot_decade_labels": all_otypes,
        "ot_decade_ds":     ot_decade_ds,

        "countries":     [{"label": c, "count": n} for c, n in _top(country_c, 20)],
        "sources":       [{"label": s, "count": n} for s, n in _top(source_c, 20)],
        "years":         sorted([[y, n] for y, n in year_c.items()]),
        "assembly":      [{"label": a, "count": n} for a, n in _top(asm_c, len(asm_c))],
        "checkm_hist":   hist,
        "generated":     "",  # deterministic: footer stamp is client-side
    }


CSS_BASE = """
:root{--navy:#0a1628;--accent:__ACCENT__;--accent-dark:#0e7490;--bg:#f8fafc;--card:#fff;--text:#1e293b;--muted:#64748b;--border:#e2e8f0;}
*{margin:0;padding:0;box-sizing:border-box;}
body{font-family:'Inter',-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;background:var(--bg);color:var(--text);line-height:1.5;}

/* ── Nav (canonical, matches the ARGUS family) ── */
.argus-nav{background:var(--navy);color:#fff;padding:20px 32px;display:flex;align-items:center;justify-content:space-between;gap:24px;box-shadow:0 2px 12px rgba(0,0,0,.15);position:sticky;top:0;z-index:100;border-bottom:2px solid __ACCENT__44;}
.argus-nav .brand{display:flex;align-items:center;gap:20px;text-decoration:none;flex-shrink:0;}
.argus-nav .brand-emoji{font-size:5.6em;line-height:1;filter:drop-shadow(0 0 14px __ACCENT__aa);flex-shrink:0;}
.argus-nav .brand-text{display:flex;flex-direction:column;gap:3px;}
.argus-nav .brand-name{font-weight:900;font-size:3.45em;letter-spacing:2px;color:var(--accent);line-height:1;}
.argus-nav .brand-tagline{font-size:1em;font-weight:400;color:#94a3b8;line-height:1.15;max-width:520px;}
.argus-nav .links{display:flex;gap:3px;align-items:center;flex-wrap:wrap;}
.argus-nav .links a{color:#cbd5e1;text-decoration:none;padding:7px 12px;border-radius:6px;font-size:.84em;font-weight:500;transition:all .15s;white-space:nowrap;}
.argus-nav .links a:hover{background:rgba(255,255,255,.08);color:#fff;}
.argus-nav .links a.active{background:var(--accent);color:#fff;font-weight:700;box-shadow:0 3px 10px __ACCENT__66;}

.page-header{background:radial-gradient(circle at 20% 25%,__ACCENT__26 0%,transparent 55%),radial-gradient(circle at 80% 75%,rgba(14,116,144,.12) 0%,transparent 50%),linear-gradient(135deg,var(--navy) 0%,#0c4a6e 55%,#155e75 100%);color:#fff;padding:44px 32px 36px;position:relative;overflow:hidden;}
.page-header::before{content:'';position:absolute;inset:0;background-image:radial-gradient(circle,rgba(255,255,255,.08) 1px,transparent 1px);background-size:36px 36px;opacity:.6;pointer-events:none;}
.page-header .inner{position:relative;z-index:1;max-width:1400px;}
.page-header .eyebrow{display:inline-flex;align-items:center;gap:8px;font-size:.78em;font-weight:800;letter-spacing:1.5px;text-transform:uppercase;color:#67e8f9;padding:5px 14px;border-radius:20px;background:__ACCENT__22;border:1px solid __ACCENT__44;margin-bottom:12px;}
.page-header h1{font-size:2.6em;margin-bottom:6px;font-weight:900;letter-spacing:-.5px;line-height:1.1;}
.page-header .subtitle{color:#cbd5e1;font-size:1.05em;margin-bottom:26px;}
.stat-row{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;max-width:1400px;}
.stat-card{background:rgba(255,255,255,.06);border:1px solid rgba(255,255,255,.12);border-radius:10px;padding:14px 16px;backdrop-filter:blur(8px);transition:all .2s;}
.stat-card:hover{background:rgba(255,255,255,.09);border-color:__ACCENT__66;transform:translateY(-2px);}
.stat-card.highlight{background:__ACCENT__33;border-color:__ACCENT__88;}
.stat-card .value{font-size:1.65em;font-weight:900;color:#67e8f9;line-height:1.1;letter-spacing:-.5px;}
.stat-card.highlight .value{color:#f0fdff;}
.stat-card .label{font-size:.74em;color:#cbd5e1;text-transform:uppercase;letter-spacing:.6px;margin-top:4px;font-weight:600;}

main{max-width:1400px;margin:0 auto;padding:28px 32px 60px;}

/* ── How-to (first-timer panel) ── */
.howto{background:var(--card);border:1px solid var(--border);border-radius:12px;margin-bottom:20px;box-shadow:0 2px 8px rgba(0,0,0,.04);overflow:hidden;}
.howto summary{cursor:pointer;padding:13px 20px;font-weight:700;font-size:.95em;color:var(--text);user-select:none;list-style:none;display:flex;align-items:center;gap:8px;}
.howto summary::-webkit-details-marker{display:none;}
.howto summary::after{content:'▸';margin-left:auto;color:var(--muted);transition:transform .15s;font-size:1.1em;}
.howto[open] summary::after{transform:rotate(90deg);}
.howto summary:hover{color:var(--accent);}
.howto-body{padding:6px 20px 16px;font-size:.9em;color:#334155;border-top:1px solid var(--border);}
.howto-body ul{margin:10px 0 4px;padding-left:20px;}
.howto-body li{margin-bottom:7px;font-weight:500;}
.howto-body strong{color:var(--accent-dark);}
.howto-body code{background:#ecfeff;color:#0e7490;font-weight:800;padding:1px 6px;border-radius:4px;font-size:.92em;border:1px solid #a5f3fc;font-family:'SF Mono',Monaco,monospace;}

/* ── Controls ── */
/* v2: search tips are BIG and BOLD (ARGUS family standard) */

/* ── Loading banner (chunked loading) ── */

/* ── Export bar ── */

/* ── Column panel ── */

/* ── Table ── */
.stat-card.warn{background:rgba(245,158,11,.16);border-color:rgba(245,158,11,.45);}
.stat-card.warn .value{color:#fcd34d;}

/* ── Pagination ── */

/* ── Note ── */
.note-block{background:#f0fdfa;border:1px solid #a5f3fc;border-radius:12px;padding:18px 22px;margin-top:24px;font-size:.9em;color:#155e75;}
.note-block h3{font-size:1em;margin-bottom:8px;color:#0e7490;}
.note-block p{margin:6px 0;}
.note-block code{background:#cffafe;padding:1px 6px;border-radius:4px;font-family:'SF Mono',Monaco,monospace;font-size:.88em;}
.note-block .cite{margin-top:10px;padding-top:10px;border-top:1px dashed #a5f3fc;}
.note-block .warn{background:#fffbeb;border:1px solid #fde68a;color:#78350f;border-radius:8px;padding:10px 14px;margin-top:10px;}
/* ── Tabs (Master Table / ST × O-Antigen) ── */

/* ── ST × O matrix ── */
@media (max-width:700px){.tabs{width:100%;flex-direction:column;}}

/* ---- comprehensive footer (cyan reskin; gold ONLY for the ARGUS mention) ---- */
.argus-footer{background:var(--navy);color:#94a3b8;margin-top:40px;padding:0;text-align:left;font-size:0.88em;line-height:1.6;border-top:2px solid __ACCENT__33;}
.sf-wrap{max-width:1180px;margin:0 auto;padding:0 32px;}
.sf-grid{display:grid;grid-template-columns:1.35fr 1fr 1.1fr 1fr;gap:32px;padding:46px 0 38px;}
.sf-logo{font-size:1.55em;font-weight:900;color:var(--accent);letter-spacing:1.5px;margin-bottom:10px;}
.sf-fullname{color:#cbd5e1;font-weight:600;line-height:1.5;margin-bottom:12px;}
.sf-mission{color:#94a3b8;margin-bottom:12px;}
.sf-affil{color:#64748b;font-size:0.92em;margin-bottom:14px;}
.sf-star{display:inline-block;background:rgba(6,182,212,0.12);border:1px solid rgba(6,182,212,0.35);color:#67e8f9;padding:7px 14px;border-radius:8px;text-decoration:none;font-weight:700;font-size:0.9em;transition:background 0.15s;}
.sf-star:hover{background:rgba(6,182,212,0.25);}
.sf-argus{margin-top:12px;color:#d4af37;font-weight:700;font-size:0.92em;}
.sf-head{color:#67e8f9;font-weight:800;font-size:0.78em;text-transform:uppercase;letter-spacing:1.2px;margin-bottom:13px;padding-bottom:8px;border-bottom:1px solid rgba(6,182,212,0.2);}
.sf-col ul{list-style:none;margin:0;padding:0;}
.sf-col li{margin-bottom:9px;}
.sf-col a{color:#cbd5e1;text-decoration:none;font-weight:500;border-bottom:1px dotted rgba(203,213,225,0.3);transition:color 0.15s;}
.sf-col a:hover{color:#67e8f9;border-bottom-color:#67e8f9;}
.sf-emoji{display:inline-block;width:1.6em;text-align:center;}
.sf-note{color:#64748b;font-size:0.88em;margin-top:10px;}
.sf-band{background:rgba(255,255,255,0.03);border-top:1px solid rgba(6,182,212,0.12);padding:15px 0;}
.sf-band strong{color:#67e8f9;font-weight:800;}
.sf-band a{color:#67e8f9;text-decoration:none;font-weight:600;}
.sf-band a:hover{text-decoration:underline;}
.sf-bottom{border-top:1px solid rgba(6,182,212,0.15);margin-top:2px;padding:18px 0 26px;display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px 20px;align-items:baseline;}
.sf-legal{color:#64748b;font-size:0.9em;}
.sf-legal a{color:#94a3b8;text-decoration:none;}
.sf-legal a:hover{color:#67e8f9;}
@media (max-width:900px){.sf-grid{grid-template-columns:1fr 1fr;}}
@media (max-width:600px){.sf-grid{grid-template-columns:1fr;}.sf-bottom{flex-direction:column;text-align:center;}}
/* ── Gene picker (v2 gene-page additions) ── */
.mode-toggle{display:flex;gap:2px;background:#f1f5f9;padding:4px;border-radius:8px;margin-left:auto;}
.mode-btn{padding:6px 16px;border:none;border-radius:6px;background:transparent;cursor:pointer;font-size:.85em;font-weight:700;color:var(--muted);font-family:inherit;transition:all .15s;}
.mode-btn.active{background:#fff;color:var(--accent);box-shadow:0 1px 3px rgba(0,0,0,.08);}
"""


# =========================================================================
# PAGE CSS (statistics-specific; chrome comes from CSS_BASE)
# =========================================================================
CSS_STATS = """
.page-header { background:
    radial-gradient(circle at 20% 25%, rgba(6,182,212,0.15) 0%, transparent 55%),
    radial-gradient(circle at 80% 75%, rgba(8,145,178,0.10) 0%, transparent 50%),
    linear-gradient(135deg, #0a1628 0%, #0c4a6e 55%, #155e75 100%);
    color: white; padding: 40px 32px 32px; position: relative; overflow: hidden; }
.page-header::before { content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 36px 36px; opacity: 0.4; pointer-events: none; }
.page-header .inner { position: relative; z-index: 1; max-width: 1500px; }
.page-header h1 { font-size: 2.2em; margin-bottom: 6px; font-weight: 900; }
.page-header .subtitle { color: #a5f3fc; font-size: 1.05em; margin-bottom: 24px; }

.stat-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr));
    gap: 14px; max-width: 1500px; }
.stat-card { background: rgba(255,255,255,0.06);
    border: 1px solid rgba(255,255,255,0.12);
    border-radius: 10px; padding: 16px 18px; backdrop-filter: blur(8px); }
.stat-card.highlight { background: rgba(6,182,212,0.20); border-color: rgba(6,182,212,0.55); }
.stat-card .value { font-size: 1.9em; font-weight: 900; color: #67e8f9; line-height: 1.1; }
.stat-card.highlight .value { color: #f0fdff; }
.stat-card .label { font-size: 0.82em; color: #cbd5e1; text-transform: uppercase;
    letter-spacing: 0.5px; margin-top: 4px; font-weight: 600; }

main { max-width: 1500px; margin: 0 auto; padding: 28px 32px 60px; }
.section-title { font-size: 1.45em; color: #0a1628;
    margin: 40px 0 6px; font-weight: 800;
    padding-bottom: 10px; border-bottom: 3px solid #06b6d4;
    display: inline-block; }
.section-sub { color: #64748b; font-size: 0.94em;
    margin-bottom: 22px; max-width: 900px; line-height: 1.65; }

.chart-grid { display: grid; gap: 20px; margin-bottom: 24px; }
.chart-grid.two { grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); }
.chart-grid.full { grid-template-columns: 1fr; }
.chart-card { background: #fff; border-radius: 14px;
    border: 1px solid #e2e8f0;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    padding: 20px 22px; transition: all 0.2s; }
.chart-card:hover { box-shadow: 0 8px 24px rgba(0,0,0,0.08); }
.chart-card h3 { font-size: 1.05em; color: #0a1628; font-weight: 800; margin-bottom: 4px; }
.chart-card .chart-sub { font-size: 0.82em; color: #64748b; margin-bottom: 16px; }
.chart-canvas-wrap { position: relative; height: 340px; }
.chart-canvas-wrap.tall { height: 500px; }

.empty-state { text-align: center; padding: 60px 20px; color: #64748b;
    background: #fff; border-radius: 12px; border: 1px solid #e2e8f0; }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }
.empty-state strong { color: #0a1628; }

.note-block { background: linear-gradient(135deg, #ecfeff 0%, #f0fdff 100%);
    border-left: 5px solid #06b6d4; border-radius: 12px;
    padding: 18px 24px; margin: 28px 0; color: #155e75;
    font-size: 0.92em; line-height: 1.65; }
.note-block strong { color: #0891b2; font-weight: 800; }
.note-block code { background: rgba(255,255,255,0.7); padding: 2px 7px;
    border-radius: 4px; font-family: monospace; font-size: 0.9em; }
.note-block a { color: #0891b2; font-weight: 700; }

@media (max-width: 900px) {
    .chart-grid.two { grid-template-columns: 1fr; }
}
@media (max-width: 700px) {
    .page-header { padding: 28px 20px 24px; }
    main { padding: 20px 16px 40px; }
    .chart-canvas-wrap.tall { height: 400px; }
}
"""


# =========================================================================
# JS
# =========================================================================
JS = r"""
const STATS = __STATS__;
const ACCENT = '#06b6d4';
const OTYPE_COLORS = __OTYPE_COLORS__;
const OTYPE_FALLBACK = __OTYPE_FALLBACK__;

Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';
Chart.defaults.plugins.legend.labels.boxWidth = 12;
Chart.defaults.plugins.legend.labels.padding = 10;
Chart.defaults.plugins.legend.labels.font = { size: 11 };

const CYAN_PALETTE = ['#06b6d4','#0891b2','#14b8a6','#22d3ee','#5eead4',
                      '#0e7490','#155e75','#67e8f9','#0d9488','#0ea5e9',
                      '#0284c7','#0369a1','#38bdf8','#7dd3fc','#bae6fd'];

function cyanFor(n) {
    return Array.from({length: n}, (_, i) => CYAN_PALETTE[i % CYAN_PALETTE.length]);
}
function shortLabel(s, max) {
    max = max || 26; s = String(s);
    return s.length <= max ? s : s.slice(0, max - 1) + '…';
}
function emptyState(el, msg) {
    if (el && el.parentElement) {
        el.parentElement.innerHTML = '<div class="empty-state"><div class="icon">🫥</div><div>' +
            msg + '</div></div>';
    }
}
function fillGenerated() {
    const el = document.getElementById('generated-at');
    if (el && STATS.generated) el.textContent = 'Updated ' + STATS.generated;
}

// ── 1. Top 20 STs ────────────────────────────────────────────────────
function renderSTDist() {
    const el = document.getElementById('stChart');
    if (!STATS.st_top20 || !STATS.st_top20.length) { emptyState(el, 'No MLST typing data yet'); return; }
    new Chart(el, {
        type: 'bar',
        data: {
            labels: STATS.st_top20.map(x => x.label),
            datasets: [{
                data: STATS.st_top20.map(x => x.count),
                backgroundColor: cyanFor(STATS.st_top20.length),
                borderRadius: 5,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: { legend: { display: false } },
            scales: {
                x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                y: { grid: { display: false }, ticks: { font: { size: 11 } } },
            },
        },
    });
}

// ── 2. O-Serotype doughnut ───────────────────────────────────────────
function renderOtypeDist() {
    const el = document.getElementById('otypeChart');
    if (!STATS.otype_dist || !STATS.otype_dist.length) { emptyState(el, 'No PAST typing data yet'); return; }
    let fbIdx = 0;
    const colors = STATS.otype_dist.map(x => {
        if (OTYPE_COLORS[x.label]) return OTYPE_COLORS[x.label];
        return OTYPE_FALLBACK[fbIdx++ % OTYPE_FALLBACK.length];
    });
    new Chart(el, {
        type: 'doughnut',
        data: {
            labels: STATS.otype_dist.map(x => x.label),
            datasets: [{ data: STATS.otype_dist.map(x => x.count),
                         backgroundColor: colors, borderColor: '#fff', borderWidth: 3 }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '55%',
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, padding: 8 } },
                tooltip: { callbacks: { label: c => {
                    const total = c.dataset.data.reduce((a, b) => a + b, 0);
                    return c.label + ': ' + c.parsed.toLocaleString() +
                        ' (' + ((c.parsed / total) * 100).toFixed(1) + '%)';
                }}},
            },
        },
    });
}

// ── Shared stacked bar renderer ──────────────────────────────────────
function renderStacked(canvasId, labels, datasets, options) {
    const el = document.getElementById(canvasId);
    if (!el) return;
    if (!labels || !labels.length || !datasets || !datasets.length) {
        emptyState(el, (options && options.emptyMsg) || 'No data yet');
        return;
    }
    const config = {
        type: 'bar',
        data: {
            labels: labels,
            datasets: datasets.map(ds => ({
                label: ds.label,
                data: ds.data,
                backgroundColor: ds.color || '#06b6d4',
            })),
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: {
                legend: {
                    position: 'bottom',
                    labels: { boxWidth: 10, padding: 6, font: { size: 10 } },
                },
                tooltip: { callbacks: { label: c => c.dataset.label + ': ' + c.parsed.y.toLocaleString() } },
            },
            scales: {
                x: { stacked: true, grid: { display: false }, ticks: { font: { size: 10 } } },
                y: { stacked: true, beginAtZero: true, grid: { color: '#f1f5f9' } },
            },
        },
    };
    if (options && options.indexAxis) {
        config.options.indexAxis = options.indexAxis;
        config.options.scales = {
            x: { stacked: true, beginAtZero: true, grid: { color: '#f1f5f9' } },
            y: { stacked: true, grid: { display: false }, ticks: { font: { size: 10 } } },
        };
    }
    new Chart(el, config);
}

// ── Baseline geography + QC ──────────────────────────────────────────
function renderCountries() {
    const el = document.getElementById('countryChart');
    if (!STATS.countries || !STATS.countries.length) { emptyState(el, 'No country data'); return; }
    new Chart(el, {
        type: 'bar',
        data: {
            labels: STATS.countries.map(x => shortLabel(x.label, 22)),
            datasets: [{ data: STATS.countries.map(x => x.count),
                         backgroundColor: cyanFor(STATS.countries.length), borderRadius: 5 }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: { legend: { display: false } },
            scales: {
                x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                y: { grid: { display: false }, ticks: { font: { size: 10 } } },
            },
        },
    });
}

function renderSources() {
    const el = document.getElementById('sourceChart');
    if (!STATS.sources || !STATS.sources.length) { emptyState(el, 'No source data'); return; }
    new Chart(el, {
        type: 'bar',
        data: {
            labels: STATS.sources.map(x => shortLabel(x.label, 22)),
            datasets: [{ data: STATS.sources.map(x => x.count),
                         backgroundColor: cyanFor(STATS.sources.length), borderRadius: 5 }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: { legend: { display: false } },
            scales: {
                x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                y: { grid: { display: false }, ticks: { font: { size: 10 } } },
            },
        },
    });
}

function renderYearTimeline() {
    const el = document.getElementById('yearChart');
    if (!STATS.years || !STATS.years.length) { emptyState(el, 'No year data'); return; }
    new Chart(el, {
        type: 'line',
        data: {
            labels: STATS.years.map(x => String(x[0])),
            datasets: [{ data: STATS.years.map(x => x[1]), borderColor: ACCENT,
                backgroundColor: 'rgba(6,182,212,0.15)', borderWidth: 2.5,
                pointRadius: 2.5, pointHoverRadius: 5, tension: 0.25, fill: true }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { display: false } },
            scales: {
                y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                x: { grid: { display: false }, ticks: { maxRotation: 60, autoSkip: true, maxTicksLimit: 25 } },
            },
        },
    });
}

function renderAssembly() {
    const el = document.getElementById('asmChart');
    if (!STATS.assembly || !STATS.assembly.length) return;
    const ASM_COLORS = { 'Complete Genome': '#10b981', 'Chromosome': ACCENT,
                         'Scaffold': '#f59e0b', 'Contig': '#dc2626' };
    new Chart(el, {
        type: 'doughnut',
        data: {
            labels: STATS.assembly.map(x => x.label),
            datasets: [{ data: STATS.assembly.map(x => x.count),
                backgroundColor: STATS.assembly.map(x => ASM_COLORS[x.label] || '#94a3b8'),
                borderColor: '#fff', borderWidth: 3 }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '55%',
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, padding: 10 } },
                tooltip: { callbacks: { label: c => {
                    const total = c.dataset.data.reduce((a, b) => a + b, 0);
                    return c.label + ': ' + c.parsed.toLocaleString() +
                        ' (' + ((c.parsed / total) * 100).toFixed(1) + '%)';
                }}},
            },
        },
    });
}

function renderCheckm() {
    const el = document.getElementById('checkmChart');
    if (!STATS.checkm_hist || !STATS.checkm_hist.some(x => x > 0)) { emptyState(el, 'No CheckM data'); return; }
    const bins = STATS.checkm_hist.map((_, i) => (i === 19) ? '95–100' : (i * 5) + '–' + (i * 5 + 5));
    new Chart(el, {
        type: 'bar',
        data: {
            labels: bins,
            datasets: [{ data: STATS.checkm_hist,
                backgroundColor: STATS.checkm_hist.map((v, i) => {
                    if (i >= 19) return '#10b981';
                    if (i >= 16) return '#06b6d4';
                    if (i >= 10) return '#f59e0b';
                    return '#dc2626';
                }), borderRadius: 4 }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { display: false } },
            scales: {
                y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                x: { grid: { display: false }, ticks: { font: { size: 10 } } },
            },
        },
    });
}

// ── Render all ───────────────────────────────────────────────────────
fillGenerated();
renderSTDist();
renderOtypeDist();

renderStacked('stOtypeChart', STATS.st_otype_labels, STATS.st_otype_ds,
    { emptyMsg: 'No ST × O-type combinations available' });

renderStacked('stSourceChart', STATS.st_source_labels, STATS.st_source_ds,
    { emptyMsg: 'No ST × source data' });

renderStacked('stDecadeChart', STATS.st_decade_labels, STATS.st_decade_ds,
    { emptyMsg: 'No ST × decade data' });

renderStacked('otSourceChart', STATS.ot_source_labels, STATS.ot_source_ds,
    { emptyMsg: 'No O-type × source data' });

renderStacked('otDecadeChart', STATS.ot_decade_labels, STATS.ot_decade_ds,
    { emptyMsg: 'No O-type × decade data' });

renderCountries();
renderSources();
renderYearTimeline();
renderAssembly();
renderCheckm();
"""

# =========================================================================
# HTML
# =========================================================================
HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Statistics — PSEUDA</title>
<meta name="description" content="Cross-tabulations of MLST, O-serotype, source, and year for the PSEUDA Pseudomonas aeruginosa catalogue.">
<style>
__CSS_BASE__
__CSS_STATS__
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">💧</span>
        <span class="brand-text">
            <span class="brand-name">PSEUDA</span>
            <span class="brand-tagline">Pseudomonas aeruginosa Surveillance, Epidemiology &amp; Unified Data Atlas</span>
        </span>
    </a>
    <div class="links">
        <a href="index.html">Home</a>
        <a href="pages/mlst.html">MLST</a>
        <a href="pages/past.html">PAST</a>
        <a href="pages/master.html">MASTER</a>
        <a href="pages/amr.html">AMR</a>
        <a href="pages/vir.html">Virulence</a>
        <a href="pages/plasmid.html">Plasmids</a>
        <a href="trends.html">Trends</a>
        <a href="compare.html">Compare</a>
        <a href="geography.html">Geography</a>
        <a href="statistics.html" class="active">Statistics</a>
        <a href="lineages.html">Lineages</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <div class="inner">
        <h1>📊 Statistics</h1>
        <div class="subtitle">MLST × O-serotype × source × year cross-tabulations</div>
        <div class="stat-row">
            <div class="stat-card highlight"><div class="value">__TOTAL__</div><div class="label">Total Genomes</div></div>
            <div class="stat-card"><div class="value">__NST__</div><div class="label">MLST Typed</div></div>
            <div class="stat-card"><div class="value">__NOT__</div><div class="label">PAST Typed</div></div>
            <div class="stat-card"><div class="value">__NBOTH__</div><div class="label">Both Typed</div></div>
            <div class="stat-card"><div class="value">__NCOUNTRIES__</div><div class="label">Countries</div></div>
            <div class="stat-card"><div class="value">__NQC__</div><div class="label">CheckM-validated</div></div>
        </div>
    </div>
</header>

<main>

    <!-- Baseline distributions -->
    <h2 class="section-title">📈 Baseline distributions</h2>
    <p class="section-sub">
        Overall MLST sequence type distribution and O-antigen serotype distribution
        across the typed subset. ST235, ST111, and ST175 are the dominant MDR clones;
        O6 and O11 are the vaccine-target serotypes (highlighted in red/orange).
    </p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top 20 MLST sequence types</h3>
            <div class="chart-sub">Pasteur scheme · typed subset (__NST__ genomes)</div>
            <div class="chart-canvas-wrap tall"><canvas id="stChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>O-Antigen serotype distribution</h3>
            <div class="chart-sub">PAST serotyping · O6 and O11 highlighted (__NOT__ genomes)</div>
            <div class="chart-canvas-wrap tall"><canvas id="otypeChart"></canvas></div>
        </div>
    </div>

    <!-- THE KEY CHART — ST × O-type -->
    <h2 class="section-title">🧬 ST × O-Serotype association</h2>
    <p class="section-sub">
        Which O-antigen serotypes co-occur with which MLST sequence types.
        In <em>P. aeruginosa</em>, certain STs are strongly tied to specific serotypes —
        ST235 → O11, ST111 → O6/O11, ST175 → O6, etc. The stacked bars show the
        serotype composition of each ST (top 15 STs by count).
    </p>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>ST × O-Serotype matrix</h3>
            <div class="chart-sub">Top 15 STs · stacked by O-antigen serotype · O6 red, O11 orange</div>
            <div class="chart-canvas-wrap tall"><canvas id="stOtypeChart"></canvas></div>
        </div>
    </div>

    <!-- ST × Source -->
    <h2 class="section-title">🏥 ST × isolation source</h2>
    <p class="section-sub">
        Which STs appear in which isolation sources. The <strong>respiratory</strong>,
        <strong>blood</strong>, and <strong>urinary</strong> categories are the
        clinically dominant sources; <strong>environmental</strong> is the
        environmental reservoir. ST-specific source biases reveal niche adaptation.
    </p>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>ST × Source</h3>
            <div class="chart-sub">Top 15 STs · stacked by isolation source (top 8 sources)</div>
            <div class="chart-canvas-wrap tall"><canvas id="stSourceChart"></canvas></div>
        </div>
    </div>

    <!-- ST × Decade -->
    <h2 class="section-title">📅 ST × collection decade</h2>
    <p class="section-sub">
        Temporal evolution of the major STs. Growth or decline of specific STs
        across decades reveals clonal replacement events. Genomes without
        collection year are excluded from this chart.
    </p>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>ST × Collection decade</h3>
            <div class="chart-sub">Top 10 STs · genomes per decade</div>
            <div class="chart-canvas-wrap tall"><canvas id="stDecadeChart"></canvas></div>
        </div>
    </div>

    <!-- O-type × Source -->
    <h2 class="section-title">🏷️ O-Serotype × isolation source</h2>
    <p class="section-sub">
        Source distribution within each O-antigen serotype. Vaccine-target serotypes
        (O6, O11) should show strong clinical source bias if their role in
        hospital-acquired infections is confirmed in this collection.
    </p>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>O-Serotype × Source</h3>
            <div class="chart-sub">All O-serotypes · stacked by isolation source (top 8 sources)</div>
            <div class="chart-canvas-wrap tall"><canvas id="otSourceChart"></canvas></div>
        </div>
    </div>

    <!-- O-type × Decade -->
    <h2 class="section-title">📅 O-Serotype × collection decade</h2>
    <p class="section-sub">
        Temporal distribution of O-serotypes. Rising O6/O11 frequencies over time
        would corroborate the vaccine-target rationale.
    </p>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>O-Serotype × Collection decade</h3>
            <div class="chart-sub">All O-serotypes · genomes per decade</div>
            <div class="chart-canvas-wrap tall"><canvas id="otDecadeChart"></canvas></div>
        </div>
    </div>

    <!-- Geography & QC -->
    <h2 class="section-title">🌍 Geography &amp; assembly quality</h2>
    <p class="section-sub">
        Coverage across all __TOTAL__ genomes regardless of typing status.
    </p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top 20 countries</h3>
            <div class="chart-sub">Samples with documented country</div>
            <div class="chart-canvas-wrap"><canvas id="countryChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Isolation source distribution</h3>
            <div class="chart-sub">Normalized source categories</div>
            <div class="chart-canvas-wrap"><canvas id="sourceChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Collection year timeline</h3>
            <div class="chart-sub">Genomes per year of isolation (all genomes)</div>
            <div class="chart-canvas-wrap"><canvas id="yearChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Assembly level</h3>
            <div class="chart-sub">Complete / Chromosome / Scaffold / Contig</div>
            <div class="chart-canvas-wrap"><canvas id="asmChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>CheckM completeness distribution</h3>
            <div class="chart-sub">Genomes per 5% completeness bin · green ≥95%, cyan 80–95%, amber 50–80%, red &lt;50%</div>
            <div class="chart-canvas-wrap"><canvas id="checkmChart"></canvas></div>
        </div>
    </div>

    <div class="note-block">
        <strong>📖 About these statistics</strong>
        Cross-tabulations use the <strong>__NBOTH__</strong> genomes with both
        MLST and PAST assignments. Baseline distributions use all typed genomes
        (__NST__ for MLST, __NOT__ for PAST).
        Geography and assembly QC cover all __TOTAL__ genomes regardless of typing.
        Gene content analysis (AMR, Virulence) lives on the dedicated
        <a href="pages/amr.html">AMR</a> and <a href="pages/vir.html">Virulence</a> pages.
        All numbers are recomputed live from the merged TSVs on each regeneration.
    </div>

</main>

<footer class="argus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">PSEUDA</div>
        <div class="sf-fullname">Pseudomonas aeruginosa Surveillance, Epidemiology &amp; Unified Data Atlas</div>
        <p class="sf-mission">Publicly sequenced <em>Pseudomonas aeruginosa</em> genomes — MLST, AMR, virulence and plasmid typing layers, queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley · University of Ghana Medical School<br>Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/pseuda">⭐ Star the PSEUDA repo</a>
        <div class="sf-argus">Part of the ARGUS family of bacterial surveillance databases</div>
      </div>
      <div class="sf-col">
        <div class="sf-head">Tools &amp; Pipelines</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/pseudoscope">PseudoScope</a> — HPC typing pipeline</li>
          <li><a href="https://github.com/bbeckley-hub/argus-cli">ARGUS-CLI</a> — ESKAPEE-wide accessions</li>
          <li><a href="https://github.com/bbeckley-hub/acinetoscope">AcinetoScope</a> — <em>A. baumannii</em> typing</li>
          <li><a href="https://github.com/bbeckley-hub/staphscope-typing-tool">StaphScope</a> — <em>S. aureus</em> typing</li>
          <li><a href="https://github.com/bbeckley-hub/EcoliTyper">EcoliTyper</a> — <em>E. coli</em> typing</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Data Sources &amp; Schema</div>
        <ul>
          <li><a href="https://pubmlst.org/organisms/pseudomonas-aeruginosa">PubMLST</a> — Pasteur MLST scheme</li>
          <li><a href="https://www.ncbi.nlm.nih.gov/genbank/">NCBI GenBank/RefSeq</a> — assemblies &amp; metadata</li>
          <li>PseudoScope — ST calls &amp; confidence</li>
          <li><a href="https://github.com/bbeckley-hub/argus-data">argus-data</a> — data bundle</li>
          <li><a href="https://github.com/bbeckley-hub/argus-code">argus-code</a> — pipeline &amp; site generators</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Cite &amp; Contact</div>
        <ul>
          <li><a href="mailto:brownbeckley94@gmail.com">brownbeckley94@gmail.com</a></li>
          <li><a href="https://github.com/bbeckley-hub/pseuda/issues">Report an issue</a></li>
          <li><a href="manual.html">CLI manual</a> · <a href="about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> — The authors wish to acknowledge the University of Ghana for providing the computing resource for this work. Typing was performed on the <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> — PSEUDA is an independent, unfunded project, developed and maintained by a single author.</div>
    <div class="sf-bottom">
      <span class="sf-legal">© 2026 Brown Beckley · <a href="https://github.com/bbeckley-hub/pseuda/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Updated <span id="generated-at"></span></span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script src="assets/chart.min.js"></script>
<script>
__JS__
</script>

</body>
</html>
"""


# =========================================================================
# BUILD
# =========================================================================
def _fmt(n):
    if n is None:
        return "—"
    if n >= 1_000_000:
        return f"{n / 1_000_000:.1f}M"
    if n >= 1_000:
        return f"{n:,}"
    return str(n)


def build_html(stats, out_path):
    stats_json = json.dumps(stats, ensure_ascii=False, separators=(",", ":"))
    js = (JS
          .replace("__STATS__", stats_json)
          .replace("__OTYPE_COLORS__", json.dumps(OTYPE_COLORS))
          .replace("__OTYPE_FALLBACK__", json.dumps(OTYPE_FALLBACK)))
    assert "__STATS__" not in js, "unreplaced __STATS__ in JS"
    assert "__OTYPE_" not in js, "unreplaced color map in JS"

    html = (HTML
            .replace("__CSS_BASE__", CSS_BASE)
            .replace("__CSS_STATS__", CSS_STATS)
            .replace("__JS__", js)
            .replace("__TOTAL__", _fmt(stats["total"]))
            .replace("__NST__", _fmt(stats["n_st_typed"]))
            .replace("__NOT__", _fmt(stats["n_ot_typed"]))
            .replace("__NBOTH__", _fmt(stats["n_both_typed"]))
            .replace("__NCOUNTRIES__", str(stats["n_countries"]))
            .replace("__NQC__", _fmt(stats["n_qc_pass"]))
            .replace("__ACCENT__", PAGE_ACCENT))

    for ph in ("__CSS_BASE__", "__CSS_STATS__", "__JS__", "@@NAV@@",
               "@@FOOTER__", "__STATS__"):
        assert ph not in html, f"unreplaced placeholder {ph} in HTML"
    assert "__ACCENT__" not in html, "accent placeholder leaked"
    assert 'class="active"' in html and html.count('class="active"') == 1

    out_path.write_text(html, encoding="utf-8")
    print(f"   Page:              {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    return out_path


# =========================================================================
# MAIN
# =========================================================================
def main():
    ap = argparse.ArgumentParser(description="Generate the PSEUDA statistics page (v3)")
    ap.add_argument("--dir", default=".", help="Directory with merged TSVs")
    ap.add_argument("-o", "--output", default="statistics.html", help="Output HTML path")
    args = ap.parse_args()

    merged = Path(args.dir).resolve() if args.dir != "." else MERGED
    out_path = (Path(args.output) if Path(args.output).is_absolute()
                else (ROOT / "docs" / args.output))
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("PSEUDA STATISTICS PAGE GENERATOR (v3)")
    print("=" * 60)

    print(f"📖 Loading data from {merged}")
    meta_rows = load_csv(merged / "metadata.tsv")
    mlst_rows = load_csv(merged / "mlst_all.tsv")
    past_rows = load_csv(merged / "past_all.tsv")
    print(f"   Metadata:        {len(meta_rows):,} rows")
    print(f"   MLST:            {len(mlst_rows):,} rows")
    print(f"   PAST:            {len(past_rows):,} rows")

    print("📊 Building cross-tabs...")
    stats = aggregate(meta_rows, mlst_rows, past_rows)
    print(f"   Both typed:      {stats['n_both_typed']:,}")
    if stats["st_top20"]:
        print(f"   Top ST:          {stats['st_top20'][0]['label']} ({stats['st_top20'][0]['count']:,})")
    else:
        print("   Top ST:          —")
    if stats["otype_dist"]:
        print(f"   Top O-type:      {stats['otype_dist'][0]['label']} ({stats['otype_dist'][0]['count']:,})")
    else:
        print("   Top O-type:      —")

    st_otype_total = sum(sum(ds["data"]) for ds in stats["st_otype_ds"])
    st_source_total = sum(sum(ds["data"]) for ds in stats["st_source_ds"])
    st_decade_total = sum(sum(ds["data"]) for ds in stats["st_decade_ds"])
    ot_source_total = sum(sum(ds["data"]) for ds in stats["ot_source_ds"])
    ot_decade_total = sum(sum(ds["data"]) for ds in stats["ot_decade_ds"])
    print("   Cross-tab totals (should ≈ n_both_typed):")
    print(f"     ST × O-type:   {st_otype_total:,}")
    print(f"     ST × Source:   {st_source_total:,}")
    print(f"     ST × Decade:   {st_decade_total:,}")
    print(f"     O × Source:    {ot_source_total:,}")
    print(f"     O × Decade:    {ot_decade_total:,}")

    print("🎨 Building HTML...")
    build_html(stats, out_path)
    print("✅ Done. Charts load assets/chart.min.js — serve with: cd docs && python3 -m http.server 8000")


if __name__ == "__main__":
    main()
