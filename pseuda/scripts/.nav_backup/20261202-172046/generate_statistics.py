#!/usr/bin/env python3
"""
generate_statistics.py — PSEUDA statistics page.

Cross-tabulates MLST × O-serotype × source × year across the typed subset,
plus baseline geography/QC charts. No gene content (that lives on the AMR
and Virulence pages).

Reads:   merged/metadata.tsv, mlst_all.tsv, past_all.tsv
Writes:  docs/statistics.html
"""

import csv
import json
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

ROOT      = Path(__file__).resolve().parent.parent
MERGED    = ROOT / "merged"
DOCS      = ROOT / "docs"
METADATA  = MERGED / "metadata.tsv"

NA = "—"
NULL_SET = {
    "", NA, "NA", "ND", "not collected", "not provided", "missing",
    "unknown", "na", "n/a", "none", "not applicable", "Not Assigned",
}

# Color maps — O6 and O11 highlighted (vaccine targets)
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


# ═══════════════════════════════════════════════════════════════════════════
# LOADERS
# ═══════════════════════════════════════════════════════════════════════════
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


# ═══════════════════════════════════════════════════════════════════════════
# AGGREGATE
# ═══════════════════════════════════════════════════════════════════════════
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
        if c: country_c[c] += 1
        s = get_clean(r, "source")
        if s: source_c[s] += 1
        y = get_clean(r, "year")
        if y and y.isdigit() and 1900 <= int(y) <= datetime.now().year:
            year_c[int(y)] += 1
        a = get_clean(r, "assembly_level")
        if a: asm_c[a] += 1
        try:
            v = float(r.get("checkm_completeness") or "")
            checkm_vals.append(v)
            if v >= 95: qc_pass += 1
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
    st_otype  = defaultdict(Counter)   # st   -> otype -> n
    st_source = defaultdict(Counter)   # st   -> source -> n
    st_decade = defaultdict(Counter)   # st   -> decade -> n
    ot_source = defaultdict(Counter)   # otype -> source -> n
    ot_decade = defaultdict(Counter)   # otype -> decade -> n

    for info in per_genome.values():
        st = info.get("st"); ot = info.get("otype")
        src = info.get("source"); dec = decade_of(info.get("year"))
        if st and ot:   st_otype[st][ot] += 1
        if st and src:  st_source[st][src] += 1
        if st and dec:  st_decade[st][dec] += 1
        if ot and src:  ot_source[ot][src] += 1
        if ot and dec:  ot_decade[ot][dec] += 1

    # Top-N selections
    top15_sts = [s for s, _ in st_c.most_common(15)]
    top10_sts = [s for s, _ in st_c.most_common(10)]
    all_otypes = [o for o, _ in otype_c.most_common()]
    top_sources = [s for s, _ in source_c.most_common(8) if s not in NULL_SET][:8]
    all_decades = ["1990s", "2000s", "2010s", "2020s"]

    # ── ST × O-type datasets ──────────────────────────────────────────
    st_otype_ds = []
    for i, ot in enumerate(all_otypes):
        color = OTYPE_COLORS.get(ot) or OTYPE_FALLBACK[i % len(OTYPE_FALLBACK)]
        st_otype_ds.append({
            "label": f"ST-{ot}",
            "data":  [st_otype[st].get(ot, 0) for st in top15_sts],
            "color": color,
        })

    # ── ST × Source datasets ─────────────────────────────────────────
    st_source_ds = []
    for i, src in enumerate(top_sources):
        color = SOURCE_COLORS.get(src) or OTYPE_FALLBACK[i % len(OTYPE_FALLBACK)]
        st_source_ds.append({
            "label": src,
            "data":  [st_source[st].get(src, 0) for st in top15_sts],
            "color": color,
        })

    # ── ST × Decade datasets ─────────────────────────────────────────
    st_decade_ds = []
    for i, st in enumerate(top10_sts):
        st_decade_ds.append({
            "label": f"ST{st}",
            "data":  [st_decade[st].get(d, 0) for d in all_decades],
            "color": ST_PALETTE[i % len(ST_PALETTE)],
        })

    # ── O-type × Source datasets ─────────────────────────────────────
    ot_source_ds = []
    for i, src in enumerate(top_sources):
        color = SOURCE_COLORS.get(src) or OTYPE_FALLBACK[i % len(OTYPE_FALLBACK)]
        ot_source_ds.append({
            "label": src,
            "data":  [ot_source[ot].get(src, 0) for ot in all_otypes],
            "color": color,
        })

    # ── O-type × Decade datasets ─────────────────────────────────────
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

        "st_top20":      [{"label": f"ST{s}", "count": c} for s, c in st_c.most_common(20)],
        "otype_dist":    [{"label": o, "count": c} for o, c in otype_c.most_common()],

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

        "countries":     [{"label": c, "count": n} for c, n in country_c.most_common(20)],
        "sources":       [{"label": s, "count": n} for s, n in source_c.most_common(20)],
        "years":         sorted([[y, n] for y, n in year_c.items()]),
        "assembly":      [{"label": a, "count": n} for a, n in asm_c.most_common()],
        "checkm_hist":   hist,
    }


# ═══════════════════════════════════════════════════════════════════════════
# NAV
# ═══════════════════════════════════════════════════════════════════════════
NAV_LINKS = [
    ("index.html", "Home", False),
    ("pages/mlst.html", "MLST", False),
    ("pages/past.html", "PAST", False),
    ("pages/master.html", "MASTER", False),
    ("pages/amr.html", "AMR", False),
    ("pages/vir.html", "Virulence", False),
    ("geography.html", "Geography", False),
    ("statistics.html", "Statistics", True),
    ("downloads.html", "Downloads", False),
    ("manual.html", "CLI Manual", False),
    ("about.html", "About", False),
]
PAGES_KEYS = {'mlst', 'past', 'amr', 'vir'}


def build_nav(active):
    parts = []
    for href, label, key in NAV_LINKS:
        cls = ' class="active"' if key == active else ''
        target = f'pages/{href}' if key in PAGES_KEYS else href
        parts.append(f'        <a href="{target}"{cls}>{label}</a>')
    return (
        '<nav class="argus-nav">\n'
        '    <a class="brand" href="index.html">\n'
        '        <span class="brand-emoji">💧</span>\n'
        '        <span class="brand-text">\n'
        '            <span class="brand-name">PSEUDA</span>\n'
        '            <span class="brand-tagline">Pseudomonas Unified Database for Analysis</span>\n'
        '        </span>\n'
        '    </a>\n'
        '    <div class="links">\n'
        + '\n'.join(parts) + '\n'
        '    </div>\n'
        '</nav>'
    )


# ═══════════════════════════════════════════════════════════════════════════
# CSS
# ═══════════════════════════════════════════════════════════════════════════
CSS = """
:root {
    --gold: #d4af37; --navy: #0a1628; --cyan: #06b6d4;
    --cyan-dark: #0891b2; --cyan-deep: #155e75;
    --cyan-light: #cffafe; --cyan-bg: #ecfeff;
    --bg: #f8fafc; --card: #ffffff; --text: #1e293b;
    --muted: #64748b; --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
body { font-family: 'Inter', -apple-system, sans-serif; background: var(--bg); color: var(--text); line-height: 1.5; }

.argus-nav { background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 100;
    border-bottom: 2px solid rgba(6,182,212,0.3); }
.argus-nav .brand { display: flex; align-items: center; gap: 20px; text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji { font-size: 5.6em; line-height: 1; filter: drop-shadow(0 0 14px #06b6d4aa); flex-shrink: 0; }
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name { font-weight: 900; font-size: 3.45em; letter-spacing: 2px; color: var(--gold); line-height: 1; }
.argus-nav .brand-tagline { font-size: 1em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a { color: #cbd5e1; text-decoration: none; padding: 7px 12px; border-radius: 6px; font-size: 0.84em; font-weight: 500; transition: all 0.15s; white-space: nowrap; }
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active { background:#dc2626; color:#0a1628; font-weight:700; box-shadow:0 3px 10px rgba(220,38,38,0.5); }
/* fix_navs.py canonical nav (matches generate_about.py) */
.argus-nav { background: #0a1628; color: white; padding: 20px 32px; display: flex; align-items: center; justify-content: space-between; gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15); position: sticky; top: 0; z-index: 100; border-bottom: 2px solid rgba(6,182,212,0.3); }
.argus-nav .brand { display: flex; align-items: center; gap: 20px; text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji { font-size: 5.6em; line-height: 1; filter: drop-shadow(0 0 14px #06b6d4aa); flex-shrink: 0; }
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name { font-weight: 900; font-size: 3.45em; letter-spacing: 2px; color: #d4af37; line-height: 1; }
.argus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a { color: #cbd5e1; text-decoration: none; padding: 7px 12px; border-radius: 6px; font-size: 0.84em; font-weight: 500; transition: all 0.15s; white-space: nowrap; }
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active { background: #dc2626; color: #0a1628; font-weight: 700; box-shadow: 0 3px 10px rgba(220,38,38,0.5); }
@media (max-width: 900px) { .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; } .argus-nav .brand-tagline { max-width: 100%; } .argus-nav .brand-emoji { font-size: 3.6em; } .argus-nav .brand-name { font-size: 2.2em; } }
@media (max-width: 700px) { .argus-nav { padding: 14px 16px; } }


.page-header { background:
    radial-gradient(circle at 20% 25%, rgba(6,182,212,0.15) 0%, transparent 55%),
    radial-gradient(circle at 80% 75%, rgba(8,145,178,0.10) 0%, transparent 50%),
    linear-gradient(135deg, var(--navy) 0%, #0c4a6e 55%, #155e75 100%);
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

.section-title { font-size: 1.45em; color: var(--navy);
    margin: 40px 0 6px; font-weight: 800;
    padding-bottom: 10px; border-bottom: 3px solid var(--cyan);
    display: inline-block; }
.section-sub { color: var(--muted); font-size: 0.94em;
    margin-bottom: 22px; max-width: 900px; line-height: 1.65; }

.chart-grid { display: grid; gap: 20px; margin-bottom: 24px; }
.chart-grid.two { grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); }
.chart-grid.full { grid-template-columns: 1fr; }

.chart-card { background: var(--card); border-radius: 14px;
    border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    padding: 20px 22px; transition: all 0.2s; }
.chart-card:hover { box-shadow: 0 8px 24px rgba(0,0,0,0.08); }
.chart-card h3 { font-size: 1.05em; color: var(--navy); font-weight: 800; margin-bottom: 4px; }
.chart-card .chart-sub { font-size: 0.82em; color: var(--muted); margin-bottom: 16px; }
.chart-canvas-wrap { position: relative; height: 340px; }
.chart-canvas-wrap.tall { height: 500px; }

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted);
    background: var(--card); border-radius: 12px; border: 1px solid var(--border); }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }
.empty-state strong { color: var(--navy); }

.note-block { background: linear-gradient(135deg, var(--cyan-bg) 0%, #f0fdff 100%);
    border-left: 5px solid var(--cyan); border-radius: 12px;
    padding: 18px 24px; margin: 28px 0; color: #155e75;
    font-size: 0.92em; line-height: 1.65; }
.note-block strong { color: var(--cyan-dark); font-weight: 800; }
.note-block code { background: rgba(255,255,255,0.7); padding: 2px 7px;
    border-radius: 4px; font-family: monospace; font-size: 0.9em; }

.argus-footer { background: var(--navy); color: #94a3b8; padding: 32px;
    text-align: center; font-size: 0.88em; margin-top: 60px;
    border-top: 2px solid #06b6d433; }
.argus-footer .footer-line { margin: 6px 0; }
.argus-footer a { color: var(--gold); text-decoration: none; }
.argus-footer a:hover { text-decoration: underline; }
.argus-footer .full-name { color: #cbd5e1; font-size: 0.95em; }
.argus-footer .full-name strong { color: var(--gold); }

@media (max-width: 900px) {
    .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .argus-nav .brand-emoji { font-size: 3.6em; }
    .argus-nav .brand-name { font-size: 2.2em; }
    .argus-nav .brand-tagline { max-width: 100%; }
    .chart-grid.two { grid-template-columns: 1fr; }
}
@media (max-width: 700px) {
    .page-header { padding: 28px 20px 24px; }
    main { padding: 20px 16px 40px; }
    .argus-nav { padding: 14px 16px; }
    .chart-canvas-wrap.tall { height: 400px; }
}
"""


# ═══════════════════════════════════════════════════════════════════════════
# JS
# ═══════════════════════════════════════════════════════════════════════════
JS = r"""
const STATS = __STATS__;
const ACCENT = '#06b6d4';

Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';
Chart.defaults.plugins.legend.labels.boxWidth = 12;
Chart.defaults.plugins.legend.labels.padding = 10;
Chart.defaults.plugins.legend.labels.font = { size: 11 };

const CYAN_PALETTE = ['#06b6d4','#0891b2','#14b8a6','#22d3ee','#5eead4',
                      '#0e7490','#155e75','#67e8f9','#0d9488','#0ea5e9',
                      '#0284c7','#0369a1','#38bdf8','#7dd3fc','#bae6fd'];

function cyanFor(n) { return Array.from({length:n}, (_,i) => CYAN_PALETTE[i % CYAN_PALETTE.length]); }
function shortLabel(s, max) { max = max || 26; s = String(s); return s.length <= max ? s : s.slice(0, max-1) + '…'; }
function emptyState(el, msg) {
    if (el && el.parentElement) {
        el.parentElement.innerHTML = '<div class="empty-state"><div class="icon">⏳</div><div>' + msg + '</div></div>';
    }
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

// ── 2. O-Serotype doughnut ────────────────────────────────────────────
function renderOtypeDist() {
    const el = document.getElementById('otypeChart');
    if (!STATS.otype_dist || !STATS.otype_dist.length) { emptyState(el, 'No PAST typing data yet'); return; }
    const OTYPE_COLORS = { 'O6': '#dc2626', 'O11': '#f97316' };
    const FALLBACK = ['#06b6d4','#0891b2','#14b8a6','#22d3ee','#0ea5e9','#3b82f6','#6366f1','#8b5cf6','#a855f7','#d946ef','#ec4899'];
    let fbIdx = 0;
    const colors = STATS.otype_dist.map(x => {
        if (OTYPE_COLORS[x.label]) return OTYPE_COLORS[x.label];
        return FALLBACK[fbIdx++ % FALLBACK.length];
    });
    new Chart(el, {
        type: 'doughnut',
        data: {
            labels: STATS.otype_dist.map(x => x.label),
            datasets: [{ data: STATS.otype_dist.map(x => x.count), backgroundColor: colors, borderColor: '#fff', borderWidth: 3 }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '55%',
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, padding: 8 } },
                tooltip: { callbacks: { label: c => {
                    const total = c.dataset.data.reduce((a,b) => a+b, 0);
                    return c.label + ': ' + c.parsed.toLocaleString() + ' (' + ((c.parsed/total)*100).toFixed(1) + '%)';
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

// ── Baseline + geography + QC ────────────────────────────────────────
function renderCountries() {
    const el = document.getElementById('countryChart');
    if (!STATS.countries || !STATS.countries.length) { emptyState(el, 'No country data'); return; }
    new Chart(el, {
        type: 'bar',
        data: {
            labels: STATS.countries.map(x => shortLabel(x.label, 22)),
            datasets: [{ data: STATS.countries.map(x => x.count), backgroundColor: cyanFor(STATS.countries.length), borderRadius: 5 }],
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
            datasets: [{ data: STATS.sources.map(x => x.count), backgroundColor: cyanFor(STATS.sources.length), borderRadius: 5 }],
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
            datasets: [{ data: STATS.years.map(x => x[1]), borderColor: '#06b6d4',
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
    const ASM_COLORS = { 'Complete Genome': '#10b981', 'Chromosome': '#06b6d4',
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
                    const total = c.dataset.data.reduce((a,b) => a+b, 0);
                    return c.label + ': ' + c.parsed.toLocaleString() + ' (' + ((c.parsed/total)*100).toFixed(1) + '%)';
                }}},
            },
        },
    });
}

function renderCheckm() {
    const el = document.getElementById('checkmChart');
    if (!STATS.checkm_hist || !STATS.checkm_hist.some(x => x > 0)) { emptyState(el, 'No CheckM data'); return; }
    const bins = STATS.checkm_hist.map((_, i) => (i === 19) ? '95–100' : (i*5) + '–' + (i*5+5));
    new Chart(el, {
        type: 'bar',
        data: {
            labels: bins,
            datasets: [{ data: STATS.checkm_hist, backgroundColor: STATS.checkm_hist.map((v, i) => {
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


# ═══════════════════════════════════════════════════════════════════════════
# BUILD
# ═══════════════════════════════════════════════════════════════════════════
def build_html(stats, out_path):
    generated = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    stats_json = json.dumps(stats, ensure_ascii=False, separators=(',', ':'))
    js = JS.replace("__STATS__", stats_json)
    nav = build_nav('statistics')

    def fmt(n):
        if n is None: return "—"
        if n >= 1_000_000: return f"{n/1_000_000:.1f}M"
        if n >= 1_000: return f"{n:,}"
        return str(n)

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Statistics — PSEUDA</title>
<meta name="description" content="Cross-tabulations of MLST, O-serotype, source, and year for the PSEUDA Pseudomonas aeruginosa catalogue.">
<style>{CSS}</style>
</head>
<body>

{nav}

<header class="page-header">
    <div class="inner">
        <h1>📊 Statistics</h1>
        <div class="subtitle">MLST × O-serotype × source × year cross-tabulations</div>
        <div class="stat-row">
            <div class="stat-card highlight"><div class="value">{fmt(stats['total'])}</div><div class="label">Total Genomes</div></div>
            <div class="stat-card"><div class="value">{fmt(stats['n_st_typed'])}</div><div class="label">MLST Typed</div></div>
            <div class="stat-card"><div class="value">{fmt(stats['n_ot_typed'])}</div><div class="label">PAST Typed</div></div>
            <div class="stat-card"><div class="value">{fmt(stats['n_both_typed'])}</div><div class="label">Both Typed</div></div>
            <div class="stat-card"><div class="value">{fmt(stats['n_countries'])}</div><div class="label">Countries</div></div>
            <div class="stat-card"><div class="value">{fmt(stats['n_qc_pass'])}</div><div class="label">CheckM-validated</div></div>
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
            <div class="chart-sub">Pasteur scheme · typed subset ({fmt(stats['n_st_typed'])} genomes)</div>
            <div class="chart-canvas-wrap tall"><canvas id="stChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>O-Antigen serotype distribution</h3>
            <div class="chart-sub">PAST serotyping · O6 and O11 highlighted ({fmt(stats['n_ot_typed'])} genomes)</div>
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
    <h2 class="chart-grid full" style="display:none"></h2>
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
        Coverage across all {fmt(stats['total'])} genomes regardless of typing status.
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
        Cross-tabulations use the <strong>{fmt(stats['n_both_typed'])}</strong> genomes with both
        MLST and PAST assignments. Baseline distributions use all typed genomes
        ({fmt(stats['n_st_typed'])} for MLST, {fmt(stats['n_ot_typed'])} for PAST).
        Geography and assembly QC cover all {fmt(stats['total'])} genomes regardless of typing.
        Gene content analysis (AMR, Virulence) lives on the dedicated
        <a href="pages/amr.html">AMR</a> and <a href="pages/vir.html">Virulence</a> pages.
        All numbers are recomputed live from the merged TSVs on each regeneration.
    </div>

</main>

<footer class="argus-footer">
    <div class="footer-line full-name"><strong>PSEUDA</strong> — Pseudomonas Unified Database for Analysis</div>
    <div class="footer-line">Part of the <strong style="color:#d4af37;">ARGUS</strong> family · University of Ghana Medical School · MIT License</div>
    <div class="footer-line">Data updated {generated} · <a href="https://github.com/bbeckley-hub/pseuda">GitHub</a> · <a href="about.html">About</a></div>
</footer>

<script src="assets/chart.min.js"></script>
<script>{js}</script>

</body>
</html>'''

    out_path.write_text(html, encoding="utf-8")
    return out_path


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════
def main():
    ap = argparse.ArgumentParser(description="Generate the PSEUDA statistics page")
    ap.add_argument("--dir", default=".", help="Directory with merged TSVs")
    ap.add_argument("-o", "--output", default="statistics.html", help="Output HTML path")
    args = ap.parse_args()

    _ROOT = Path(__file__).resolve().parent.parent
    merged = Path(args.dir).resolve() if args.dir != "." else (_ROOT / "merged")
    out_path = Path(args.output) if Path(args.output).is_absolute() else (_ROOT / "docs" / args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("PSEUDA STATISTICS PAGE GENERATOR")
    print("=" * 60)

    print("\n📖 Loading data...")
    meta_rows = load_csv(MERGED / "metadata.tsv")
    mlst_rows = load_csv(MERGED / "mlst_all.tsv")
    past_rows = load_csv(MERGED / "past_all.tsv")
    print(f"   Metadata:        {len(meta_rows):,} rows")
    print(f"   MLST:            {len(mlst_rows):,} rows")
    print(f"   PAST:            {len(past_rows):,} rows")

    print("\n📊 Building cross-tabs...")
    stats = aggregate(meta_rows, mlst_rows, past_rows)
    print(f"   Both typed:      {stats['n_both_typed']:,}")
    print(f"   Top ST:          {stats['st_top20'][0]['label']} ({stats['st_top20'][0]['count']:,})" if stats['st_top20'] else "   Top ST:          —")
    print(f"   Top O-type:      {stats['otype_dist'][0]['label']} ({stats['otype_dist'][0]['count']:,})" if stats['otype_dist'] else "   Top O-type:      —")

    # Sanity check — how many ST×O combos have data
    st_otype_total = sum(sum(ds['data']) for ds in stats['st_otype_ds'])
    st_source_total = sum(sum(ds['data']) for ds in stats['st_source_ds'])
    st_decade_total = sum(sum(ds['data']) for ds in stats['st_decade_ds'])
    ot_source_total = sum(sum(ds['data']) for ds in stats['ot_source_ds'])
    ot_decade_total = sum(sum(ds['data']) for ds in stats['ot_decade_ds'])
    print(f"\n   Cross-tab totals (should ≈ n_both_typed):")
    print(f"     ST × O-type:   {st_otype_total:,}")
    print(f"     ST × Source:   {st_source_total:,}")
    print(f"     ST × Decade:   {st_decade_total:,}")
    print(f"     O × Source:    {ot_source_total:,}")
    print(f"     O × Decade:    {ot_decade_total:,}")

    print("\n🎨 Building HTML...")
    build_html(stats, out_path)
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()