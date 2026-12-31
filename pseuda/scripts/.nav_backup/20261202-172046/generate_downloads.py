#!/usr/bin/env python3
"""
generate_downloads.py — PSEUDA downloads page + gzipped data bundler.

Gzips every merged TSV into docs/data/, then builds downloads.html listing
them. Optionally bundles everything into a single ZIP.

Reads:   merged/*.tsv, merged/accessions.txt
Writes:  docs/data/<name>.gz               (compressed data files)
         docs/data/pseudoscope_data_all.zip (bulk archive)
         docs/downloads.html
"""

import argparse
import gzip
import shutil
import zipfile
import sys
from pathlib import Path
from datetime import datetime

# ═══════════════════════════════════════════════════════════════════════════
# CONFIG
# ═══════════════════════════════════════════════════════════════════════════
ROOT      = Path(__file__).resolve().parent.parent
MERGED    = ROOT / "merged"
DOCS      = ROOT / "docs"

# (source filename, display name, module/category, description)
FILES = [
    # ── Metadata ────────────────────────────────────────────────────────
    ("metadata.tsv",       "BioSample metadata",        "Metadata",
     "Full per-genome metadata — country, source, host, year, CheckM, BUSCO, GC%, N50, seq tech, submitter, dual accessions (30+ columns)"),
    ("accessions.txt",     "GCA accession list",        "Metadata",
     "Plain-text list of all GCA accessions, one per line — pipe directly to `datasets download genome accession`"),

    # ── Typing ──────────────────────────────────────────────────────────
    ("mlst_all.tsv",       "MLST typing",               "Typing",
     "Pasteur MLST — ST, MLST status, confidence, full allele profile per genome"),
    ("past_all.tsv",       "PAST serotyping",           "Typing",
     "O-antigen serotype — Type, coverage, hits, status per genome"),

    # ── AMR ─────────────────────────────────────────────────────────────
    ("amr_all.tsv",        "AMR genes (long)",          "AMR",
     "One row per (genome × gene family) — variant-collapsed, cross-database deduplicated, with sources and raw variant names"),
    ("amr_gene_freq.tsv",  "AMR gene frequencies",      "AMR",
     "One row per gene family — num_genomes, prevalence %, occurrences"),

    # ── Virulence ───────────────────────────────────────────────────────
    ("vir_all.tsv",        "Virulence genes (long)",    "Virulence",
     "One row per (genome × gene family) — T3SS, T6SS, toxins, siderophores, biofilm, QS"),
    ("vir_gene_freq.tsv",  "Virulence frequencies",     "Virulence",
     "One row per gene family — num_genomes, prevalence %, occurrences"),
]

# Bulk ZIP contents (order matters for tidy archive)
BULK_INCLUDE = [
    "metadata.tsv.gz",
    "accessions.txt.gz",
    "mlst_all.tsv.gz",
    "past_all.tsv.gz",
    "amr_all.tsv.gz",
    "amr_gene_freq.tsv.gz",
    "vir_all.tsv.gz",
    "vir_gene_freq.tsv.gz",
]


# ═══════════════════════════════════════════════════════════════════════════
# HELPERS
# ═══════════════════════════════════════════════════════════════════════════
def human_size(n):
    if n < 1024: return f"{n} B"
    if n < 1024 * 1024: return f"{n/1024:.1f} KB"
    if n < 1024 ** 3: return f"{n/1024/1024:.1f} MB"
    return f"{n/1024**3:.2f} GB"


def gzip_file(src, dst):
    """Gzip src → dst (mtime=0, deterministic)."""
    with open(src, "rb") as fi:
        with gzip.GzipFile(str(dst), "wb", compresslevel=6, mtime=0) as fo:
            shutil.copyfileobj(fi, fo, length=1024 * 1024)


def count_lines(path, has_header=True):
    """Count data rows (excl. header if has_header=True). Works for .gz too."""
    try:
        if str(path).endswith(".gz"):
            with gzip.open(path, "rt") as f:
                n = sum(1 for _ in f)
        else:
            with open(path, "rb") as f:
                n = sum(1 for _ in f)
        return max(0, n - (1 if has_header else 0))
    except Exception:
        return 0


def build_bulk_zip(data_dir, out_zip):
    zips = [data_dir / name for name in BULK_INCLUDE]
    zips = [z for z in zips if z.exists()]
    if not zips:
        return None
    print(f"   📦 Bundling {len(zips)} files into {out_zip.name}...")
    with zipfile.ZipFile(out_zip, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for z in zips:
            zf.write(z, arcname=z.name)
    return out_zip


# ═══════════════════════════════════════════════════════════════════════════
# NAV (inline — downloads.html sits at docs/ root)
# ═══════════════════════════════════════════════════════════════════════════
NAV_LINKS = [
    ('index.html',      'Home',       'home'),
    ('pages/mlst.html', 'MLST',       'mlst'),
    ('pages/past.html', 'PAST',       'past'),
    ("pages/master.html", "MASTER",   'master'),
    ('pages/amr.html',  'AMR',        'amr'),
    ('pages/vir.html',  'Virulence',  'vir'),
    ('geography.html',  'Geography',  'geography'),
    ('statistics.html', 'Statistics', 'statistics'),
    ('downloads.html',  'Downloads',  'downloads'),
    ('manual.html',     'CLI Manual',     'manual'),
    ('about.html',      'About',      'about'),
]


def build_nav(active):
    parts = []
    for href, label, key in NAV_LINKS:
        cls = ' class="active"' if key == active else ''
        parts.append(f'        <a href="{href}"{cls}>{label}</a>')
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
html { scroll-behavior: smooth; }
body { font-family: 'Inter', -apple-system, sans-serif; background: var(--bg); color: var(--text); line-height: 1.55; -webkit-font-smoothing: antialiased; }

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
    radial-gradient(circle at 20% 30%, rgba(6,182,212,0.18) 0%, transparent 55%),
    radial-gradient(circle at 80% 70%, rgba(6,182,212,0.10) 0%, transparent 45%),
    linear-gradient(135deg, var(--navy) 0%, #0c4a6e 55%, #155e75 100%);
    color: white; padding: 44px 32px 36px; position: relative; overflow: hidden; }
.page-header::before { content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 36px 36px; opacity: 0.6; pointer-events: none; }
.page-header .inner { position: relative; z-index: 1; max-width: 1400px; }
.page-header .module-eyebrow { display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.78em; font-weight: 800; letter-spacing: 1.5px;
    text-transform: uppercase; color: #67e8f9;
    padding: 5px 14px; border-radius: 20px;
    background: rgba(6,182,212,0.15); border: 1px solid rgba(6,182,212,0.4);
    margin-bottom: 12px; }
.page-header h1 { font-size: 2.6em; margin-bottom: 6px; font-weight: 900; letter-spacing: -0.5px; line-height: 1.1; }
.page-header .subtitle { color: #cbd5e1; font-size: 1.05em; margin-bottom: 24px; }

main { max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }

/* Status banner */
.data-status {
    background: linear-gradient(135deg, rgba(6,182,212,0.10) 0%, rgba(6,182,212,0.03) 100%);
    border-left: 5px solid var(--cyan);
    border-radius: 12px;
    padding: 16px 22px;
    margin-bottom: 24px;
    color: #155e75;
    font-size: 0.94em;
    line-height: 1.65;
    box-shadow: 0 2px 8px rgba(6,182,212,0.08);
}
.data-status strong { color: var(--cyan-dark); font-weight: 800; }
.data-status a { color: var(--cyan-dark); font-weight: 700; text-decoration: none; border-bottom: 1px dotted var(--cyan-dark); }
.data-status a:hover { color: #0e7490; }

/* Bulk bar */
.bulk-bar { background: linear-gradient(135deg, var(--navy) 0%, #0c4a6e 100%);
    color: white; border-radius: 16px; padding: 28px 32px;
    margin-bottom: 28px; display: flex; align-items: center;
    justify-content: space-between; gap: 24px; flex-wrap: wrap;
    border: 1px solid rgba(6,182,212,0.3);
    box-shadow: 0 16px 40px rgba(12,74,110,0.25);
    position: relative; overflow: hidden; }
.bulk-bar::before { content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(103,232,249,0.1) 1px, transparent 1px);
    background-size: 28px 28px; opacity: 0.5; pointer-events: none; }
.bulk-bar .bulk-info { position: relative; z-index: 1; }
.bulk-bar .bulk-info h3 { color: #67e8f9; font-size: 1.3em; margin-bottom: 4px; font-weight: 900; }
.bulk-bar .bulk-info p { color: #cbd5e1; font-size: 0.95em; }
.bulk-bar .bulk-info strong { color: #f0f9ff; }
.bulk-bar .bulk-actions { display: flex; gap: 10px; flex-wrap: wrap; position: relative; z-index: 1; }
.bulk-btn { display: inline-flex; align-items: center; gap: 8px;
    padding: 14px 26px; border-radius: 10px; font-size: 1em; font-weight: 800;
    text-decoration: none; border: none; cursor: pointer;
    font-family: inherit; transition: all 0.15s; letter-spacing: 0.2px; }
.bulk-btn.primary { background: var(--cyan); color: var(--navy); box-shadow: 0 8px 24px rgba(6,182,212,0.5); }
.bulk-btn.primary:hover { transform: translateY(-2px); box-shadow: 0 12px 32px rgba(6,182,212,0.7); background: #22d3ee; }
.bulk-btn.secondary { background: rgba(255,255,255,0.08); color: white; border: 2px solid rgba(255,255,255,0.2); }
.bulk-btn.secondary:hover { background: rgba(255,255,255,0.15); border-color: rgba(103,232,249,0.5); }
.bulk-btn:disabled { opacity: 0.5; cursor: not-allowed; }

.section-title { font-size: 1.3em; color: var(--navy); margin: 32px 0 8px;
    font-weight: 800; padding-bottom: 8px; border-bottom: 3px solid var(--cyan);
    display: inline-block; }
.section-desc { color: var(--muted); font-size: 0.94em; margin-bottom: 16px; max-width: 860px; }

.dl-table { width: 100%; background: var(--card); border-radius: 14px;
    border: 1px solid var(--border); overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); border-collapse: collapse;
    font-size: 0.88em; margin-bottom: 24px; }
.dl-table thead th { background: #f1f5f9; padding: 12px 16px;
    text-align: left; font-weight: 800; color: #334155;
    font-size: 0.8em; text-transform: uppercase;
    letter-spacing: 0.5px; border-bottom: 2px solid var(--border);
    white-space: nowrap; }
.dl-table tbody td { padding: 14px 16px; border-bottom: 1px solid #f1f5f9; vertical-align: middle; }
.dl-table tbody tr:hover td { background: #fafbfc; }
.dl-table tbody tr:last-child td { border-bottom: none; }
.dl-fname { font-family: 'SF Mono', Monaco, monospace; font-weight: 700; color: var(--navy); font-size: 0.86em; }
.dl-module { display: inline-block; padding: 3px 10px; border-radius: 10px;
    background: var(--cyan-light); color: var(--cyan-deep);
    font-weight: 800; font-size: 0.75em; text-transform: uppercase;
    letter-spacing: 0.4px; }
.dl-desc { color: #475569; font-size: 0.88em; line-height: 1.5; }
.dl-size, .dl-rows { font-family: 'SF Mono', Monaco, monospace;
    font-size: 0.85em; text-align: right;
    white-space: nowrap; font-weight: 700; color: #334155; }
.dl-rows { color: #64748b; }
.dl-btn { display: inline-flex; align-items: center; gap: 6px;
    padding: 8px 16px; border-radius: 8px;
    background: var(--cyan); color: var(--navy);
    text-decoration: none; font-size: 0.82em; font-weight: 800;
    transition: all 0.15s; white-space: nowrap; border: none;
    font-family: inherit; cursor: pointer; }
.dl-btn:hover { transform: translateY(-1px);
    box-shadow: 0 4px 12px rgba(6,182,212,0.5);
    background: #22d3ee; }
.dl-btn.disabled { background: #cbd5e1; color: #64748b; pointer-events: none; cursor: not-allowed; }

.note-block { background: linear-gradient(135deg, var(--cyan-bg) 0%, #f0fdff 100%);
    border-left: 6px solid var(--cyan); border-radius: 12px;
    padding: 24px 28px; margin: 28px 0; color: #155e75;
    font-size: 0.94em; line-height: 1.7; }
.note-block h3 { color: var(--cyan-dark); margin-bottom: 10px;
    font-size: 1.1em; display: flex; align-items: center; gap: 8px; }
.note-block code { background: rgba(255,255,255,0.8);
    padding: 2px 7px; border-radius: 4px;
    font-family: 'SF Mono', Monaco, monospace;
    font-size: 0.88em; border: 1px solid rgba(6,182,212,0.15); }
.note-block ul { margin: 8px 0 4px 22px; }
.note-block li { margin-bottom: 6px; }
.note-block pre { background: var(--navy); color: #67e8f9;
    padding: 14px 18px; border-radius: 8px; overflow-x: auto;
    margin: 12px 0; font-size: 0.86em;
    font-family: 'SF Mono', Monaco, monospace;
    line-height: 1.55; border: 1px solid rgba(103,232,249,0.2); }
.note-block a { color: var(--cyan-dark); font-weight: 700; text-decoration: none;
    border-bottom: 1px dotted var(--cyan-dark); }
.note-block a:hover { color: #0e7490; }

.argus-footer { background: var(--navy); color: #94a3b8; padding: 32px;
    text-align: center; font-size: 0.86em; margin-top: 60px;
    border-top: 2px solid #06b6d433; }
.argus-footer a { color: var(--gold); text-decoration: none; }
.argus-footer a:hover { text-decoration: underline; }
.argus-footer .footer-line { margin: 6px 0; }
.argus-footer .full-name { color: #cbd5e1; font-size: 0.95em;
    letter-spacing: 0.2px; font-weight: 600; }
.argus-footer .full-name strong { color: var(--gold); }

@media (max-width: 900px) {
    .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .argus-nav .brand-tagline { max-width: 100%; }
    .argus-nav .brand-emoji { font-size: 3.6em; }
    .argus-nav .brand-name { font-size: 2.2em; }
    .bulk-bar { flex-direction: column; align-items: stretch; text-align: center; }
    .bulk-bar .bulk-actions { justify-content: center; }
    .bulk-btn { flex: 1; justify-content: center; }
    .dl-table { display: block; overflow-x: auto; }
}
@media (max-width: 700px) {
    .page-header { padding: 28px 20px 24px; }
    .page-header h1 { font-size: 1.8em; }
    main { padding: 20px 16px 40px; }
    .argus-nav { padding: 14px 16px; }
}
"""


# ═══════════════════════════════════════════════════════════════════════════
# HTML
# ═══════════════════════════════════════════════════════════════════════════
def build_html(rows, stats, out_path, bulk_name, bulk_size):
    nav = build_nav('downloads')
    generated = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    categories = {}
    for r in rows:
        categories.setdefault(r["category"], []).append(r)

    section_order = ["Metadata", "Typing", "AMR", "Virulence"]

    tables_html = ""
    for cat in section_order:
        if cat not in categories:
            continue
        rows_cat = categories[cat]
        tables_html += f'<h2 class="section-title">{cat}</h2>\n'
        tables_html += ('<table class="dl-table"><thead><tr>'
                        '<th>File</th><th>Description</th>'
                        '<th style="text-align:right;">Rows</th>'
                        '<th style="text-align:right;">Size (.gz)</th>'
                        '<th>Download</th></tr></thead><tbody>')
        for r in rows_cat:
            if r["exists"]:
                rows_cell = f'<td class="dl-rows">{r["rows"]:,}</td>'
                size_cell = f'<td class="dl-size">{human_size(r["size"])}</td>'
                btn = f'<td><a class="dl-btn" href="data/{r["file"]}.gz" download>⬇ Download</a></td>'
            else:
                rows_cell = '<td class="dl-rows">—</td>'
                size_cell = '<td class="dl-size">—</td>'
                btn = '<td><span class="dl-btn disabled">not built</span></td>'
            tables_html += (
                '<tr>'
                f'<td class="dl-fname">{r["file"]}</td>'
                f'<td class="dl-desc">{r["desc"]}</td>'
                f'{rows_cell}{size_cell}{btn}'
                '</tr>'
            )
        tables_html += '</tbody></table>\n'

    bulk_available = bulk_name is not None
    if bulk_available:
        bulk_btn = (
            f'<a class="bulk-btn primary" href="data/{bulk_name}" download>'
            f'📦 Download all ({human_size(bulk_size)})</a>'
        )
    else:
        bulk_btn = '<button class="bulk-btn primary" disabled>📦 Bulk ZIP unavailable</button>'

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Downloads — PSEUDA</title>
<meta name="description" content="Download the complete PSEUDA data — MLST, PAST serotyping, AMR, virulence, and epidemiological metadata across {stats['n_genomes']:,} Pseudomonas aeruginosa genomes.">
<style>{CSS}</style>
</head>
<body>

{nav}

<header class="page-header">
    <div class="inner">
        <div class="module-eyebrow">📥 DATA MODULE</div>
        <h1>Downloads</h1>
        <div class="subtitle">
            Every typing module, every gene table, every metadata field.
            Gzipped TSVs, ready for pandas, R, or any pipeline.
        </div>
    </div>
</header>

<main>

    <div class="data-status">
        <strong>📊 Data status:</strong>
        All <strong>{stats['n_genomes']:,}</strong> genomes are present in <strong>metadata.tsv</strong>
        (country, source, host, year, CheckM, BUSCO, GC%, N50, accessions). MLST and PAST are
        typed on <strong>{stats['n_mlst']:,}</strong> genomes; AMR and Virulence annotations
        currently cover <strong>{stats['n_amr']:,}</strong> genomes and will fill in as
        PseudoScope processing completes. Each regeneration of these files updates
        automatically — no metadata schema changes needed.
    </div>

    <div class="bulk-bar">
        <div class="bulk-info">
            <h3>📦 Download everything in one click</h3>
            <p>
                {stats["n_files"]} files · {stats["total_rows"]:,} total rows ·
                <strong>{human_size(bulk_size) if bulk_available else "—"}</strong> as a single archive
            </p>
        </div>
        <div class="bulk-actions">
            {bulk_btn}
            <a class="bulk-btn secondary" href="#files">⬇ Pick individual files</a>
        </div>
    </div>

    <div id="files">
    {tables_html}
    </div>

    <div class="note-block">
        <h3>📖 How to use these files</h3>
        <p>Every file is a gzipped TSV. Decompress and open with pandas, R, or the command line:</p>
<pre>gunzip metadata.tsv.gz
head -5 metadata.tsv</pre>
        <p>Or read directly from Python without decompressing — pandas handles <code>.gz</code> automatically:</p>
<pre>import pandas as pd

meta = pd.read_csv("metadata.tsv.gz", sep="\\t")
mlst = pd.read_csv("mlst_all.tsv.gz", sep="\\t")
past = pd.read_csv("past_all.tsv.gz", sep="\\t")
amr  = pd.read_csv("amr_all.tsv.gz",  sep="\\t")
vir  = pd.read_csv("vir_all.tsv.gz",  sep="\\t")

# Join typing + metadata on accession
df = mlst.merge(meta, on="accession", how="left")
df[df["ST"] == "235"].head()</pre>

        <h3>🧬 Long-format gene tables</h3>
        <p>
            <code>amr_all.tsv</code> and <code>vir_all.tsv</code> are in long format —
            one row per (genome, gene family) presence. To pivot to a wide
            presence/absence matrix:
        </p>
<pre>amr_wide = (amr.assign(present=1)
               .pivot_table(index="accession", columns="gene",
                            values="present", fill_value=0))</pre>

        <h3>🔍 Recommended filters</h3>
        <ul>
            <li><strong>High-quality genomes only:</strong> filter metadata where
                <code>checkm_completeness &gt;= 95</code> AND
                <code>checkm_contamination &lt;= 5</code></li>
            <li><strong>RefSeq-validated only:</strong> filter where
                <code>gcf_accession</code> is non-empty</li>
            <li><strong>Complete assemblies only:</strong> filter where
                <code>assembly_level</code> is <code>Complete Genome</code> or <code>Chromosome</code></li>
        </ul>

        <h3>📎 Related resources</h3>
        <ul>
            <li>Source genomes:
                <a href="https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon=287" target="_blank">NCBI Assembly — Pseudomonas aeruginosa</a></li>
            <li>Download the genomes themselves:
                <code>datasets download genome accession --inputfile accessions.txt</code></li>
            <li>Typing pipeline:
                <a href="https://github.com/bbeckley-hub/pseudoscope" target="_blank">PseudoScope on GitHub</a></li>
            <li>Metadata source:
                <a href="https://www.ncbi.nlm.nih.gov/biosample/" target="_blank">NCBI BioSample</a></li>
            <li>MLST reference:
                <a href="https://pubmlst.org/organisms/pseudomonas-aeruginosa" target="_blank">PubMLST Pasteur scheme</a></li>
        </ul>

        <h3>📚 Please cite</h3>
        <p>
            If you use these data in your research, please cite <strong>PseudoScope</strong>:
        </p>
        <p>
            Beckley B. PseudoScope: a species-specific bioinformatics suite for
            rapid and accessible <em>Pseudomonas aeruginosa</em> genomic analysis.
            <em>GitHub</em> 2026.
            <a href="https://github.com/bbeckley-hub/pseudoscope" target="_blank">github.com/bbeckley-hub/pseudoscope</a>
        </p>
        <p>
            Please also cite the specific downstream tools you used (Pasteur MLST,
            PAST, AMRFinderPlus, ABRicate, and their reference databases).
            The complete list is maintained in the
            <a href="https://github.com/bbeckley-hub/pseudoscope" target="_blank">PseudoScope repository</a>.
        </p>
    </div>

</main>

<footer class="argus-footer">
    <div class="footer-line full-name">
        <strong>PSEUDA</strong> — Pseudomonas Unified Database for Analysis
    </div>
    <div class="footer-line">
        Part of the <strong style="color:#d4af37;">ARGUS</strong> family ·
        University of Ghana Medical School · MIT License
    </div>
    <div class="footer-line">
        Data updated {generated} ·
        <a href="https://github.com/bbeckley-hub/pseuda">GitHub</a> ·
        <a href="about.html">About</a> ·
        <a href="mailto:brownbeckley94@gmail.com">Contact</a>
    </div>
</footer>

</body>
</html>'''

    out_path.write_text(html, encoding="utf-8")
    return out_path


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════
def main():
    ap = argparse.ArgumentParser(description="Build PSEUDA downloads page + gzipped data")
    ap.add_argument("--dir", "-d", default=".", help="Directory with merged TSVs")
    ap.add_argument("--outdir", "-o", default=None, help="Docs output root (default: <script>/../docs)")
    ap.add_argument("--no-zip", action="store_true", help="Skip bulk ZIP bundling")
    args = ap.parse_args()

    merged = Path(args.dir).resolve() if args.dir != "." else MERGED
    out_dir = Path(args.outdir).resolve() if args.outdir else DOCS
    data_dir = out_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("PSEUDA DOWNLOADS PAGE + DATA BUNDLER")
    print("=" * 60)
    print(f"Input:  {merged}")
    print(f"Output: {out_dir}")
    print(f"Data:   {data_dir}")
    print()

    # ─── Gzip each source file ───
    rows = []
    total_size = 0
    total_rows = 0
    n_files = 0
    per_file_rows = {}

    for src_name, display, module, desc in FILES:
        src_path = merged / src_name
        gz_name = src_name + ".gz"
        gz_path = data_dir / gz_name

        if not src_path.exists():
            print(f"   ✗ {src_name:<28} (missing)")
            rows.append({
                "file": src_name, "desc": desc, "category": module,
                "exists": False, "size": 0, "rows": 0,
            })
            per_file_rows[src_name] = 0
            continue

        size_before = src_path.stat().st_size
        gzip_file(src_path, gz_path)
        size_after = gz_path.stat().st_size
        has_header = src_name.endswith(".tsv")
        n_rows = count_lines(src_path, has_header)

        ratio = (1 - size_after / size_before) * 100 if size_before else 0
        print(f"   ✓ {src_name:<28} {human_size(size_before):>8} → {human_size(size_after):>8}  "
              f"({ratio:.0f}% smaller, {n_rows:,} rows)")

        rows.append({
            "file": src_name, "desc": desc, "category": module,
            "exists": True, "size": size_after, "rows": n_rows,
        })
        per_file_rows[src_name] = n_rows
        total_size += size_after
        total_rows += n_rows
        n_files += 1

    # ─── Build bulk ZIP ───
    bulk_name = None
    bulk_size = 0
    if not args.no_zip:
        zip_path = data_dir / "pseudoscope_data_all.zip"
        result = build_bulk_zip(data_dir, zip_path)
        if result:
            bulk_name = result.name
            bulk_size = result.stat().st_size
            print(f"   📦 {bulk_name} ({human_size(bulk_size)})")

    stats = {
        "n_files":    n_files,
        "total_rows": total_rows,
        "total_size": total_size,
        "n_genomes":  per_file_rows.get("metadata.tsv", 0),
        "n_mlst":     per_file_rows.get("mlst_all.tsv", 0),
        "n_amr":      max([r["rows"] for r in rows
                           if r["file"] == "amr_all.tsv"] + [0]),
    }

    # ─── Build HTML ───
    out_path = out_dir / "downloads.html"
    build_html(rows, stats, out_path, bulk_name, bulk_size)
    print()
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    print(f"   {n_files} data files · {human_size(total_size)} total · {total_rows:,} rows")


if __name__ == "__main__":
    main()
