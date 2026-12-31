#!/usr/bin/env python3
"""
generate_downloads.py -- ECLIPSE Downloads page + gzipped data bundler (v2.0).

Full rebuild of the downloads module, following the house ECLIPSE pattern
defined by generate_mlst.py (violet chrome, shade-gradient brand, canonical
sf-* footer, NAV imported from generate_mlst.py at runtime).

v2.0 changes over v1 (the old emerald page):
  * House chrome: violet accent everywhere, 7-span shade-gradient brand,
    canonical sf-* footer with Acknowledgements / Funding bands and a
    client-side #generated-at stamp (NO datetime.now() in the output --
    deterministic HTML, byte-stable re-runs).
  * Canonical NAV: imported at runtime from generate_mlst.py (basename-active
    matching, self-healing), so the Downloads chip can never drift again.
  * Interactivity: live search (AND-token), module filter chips with counts,
    sortable columns (click a header or use the Sort select), click-to-copy
    filenames, multi-select checkboxes with a floating action bar
    (Download selected / Copy filenames for `datasets --inputfile` / Clear),
    and toast feedback for every copy/download action.
  * Missing sources (e.g. a not-yet-built vfdb_all.tsv) render a clean
    "not built" row instead of breaking the page or the counts.

Reads:   *.tsv / *.txt  (merged catalog files, --dir)
Writes:  <outdir>/data/<name>.tsv.gz        (compressed data files)
         <outdir>/data/eclipse_data_all.zip (bulk archive, unless --no-zip)
         <outdir>/downloads.html            (self-contained interactive page)

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import gzip
import shutil
import zipfile
import re
import json
import importlib.util
from pathlib import Path

# =========================================================================
# CONFIG
# =========================================================================
PAGE_ACCENT   = "#7c3aed"          # color law: violet everywhere ...
PAGE_ACCENT_D = "#5b21b6"
GOLD          = "#d4af37"          # ... gold ONLY for the ARGUS family mention

# (source filename, display name, module/category, description)
FILES = [
    # --- Typing (per-accession calls) ---
    ("mlst_all.tsv",         "MLST typing",             "Typing",
     "One row per genome: Achtman ST, allele profile, status"),
    ("phylogroup_all.tsv",   "Phylogroup typing",       "Typing",
     "Clermont phylogroup (A/B1/B2/C/D/E/F/G) per genome"),
    ("serotype_all.tsv",     "Serotype typing",         "Typing",
     "SerotypeFinder O:H serotype, O-type, H-type, confidence"),
    ("chtyper_all.tsv",      "CHTyper typing",          "Typing",
     "fumC and fimH allele types per genome"),

    # --- Metadata ---
    ("eclipse_metadata.tsv", "BioSample metadata",      "Metadata",
     "Country, isolation source, host, collection year, strain, assembly level"),

    # --- AMR ---
    ("amr_all.tsv",          "AMR genes (long)",        "AMR",
     "One row per (genome \u00d7 gene): gene, num_hits, best identity, class, subclass"),
    ("amr_gene_freq.tsv",    "AMR gene frequencies",    "AMR",
     "One row per gene: num_genomes, prevalence %, occurrences, class"),
    ("mutation_all.tsv",     "AMR point mutations (long)", "AMR",
     "One row per (genome \u00d7 mutation): gyrA, parC, rpoB, pmrB, etc."),

    # --- Virulence ---
    ("vfdb_all.tsv",         "Virulence genes (long)",  "Virulence",
     "One row per (genome \u00d7 gene): gene, num_hits, VFC class, VF category"),
    ("vfdb_gene_freq.tsv",   "Virulence frequencies",   "Virulence",
     "One row per gene: num_genomes, prevalence %, VFC class"),

    # --- Plasmid ---
    ("plasmid_all.tsv",      "Plasmid replicons (long)", "Plasmid",
     "One row per (genome \u00d7 replicon): gene, num_hits, best identity"),
    ("plasmid_gene_freq.tsv","Plasmid frequencies",     "Plasmid",
     "One row per replicon: num_genomes, prevalence %, occurrences"),

    # --- Other ---
    ("ecoli_accessions.txt", "Accession list (plain text)", "Other",
     "One GCA accession per line \u2014 feed to `datasets download genome --inputfile`"),
]

# What goes into the bulk ZIP (order matters for a tidy archive)
BULK_INCLUDE = [
    "mlst_all.tsv.gz",
    "phylogroup_all.tsv.gz",
    "serotype_all.tsv.gz",
    "chtyper_all.tsv.gz",
    "eclipse_metadata.tsv.gz",
    "amr_all.tsv.gz",
    "amr_gene_freq.tsv.gz",
    "mutation_all.tsv.gz",
    "vfdb_all.tsv.gz",
    "vfdb_gene_freq.tsv.gz",
    "plasmid_all.tsv.gz",
    "plasmid_gene_freq.tsv.gz",
    "ecoli_accessions.txt.gz",
]


# =========================================================================
# Helpers
# =========================================================================
def human_size(n):
    if n < 1024:
        return f"{n} B"
    if n < 1024 * 1024:
        return f"{n/1024:.1f} KB"
    if n < 1024 * 1024 * 1024:
        return f"{n/1024/1024:.1f} MB"
    return f"{n/1024/1024/1024:.2f} GB"


def gzip_file(src, dst):
    """Gzip src -> dst. Deterministic (mtime=0)."""
    with open(src, "rb") as f_in:
        with gzip.GzipFile(str(dst), "wb", compresslevel=6, mtime=0) as f_out:
            shutil.copyfileobj(f_in, f_out, length=1024 * 1024)


def count_rows(path):
    """Count data rows. TSVs subtract the header; plain .txt files don't."""
    try:
        s = str(path).lower()
        has_header = s.endswith((".tsv", ".tsv.gz", ".csv", ".csv.gz"))
        if s.endswith(".gz"):
            with gzip.open(path, "rt") as f:
                n = sum(1 for _ in f)
        else:
            with open(path, "rb") as f:
                n = sum(1 for _ in f)
        return max(0, n - 1) if has_header else n
    except Exception:
        return 0


def build_bulk_zip(data_dir, out_zip):
    """Bundle the gzipped data files into one ZIP."""
    zips = [data_dir / name for name in BULK_INCLUDE]
    zips = [z for z in zips if z.exists()]
    if not zips:
        return None
    print(f"\U0001F4E6 Bundling {len(zips)} files into {out_zip.name}...")
    with zipfile.ZipFile(out_zip, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for z in zips:
            zf.write(z, arcname=z.name)
    return out_zip


def _json(obj):
    """JSON for inline <script>: escape every '<' (deterministic, no dates)."""
    return json.dumps(obj, ensure_ascii=False, sort_keys=False).replace("<", "\\u003c")


# =========================================================================
# NAV  (canonical: imported from generate_mlst.py at runtime)
# =========================================================================
NAV_FALLBACK = [
    ("index.html",      "Home",       False),
    ("statistics.html", "Statistics", False),
    ("trends.html",     "Trends",     False),
    ("compare.html",    "Compare",    False),
    ("pages/mlst.html", "MLST",       False),
    ("downloads.html",  "Downloads",  True),
]


def load_nav():
    """Borrow the canonical NAV list from generate_mlst.py when available."""
    try:
        ref = Path(__file__).resolve().parent / "generate_mlst.py"
        spec = importlib.util.spec_from_file_location("_mlst_nav_ref_dl", ref)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        nav = getattr(mod, "NAV", None)
        if nav:
            out = []
            for entry in nav:
                href, label = entry[0], entry[1]
                active = len(entry) > 2 and bool(entry[2])
                out.append((href, label, active))
            return out, "generate_mlst.py (canonical)"
    except Exception:
        pass
    return NAV_FALLBACK, "FALLBACK \u2014 check hrefs against generate_mlst.py!"


def render_nav(nav):
    """downloads.html is a docs-root page: hrefs used as-is; active = basename."""
    def is_dl(href):
        return href.rstrip("/").rsplit("/", 1)[-1] == "downloads.html"

    has_link = any(is_dl(h) for h, _l, _a in nav)
    if not has_link:
        nav = list(nav) + [("downloads.html", "Downloads", True)]
    parts = []
    for href, label, _a in nav:
        cls = ' class="active"' if is_dl(href) else ""
        parts.append('<a href="' + href + '"' + cls + ">" + label + "</a>")
    nav_html = "".join(parts)
    assert nav_html.count('class="active"') == 1, "exactly one active nav link expected"
    return nav_html


# =========================================================================
# BRAND  (exact MLST shade gradient -- NEVER multicolor)
# =========================================================================
BRAND_NAME_HTML = (
    '<span style="color:#6d28d9">E</span>'
    '<span style="color:#7c3aed">C</span>'
    '<span style="color:#8b5cf6">L</span>'
    '<span style="color:#a78bfa">I</span>'
    '<span style="color:#c4b5fd">P</span>'
    '<span style="color:#ddd6fe">S</span>'
    '<span style="color:#ede9fe">E</span>'
)


# =========================================================================
# CHROME CSS  (canonical ECLIPSE violet chrome, matches generate_mlst.py)
# =========================================================================
CSS_CHROME = """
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

/* ---- nav (canonical) ---- */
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
        radial-gradient(circle at 20% 25%, __ACCENT__26 0%, transparent 55%),
        radial-gradient(circle at 80% 75%, rgba(30,27,75,0.55) 0%, transparent 50%),
        linear-gradient(135deg, #0a1628 0%, #2e1065 55%, #1e1b4b 100%);
    color: white; padding: 44px 32px 36px;
    position: relative; overflow: hidden;
}
.page-header::before {
    content: '';
    position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 36px 36px;
    opacity: 0.6; pointer-events: none;
}
.page-header .inner { position: relative; z-index: 1; max-width: 1400px; }
.page-header .module-eyebrow {
    display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.78em; font-weight: 800; letter-spacing: 1.5px;
    text-transform: uppercase; color: #c4b5fd;
    padding: 5px 14px; border-radius: 20px;
    background: __ACCENT__22; border: 1px solid __ACCENT__44;
    margin-bottom: 12px;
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
    background: rgba(255,255,255,0.06);
    border: 1px solid rgba(255,255,255,0.12);
    border-radius: 10px; padding: 14px 16px;
    backdrop-filter: blur(8px);
    transition: all 0.2s;
}
.stat-card:hover {
    background: rgba(255,255,255,0.09);
    border-color: __ACCENT__66; transform: translateY(-2px);
}
.stat-card.highlight { background: __ACCENT__33; border-color: __ACCENT__88; }
.stat-card .value {
    font-size: 1.65em; font-weight: 900;
    color: #c4b5fd; line-height: 1.1; letter-spacing: -0.5px;
}
.stat-card.highlight .value { color: #f5f3ff; }
.stat-card .label {
    font-size: 0.74em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.6px;
    margin-top: 4px; font-weight: 600;
}

main { max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }

/* ---- note block (How to read this page) ---- */
.note-block { background: var(--card); border: 1px solid var(--border);
    border-left: 5px solid var(--gold); border-radius: 12px;
    padding: 18px 22px; margin: 36px 0 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.note-block h3 { font-size: 1em; margin-bottom: 8px; color: var(--accent-dark); }
.note-block p { margin: 6px 0; font-size: 0.9em; color: #334155; }
.note-block code { background: var(--accent-light); color: var(--accent-dark);
    font-weight: 800; padding: 1px 6px; border-radius: 4px; font-size: 0.92em;
    font-family: 'SF Mono', Monaco, monospace; }
.note-block .warn { background: #fffbeb; border: 1px solid #fde68a;
    color: #78350f; border-radius: 8px; padding: 10px 14px; margin-top: 10px; }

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

/* ---- responsive (chrome) ---- */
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
}
@media (max-width: 600px) {
    .sf-grid { grid-template-columns: 1fr; }
    .sf-bottom { flex-direction: column; text-align: center; }
}
"""


# =========================================================================
# PAGE CSS  (downloads specifics; violet only)
# =========================================================================
CSS_DL = """
/* ---- bulk bar ---- */
.bulk-bar {
    background: linear-gradient(135deg, #0a1628 0%, #2e1065 55%, #1e1b4b 100%);
    color: white; border-radius: 16px; padding: 28px 32px;
    margin-bottom: 28px; display: flex; align-items: center;
    justify-content: space-between; gap: 24px; flex-wrap: wrap;
    border: 1px solid __ACCENT__44;
    box-shadow: 0 16px 40px rgba(46,16,101,0.35);
    position: relative; overflow: hidden;
}
.bulk-bar::before {
    content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(196,181,252,0.10) 1px, transparent 1px);
    background-size: 28px 28px; opacity: 0.55; pointer-events: none;
}
.bulk-bar .bulk-info { position: relative; z-index: 1; }
.bulk-bar .bulk-info h3 { color: #c4b5fd; font-size: 1.3em;
    margin-bottom: 4px; font-weight: 900; }
.bulk-bar .bulk-info p { color: #cbd5e1; font-size: 0.95em; }
.bulk-bar .bulk-info strong { color: #f5f3ff; }
.bulk-bar .bulk-actions { display: flex; gap: 10px; flex-wrap: wrap;
    position: relative; z-index: 1; }
.bulk-btn { display: inline-flex; align-items: center; gap: 8px;
    padding: 14px 26px; border-radius: 10px; font-size: 1em;
    font-weight: 800; text-decoration: none; border: none; cursor: pointer;
    font-family: inherit; transition: all 0.15s; letter-spacing: 0.2px; }
.bulk-btn.primary { background: var(--accent); color: white;
    box-shadow: 0 8px 24px __ACCENT__66; }
.bulk-btn.primary:hover { transform: translateY(-2px); background: var(--accent-dark);
    box-shadow: 0 12px 32px __ACCENT__88; }
.bulk-btn.secondary { background: rgba(255,255,255,0.08); color: white;
    border: 2px solid rgba(255,255,255,0.2); }
.bulk-btn.secondary:hover { background: rgba(255,255,255,0.15);
    border-color: rgba(196,181,252,0.5); }
.bulk-btn[disabled] { opacity: 0.5; cursor: not-allowed; }

.section-title { font-size: 1.3em; color: var(--navy); margin: 28px 0 4px;
    font-weight: 800; padding-bottom: 8px; border-bottom: 3px solid var(--accent);
    display: inline-block; }
.section-desc { color: var(--muted); font-size: 0.92em; margin-bottom: 18px;
    max-width: 860px; }

/* ---- controls ---- */
.controls { background: var(--card); border-radius: 12px; padding: 16px 20px;
    border: 1px solid var(--border); box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    margin-bottom: 16px; display: flex; flex-wrap: wrap; gap: 12px;
    align-items: center; }
.search-wrap { position: relative; flex: 1; min-width: 260px; }
.search-wrap input { width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px; font-size: 0.95em;
    font-family: inherit; outline: none; }
.search-wrap input:focus { border-color: var(--accent);
    box-shadow: 0 0 0 3px __ACCENT__26; }
.search-wrap::before { content: '🔍'; position: absolute; left: 14px;
    top: 50%; transform: translateY(-50%); opacity: 0.6; }
.filter-label { display: flex; flex-direction: column; gap: 4px;
    font-size: 0.72em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.4px; }
.filter-select { padding: 9px 12px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-size: 0.9em;
    font-family: inherit; color: var(--text); min-width: 150px;
    cursor: pointer; outline: none; }
.filter-select:focus { border-color: var(--accent); }
.result-count { font-size: 0.85em; color: var(--muted); font-weight: 700;
    margin-left: auto; }

/* ---- category chips (chip-on, never "active": that word is nav-only) ---- */
.chip-row { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 18px; }
.chip { display: inline-flex; align-items: center; gap: 6px; padding: 7px 14px;
    border-radius: 20px; border: 2px solid var(--border); background: var(--card);
    color: var(--muted); font-size: 0.8em; font-weight: 700; cursor: pointer;
    transition: all 0.15s; user-select: none; font-family: inherit; }
.chip:hover { border-color: var(--accent); color: var(--accent-dark); }
.chip.chip-on { background: var(--accent); border-color: var(--accent);
    color: white; box-shadow: 0 3px 10px __ACCENT__66; }
.chip .chip-n { background: rgba(255,255,255,0.18); border-radius: 10px;
    padding: 0 7px; font-size: 0.85em; }
.chip:not(.chip-on) .chip-n { background: var(--accent-light);
    color: var(--accent-dark); }

/* ---- file table ---- */
.table-wrap { overflow-x: auto; background: var(--card);
    border: 1px solid var(--border); border-radius: 12px;
    box-shadow: 0 2px 8px rgba(0,0,0,.04); margin-bottom: 8px; }
.dl-table { width: 100%; border-collapse: collapse; font-size: 0.86em; }
.dl-table thead th { background: #f1f5f9; padding: 12px 14px; text-align: left;
    font-weight: 800; color: #334155; font-size: 0.78em; text-transform: uppercase;
    letter-spacing: 0.5px; border-bottom: 2px solid var(--border);
    white-space: nowrap; }
.dl-table thead th[data-sort] { cursor: pointer; user-select: none; }
.dl-table thead th[data-sort]:hover { background: #ece7fb;
    color: var(--accent-dark); }
.dl-table tbody td { padding: 13px 14px; border-bottom: 1px solid #f1f5f9;
    vertical-align: middle; }
.dl-table tbody tr:hover td { background: #faf9fe; }
.dl-table tbody tr:last-child td { border-bottom: none; }
.dl-table tbody tr.row-sel td { background: var(--accent-light); }
.sel-cell { width: 34px; text-align: center; }
.sel-cell input { width: 16px; height: 16px; accent-color: var(--accent);
    cursor: pointer; }
.dl-fname { font-family: 'SF Mono', Monaco, monospace; font-weight: 700;
    color: var(--navy); font-size: 0.92em; }
.dl-display { color: #94a3b8; font-size: 0.84em; margin-top: 2px; }
.copy-fname { background: none; border: none; padding: 0 0 0 7px; cursor: pointer;
    color: var(--muted); font-size: 0.9em; font-family: inherit;
    vertical-align: middle; }
.copy-fname:hover { color: var(--accent-dark); text-decoration: underline; }
.dl-module { display: inline-block; padding: 3px 10px; border-radius: 10px;
    background: var(--accent-light); color: var(--accent-dark); font-weight: 800;
    font-size: 0.75em; text-transform: uppercase; letter-spacing: 0.4px;
    white-space: nowrap; }
.dl-desc { color: #475569; font-size: 0.94em; line-height: 1.5; min-width: 260px; }
.num { font-family: 'SF Mono', Monaco, monospace; text-align: right;
    white-space: nowrap; font-weight: 700; color: #334155; }
.num.dim { color: #94a3b8; }
.dl-btn { display: inline-flex; align-items: center; gap: 6px; padding: 8px 16px;
    border-radius: 8px; background: var(--accent); color: white;
    text-decoration: none; font-size: 0.82em; font-weight: 800;
    transition: all 0.15s; white-space: nowrap; border: none;
    font-family: inherit; cursor: pointer; }
.dl-btn:hover { transform: translateY(-1px); background: var(--accent-dark);
    box-shadow: 0 4px 12px __ACCENT__66; }
.dl-btn.disabled { background: #e2e8f0; color: #94a3b8; pointer-events: none;
    cursor: not-allowed; box-shadow: none; }
.dl-empty td { text-align: center; padding: 28px; color: var(--muted);
    font-size: 0.95em; }

/* ---- selection action bar ---- */
.sel-bar { position: fixed; left: 50%; bottom: 20px;
    transform: translate(-50%, 80px);
    background: var(--navy); color: white; border: 1px solid __ACCENT__88;
    border-radius: 14px; padding: 12px 18px; display: flex;
    align-items: center; gap: 14px; box-shadow: 0 14px 40px rgba(10,22,40,0.5);
    z-index: 200; transition: transform 0.25s ease, opacity 0.25s ease;
    opacity: 0; pointer-events: none; flex-wrap: wrap; max-width: 92vw; }
.sel-bar.show { transform: translate(-50%, 0); opacity: 1; pointer-events: auto; }
.sel-bar .sel-count { font-weight: 800; font-size: 0.9em; color: #c4b5fd; }
.sel-btn { display: inline-flex; align-items: center; gap: 6px; padding: 9px 16px;
    border-radius: 8px; border: none; background: var(--accent); color: white;
    font-weight: 800; font-size: 0.85em; font-family: inherit; cursor: pointer;
    transition: all 0.15s; }
.sel-btn:hover { background: var(--accent-dark); transform: translateY(-1px); }
.sel-btn.ghost { background: transparent; border: 1px solid rgba(255,255,255,0.25);
    color: #cbd5e1; }
.sel-btn.ghost:hover { border-color: #c4b5fd; color: #c4b5fd; transform: none; }
.sel-btn[disabled] { opacity: 0.45; cursor: not-allowed; transform: none; }

/* ---- toast ---- */
.toast { position: fixed; left: 50%; bottom: 76px; transform: translate(-50%, 16px);
    background: var(--accent-dark); color: white; padding: 11px 22px;
    border-radius: 10px; font-size: 0.9em; font-weight: 700; opacity: 0;
    pointer-events: none; transition: all 0.25s ease; z-index: 300;
    box-shadow: 0 10px 30px __ACCENT__66; border: 1px solid __ACCENT__88;
    max-width: 90vw; }
.toast.show { transform: translate(-50%, 0); opacity: 1; }

/* ---- note block extras (chrome owns the base .note-block) ---- */
.note-block pre { background: #0a1628; color: #c4b5fd; padding: 14px 18px;
    border-radius: 8px; overflow-x: auto; margin: 12px 0; font-size: 0.86em;
    font-family: 'SF Mono', Monaco, monospace; line-height: 1.55;
    border: 1px solid rgba(196,181,252,0.25); }
.note-block ul { margin: 8px 0 4px 22px; }
.note-block li { margin-bottom: 6px; }
.note-block a { color: var(--accent-dark); font-weight: 700;
    text-decoration: none; border-bottom: 1px dotted var(--accent-dark); }
.note-block a:hover { color: var(--accent); }

/* ---- responsive (page) ---- */
@media (max-width: 900px) {
    .bulk-bar { flex-direction: column; align-items: stretch; text-align: center; }
    .bulk-bar .bulk-actions { justify-content: center; }
    .bulk-btn { flex: 1; justify-content: center; }
    .sel-bar { width: 92vw; justify-content: center; }
}
@media (max-width: 700px) {
    .controls { flex-direction: column; align-items: stretch; }
    .result-count { margin-left: 0; }
}
"""


# =========================================================================
# PAGE JS
# =========================================================================
JS = r"""
const FILES = __FILES__;
const STATS = __STATS__;

const state = { query: "", category: "", sortKey: "order", selected: new Set() };

const SORTERS = {
    order: function (a, b) { return a.order - b.order; },
    name:  function (a, b) { return a.file.localeCompare(b.file); },
    rows:  function (a, b) { return (b.rows || 0) - (a.rows || 0) || a.order - b.order; },
    size:  function (a, b) { return (b.size || 0) - (a.size || 0) || a.order - b.order; },
    cat:   function (a, b) { return a.category.localeCompare(b.category) || a.order - b.order; }
};

function esc(s) {
    return String(s == null ? "" : s)
        .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
        .replace(/"/g, "&quot;").replace(/'/g, "&#39;");
}

let toastTimer = null;
function toast(msg) {
    const t = document.getElementById("toast");
    if (!t) return;
    t.textContent = msg;
    t.classList.add("show");
    if (toastTimer) clearTimeout(toastTimer);
    toastTimer = setTimeout(function () { t.classList.remove("show"); }, 1600);
}

function fallbackCopy(text, done) {
    const ta = document.createElement("textarea");
    ta.value = text;
    ta.style.position = "fixed";
    ta.style.opacity = "0";
    document.body.appendChild(ta);
    ta.select();
    try { document.execCommand("copy"); done(); }
    catch (e) { toast("Copy failed"); }
    document.body.removeChild(ta);
}

function copyText(text, label) {
    const done = function () { toast((label || "Copied") + " \u2713"); };
    if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text).then(done, function () { fallbackCopy(text, done); });
    } else {
        fallbackCopy(text, done);
    }
}

function catCounts() {
    const counts = {};
    FILES.forEach(function (f) {
        if (!f.exists) return;
        counts[f.category] = (counts[f.category] || 0) + 1;
    });
    return counts;
}

function renderChips() {
    const wrap = document.getElementById("cat-chips");
    if (!wrap) return;
    const counts = catCounts();
    const nAvail = FILES.filter(function (f) { return f.exists; }).length;
    let html = '<button type="button" class="chip' + (state.category === "" ? " chip-on" : "") +
        '" data-cat="">All <span class="chip-n">' + nAvail + "</span></button>";
    Object.keys(counts).sort().forEach(function (c) {
        html += '<button type="button" class="chip' + (state.category === c ? " chip-on" : "") +
            '" data-cat="' + esc(c) + '">' + esc(c) +
            ' <span class="chip-n">' + counts[c] + "</span></button>";
    });
    wrap.innerHTML = html;
}

function getFiltered() {
    const q = state.query.trim().toLowerCase();
    let list = FILES.filter(function (f) {
        if (state.category && f.category !== state.category) return false;
        if (!q) return true;
        const hay = (f.file + " " + f.display + " " + f.desc + " " + f.category).toLowerCase();
        return q.split(/\s+/).every(function (tok) { return hay.indexOf(tok) !== -1; });
    });
    return list.slice().sort(SORTERS[state.sortKey] || SORTERS.order);
}

function renderTable() {
    const tbody = document.getElementById("dl-tbody");
    const count = document.getElementById("dl-count");
    if (!tbody) return;
    const list = getFiltered();
    if (count) count.textContent = list.length + " / " + FILES.length + " files";
    if (!list.length) {
        tbody.innerHTML = '<tr class="dl-empty"><td colspan="7">No files match your search.</td></tr>';
        return;
    }
    const rows = list.map(function (f) {
        const sel = f.exists
            ? '<td class="sel-cell"><input type="checkbox" class="f-sel" data-f="' +
              esc(f.file) + '"' + (state.selected.has(f.file) ? " checked" : "") + "></td>"
            : '<td class="sel-cell"></td>';
        const nameCell =
            '<td><span class="dl-fname">' + esc(f.file) + "</span>" +
            '<button type="button" class="copy-fname" data-f="' + esc(f.file) +
            '" title="Click to copy filename">&#128203;</button>' +
            '<div class="dl-display">' + esc(f.display) + "</div></td>";
        const modCell = '<td><span class="dl-module">' + esc(f.category) + "</span></td>";
        const descCell = '<td class="dl-desc">' + esc(f.desc) + "</td>";
        const rowsCell = f.exists
            ? '<td class="num">' + f.rows.toLocaleString() + "</td>"
            : '<td class="num dim">&mdash;</td>';
        const sizeCell = f.exists
            ? '<td class="num">' + esc(f.hsize) + "</td>"
            : '<td class="num dim">&mdash;</td>';
        const dlCell = f.exists
            ? '<td><a class="dl-btn" href="data/' + esc(f.gz) + '" download>&#11015; .gz</a></td>'
            : '<td><span class="dl-btn disabled">not built</span></td>';
        return "<tr" + (state.selected.has(f.file) ? ' class="row-sel"' : "") + ">" +
            sel + nameCell + modCell + descCell + rowsCell + sizeCell + dlCell + "</tr>";
    });
    tbody.innerHTML = rows.join("");
}

function renderSelBar() {
    const bar = document.getElementById("sel-bar");
    if (!bar) return;
    const n = state.selected.size;
    bar.classList.toggle("show", n > 0);
    const c = document.getElementById("sel-count");
    if (c) c.textContent = n + " selected";
    const d = document.getElementById("sel-download");
    const cp = document.getElementById("sel-copy");
    if (d) d.disabled = n === 0;
    if (cp) cp.disabled = n === 0;
}

function downloadSelected() {
    const names = FILES.filter(function (f) { return state.selected.has(f.file); })
                       .map(function (f) { return f.gz; });
    if (!names.length) return;
    toast("Downloading " + names.length + " file" + (names.length > 1 ? "s" : "") + " \u2026");
    names.forEach(function (gz, i) {
        setTimeout(function () {
            const a = document.createElement("a");
            a.href = "data/" + gz;
            a.download = gz;
            document.body.appendChild(a);
            a.click();
            document.body.removeChild(a);
        }, i * 350);
    });
}

(function () {
    const search = document.getElementById("search");
    let deb = null;
    if (search) {
        search.addEventListener("input", function () {
            if (deb) clearTimeout(deb);
            deb = setTimeout(function () {
                state.query = search.value;
                renderTable();
            }, 120);
        });
    }
    const sortSel = document.getElementById("dl-sort");
    if (sortSel) {
        sortSel.addEventListener("change", function () {
            state.sortKey = sortSel.value;
            renderTable();
        });
    }
    const chips = document.getElementById("cat-chips");
    if (chips) {
        chips.addEventListener("click", function (ev) {
            const btn = ev.target.closest(".chip");
            if (!btn) return;
            state.category = btn.getAttribute("data-cat") || "";
            renderChips();
            renderTable();
        });
    }
    const thead = document.querySelector(".dl-table thead");
    if (thead) {
        thead.addEventListener("click", function (ev) {
            const th = ev.target.closest("th[data-sort]");
            if (!th) return;
            state.sortKey = th.getAttribute("data-sort");
            if (sortSel) sortSel.value = state.sortKey;
            renderTable();
        });
    }
    const tbody = document.getElementById("dl-tbody");
    if (tbody) {
        tbody.addEventListener("change", function (ev) {
            const box = ev.target.closest(".f-sel");
            if (!box) return;
            const name = box.getAttribute("data-f");
            if (box.checked) state.selected.add(name);
            else state.selected.delete(name);
            const tr = box.closest("tr");
            if (tr) tr.classList.toggle("row-sel", box.checked);
            renderSelBar();
        });
        tbody.addEventListener("click", function (ev) {
            const btn = ev.target.closest(".copy-fname");
            if (btn) copyText(btn.getAttribute("data-f"), "Filename copied");
        });
    }
    const dlSel = document.getElementById("sel-download");
    if (dlSel) dlSel.addEventListener("click", downloadSelected);
    const cpSel = document.getElementById("sel-copy");
    if (cpSel) {
        cpSel.addEventListener("click", function () {
            const names = FILES.filter(function (f) { return state.selected.has(f.file); })
                               .map(function (f) { return f.file; })
                               .sort();
            if (names.length) copyText(names.join("\n"), names.length + " filenames copied");
        });
    }
    const clear = document.getElementById("sel-clear");
    if (clear) {
        clear.addEventListener("click", function () {
            state.selected.clear();
            renderTable();
            renderSelBar();
            toast("Selection cleared");
        });
    }
    renderChips();
    renderTable();
    renderSelBar();
})();

(function () {
    const el = document.getElementById("generated-at");
    if (el) el.textContent = new Date().toISOString().slice(0, 10);
})();
"""


# =========================================================================
# HTML template  (plain string + __PLACEHOLDER__ swaps; no f-strings)
# =========================================================================
HTML_T = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Downloads &#x2014; ECLIPSE</title>
<meta name="description" content="Download the complete ECLIPSE data — typing annotations, gene presence tables, and epidemiological metadata. Gzipped TSVs, ready for pandas, R, or any pipeline.">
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
        <div class="module-eyebrow">&#x1F4E5; DATA MODULE</div>
        <h1>Downloads</h1>
        <div class="subtitle">
            The complete ECLIPSE data — every typing module, every gene table,
            every metadata field. Gzipped TSVs, ready for pandas, R, or any pipeline.
        </div>
        <div class="stat-row">__STAT_CARDS__</div>
    </div>
</header>

<main>

    <!-- ============ BULK DOWNLOAD ============ -->
    <div class="bulk-bar">
        <div class="bulk-info">
            <h3>&#x1F4E6; Download everything in one click</h3>
            <p>__BULK_INFO_P__</p>
        </div>
        <div class="bulk-actions">__BULK_BTNS__</div>
    </div>

    <!-- ============ FILE BROWSER ============ -->
    <h2 class="section-title" id="files">&#x1F5C2;&#xFE0F; Browse the files</h2>
    <p class="section-desc">
        Search, filter by module, sort any column, click a filename to copy it —
        or tick several rows and use the action bar to download them together.
    </p>

    <div class="controls">
        <div class="search-wrap">
            <input type="text" id="search" placeholder="Search filename, module, description...">
        </div>
        <div class="filter-label">
            <span>Sort</span>
            <select class="filter-select" id="dl-sort">
                <option value="order">Default order</option>
                <option value="name">Filename</option>
                <option value="cat">Module</option>
                <option value="rows">Row count</option>
                <option value="size">Size (.gz)</option>
            </select>
        </div>
        <span class="result-count" id="dl-count">__N_FILES__ / __N_TOTAL__ files</span>
    </div>

    <div class="chip-row" id="cat-chips"></div>

    <div class="table-wrap">
        <table class="dl-table">
            <thead>
                <tr>
                    <th class="sel-cell"></th>
                    <th data-sort="name">File</th>
                    <th data-sort="cat">Module</th>
                    <th>Description</th>
                    <th data-sort="rows" style="text-align:right;">Rows</th>
                    <th data-sort="size" style="text-align:right;">Size (.gz)</th>
                    <th>Download</th>
                </tr>
            </thead>
            <tbody id="dl-tbody"></tbody>
        </table>
    </div>

    <!-- ============ HOW TO USE ============ -->
    <div class="note-block">
        <h3>&#x1F4D6; How to use these files</h3>
        <p>Every file is a gzipped TSV. Decompress and open with pandas, R, or the command line:</p>
<pre>gunzip mlst_all.tsv.gz
head -5 mlst_all.tsv</pre>
        <p>Or read directly from Python without decompressing — pandas handles <code>.gz</code> automatically:</p>
<pre>import pandas as pd

mlst = pd.read_csv("mlst_all.tsv.gz", sep="\\t")
amr  = pd.read_csv("amr_all.tsv.gz",  sep="\\t")
meta = pd.read_csv("eclipse_metadata.tsv.gz", sep="\\t")

# Join typing + metadata on accession
df = mlst.merge(meta, on="accession", how="left")
df[df["ST"] == "131"].head()</pre>

        <h3>&#x1F9EC; Long-format gene tables</h3>
        <p>
            <code>amr_all.tsv</code>, <code>vfdb_all.tsv</code>, and
            <code>plasmid_all.tsv</code> are in long format — one row per
            (genome, gene) presence. To pivot to a wide presence/absence matrix:
        </p>
<pre>amr_wide = (amr.assign(present=1)
               .pivot_table(index="accession", columns="gene",
                            values="present", fill_value=0))</pre>

        <h3>&#x1F4CE; Downloading the genomes themselves</h3>
        <p>
            Tick rows above and press <strong>&#x1F4CB; Copy filenames</strong> to get a
            ready-made accession/file list, or use the shipped
            <code>ecoli_accessions.txt</code> directly:
        </p>
<pre>datasets download genome accession --inputfile ecoli_accessions.txt</pre>

        <h3>&#x1F517; Related resources</h3>
        <ul>
            <li>Source genomes: <a href="https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon=562" target="_blank" rel="noopener">NCBI Assembly — Escherichia coli</a></li>
            <li>Typing pipeline: <a href="https://github.com/bbeckley-hub/EcoliTyper" target="_blank" rel="noopener">EcoliTyper on GitHub</a></li>
            <li>Metadata source: <a href="https://www.ncbi.nlm.nih.gov/biosample/" target="_blank" rel="noopener">NCBI BioSample</a></li>
            <li>Interactive views: <a href="statistics.html">Statistics</a> &#xB7; <a href="trends.html">Trends</a> &#xB7; <a href="compare.html">Compare</a> &#xB7; <a href="geography.html">Geography</a></li>
        </ul>

        <h3>&#x1F4DA; Please cite</h3>
        <p>
            If you use these data in your research, please cite
            <strong>EcoliTyper</strong>:
        </p>
        <p>
            Beckley B, Amarh V. EcoliTyper: a species-optimized computational pipeline
            for comprehensive genotyping and surveillance of <em>Escherichia coli</em>.
            <em>BMC Bioinformatics</em>. 2026.
            <a href="https://doi.org/10.1186/s12859-026-06529-6" target="_blank" rel="noopener">doi:10.1186/s12859-026-06529-6</a>
        </p>
        <p>
            Please also cite the specific downstream tools you used
            (mlst, ClermonTyping, SerotypeFinder, CHTyper, AMRFinderPlus, ABRicate,
            and their reference databases). The complete list is maintained in the
            <a href="https://github.com/bbeckley-hub/EcoliTyper" target="_blank" rel="noopener">EcoliTyper repository</a>.
        </p>
    </div>

</main>

<!-- ============ SELECTION ACTION BAR ============ -->
<div class="sel-bar" id="sel-bar">
    <span class="sel-count" id="sel-count">0 selected</span>
    <button type="button" class="sel-btn" id="sel-download">&#11015; Download selected</button>
    <button type="button" class="sel-btn" id="sel-copy">&#x1F4CB; Copy filenames</button>
    <button type="button" class="sel-btn ghost" id="sel-clear">&#x2715; Clear</button>
</div>

<div id="toast" class="toast"></div>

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


# =========================================================================
# Build
# =========================================================================
def files_json(rows):
    """Serialisable per-file records for the page JS (display sizes pre-built)."""
    out = []
    for i, r in enumerate(rows):
        out.append({
            "file":     r["file"],
            "display":  r["display"],
            "desc":     r["desc"],
            "category": r["category"],
            "exists":   r["exists"],
            "rows":     r["rows"],
            "size":     r["size"],
            "gz":       r["file"] + ".gz",
            "hsize":    human_size(r["size"]) if r["exists"] else "",
            "order":    i,
        })
    return out


def stat_cards_html(stats, bulk_size, bulk_name):
    cards = [
        ("Files Available", f"{stats['n_files']} / {stats['n_total']}", True),
        ("Data Rows",       f"{stats['total_rows']:,}",                 False),
        ("Compressed Size", human_size(stats["total_size"]),            False),
        ("Bulk ZIP",        human_size(bulk_size) if bulk_name else "\u2014", False),
    ]
    return "".join(
        '<div class="stat-card' + (" highlight" if hl else "") + '">' +
        '<div class="value">' + v + '</div><div class="label">' + l + "</div></div>"
        for l, v, hl in cards
    )


def build_html(rows, stats, out_path, bulk_name, bulk_size, nav):
    css = (CSS_CHROME + CSS_DL)
    css = css.replace("__ACCENT__", PAGE_ACCENT).replace("__ACCENT_D__", PAGE_ACCENT_D)

    js = (JS
          .replace("__FILES__", _json(files_json(rows)))
          .replace("__STATS__", _json(stats)))

    n_files = stats["n_files"]
    n_total = stats["n_total"]
    if bulk_name:
        bulk_btns = (
            f'<a class="bulk-btn primary" href="data/{bulk_name}" download>'
            f'&#x1F4E6; Download all ({human_size(bulk_size)})</a>'
            '<a class="bulk-btn secondary" href="#files">&#x2B07; Browse individual files</a>'
        )
    else:
        bulk_btns = (
            '<button class="bulk-btn primary" disabled>&#x1F4E6; Bulk ZIP unavailable</button>'
            '<a class="bulk-btn secondary" href="#files">&#x2B07; Browse individual files</a>'
        )
    bulk_info_p = (
        f"{n_files} of {n_total} catalogued data files &#xB7; "
        f"{stats['total_rows']:,} data rows &#xB7; "
        f"<strong>{human_size(stats['total_size'])}</strong> gzipped"
    )

    html = (HTML_T
            .replace("__BRAND_NAME__", BRAND_NAME_HTML)
            .replace("__NAV__", render_nav(nav))
            .replace("__STAT_CARDS__", stat_cards_html(stats, bulk_size, bulk_name))
            .replace("__BULK_INFO_P__", bulk_info_p)
            .replace("__BULK_BTNS__", bulk_btns)
            .replace("__N_FILES__", str(n_files))
            .replace("__N_TOTAL__", str(n_total))
            .replace("__CSS__", css)
            .replace("__JS__", js))

    # ---- build asserts (fail loudly, never ship a broken page) ----
    for ph in ("__FILES__", "__STATS__", "__CSS__", "__JS__", "__NAV__",
               "__BRAND_NAME__", "__STAT_CARDS__", "__BULK_INFO_P__",
               "__BULK_BTNS__", "__ACCENT__", "__N_FILES__", "__N_TOTAL__"):
        assert ph not in html, f"placeholder not replaced: {ph}"
    assert len(re.findall(r'<a [^>]*class="active"', html)) == 1, \
        "exactly one active nav <a> expected"
    assert html.count(GOLD) == 1, "gold hex must appear exactly once (the :root var)"
    assert html.rstrip().endswith("</html>"), "page must end with </html>"

    out_path.write_text(html, encoding="utf-8")
    return out_path


# =========================================================================
# Main
# =========================================================================
def main():
    ap = argparse.ArgumentParser(description="Build the ECLIPSE downloads page + gzipped data")
    ap.add_argument("--dir", "-d", default=".", help="Directory with merged TSVs")
    ap.add_argument("--outdir", "-o", default="../docs", help="Docs output root")
    ap.add_argument("--no-zip", action="store_true", help="Skip bulk ZIP bundling")
    args = ap.parse_args()

    in_dir = Path(args.dir).resolve()
    out_dir = Path(args.outdir).resolve()
    data_dir = out_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 64)
    print("ECLIPSE DOWNLOADS v2.0 -- data bundler + interactive page")
    print("=" * 64)
    print(f"Input:  {in_dir}")
    print(f"Output: {out_dir}")
    print(f"Data:   {data_dir}")
    print()

    nav, nav_src = load_nav()
    print(f"   nav: {len(nav)} links -- {nav_src}")
    print()

    # --- Gzip each source file ---
    rows = []
    total_size = 0
    total_rows = 0
    n_files = 0

    for src_name, display, module, desc in FILES:
        src_path = in_dir / src_name
        gz_name = src_name + ".gz"
        gz_path = data_dir / gz_name

        if not src_path.exists():
            print(f"   \u2717 {src_name:<30} (missing)")
            rows.append({
                "file": src_name, "display": display, "desc": desc,
                "category": module, "exists": False, "size": 0, "rows": 0,
            })
            continue

        size_before = src_path.stat().st_size
        gzip_file(src_path, gz_path)
        size_after = gz_path.stat().st_size
        n_rows = count_rows(src_path)

        ratio = (1 - size_after / size_before) * 100 if size_before else 0
        print(f"   \u2713 {src_name:<30} {human_size(size_before):>8} -> "
              f"{human_size(size_after):>8}  ({ratio:.0f}% smaller, {n_rows:,} rows)")

        rows.append({
            "file": src_name, "display": display, "desc": desc,
            "category": module, "exists": True, "size": size_after, "rows": n_rows,
        })
        total_size += size_after
        total_rows += n_rows
        n_files += 1

    # --- Build bulk ZIP ---
    bulk_name = None
    bulk_size = 0
    if not args.no_zip:
        zip_path = data_dir / "eclipse_data_all.zip"
        result = build_bulk_zip(data_dir, zip_path)
        if result:
            bulk_name = result.name
            bulk_size = result.stat().st_size
            print(f"   \U0001F4E6 {bulk_name} ({human_size(bulk_size)})")

    stats = {
        "n_files": n_files,
        "n_total": len(FILES),
        "total_rows": total_rows,
        "total_size": total_size,
    }

    # --- Build HTML ---
    out_path = out_dir / "downloads.html"
    build_html(rows, stats, out_path, bulk_name, bulk_size, nav)
    print()
    print(f"\u2705 Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    print(f"   {n_files}/{len(FILES)} data files \u00b7 {human_size(total_size)} total "
          f"\u00b7 {total_rows:,} rows")
    print("Done.")


if __name__ == "__main__":
    main()