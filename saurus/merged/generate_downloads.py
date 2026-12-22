#!/usr/bin/env python3
"""
generate_downloads.py — SAURUS downloads page.
Produces a file listing with per-file download buttons and a bulk ZIP.

Reads:   merged/*.tsv (or docs/data/*.tsv.gz)
Writes:  downloads.html
         data/saurus_data_all.zip  (bulk archive)

Author: Brown Beckley
"""

import argparse
import zipfile
from pathlib import Path
from datetime import datetime

ACCENT = "#0ea5e9"

# (filename, short desc, module tag, long description)
FILES = [
    # Combined master table — serves saurus://master
    ("mrsa_all.tsv",       "Master combined table",        "Master",     "All seven typing and metadata modules joined by accession into one wide-format table (134,273 rows × 20 columns) — the table served by saurus://master"),

    # Individual typing modules
    ("mlst_all.tsv",       "MLST typing",                "MLST",       "One row per sample: ST, status, identity, coverage, allele profile"),
    ("spa_all.tsv",        "spa typing",                 "spa",        "spa type, repeat pattern, count, confidence, status"),
    ("sccmec_cge_all.tsv", "SCCmec (CGE caller)",        "SCCmec",     "SCCmecFinder output — type, MRSA status, confidence, evidence"),
    ("sccmec_rpet_all.tsv","SCCmec (RPet caller)",       "SCCmec",     "sccmec output — type, subtype, mec class, ccr complexes, genes"),
    ("capsule_all.tsv",    "Capsule typing",             "Capsule",    "cap5/cap8 serotype, completeness, scores, gene list"),
    ("agr_all.tsv",        "agr typing",                 "agr",        "agr type, group, match score, canonical agrD"),

    # Metadata
    ("metadata.tsv",       "BioSample metadata",         "Metadata",   "Country, isolation source, host, collection year, strain, assembly level — one row per accession"),

    # Gene content
    ("amr_all.tsv",        "AMR genes (long)",           "AMR",        "One row per sample×gene: gene, num hits, identities"),
    ("amr_gene_freq.tsv",  "AMR gene frequencies",       "AMR",        "One row per gene: num genomes, prevalence %, occurrences"),
    ("vfdb_all.tsv",       "Virulence genes (long)",     "Virulence",  "One row per sample×gene: gene, num hits, identities"),
    ("vfdb_gene_freq.tsv", "Virulence frequencies",      "Virulence",  "One row per gene: num genomes, prevalence %, occurrences"),
    ("plasmid_all.tsv",    "Plasmid replicons (long)",   "Plasmid",    "One row per sample×replicon: gene, num hits, identities"),
    ("plasmid_gene_freq.tsv","Plasmid frequencies",      "Plasmid",    "One row per replicon: num genomes, prevalence %, occurrences"),

    # Lineage reference
    ("cc.txt",             "Lineage mapping",            "Lineages",   "GCA accession → clonal complex → MLST ST"),
    ("cc_analysis.json",   "Lineage coverage summary",   "Lineages",   "Aggregated stats: top CCs, top STs, coverage"),
]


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
.saurus-nav .links { display: flex; gap: 2px; flex-wrap: wrap; align-items: center; }
.saurus-nav .links a { color: #cbd5e1; text-decoration: none; padding: 6px 10px; border-radius: 6px; font-size: 0.85em; font-weight: 500; transition: all 0.15s; }
.saurus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.saurus-nav .links a.active { background: var(--gold); color: var(--navy); font-weight: 600; }

.page-header { background: linear-gradient(135deg, #0369a1 0%, var(--navy) 100%); color: white; padding: 40px 32px 32px; }
.page-header h1 { font-size: 2.2em; margin-bottom: 6px; font-weight: 700; }
.page-header .subtitle { color: #bae6fd; font-size: 1.05em; margin-bottom: 20px; }
.stat-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 14px; max-width: 1400px; }
.stat-card { background: rgba(255,255,255,0.06); border: 1px solid rgba(255,255,255,0.1); border-radius: 10px; padding: 14px 16px; }
.stat-card .value { font-size: 1.7em; font-weight: 800; color: var(--gold); line-height: 1.1; }
.stat-card .label { font-size: 0.78em; color: #cbd5e1; text-transform: uppercase; letter-spacing: 0.5px; margin-top: 4px; }

main { max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }

.bulk-bar {
    background: linear-gradient(135deg, #0a1628 0%, #1e293b 100%);
    color: white;
    border-radius: 14px;
    padding: 24px 28px;
    margin-bottom: 28px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 20px;
    flex-wrap: wrap;
    border: 1px solid rgba(212,175,55,0.2);
    box-shadow: 0 6px 24px rgba(10,22,40,0.15);
}
.bulk-bar .bulk-info h3 { color: var(--gold); font-size: 1.2em; margin-bottom: 4px; font-weight: 800; }
.bulk-bar .bulk-info p { color: #cbd5e1; font-size: 0.92em; margin: 0; }
.bulk-bar .bulk-actions { display: flex; gap: 10px; flex-wrap: wrap; }
.bulk-btn {
    display: inline-flex; align-items: center; gap: 8px;
    padding: 12px 22px; border-radius: 10px;
    font-size: 0.95em; font-weight: 700; text-decoration: none;
    border: none; cursor: pointer; font-family: inherit;
    transition: all 0.15s;
}
.bulk-btn.primary {
    background: var(--gold); color: var(--navy);
    box-shadow: 0 6px 18px rgba(212,175,55,0.35);
}
.bulk-btn.primary:hover {
    transform: translateY(-2px);
    box-shadow: 0 10px 28px rgba(212,175,55,0.5);
    background: #e0bc47;
}
.bulk-btn.secondary {
    background: rgba(255,255,255,0.08);
    color: white; border: 2px solid rgba(255,255,255,0.2);
}
.bulk-btn.secondary:hover {
    background: rgba(255,255,255,0.15);
    border-color: rgba(255,255,255,0.35);
}
.bulk-btn:disabled { opacity: 0.5; cursor: not-allowed; }

.section-title { font-size: 1.3em; color: var(--navy); margin: 22px 0 14px; font-weight: 800; padding-bottom: 8px; border-bottom: 3px solid var(--accent); display: inline-block; }

.dl-table { width: 100%; background: var(--card); border-radius: 12px; border: 1px solid var(--border); overflow: hidden; box-shadow: 0 2px 8px rgba(0,0,0,0.04); border-collapse: collapse; font-size: 0.9em; }
.dl-table thead th { background: #f1f5f9; padding: 12px 14px; text-align: left; font-weight: 700; color: #334155; font-size: 0.82em; text-transform: uppercase; letter-spacing: 0.4px; border-bottom: 2px solid var(--border); }
.dl-table tbody td { padding: 12px 14px; border-bottom: 1px solid #f1f5f9; vertical-align: middle; }
.dl-table tbody tr:hover td { background: #f8fafc; }
.dl-table tbody tr:last-child td { border-bottom: none; }
.dl-fname { font-family: 'SF Mono', Monaco, monospace; font-weight: 700; color: var(--navy); font-size: 0.88em; }
.dl-module { display: inline-block; padding: 2px 8px; border-radius: 8px; background: #ede9fe; color: #5b21b6; font-weight: 700; font-size: 0.75em; }
.dl-size, .dl-rows { font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; color: #475569; text-align: right; white-space: nowrap; }
.dl-desc { color: #475569; font-size: 0.88em; }
.dl-btn {
    display: inline-block; padding: 7px 16px; border-radius: 8px;
    background: var(--accent); color: white; text-decoration: none;
    font-size: 0.82em; font-weight: 700; transition: all 0.15s;
    white-space: nowrap;
    border: none; cursor: pointer; font-family: inherit;
}
.dl-btn:hover { transform: translateY(-1px); box-shadow: 0 4px 12px __ACCENT__55; }
.dl-btn.disabled { background: #94a3b8; pointer-events: none; opacity: 0.6; }

.note-block {
    background: linear-gradient(135deg, #fef3c7 0%, #fffbeb 100%);
    border-left: 6px solid var(--gold);
    border-radius: 12px; padding: 20px 24px; margin: 24px 0;
    color: #78350f; font-size: 0.92em; line-height: 1.65;
}
.note-block h3 { color: #92400e; margin-bottom: 10px; font-size: 1.05em; }
.note-block code { background: rgba(255,255,255,0.6); padding: 2px 7px; border-radius: 4px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.88em; }
.note-block ul { margin: 8px 0 4px 22px; }
.note-block li { margin-bottom: 5px; }
.note-block pre { background: #1e293b; color: #e2e8f0; padding: 12px 16px; border-radius: 8px; overflow-x: auto; margin: 10px 0; font-size: 0.85em; font-family: 'SF Mono', Monaco, monospace; }

.saurus-footer { background: var(--navy); color: #94a3b8; padding: 32px; text-align: center; font-size: 0.88em; margin-top: 60px; }
.saurus-footer a { color: var(--gold); text-decoration: none; }
.saurus-footer .footer-line { margin: 6px 0; }
.saurus-footer .full-name { color: #cbd5e1; font-size: 0.95em; letter-spacing: 0.2px; }

@media (max-width: 900px) {
    .saurus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .saurus-nav .brand-tagline { max-width: 100%; }
    .saurus-nav .brand-emoji { font-size: 3.6em; }
    .saurus-nav .brand-name { font-size: 2.2em; }
    .dl-table { display: block; overflow-x: auto; }
    .bulk-bar { flex-direction: column; align-items: stretch; }
    .bulk-actions { justify-content: stretch; }
    .bulk-btn { flex: 1; justify-content: center; }
}
@media (max-width: 700px) {
    .page-header { padding: 28px 20px 24px; }
    main { padding: 20px 16px 40px; }
    .saurus-nav { padding: 14px 16px; }
}
"""


NAV = [
    ("index.html", "Home"),
    ("pages/mlst.html", "MLST"),
    ("pages/spa.html", "spa"),
    ("pages/sccmec.html", "SCCmec"),
    ("pages/capsule.html", "Capsule"),
    ("pages/agr.html", "agr"),
    ("pages/mrsa.html", "MRSA"),
    ("pages/amr.html", "AMR"),
    ("pages/vfdb.html", "Virulence"),
    ("pages/plasmid.html", "Plasmid"),
    ("statistics.html", "Statistics"), ("lineages.html", "Lineages"),
    ("downloads.html", "Downloads"),
    ("about.html", "About"),
]


def human_size(n):
    if n < 1024:
        return f"{n} B"
    if n < 1024 * 1024:
        return f"{n/1024:.1f} KB"
    if n < 1024 * 1024 * 1024:
        return f"{n/1024/1024:.1f} MB"
    return f"{n/1024/1024/1024:.2f} GB"


def count_rows(path):
    try:
        with open(path, "rb") as f:
            return max(0, sum(1 for _ in f) - 1)
    except Exception:
        return 0


def build_row(r):
    """Build one <tr> row with a proper download button."""
    rows_cell = (
        f'<td class="dl-rows">{r["rows"]:,}</td>'
        if r["rows"] > 0
        else '<td class="dl-rows">—</td>'
    )
    size_cell = (
        f'<td class="dl-size">{human_size(r["size"])}</td>'
        if r["exists"]
        else '<td class="dl-size">—</td>'
    )
    if r["exists"]:
        btn_cell = (
            f'<td><a class="dl-btn" '
            f'href="data/{r["file"]}.gz" download>'
            f'⬇ Download</a></td>'
        )
    else:
        btn_cell = '<td><span class="dl-btn disabled">missing</span></td>'

    return (
        '<tr>'
        f'<td class="dl-fname">{r["file"]}</td>'
        f'<td><span class="dl-module">{r["module"]}</span></td>'
        f'<td class="dl-desc">{r["desc"]}</td>'
        f'{rows_cell}'
        f'{size_cell}'
        f'{btn_cell}'
        '</tr>'
    )


def build_html(rows, out_path, total_size, bulk_zip_path):
    nav_html = "".join(
        f'<a href="{href}"{" class=\'active\'" if label == "Downloads" else ""}>{label}</a>'
        for href, label in NAV
    )

    trs = "\n".join(build_row(r) for r in rows)

    n_files = len([r for r in rows if r["exists"]])
    n_total_rows = sum(r["rows"] for r in rows)
    bulk_available = bulk_zip_path and bulk_zip_path.exists()
    bulk_size = human_size(bulk_zip_path.stat().st_size) if bulk_available else "—"

    if bulk_available:
        bulk_button = (
            f'<a class="bulk-btn primary" href="data/{bulk_zip_path.name}" download>'
            f'📦 Download all ({bulk_size})</a>'
        )
    else:
        bulk_button = (
            f'<button class="bulk-btn primary" disabled>📦 Bulk ZIP unavailable</button>'
        )

    generated = datetime.now().strftime("%Y-%m-%d")

    return f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Downloads — SAURUS</title>
<style>{CSS.replace("__ACCENT__", ACCENT)}</style>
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
        <a href="trends.html">Trends</a>
        <a href="compare.html">Compare</a>
        <a href="geography.html">Geography</a>
        <a href="lineages.html">Lineages</a>
        <a href="downloads.html" class="active">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <h1>📥 Downloads</h1>
    <div class="subtitle">Bulk data — every typing module and gene database, as plain TSV</div>
    <div class="stat-row">
        <div class="stat-card"><div class="value">{n_files}</div><div class="label">Files available</div></div>
        <div class="stat-card"><div class="value">{human_size(total_size)}</div><div class="label">Uncompressed size</div></div>
        <div class="stat-card"><div class="value">{n_total_rows:,}</div><div class="label">Total rows</div></div>
        <div class="stat-card"><div class="value">TSV(.gz)</div><div class="label">Format</div></div>
    </div>
</header>

<main>

    <!-- ============ BULK DOWNLOAD ============ -->
    <div class="bulk-bar">
        <div class="bulk-info">
            <h3>📦 Download the entire dataset</h3>
            <p>All {n_files} files, gzipped and packaged as a single archive ({bulk_size}).</p>
        </div>
        <div class="bulk-actions">
            {bulk_button}
            <a class="bulk-btn secondary" href="#files">⬇ Pick individual files</a>
        </div>
    </div>

    <h2 class="section-title" id="files">Individual files</h2>
    <table class="dl-table">
        <thead>
            <tr>
                <th>File</th>
                <th>Module</th>
                <th>Description</th>
                <th style="text-align:right;">Rows</th>
                <th style="text-align:right;">Size</th>
                <th>Download</th>
            </tr>
        </thead>
        <tbody>
{trs}
        </tbody>
    </table>

    <div class="note-block">
        <h3>📖 How to use these files</h3>
        <p>All files are gzipped TSV. Decompress locally then open in pandas, R, or any tool:</p>
        <pre>gunzip mlst_all.tsv.gz
head -5 mlst_all.tsv</pre>
        <p>Or read directly from Python without extracting:</p>
        <ul>
            <li><code>pd.read_csv('mlst_all.tsv.gz', sep='\\t')</code> — pandas (auto-decompresses)</li>
            <li><code>read.delim('mlst_all.tsv.gz', sep='\\t')</code> — R</li>
        </ul>
    <h3>📎 Master table vs. module files</h3>
    <p>
        <code>mrsa_all.tsv</code> is a wide-format join of all seven typing
        and metadata modules, one row per genome. Start from it when you
        need any combination of fields in a single DataFrame.
        Start from the individual module files when you only need one typing
        scheme and want a smaller download.
    </p>
    <p>
        The master table is also available through the
        <a href="https://pypi.org/project/saurus-fsspec/">saurus-fsspec</a>
        Python package as <code>pd.read_csv("saurus://master")</code>,
        with no local download required.
    </p>

        <h3>🧬 Long-format gene files</h3>
        <p><code>amr_all.tsv</code>, <code>vfdb_all.tsv</code>, <code>plasmid_all.tsv</code> are long format — one row per present (sample, gene). To pivot to wide:</p>
        <pre>df.pivot_table(index='accession', columns='gene',
               values='num_hits', fill_value=0)</pre>

        <h3>📎 Related resources</h3>
        <ul>
            <li>Source genomes: <a href="https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon=1280" target="_blank">NCBI Assembly database</a></li>
            <li>Download accessions via <code>datasets download genome accession --inputfile list.txt</code></li>
            <li>Typing pipeline: <a href="https://github.com/bbeckley-hub/staphscope-typing-tool" target="_blank">StaphScope on GitHub</a></li>
        </ul>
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

</body>
</html>'''


def make_bulk_zip(in_dir, out_path):
    """Zip all gzipped files in in_dir into one archive."""
    gz_files = sorted(in_dir.glob("*.gz"))
    if not gz_files:
        return None
    print(f"📦 Building bulk archive ({len(gz_files)} files)...")
    with zipfile.ZipFile(out_path, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for f in gz_files:
            zf.write(f, arcname=f.name)
    print(f"   ✓ {out_path.name} ({human_size(out_path.stat().st_size)})")
    return out_path


def main():
    ap = argparse.ArgumentParser(description="Generate SAURUS downloads page")
    ap.add_argument("--dir", default=".", help="Folder with TSV files (for row counts)")
    ap.add_argument("--data-dir", default=None,
                    help="Folder with .gz files (default: --dir)")
    ap.add_argument("-o", "--output", default="downloads.html")
    ap.add_argument("--bulk-zip", default=None,
                    help="Path to bulk zip (default: <data-dir>/saurus_data_all.zip)")
    args = ap.parse_args()

    src_dir = Path(args.dir).resolve()
    data_dir = Path(args.data_dir).resolve() if args.data_dir else src_dir
    out_path = Path(args.output).resolve()
    bulk_path = Path(args.bulk_zip) if args.bulk_zip else (data_dir / "saurus_data_all.zip")

    print("=" * 60)
    print("SAURUS DOWNLOADS PAGE GENERATOR")
    print("=" * 60)
    print(f"   Source TSVs:  {src_dir}")
    print(f"   Data (.gz):   {data_dir}")
    print()

    rows = []
    total_size = 0
    for fname, short, module, longdesc in FILES:
        # Row count from the uncompressed TSV
        src_path = src_dir / fname
        row_count = count_rows(src_path) if src_path.exists() else 0

        # Compressed file present?
        gz_path = data_dir / (fname + ".gz")
        exists = gz_path.exists()
        size = gz_path.stat().st_size if exists else 0
        total_size += size

        mark = "✓" if exists else "✗"
        print(f"   {mark} {fname:<30} {row_count:>10,} rows  "
              f"{human_size(size) if exists else '—'}")

        rows.append({
            "file": fname,
            "desc": longdesc,
            "module": module,
            "rows": row_count,
            "size": size,
            "exists": exists,
        })

    # Build the bulk ZIP
    bulk_path_actual = None
    if data_dir.exists():
        bulk_path_actual = make_bulk_zip(data_dir, bulk_path)

    html = build_html(rows, out_path, total_size, bulk_path_actual)
    out_path.write_text(html, encoding="utf-8")
    print(f"\n✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()