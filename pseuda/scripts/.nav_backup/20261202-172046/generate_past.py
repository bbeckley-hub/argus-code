#!/usr/bin/env python3
"""
generate_past.py — Build the interactive PAST serotyping page for PSEUDA.
"""

import csv
import json
import sys
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter

MODULE_KEY      = "past"
MODULE_TITLE    = "PAST Serotyping"
MODULE_SUBTITLE = "O-Antigen (LPS) Serotype Distribution"
MODULE_ACCENT   = "#06b6d4"

ROOT           = Path(__file__).resolve().parent.parent
METADATA_FILE  = ROOT / "merged" / "metadata.tsv"
PAST_FILE      = ROOT / "merged" / "past_all.tsv"
DEFAULT_OUTPUT = ROOT / "docs" / "pages" / "past.html"
NA = "—"

# O-serotypes dominant in MDR/hospital infections — highlighted in the table
CLINICAL_SEROTYPES = {"O6", "O11"}

DEFAULT_COLUMNS = [
    ("accession",   "Accession",   "string"),
    ("O_Serotype",  "O-Serotype",  "string"),
    ("Past_Status", "Status",      "string"),
    ("Coverage",    "Coverage (%)", "string"),
    ("Hits",        "Hits",        "string"),
    ("strain",      "Strain",      "string"),
    ("year",        "Collection Year", "string"),
    ("country",     "Country",     "string"),
    ("source",      "Source",      "string"),
    ("host",        "Host",        "string"),
    ("assembly_level", "Assembly", "string"),
]

HIDDEN_COLUMNS = [
    ("gcf_status",           "RefSeq",             "string"),
    ("checkm_completeness",  "CheckM comp. (%)",   "number"),
    ("checkm_contamination", "CheckM contam. (%)", "number"),
    ("checkm_marker_set",    "CheckM lineage",     "string"),
    ("busco_complete",       "BUSCO complete",     "string"),
    ("busco_duplicated",     "BUSCO dup.",         "string"),
    ("busco_fragmented",     "BUSCO frag.",        "string"),
    ("busco_lineage",        "BUSCO lineage",      "string"),
    ("gc_percent",           "GC %",               "number"),
    ("total_length",         "Total (bp)",         "number"),
    ("n_contigs",            "Contigs",            "number"),
    ("n_scaffolds",          "Scaffolds",          "number"),
    ("n50_contig",           "N50 contig",         "number"),
    ("n50_scaffold",         "N50 scaffold",       "number"),
    ("seq_tech",             "Seq. tech",          "string"),
    ("submitter",            "Submitter",          "string"),
    ("seq_rel_date",         "Release date",       "string"),
    ("wgs_project",          "WGS project",        "string"),
    ("biosample",            "BioSample",          "string"),
    ("bioproject",           "BioProject",         "string"),
    ("gca_accession",        "GCA accession",      "string"),
    ("gcf_accession",        "GCF accession",      "string"),
]

ALL_COLUMNS = DEFAULT_COLUMNS + HIDDEN_COLUMNS

FILTER_COLUMNS = [
    ("O_Serotype",      "O-Serotype"),
    ("Past_Status",     "Assignment Status"),
    ("year",            "Collection Year"),
    ("country",         "Country"),
    ("source",          "Source"),
    ("assembly_level",  "Assembly"),
]

# O_Serotype has ~15 values → select, not datalist
DATALIST_FIELDS = {"country", "source"}

METADATA_FIELDS = [
    "country", "source", "host", "year", "region", "strain", "assembly_level",
    "gcf_accession", "gca_accession",
    "checkm_completeness", "checkm_contamination", "checkm_marker_set",
    "busco_complete", "busco_duplicated", "busco_fragmented", "busco_lineage",
    "gc_percent", "total_length", "n_contigs", "n_scaffolds",
    "n50_contig", "n50_scaffold",
    "seq_tech", "submitter", "seq_rel_date", "wgs_project",
    "biosample", "bioproject",
]


def sort_filter_values(counter, key):
    vals = [v for v in counter if v and v != NA]
    if key == "O_Serotype":
        def k(v):
            try: return (0, int(str(v).replace("O", "")))
            except ValueError: return (1, str(v))
        return sorted(vals, key=k)
    if key == "year":
        def k(v):
            try: return (0, -int(v))
            except ValueError: return (1, str(v))
        return sorted(vals, key=k)
    if key == "Past_Status":
        order = {"Assigned": 0, "Not Assigned": 1}
        return sorted(vals, key=lambda v: (order.get(v, 2), v))
    if key == "assembly_level":
        order = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
        return sorted(vals, key=lambda v: (order.get(v, 4), v))
    return sorted(vals, key=lambda v: (-counter[v], v))


def load_metadata(path):
    if not path.exists():
        print(f"⚠️  metadata.tsv not found at {path}")
        return {}
    meta = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            if not acc: continue
            meta[acc] = {c: (row.get(c) or "").strip() for c in METADATA_FIELDS}
    return meta


def load_tsv(path, meta):
    rows = []
    if not path.exists():
        print(f"❌ PAST file not found: {path}")
        return rows
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            for ext in (".fna", ".fasta", ".fa"):
                if acc.endswith(ext): acc = acc[: -len(ext)]
            row["accession"] = acc
            ot = (row.get("O_Serotype") or "").strip()
            if ot in ("Not Assigned", "", "-"):
                row["O_Serotype"] = "Not Assigned"
            info = meta.get(acc, {})
            for col in METADATA_FIELDS:
                v = info.get(col) or ""
                row[col] = v if v else NA
            gcf = info.get("gcf_accession") or ""
            row["gcf_status"] = "Yes" if gcf and gcf != NA else "—"
            rows.append(row)
    return rows


def compute_stats(rows):
    total = len(rows)
    assigned = sum(1 for r in rows if r.get("Past_Status") == "Assigned")
    o_counter = Counter(
        r["O_Serotype"] for r in rows if r["O_Serotype"] != "Not Assigned"
    )
    unique_otypes = len(o_counter)
    top_o = o_counter.most_common(1)[0] if o_counter else ("—", 0)

    def _f(v):
        try: return float(v)
        except (ValueError, TypeError): return None

    qc_pass = qc_unassessed = 0
    for r in rows:
        c = _f(r.get("checkm_completeness"))
        x = _f(r.get("checkm_contamination"))
        if c is None: qc_unassessed += 1
        elif c >= 95 and (x is not None and x <= 5): qc_pass += 1

    gcf_yes = sum(1 for r in rows if r["gcf_status"] == "Yes")

    filter_values = {}
    for key, _ in FILTER_COLUMNS:
        vals = Counter(r.get(key, "") for r in rows)
        filter_values[key] = sort_filter_values(vals, key)

    return {
        "total": total, "assigned": assigned, "untyped": total - assigned,
        "assign_rate": round(assigned / total * 100, 1) if total else 0,
        "unique_otypes": unique_otypes,
        "top_o": top_o[0], "top_o_count": top_o[1],
        "o6_count": o_counter.get("O6", 0),
        "o11_count": o_counter.get("O11", 0),
        "qc_pass": qc_pass, "qc_unassessed": qc_unassessed, "gcf_yes": gcf_yes,
        "filter_values": filter_values,
        "generated": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }


CSS = """
:root{--gold:#d4af37;--navy:#0a1628;--accent:#06b6d4;--bg:#f8fafc;--card:#fff;--text:#1e293b;--muted:#64748b;--border:#e2e8f0;}
*{margin:0;padding:0;box-sizing:border-box;}
body{font-family:'Inter',-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;background:var(--bg);color:var(--text);line-height:1.5;}
.argus-nav{background:var(--navy);color:#fff;padding:20px 32px;display:flex;align-items:center;justify-content:space-between;gap:24px;box-shadow:0 2px 12px rgba(0,0,0,.15);position:sticky;top:0;z-index:100;border-bottom:2px solid #06b6d444;}
.argus-nav .brand{display:flex;align-items:center;gap:20px;text-decoration:none;flex-shrink:0;}
.argus-nav .brand-emoji{font-size:5.6em;line-height:1;filter:drop-shadow(0 0 14px #06b6d4aa);flex-shrink:0;}
.argus-nav .brand-text{display:flex;flex-direction:column;gap:3px;}
.argus-nav .brand-name{font-weight:900;font-size:3.45em;letter-spacing:2px;color:var(--gold);line-height:1;}
.argus-nav .brand-tagline{font-size:1em;font-weight:400;color:#94a3b8;line-height:1.15;max-width:520px;}
.argus-nav .links{display:flex;gap:3px;align-items:center;flex-wrap:wrap;}
.argus-nav .links a{color:#cbd5e1;text-decoration:none;padding:7px 12px;border-radius:6px;font-size:.84em;font-weight:500;transition:all .15s;white-space:nowrap;}
.argus-nav .links a:hover{background:rgba(255,255,255,.08);color:#fff;}
.argus-nav .links a.active{background:#dc2626;color:#0a1628;font-weight:700;box-shadow:0 3px 10px rgba(220,38,38,0.5);}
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

.page-header{background:radial-gradient(circle at 20% 25%,rgba(6,182,212,.15) 0%,transparent 55%),radial-gradient(circle at 80% 75%,rgba(8,145,178,.1) 0%,transparent 50%),linear-gradient(135deg,var(--navy) 0%,#0c4a6e 55%,#155e75 100%);color:#fff;padding:40px 32px 32px;}
.page-header h1{font-size:2.2em;margin-bottom:6px;font-weight:900;}
.page-header .subtitle{color:#a5f3fc;font-size:1.05em;margin-bottom:24px;}
.stat-row{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:14px;max-width:1400px;}
.stat-card{background:rgba(255,255,255,.06);border:1px solid rgba(255,255,255,.12);border-radius:10px;padding:16px 18px;backdrop-filter:blur(8px);}
.stat-card.highlight{background:rgba(6,182,212,.2);border-color:rgba(6,182,212,.55);}
.stat-card .value{font-size:1.9em;font-weight:900;color:#67e8f9;line-height:1.1;}
.stat-card.highlight .value{color:#f0fdff;}
.stat-card .label{font-size:.82em;color:#cbd5e1;text-transform:uppercase;letter-spacing:.5px;margin-top:4px;font-weight:600;}
main{max-width:1400px;margin:0 auto;padding:28px 32px 60px;}
.controls{background:var(--card);border-radius:12px;padding:16px 20px;box-shadow:0 2px 8px rgba(0,0,0,.04);border:1px solid var(--border);margin-bottom:20px;display:flex;flex-wrap:wrap;gap:12px;align-items:center;}
.search-wrapper{position:relative;flex:1;min-width:260px;}
.search-wrapper input{width:100%;padding:10px 14px 10px 40px;border:2px solid var(--border);border-radius:8px;font-size:.95em;font-family:inherit;outline:none;transition:border .15s;}
.search-wrapper input:focus{border-color:var(--accent);box-shadow:0 0 0 3px #06b6d422;}
.search-wrapper::before{content:'🔍';position:absolute;left:14px;top:50%;transform:translateY(-50%);font-size:14px;opacity:.6;}
.search-hint{font-size:.72em;color:var(--muted);margin-top:4px;padding-left:4px;}
.search-hint code{background:#f1f5f9;padding:1px 5px;border-radius:3px;font-size:.95em;}
.filter-label{display:flex;flex-direction:column;gap:4px;font-size:.78em;color:var(--muted);font-weight:600;text-transform:uppercase;letter-spacing:.3px;}
.filter-select{padding:9px 12px;border:2px solid var(--border);border-radius:8px;background:#fff;font-size:.9em;font-family:inherit;color:var(--text);min-width:140px;cursor:pointer;outline:none;transition:border .15s;}
.filter-select:focus{border-color:var(--accent);}
.filter-datalist::placeholder{color:#94a3b8;font-style:italic;}
.export-bar{display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin-left:auto;}
.scope-select{padding:8px 12px;border:2px solid var(--border);border-radius:8px;background:#fff;font-size:.88em;font-family:inherit;cursor:pointer;font-weight:600;color:var(--muted);}
.export-btn{padding:9px 16px;border:none;border-radius:8px;font-size:.88em;font-weight:600;cursor:pointer;transition:all .15s;color:#fff;background:var(--accent);font-family:inherit;}
.export-btn:hover{transform:translateY(-1px);box-shadow:0 4px 12px #06b6d455;}
.export-btn.secondary{background:#64748b;}
.col-toggle-wrap{position:relative;}
.col-toggle-btn{padding:9px 14px;border:2px solid var(--border);border-radius:8px;background:#fff;font-family:inherit;font-size:.88em;font-weight:700;color:var(--muted);cursor:pointer;transition:all .15s;display:flex;align-items:center;gap:6px;}
.col-toggle-btn:hover{border-color:var(--accent);color:var(--accent);}
.col-panel{position:absolute;right:0;top:calc(100% + 6px);background:#fff;border:1px solid var(--border);border-radius:10px;box-shadow:0 10px 30px rgba(0,0,0,.12);padding:10px 14px;min-width:240px;max-height:400px;overflow-y:auto;z-index:50;display:none;}
.col-panel.open{display:block;}
.col-panel label{display:flex;align-items:center;gap:8px;padding:6px 4px;font-size:.88em;color:var(--text);cursor:pointer;border-radius:4px;}
.col-panel label:hover{background:#f8fafc;}
.col-panel input[type=checkbox]{cursor:pointer;accent-color:var(--accent);}
.sel-counter{padding:6px 12px;background:#cffafe;color:#155e75;border-radius:20px;font-size:.82em;font-weight:700;white-space:nowrap;}
.table-wrap{background:var(--card);border-radius:12px;border:1px solid var(--border);overflow:hidden;box-shadow:0 2px 8px rgba(0,0,0,.04);}
.table-scroll{max-height:70vh;overflow:auto;}
table{width:100%;border-collapse:collapse;font-size:.9em;}
thead th{background:#f1f5f9;padding:12px 14px;text-align:left;font-weight:700;color:#334155;font-size:.85em;text-transform:uppercase;letter-spacing:.3px;position:sticky;top:0;z-index:5;cursor:pointer;user-select:none;border-bottom:2px solid var(--border);white-space:nowrap;}
thead th:hover{background:#e2e8f0;}
thead th.sortable::after{content:' ⇅';opacity:.35;font-size:.85em;}
thead th.sorted-asc::after{content:' ▲';opacity:1;color:var(--accent);}
thead th.sorted-desc::after{content:' ▼';opacity:1;color:var(--accent);}
thead th.checkbox-col,tbody td.checkbox-col{width:40px;text-align:center;padding:8px;}
tbody td{padding:11px 14px;border-bottom:1px solid #f1f5f9;vertical-align:top;}
tbody tr:hover td{background:#fafbfc;}
tbody tr.selected td{background:#cffafe !important;}
.o-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#cffafe;color:#155e75;font-weight:700;font-size:.85em;font-family:'SF Mono',Monaco,monospace;}
.o-clinical{display:inline-block;padding:3px 10px;border-radius:12px;background:linear-gradient(135deg,#06b6d4 0%,#0891b2 100%);color:#fff;font-weight:800;font-size:.85em;font-family:'SF Mono',Monaco,monospace;box-shadow:0 2px 6px rgba(6,182,212,.4);}
.cov-100{color:#059669;font-weight:700;}
.cov-high{color:#0891b2;font-weight:700;}
.cov-low{color:#dc2626;font-weight:700;}
.hits-multi{color:#059669;font-weight:800;}
.status-assigned{color:#15803d;font-weight:600;}
.status-missing{color:#b91c1c;font-weight:600;}
.cc-na{color:#94a3b8;font-style:italic;font-size:.9em;}
.mono-cell{font-family:'SF Mono',Monaco,monospace;font-size:.82em;color:#475569;}
.country-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#dbeafe;color:#1e40af;font-weight:700;font-size:.85em;}
.source-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#cffafe;color:#155e75;font-weight:700;font-size:.85em;}
.year-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#d1fae5;color:#065f46;font-weight:700;font-size:.85em;font-family:'SF Mono',Monaco,monospace;}
.gcf-yes{display:inline-block;padding:3px 10px;border-radius:12px;background:#d1fae5;color:#065f46;font-weight:800;font-size:.82em;}
.qc-pass{color:#059669;font-weight:700;}
.qc-mid{color:#d97706;font-weight:700;}
.qc-fail{color:#dc2626;font-weight:700;}
.pagination{display:flex;gap:12px;align-items:center;justify-content:center;padding:14px 18px;background:#f8fafc;border-top:1px solid var(--border);font-size:.88em;flex-wrap:wrap;}
.pagination button{padding:7px 14px;border:1px solid var(--border);background:#fff;border-radius:6px;cursor:pointer;font-weight:600;color:var(--text);font-family:inherit;}
.pagination button:hover:not(:disabled){background:var(--accent);color:#fff;border-color:var(--accent);}
.pagination button:disabled{opacity:.4;cursor:not-allowed;}
.pagination .page-info{color:var(--muted);font-weight:600;}
.page-size-label{display:flex;align-items:center;gap:6px;font-size:.85em;color:var(--muted);font-weight:600;margin-left:auto;white-space:nowrap;}
.page-size-label select{padding:5px 8px;border:1px solid var(--border);border-radius:6px;background:#fff;font-family:inherit;font-size:1em;cursor:pointer;font-weight:700;color:var(--text);}
.empty-state{text-align:center;padding:60px 20px;color:var(--muted);}
.empty-state .icon{font-size:3em;opacity:.4;margin-bottom:12px;}
.note-block{background:linear-gradient(135deg,#ecfeff 0%,#f0fdff 100%);border-left:6px solid var(--accent);border-radius:12px;padding:20px 24px;margin:28px 0;color:#155e75;font-size:.92em;line-height:1.65;}
.note-block h3{color:#0891b2;margin-bottom:10px;font-size:1.05em;}
.note-block code{background:rgba(255,255,255,.7);padding:2px 7px;border-radius:4px;font-family:'SF Mono',Monaco,monospace;font-size:.88em;}
.argus-footer{background:var(--navy);color:#94a3b8;padding:32px;text-align:center;font-size:.88em;margin-top:60px;border-top:2px solid #06b6d433;}
.argus-footer a{color:var(--gold);text-decoration:none;}
.argus-footer a:hover{text-decoration:underline;}
.argus-footer .footer-line{margin:6px 0;}
.argus-footer .full-name{color:#cbd5e1;font-size:.95em;letter-spacing:.2px;}
.argus-footer .full-name strong{color:var(--gold);}
@media (max-width:900px){.argus-nav{flex-direction:column;align-items:flex-start;gap:12px;}.argus-nav .brand-tagline{max-width:100%;}.argus-nav .brand-emoji{font-size:3.6em;}.argus-nav .brand-name{font-size:2.2em;}}
@media (max-width:700px){.controls{flex-direction:column;align-items:stretch;}.export-bar{margin-left:0;}.page-header{padding:28px 20px 24px;}main{padding:20px 16px 40px;}.argus-nav{padding:14px 16px;}.page-size-label{margin-left:0;}}
"""


JS = r"""
const DATA = __DATA__;
const STATS = __STATS__;
const COLUMNS = __COLUMNS__;
const ACCENT = "__ACCENT__";
const CLINICAL_OS = new Set(["O6", "O11"]);

let filtered = DATA.slice();
let currentPage = 1;
let pageSize = 100;
let sortKey = null;
let sortAsc = true;
const selected = new Set();

const tbody = document.getElementById('table-body');
const thead = document.getElementById('table-head');
const searchInput = document.getElementById('search');
const paginationEl = document.getElementById('pagination');
const selCounter = document.getElementById('sel-counter');
const colPanel = document.getElementById('col-panel');
const colToggleBtn = document.getElementById('col-toggle-btn');
const statRow = document.getElementById('stat-row');

function renderStats() {
    const cards = [
        { value: STATS.total.toLocaleString(), label: 'Total Typed' },
        { value: STATS.assigned.toLocaleString(), label: 'Assigned', hl: true },
        { value: STATS.assign_rate + '%', label: 'Assignment Rate' },
        { value: STATS.unique_otypes.toLocaleString(), label: 'Unique O-Types' },
        { value: STATS.top_o, label: 'Top O-Type (' + STATS.top_o_count.toLocaleString() + ')' },
        { value: STATS.untyped.toLocaleString(), label: 'Untyped' },
    ];
    statRow.innerHTML = cards.map(c =>
        '<div class="stat-card ' + (c.hl ? 'highlight' : '') + '">' +
        '<div class="value">' + c.value + '</div>' +
        '<div class="label">' + c.label + '</div></div>'
    ).join('');
    document.getElementById('generated-at').textContent = STATS.generated;
}

function renderHead() {
    let html = '<tr>';
    html += '<th class="checkbox-col"><input type="checkbox" id="select-all"></th>';
    for (const [key, label, type] of getVisibleColumns()) {
        html += '<th class="sortable" data-key="' + key + '" data-type="' + type + '">' + label + '</th>';
    }
    html += '</tr>';
    thead.innerHTML = html;

    thead.querySelectorAll('th.sortable').forEach(th => {
        th.addEventListener('click', () => {
            const key = th.dataset.key;
            if (sortKey === key) sortAsc = !sortAsc;
            else { sortKey = key; sortAsc = true; }
            applySort();
            renderBody();
        });
    });

    document.getElementById('select-all').addEventListener('change', e => {
        if (e.target.checked) filtered.forEach(r => selected.add(r.accession));
        else filtered.forEach(r => selected.delete(r.accession));
        renderBody();
        updateSelectAll();
    });
}

function rowMatches(row, term) {
    if (!term) return true;
    const tokens = term.toLowerCase().trim().split(/\s+/).filter(Boolean);
    for (const tok of tokens) {
        // Exact O-type match (e.g. "o6" or "6")
        const oNum = tok.replace(/^o/, '');
        if (/^o?\d+$/.test(tok)) {
            const rowO = String(row.O_Serotype ?? '').toLowerCase().replace(/^o/, '');
            if (rowO !== oNum) return false;
            continue;
        }
        let found = false;
        for (const [k] of COLUMNS) {
            if (String(row[k] ?? '').toLowerCase().includes(tok)) {
                found = true; break;
            }
        }
        if (!found) return false;
    }
    return true;
}

function applySort() {
    if (!sortKey) return;
    filtered.sort((a, b) => {
        let av = a[sortKey] ?? '';
        let bv = b[sortKey] ?? '';
        const an = parseFloat(String(av).replace(/^O/, ''));
        const bn = parseFloat(String(bv).replace(/^O/, ''));
        if (!isNaN(an) && !isNaN(bn)) return sortAsc ? an - bn : bn - an;
        return sortAsc
            ? String(av).localeCompare(String(bv))
            : String(bv).localeCompare(String(av));
    });
}

function applyFilters() {
    const term = searchInput.value.trim();
    const activeFilters = {};
    document.querySelectorAll('.filter-select').forEach(sel => {
        const key = sel.dataset.filterKey;
        const raw = (sel.value || '').trim();
        if (!raw) return;
        if (sel.classList.contains('filter-datalist')) {
            const dl = document.getElementById('dl-' + key);
            const valid = dl ? Array.from(dl.options).some(o => o.value === raw) : true;
            if (!valid) return;
        }
        activeFilters[key] = raw;
    });

    filtered = DATA.filter(row => {
        if (!rowMatches(row, term)) return false;
        for (const [key, val] of Object.entries(activeFilters)) {
            if (String(row[key] ?? '') !== val) return false;
        }
        return true;
    });

    applySort();
    currentPage = 1;
    renderBody();
    renderPagination();
}

function getVisibleRows() {
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}

function renderBody() {
    const rows = getVisibleRows();
    if (rows.length === 0) {
        tbody.innerHTML = '<tr><td colspan="' + (COLUMNS.length + 1) + '">' +
            '<div class="empty-state"><div class="icon">🔍</div>' +
            '<div>No matching rows</div></div></td></tr>';
        updateSelCounter(); updateSelectAll(); return;
    }
    tbody.innerHTML = rows.map(row => {
        const isSel = selected.has(row.accession);
        let cells = '<td class="checkbox-col">' +
            '<input type="checkbox" class="row-check" data-acc="' + esc(row.accession) + '"' +
            (isSel ? ' checked' : '') + '></td>';
        for (const [key] of getVisibleColumns()) cells += '<td>' + formatCell(key, row[key]) + '</td>';
        return '<tr class="' + (isSel ? 'selected' : '') + '" data-acc="' + esc(row.accession) + '">' + cells + '</tr>';
    }).join('');

    tbody.querySelectorAll('.row-check').forEach(cb => {
        cb.addEventListener('change', e => {
            const acc = e.target.dataset.acc;
            if (e.target.checked) selected.add(acc);
            else selected.delete(acc);
            e.target.closest('tr').classList.toggle('selected', e.target.checked);
            updateSelCounter(); updateSelectAll();
        });
    });
    updateSelCounter();
    updateSelectAll();
}

function updateSelectAll() {
    const cb = document.getElementById('select-all');
    if (!cb) return;
    const allSel = filtered.length > 0 && filtered.every(r => selected.has(r.accession));
    const anySel = filtered.some(r => selected.has(r.accession));
    cb.checked = allSel;
    cb.indeterminate = anySel && !allSel;
}

function formatCell(key, val) {
    const v = val == null ? '' : String(val);

    if (key === 'O_Serotype') {
        if (v === 'Not Assigned' || !v) return '<span class="cc-na">Not Assigned</span>';
        if (CLINICAL_OS.has(v)) return '<span class="o-clinical">' + esc(v) + '</span>';
        return '<span class="o-pill">' + esc(v) + '</span>';
    }

    if (key === 'Past_Status') {
        const cls = v === 'Assigned' ? 'status-assigned' : 'status-missing';
        return '<span class="' + cls + '">' + esc(v) + '</span>';
    }

    if (key === 'Coverage') {
        const f = parseFloat(v);
        if (isNaN(f)) return '<span class="cc-na">—</span>';
        let cls = 'cov-low';
        if (f >= 100) cls = 'cov-100';
        else if (f >= 95) cls = 'cov-high';
        return '<span class="' + cls + '">' + f.toFixed(2) + '%</span>';
    }

    if (key === 'Hits') {
        const n = parseInt(v, 10);
        if (isNaN(n)) return '<span class="cc-na">—</span>';
        if (n > 1) return '<span class="hits-multi">' + n + '</span>';
        return '<span class="mono-cell">' + n + '</span>';
    }

    if (key === 'country') return '<span class="country-pill">' + esc(v) + '</span>';
    if (key === 'source') return '<span class="source-pill">' + esc(v) + '</span>';
    if (key === 'year') return '<span class="year-pill">' + esc(v) + '</span>';
    if (key === 'gcf_status') {
        return v === 'Yes' ? '<span class="gcf-yes">✓ Yes</span>' : '<span class="cc-na">—</span>';
    }
    if (key === 'checkm_completeness') {
        const f = parseFloat(v);
        if (isNaN(f)) return '<span class="cc-na">—</span>';
        let cls = 'qc-fail';
        if (f >= 95) cls = 'qc-pass';
        else if (f >= 80) cls = 'qc-mid';
        return '<span class="' + cls + '">' + f.toFixed(1) + '</span>';
    }
    if (key === 'checkm_contamination') {
        const f = parseFloat(v);
        if (isNaN(f)) return '<span class="cc-na">—</span>';
        let cls = 'qc-pass';
        if (f > 10) cls = 'qc-fail';
        else if (f > 5) cls = 'qc-mid';
        return '<span class="' + cls + '">' + f.toFixed(1) + '</span>';
    }
    if (key === 'gc_percent' || key === 'total_length' ||
        key === 'n_contigs' || key === 'n_scaffolds' ||
        key === 'n50_contig' || key === 'n50_scaffold' ||
        key === 'checkm_marker_set' || key === 'busco_complete' ||
        key === 'busco_duplicated' || key === 'busco_fragmented' ||
        key === 'busco_lineage' ||
        key === 'biosample' || key === 'bioproject' ||
        key === 'gca_accession' || key === 'gcf_accession' ||
        key === 'wgs_project') {
        if (!v || v === '—') return '<span class="cc-na">—</span>';
        return '<span class="mono-cell">' + esc(v) + '</span>';
    }
    if (!v || v === '—') return '<span class="cc-na">—</span>';
    return esc(v);
}

function renderPagination() {
    const totalPages = Math.max(1, Math.ceil(filtered.length / pageSize));
    paginationEl.innerHTML =
        '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>← Prev</button>' +
        '<span class="page-info">Page ' + currentPage + ' / ' + totalPages +
        ' · ' + filtered.length.toLocaleString() + ' rows</span>' +
        '<button id="next-page"' + (currentPage === totalPages ? ' disabled' : '') + '>Next →</button>' +
        '<label class="page-size-label">Show <select id="page-size">' +
        '<option value="20"' + (pageSize === 20 ? ' selected' : '') + '>20</option>' +
        '<option value="50"' + (pageSize === 50 ? ' selected' : '') + '>50</option>' +
        '<option value="100"' + (pageSize === 100 ? ' selected' : '') + '>100</option>' +
        '<option value="500"' + (pageSize === 500 ? ' selected' : '') + '>500</option>' +
        '</select> per page</label>';
    document.getElementById('prev-page').addEventListener('click', () => {
        if (currentPage > 1) { currentPage--; renderBody(); renderPagination(); }
    });
    document.getElementById('next-page').addEventListener('click', () => {
        if (currentPage < totalPages) { currentPage++; renderBody(); renderPagination(); }
    });
    document.getElementById('page-size').addEventListener('change', (e) => {
        pageSize = parseInt(e.target.value);
        currentPage = 1;
        renderBody(); renderPagination();
    });
}

function updateSelCounter() {
    selCounter.textContent = selected.size.toLocaleString() + ' selected';
}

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

document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        const fmt = btn.dataset.fmt;
        const rows = getExportRows();
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'pseuda_past_' + stamp;
        const keys = getVisibleColumns().map(([k]) => k);
        const headers = getVisibleColumns().map(([, l]) => l);

        if (fmt === 'tsv') {
            const lines = [headers.join('\t')];
            for (const r of rows) lines.push(keys.map(k => String(r[k] ?? '').replace(/\t/g, ' ')).join('\t'));
            download(base + '.tsv', lines.join('\n'), 'text/tab-separated-values');
        } else if (fmt === 'csv') {
            const h = headers.map(x => '"' + x + '"');
            const lines = [h.join(',')];
            for (const r of rows) lines.push(keys.map(k => '"' + String(r[k] ?? '').replace(/"/g, '""') + '"').join(','));
            download(base + '.csv', lines.join('\n'), 'text/csv');
        } else if (fmt === 'json') {
            download(base + '.json', JSON.stringify(rows, null, 2), 'application/json');
        } else if (fmt === 'accessions') {
            const accs = rows.map(r => r.accession).join('\n');
            download(base + '_accessions.txt', accs, 'text/plain');
        }
    });
});

function esc(s) {
    return String(s ?? '')
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

searchInput.addEventListener('input', () => {
    clearTimeout(window._searchTimer);
    window._searchTimer = setTimeout(applyFilters, 180);
});
document.querySelectorAll('.filter-select').forEach(sel => {
    sel.addEventListener('change', applyFilters);
});

const COL_KEY = 'pseuda_past_cols';
const _HIDDEN_DEFAULT = [
    'gcf_status',
    'checkm_completeness', 'checkm_contamination', 'checkm_marker_set',
    'busco_complete', 'busco_duplicated', 'busco_fragmented', 'busco_lineage',
    'gc_percent', 'total_length', 'n_contigs', 'n_scaffolds',
    'n50_contig', 'n50_scaffold',
    'seq_tech', 'submitter', 'seq_rel_date', 'wgs_project',
    'biosample', 'bioproject',
    'gca_accession', 'gcf_accession',
];
function getColumnState() {
    const saved = localStorage.getItem(COL_KEY);
    if (saved) {
        try {
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === COLUMNS.length) return arr;
        } catch (e) {}
    }
    return COLUMNS.map(c => !_HIDDEN_DEFAULT.includes(c[0]));
}
function saveColumnState(state) {
    localStorage.setItem(COL_KEY, JSON.stringify(state));
}
function getVisibleColumns() {
    const state = getColumnState();
    return COLUMNS.filter((c, i) => state[i]);
}
function renderColumnPanel() {
    const state = getColumnState();
    colPanel.innerHTML = COLUMNS.map((col, i) =>
        '<label><input type="checkbox" data-col-idx="' + i + '"' +
        (state[i] ? ' checked' : '') +
        '><span>' + col[1] + '</span></label>'
    ).join('');
    colPanel.querySelectorAll('input[type=checkbox]').forEach(cb => {
        cb.addEventListener('change', e => {
            const idx = parseInt(e.target.dataset.colIdx);
            const newState = getColumnState();
            newState[idx] = e.target.checked;
            saveColumnState(newState);
            renderHead();
            renderBody();
        });
    });
}
colToggleBtn.addEventListener('click', e => {
    e.stopPropagation();
    colPanel.classList.toggle('open');
});
document.addEventListener('click', e => {
    if (!colPanel.contains(e.target) && e.target !== colToggleBtn) {
        colPanel.classList.remove('open');
    }
});

renderStats();
renderHead();
applyFilters();
renderColumnPanel();
"""


def build_html(rows, stats, out_path):
    keep_keys = [k for k, _, _ in ALL_COLUMNS]
    slim_rows = [{k: r.get(k, "") for k in keep_keys} for r in rows]

    data_json    = json.dumps(slim_rows, ensure_ascii=False, separators=(',', ':'))
    stats_json   = json.dumps(stats, ensure_ascii=False, separators=(',', ':'))
    columns_json = json.dumps(ALL_COLUMNS, ensure_ascii=False)
    js = (JS.replace("__DATA__", data_json)
            .replace("__STATS__", stats_json)
            .replace("__COLUMNS__", columns_json)
            .replace("__ACCENT__", MODULE_ACCENT))

    filter_html = ""
    for key, label in FILTER_COLUMNS:
        vals = stats["filter_values"].get(key, [])
        if key in DATALIST_FIELDS:
            opts = "".join(f'<option value="{v}">' for v in vals)
            filter_html += (
                f'<label class="filter-label"><span>{label}</span>'
                f'<input class="filter-select filter-datalist" type="text" '
                f'list="dl-{key}" data-filter-key="{key}" '
                f'placeholder="All — type to search" autocomplete="off">'
                f'<datalist id="dl-{key}">{opts}</datalist></label>'
            )
        else:
            opts = "".join(f'<option value="{v}">{v}</option>' for v in vals)
            filter_html += (
                f'<label class="filter-label"><span>{label}</span>'
                f'<select class="filter-select" data-filter-key="{key}">'
                f'<option value="">All</option>{opts}</select></label>'
            )

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{MODULE_TITLE} — PSEUDA</title>
<style>{CSS}</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="../index.html">
        <span class="brand-emoji">💧</span>
        <span class="brand-text">
            <span class="brand-name">PSEUDA</span>
            <span class="brand-tagline">Pseudomonas Unified Database for Analysis</span>
        </span>
    </a>
    <div class="links">
        <a href="../index.html">Home</a>
        <a href="../pages/mlst.html">MLST</a>
        <a href="../pages/past.html" class="active">PAST</a>
        <a href="../pages/master.html">MASTER</a>
        <a href="../pages/amr.html">AMR</a>
        <a href="../pages/vir.html">Virulence</a>
        <a href="../geography.html">Geography</a>
        <a href="../statistics.html">Statistics</a>
        <a href="../downloads.html">Downloads</a>
        <a href="../manual.html">CLI Manual</a>
        <a href="../about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <h1>{MODULE_TITLE}</h1>
    <div class="subtitle">{MODULE_SUBTITLE}</div>
    <div class="stat-row" id="stat-row"></div>
</header>

<main>
    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="search" placeholder="Search accession, O-type, country, strain...">
            </div>
            <div class="search-hint">
                Tip: type <code>O6</code> or <code>O11</code> for MDR-associated serotypes
            </div>
        </div>
        {filter_html}
        <div class="col-toggle-wrap">
            <button class="col-toggle-btn" id="col-toggle-btn">&#9881; Columns</button>
            <div class="col-panel" id="col-panel"></div>
        </div>
        <div class="export-bar">
            <span class="sel-counter" id="sel-counter">0 selected</span>
            <select class="scope-select" id="export-scope">
                <option value="visible">Visible rows</option>
                <option value="selected">Selected rows</option>
            </select>
            <button class="export-btn" data-fmt="tsv">⬇ TSV</button>
            <button class="export-btn" data-fmt="csv">⬇ CSV</button>
            <button class="export-btn" data-fmt="json">⬇ JSON</button>
            <button class="export-btn secondary" data-fmt="accessions">🧬 Accessions</button>
        </div>
    </div>

    <div class="table-wrap">
        <div class="table-scroll">
            <table id="data-table">
                <thead id="table-head"></thead>
                <tbody id="table-body"></tbody>
            </table>
        </div>
        <div class="pagination" id="pagination"></div>
    </div>

    <div class="note-block">
        <h3>📖 About this data</h3>
        <p>
            O-antigen serotypes come from <strong>PseudoScope</strong> running the
            <strong>PAST</strong> module — a BLAST-based classifier against reference
            O-antigen biosynthesis gene clusters (wzx, wzy, glycosyltransferases). All
            ~15 known <em>P. aeruginosa</em> O-serotypes are queried simultaneously;
            the highest-scoring full-cluster match becomes the assigned serotype.
        </p>
        <p style="margin-top:10px;">
            <strong style="color:#0891b2;">O6</strong> and <strong style="color:#0891b2;">O11</strong>
            are the two dominant MDR-associated serotypes globally — highlighted with a filled pill
            in the table. Together they cause roughly half of hospital-acquired <em>P. aeruginosa</em>
            infections in most surveillance studies. Both are the current targets of investigational
            O-polysaccharide conjugate vaccines, which is why their frequencies are reported as
            first-class clinical metrics here.
        </p>
        <p style="margin-top:10px;">
            <strong>Coverage</strong> is the percentage of the reference O-antigen gene cluster
            matched by the assembly. <strong>Hits</strong> is the number of distinct targets
            matched. <em>Not Assigned</em> typically means the ~15 kb O-antigen gene cluster was
            fragmented across contigs in a draft assembly — a real limitation of short-read
            assemblies, not a data error.
        </p>
        <p style="margin-top:10px;">
            Click <strong>⚙ Columns</strong> to reveal assembly QC fields (CheckM, BUSCO, GC%, N50,
            sequencing platform, submitter, dual GCA/GCF accessions). Selections persist in your browser.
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
        Data updated <span id="generated-at"></span> ·
        <a href="https://github.com/bbeckley-hub/pseuda">GitHub</a> ·
        <a href="about.html">About</a> ·
        <a href="mailto:brownbeckley94@gmail.com">Contact</a>
    </div>
</footer>

<script>{js}</script>
</body>
</html>'''
    out_path.write_text(html, encoding="utf-8")
    return out_path


def main():
    parser = argparse.ArgumentParser(description=f"Generate the {MODULE_TITLE} page for PSEUDA")
    parser.add_argument("--metadata", default=str(METADATA_FILE))
    parser.add_argument("--past", default=str(PAST_FILE))
    parser.add_argument("-o", "--output", default=str(DEFAULT_OUTPUT))
    args = parser.parse_args()

    in_path = Path(args.past)
    meta_path = Path(args.metadata)
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    if not in_path.exists():
        print(f"❌ Input not found: {in_path}", file=sys.stderr)
        sys.exit(1)

    print("=" * 60)
    print("PSEUDA PAST PAGE GENERATOR")
    print("=" * 60)
    print(f"📖 Reading metadata:  {meta_path}")
    meta = load_metadata(meta_path)
    print(f"   {len(meta):,} metadata records loaded")
    print(f"📖 Reading PAST:      {in_path}")
    rows = load_tsv(in_path, meta)
    print(f"   {len(rows):,} PAST rows loaded")
    print("📊 Computing stats...")
    stats = compute_stats(rows)
    print(f"   Assigned:       {stats['assigned']:,} ({stats['assign_rate']}%)")
    print(f"   Unique O-types: {stats['unique_otypes']:,}")
    print(f"   Top O-type:     {stats['top_o']} ({stats['top_o_count']:,})")
    print(f"   O6 count:       {stats['o6_count']:,}")
    print(f"   O11 count:      {stats['o11_count']:,}")
    print(f"   CheckM pass:    {stats['qc_pass']:,}")
    print(f"   With RefSeq:    {stats['gcf_yes']:,}")
    print("🎨 Building HTML...")
    build_html(rows, stats, out_path)
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
