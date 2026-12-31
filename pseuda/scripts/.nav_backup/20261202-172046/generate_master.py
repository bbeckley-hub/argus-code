#!/usr/bin/env python3
"""
generate_master.py — Build the interactive MASTER page for PSEUDA.

Combines, per genome:
    MLST  (ST, status, confidence, allele profile)   <- merged/mlst_all.tsv
    PAST  (O-serotype, status, coverage, hits)       <- merged/past_all.tsv
    Metadata (country, source, host, year, QC, ...)  <- merged/metadata.tsv

Tabs:
    1. Master Table   - searchable / filterable / sortable / exportable
    2. ST x O-antigen - heat-map matrix (click a cell to jump to those genomes),
                        plus an O-antigen summary (top STs per serotype)

Writes: docs/pages/master.html
Usage : python3 scripts/generate_master.py
"""

import csv
import html as htmllib
import json
import re
import sys
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# =========================================================================
# CONFIG
# =========================================================================
MODULE_KEY      = "master"
MODULE_TITLE    = "Master Table"
MODULE_SUBTITLE = "Sequence Type · O-Antigen Serotype · Metadata — all genomes in one view"
MODULE_ACCENT   = "#06b6d4"

ROOT           = Path(__file__).resolve().parent.parent
METADATA_FILE  = ROOT / "merged" / "metadata.tsv"
MLST_FILE      = ROOT / "merged" / "mlst_all.tsv"
PAST_FILE      = ROOT / "merged" / "past_all.tsv"
DEFAULT_OUTPUT = ROOT / "docs" / "pages" / "master.html"
NA = "—"

# Highlighted in the table (same sets used on the MLST / PAST pages)
HIGH_RISK_STS      = ["ST235", "ST111", "ST175", "ST244", "ST357"]
CLINICAL_SEROTYPES = ["O6", "O11"]

BAD_VALUES = {"", "-", "ND", "NA", "N/A", "None", "nan", "Not Assigned", NA}

# (key, label, type)
DEFAULT_COLUMNS = [
    ("accession",      "Accession",        "string"),
    ("ST_display",     "ST",               "string"),
    ("O_Serotype",     "O-Antigen",        "string"),
    ("typing_status",  "Typing",           "string"),
    ("MLST_Status",    "MLST Status",      "string"),
    ("Confidence",     "ST Confidence",    "string"),
    ("Past_Status",    "PAST Status",      "string"),
    ("Coverage",       "O Coverage (%)",   "string"),
    ("Hits",           "O Hits",           "string"),
    ("strain",         "Strain",           "string"),
    ("year",           "Collection Year",  "string"),
    ("country",        "Country",          "string"),
    ("source",         "Source",           "string"),
    ("host",           "Host",             "string"),
    ("assembly_level", "Assembly",         "string"),
]

HIDDEN_COLUMNS = [
    ("Allele_Profile",       "Allele Profile",     "string"),
    ("region",               "Region",             "string"),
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
HIDDEN_KEYS = [k for k, _, _ in HIDDEN_COLUMNS]

FILTER_COLUMNS = [
    ("ST_display",     "Sequence Type"),
    ("O_Serotype",     "O-Antigen"),
    ("typing_status",  "Typing"),
    ("Confidence",     "ST Confidence"),
    ("year",           "Collection Year"),
    ("country",        "Country"),
    ("source",         "Source"),
    ("host",           "Host"),
    ("assembly_level", "Assembly"),
]

# High-cardinality fields get a type-to-search box instead of a <select>
DATALIST_FIELDS = {"ST_display", "country", "source", "host"}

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
# =========================================================================


# ---------------------------------------------------------------------------
# Cleaning helpers
# ---------------------------------------------------------------------------
def norm_acc(raw):
    s = (raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


def clean_st(raw):
    s = (raw or "").strip()
    if s in BAD_VALUES:
        return "Not Assigned"
    m = re.match(r"^(?:ST)?\s*(\d+)$", s, re.IGNORECASE)
    return f"ST{m.group(1)}" if m else s


def clean_o(raw):
    s = (raw or "").strip()
    if s in BAD_VALUES:
        return "Not Assigned"
    m = re.match(r"^O?\s*(\d+)$", s, re.IGNORECASE)
    return f"O{m.group(1)}" if m else s


def num_key(v, prefix):
    """Sort key: numeric part first (ST5 < ST10), then text, 'Not Assigned' last."""
    s = str(v)
    m = re.match(rf"^{prefix}(\d+)$", s, re.IGNORECASE)
    if m:
        return (0, int(m.group(1)), "")
    if s == "Not Assigned":
        return (2, 0, s)
    return (1, 0, s.lower())


def st_key(v):
    return num_key(v, "ST")


def o_key(v):
    return num_key(v, "O")


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------
def load_metadata(path):
    if not path.exists():
        print(f"⚠️  metadata.tsv not found at {path}")
        return {}
    meta = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = norm_acc(row.get("accession"))
            if not acc:
                continue
            meta[acc] = {c: (row.get(c) or "").strip() for c in METADATA_FIELDS}
    return meta


def load_mlst(path):
    data = {}
    if not path.exists():
        print(f"⚠️  MLST file not found: {path}")
        return data
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = norm_acc(row.get("accession"))
            if not acc or acc in data:
                continue
            st = clean_st(row.get("ST"))
            status = (row.get("MLST_Status") or "").strip()
            data[acc] = {
                "ST_display":     st,
                "MLST_Status":    status or ("Assigned" if st != "Not Assigned" else "Not Assigned"),
                "Confidence":     (row.get("Confidence") or "").strip() or NA,
                "Allele_Profile": (row.get("Allele_Profile") or "").strip() or NA,
            }
    return data


def load_past(path):
    data = {}
    if not path.exists():
        print(f"⚠️  PAST file not found: {path}")
        return data
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = norm_acc(row.get("accession"))
            if not acc or acc in data:
                continue
            o = clean_o(row.get("O_Serotype"))
            status = (row.get("Past_Status") or "").strip()
            data[acc] = {
                "O_Serotype":  o,
                "Past_Status": status or ("Assigned" if o != "Not Assigned" else "Not Assigned"),
                "Coverage":    (row.get("Coverage") or "").strip() or NA,
                "Hits":        (row.get("Hits") or "").strip() or NA,
            }
    return data


# ---------------------------------------------------------------------------
# Merge
# ---------------------------------------------------------------------------
def merge_all(mlst, past, meta):
    all_acc = sorted(set(mlst) | set(past))
    rows = []
    for acc in all_acc:
        row = {"accession": acc}

        m = mlst.get(acc)
        row.update(m if m else {
            "ST_display": "Not Assigned", "MLST_Status": NA,
            "Confidence": NA, "Allele_Profile": NA,
        })
        p = past.get(acc)
        row.update(p if p else {
            "O_Serotype": "Not Assigned", "Past_Status": NA,
            "Coverage": NA, "Hits": NA,
        })

        st_ok = row["ST_display"] != "Not Assigned"
        o_ok = row["O_Serotype"] != "Not Assigned"
        row["typing_status"] = ("ST + O" if st_ok and o_ok else
                                "ST only" if st_ok else
                                "O only" if o_ok else "Neither")

        info = meta.get(acc, {})
        for col in METADATA_FIELDS:
            v = info.get(col) or ""
            row[col] = v if v else NA
        gcf = info.get("gcf_accession") or ""
        row["gcf_status"] = "Yes" if gcf and gcf != NA else NA
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Stats / matrix
# ---------------------------------------------------------------------------
def sort_filter_values(counter, key):
    vals = [v for v in counter if v and v != NA]
    if key == "ST_display":
        return sorted(vals, key=st_key)
    if key == "O_Serotype":
        return sorted(vals, key=o_key)
    if key == "year":
        def k(v):
            try:
                return (0, -int(float(v)))
            except ValueError:
                return (1, str(v))
        return sorted(vals, key=k)
    if key == "typing_status":
        order = {"ST + O": 0, "ST only": 1, "O only": 2, "Neither": 3}
        return sorted(vals, key=lambda v: (order.get(v, 4), v))
    if key == "Confidence":
        order = {"HIGH": 0, "MEDIUM": 1, "LOW": 2}
        return sorted(vals, key=lambda v: (order.get(str(v).upper(), 3), v))
    if key == "assembly_level":
        order = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
        return sorted(vals, key=lambda v: (order.get(v, 4), v))
    return sorted(vals, key=lambda v: (-counter[v], v))


def compute_matrix(rows):
    """ST x O-antigen contingency + per-O summary."""
    per_st = defaultdict(Counter)
    per_o = defaultdict(Counter)
    o_set = set()
    for r in rows:
        st, o = r["ST_display"], r["O_Serotype"]
        if st != "Not Assigned":
            per_st[st][o] += 1
        if o != "Not Assigned":
            o_set.add(o)
            per_o[o][st] += 1

    o_cols = sorted(o_set, key=o_key)

    st_rows = []
    for st, c in per_st.items():
        typed = {o: n for o, n in c.items() if o != "Not Assigned"}
        typed_total = sum(typed.values())
        dom, dom_n = (None, 0)
        if typed:
            dom, dom_n = max(typed.items(), key=lambda kv: (kv[1], kv[0]))
        st_rows.append({
            "st": st,
            "total": sum(c.values()),
            "counts": typed,
            "untyped": c.get("Not Assigned", 0),
            "dominant": dom or NA,
            "dominant_pct": round(dom_n / typed_total * 100, 1) if typed_total else 0,
            "n_o": len(typed),
        })
    st_rows.sort(key=lambda r: (-r["total"], st_key(r["st"])))

    typed_grand = sum(sum(c.values()) for c in per_o.values())
    o_rows = []
    for o in o_cols:
        c = per_o[o]
        total = sum(c.values())
        o_rows.append({
            "o": o,
            "total": total,
            "pct": round(total / typed_grand * 100, 1) if typed_grand else 0,
            "n_st": len([s for s in c if s != "Not Assigned"]),
            "top_sts": [[s, n] for s, n in c.most_common(4)],
        })

    return {"o_cols": o_cols, "st_rows": st_rows, "o_rows": o_rows}


def compute_stats(rows):
    total = len(rows)
    st_ok = sum(1 for r in rows if r["ST_display"] != "Not Assigned")
    o_ok = sum(1 for r in rows if r["O_Serotype"] != "Not Assigned")
    both = sum(1 for r in rows if r["typing_status"] == "ST + O")

    st_counter = Counter(r["ST_display"] for r in rows if r["ST_display"] != "Not Assigned")
    o_counter = Counter(r["O_Serotype"] for r in rows if r["O_Serotype"] != "Not Assigned")
    combo = Counter((r["ST_display"], r["O_Serotype"]) for r in rows if r["typing_status"] == "ST + O")

    top_st = st_counter.most_common(1)[0] if st_counter else (NA, 0)
    top_o = o_counter.most_common(1)[0] if o_counter else (NA, 0)
    top_combo = combo.most_common(1)[0] if combo else ((NA, NA), 0)
    hr = sum(st_counter.get(s, 0) for s in HIGH_RISK_STS)

    def _f(v):
        try:
            return float(v)
        except (ValueError, TypeError):
            return None

    qc_pass = 0
    for r in rows:
        c, x = _f(r.get("checkm_completeness")), _f(r.get("checkm_contamination"))
        if c is not None and c >= 95 and x is not None and x <= 5:
            qc_pass += 1

    filter_values = {}
    for key, _ in FILTER_COLUMNS:
        filter_values[key] = sort_filter_values(Counter(r.get(key, "") for r in rows), key)

    def pct(n):
        return round(n / total * 100, 1) if total else 0

    return {
        "total": total,
        "st_assigned": st_ok, "st_rate": pct(st_ok),
        "o_assigned": o_ok, "o_rate": pct(o_ok),
        "both": both, "both_rate": pct(both),
        "unique_sts": len(st_counter), "unique_os": len(o_counter),
        "top_st": top_st[0], "top_st_count": top_st[1],
        "top_o": top_o[0], "top_o_count": top_o[1],
        "top_combo": f"{top_combo[0][0]} · {top_combo[0][1]}", "top_combo_count": top_combo[1],
        "high_risk": hr,
        "high_risk_sts": HIGH_RISK_STS,
        "clinical_os": CLINICAL_SEROTYPES,
        "qc_pass": qc_pass,
        "filter_values": filter_values,
        "generated": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }


# ---------------------------------------------------------------------------
# CSS
# ---------------------------------------------------------------------------
CSS = """
:root{--gold:#d4af37;--navy:#0a1628;--accent:__ACCENT__;--bg:#f8fafc;--card:#fff;--text:#1e293b;--muted:#64748b;--border:#e2e8f0;}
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
.stat-card.warn{background:rgba(245,158,11,.16);border-color:rgba(245,158,11,.45);}
.stat-card .value{font-size:1.9em;font-weight:900;color:#67e8f9;line-height:1.1;}
.stat-card.highlight .value{color:#f0fdff;}
.stat-card.warn .value{color:#fcd34d;}
.stat-card .label{font-size:.82em;color:#cbd5e1;text-transform:uppercase;letter-spacing:.5px;margin-top:4px;font-weight:600;}
main{max-width:1400px;margin:0 auto;padding:28px 32px 60px;}
.tabs{display:flex;gap:6px;margin-bottom:18px;background:var(--card);padding:8px;border-radius:12px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);width:fit-content;}
.tab-btn{padding:10px 22px;border:none;border-radius:8px;background:transparent;color:var(--muted);font-size:.92em;font-weight:700;cursor:pointer;transition:all .15s;font-family:inherit;}
.tab-btn:hover{background:#f1f5f9;color:var(--text);}
.tab-btn.active{background:var(--accent);color:#fff;box-shadow:0 3px 10px #06b6d455;}
.tab-panel{display:none;}
.tab-panel.active{display:block;}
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
.reset-btn{padding:9px 14px;border:2px solid var(--border);border-radius:8px;background:#fff;font-family:inherit;font-size:.88em;font-weight:700;color:var(--muted);cursor:pointer;}
.reset-btn:hover{border-color:#dc2626;color:#dc2626;}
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
.st-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#cffafe;color:#155e75;font-weight:700;font-size:.85em;font-family:'SF Mono',Monaco,monospace;}
.st-hr{display:inline-block;padding:3px 10px;border-radius:12px;background:linear-gradient(135deg,#f59e0b 0%,#d97706 100%);color:#fff;font-weight:800;font-size:.85em;font-family:'SF Mono',Monaco,monospace;box-shadow:0 2px 6px rgba(245,158,11,.4);}
.o-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#ede9fe;color:#5b21b6;font-weight:700;font-size:.85em;font-family:'SF Mono',Monaco,monospace;}
.o-clinical{display:inline-block;padding:3px 10px;border-radius:12px;background:linear-gradient(135deg,#8b5cf6 0%,#6d28d9 100%);color:#fff;font-weight:800;font-size:.85em;font-family:'SF Mono',Monaco,monospace;box-shadow:0 2px 6px rgba(139,92,246,.4);}
.ty-both{display:inline-block;padding:3px 10px;border-radius:12px;background:#d1fae5;color:#065f46;font-weight:700;font-size:.8em;}
.ty-part{display:inline-block;padding:3px 10px;border-radius:12px;background:#fef3c7;color:#92400e;font-weight:700;font-size:.8em;}
.ty-none{display:inline-block;padding:3px 10px;border-radius:12px;background:#fee2e2;color:#991b1b;font-weight:700;font-size:.8em;}
.conf-high{color:#059669;font-weight:700;}
.conf-medium{color:#d97706;font-weight:700;}
.conf-low{color:#dc2626;font-weight:700;}
.cov-100{color:#059669;font-weight:700;}
.cov-high{color:#0891b2;font-weight:700;}
.cov-low{color:#dc2626;font-weight:700;}
.hits-multi{color:#059669;font-weight:800;}
.status-assigned{color:#15803d;font-weight:600;}
.status-missing{color:#b91c1c;font-weight:600;}
.cc-na{color:#94a3b8;font-style:italic;font-size:.9em;}
.allele-profile,.mono-cell{font-family:'SF Mono',Monaco,monospace;font-size:.82em;color:#475569;}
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
.matrix-bar{display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin-bottom:14px;color:var(--muted);font-size:.9em;}
.matrix-bar select{padding:7px 10px;border:2px solid var(--border);border-radius:8px;background:#fff;font-family:inherit;font-weight:700;color:var(--text);}
.matrix-wrap{background:var(--card);border-radius:12px;border:1px solid var(--border);overflow:hidden;box-shadow:0 2px 8px rgba(0,0,0,.04);margin-bottom:24px;}
.matrix-wrap h3{padding:14px 18px;background:#f8fafc;color:#334155;border-bottom:1px solid var(--border);font-size:1.05em;font-weight:700;}
.matrix-scroll{max-height:70vh;overflow:auto;}
.matrix-wrap table{font-size:.85em;}
.matrix-wrap thead th{padding:10px 10px;font-size:.78em;text-align:center;cursor:default;}
.matrix-wrap thead th:first-child{text-align:left;}
.matrix-wrap tbody td{padding:7px 10px;text-align:center;}
.matrix-wrap tbody td:first-child{text-align:left;position:sticky;left:0;background:#fff;z-index:2;}
td.heat{cursor:pointer;font-family:'SF Mono',Monaco,monospace;font-weight:700;transition:outline .1s;}
td.heat:hover{outline:2px solid var(--gold);outline-offset:-2px;}
td.heat-zero{color:#e2e8f0;}
.pct-bar{height:6px;background:#e2e8f0;border-radius:3px;overflow:hidden;min-width:70px;margin-top:3px;}
.pct-fill{height:100%;background:var(--accent);}
.top-st-chip{display:inline-block;margin:2px 4px 2px 0;padding:2px 9px;border-radius:10px;background:#f1f5f9;color:#334155;font-size:.85em;font-weight:600;cursor:pointer;}
.top-st-chip:hover{background:#cffafe;color:#155e75;}
.top-st-chip b{font-family:'SF Mono',Monaco,monospace;}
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
@media (max-width:700px){.controls{flex-direction:column;align-items:stretch;}.export-bar{margin-left:0;}.page-header{padding:28px 20px 24px;}main{padding:20px 16px 40px;}.argus-nav{padding:14px 16px;}.page-size-label{margin-left:0;}.tabs{width:100%;flex-direction:column;}}
"""


# ---------------------------------------------------------------------------
# JS  (raw string: backslashes are passed to the browser untouched)
# ---------------------------------------------------------------------------
JS = r"""
const DATA = __DATA__;
const STATS = __STATS__;
const COLUMNS = __COLUMNS__;
const MATRIX = __MATRIX__;
const HIDDEN_DEFAULT = __HIDDEN__;
const HIGH_RISK = new Set(STATS.high_risk_sts);
const CLINICAL_OS = new Set(STATS.clinical_os);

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

function esc(s) {
    return String(s ?? '')
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

/* ---------------- stats ---------------- */
function renderStats() {
    const n = x => Number(x).toLocaleString();
    const cards = [
        { value: n(STATS.total), label: 'Total Genomes' },
        { value: n(STATS.both), label: 'Typed: ST + O (' + STATS.both_rate + '%)', cls: 'highlight' },
        { value: STATS.st_rate + '%', label: 'ST Assigned (' + n(STATS.st_assigned) + ')' },
        { value: STATS.o_rate + '%', label: 'O-Antigen Assigned (' + n(STATS.o_assigned) + ')' },
        { value: n(STATS.unique_sts), label: 'Unique STs' },
        { value: n(STATS.unique_os), label: 'Unique O-Types' },
        { value: STATS.top_st, label: 'Top ST (' + n(STATS.top_st_count) + ')' },
        { value: STATS.top_o, label: 'Top O-Type (' + n(STATS.top_o_count) + ')' },
        { value: STATS.top_combo, label: 'Top ST · O (' + n(STATS.top_combo_count) + ')' },
        { value: n(STATS.high_risk), label: 'High-risk clones', cls: 'warn' },
    ];
    statRow.innerHTML = cards.map(c =>
        '<div class="stat-card ' + (c.cls || '') + '"><div class="value">' + esc(c.value) +
        '</div><div class="label">' + esc(c.label) + '</div></div>'
    ).join('');
    document.getElementById('generated-at').textContent = STATS.generated;
}

/* ---------------- column state ---------------- */
const COL_KEY = 'pseuda_master_cols';
function getColumnState() {
    try {
        const saved = localStorage.getItem(COL_KEY);
        if (saved) {
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === COLUMNS.length) return arr;
        }
    } catch (e) {}
    return COLUMNS.map(c => !HIDDEN_DEFAULT.includes(c[0]));
}
function saveColumnState(state) {
    try { localStorage.setItem(COL_KEY, JSON.stringify(state)); } catch (e) {}
}
function getVisibleColumns() {
    const state = getColumnState();
    return COLUMNS.filter((c, i) => state[i]);
}
function renderColumnPanel() {
    const state = getColumnState();
    colPanel.innerHTML = COLUMNS.map((col, i) =>
        '<label><input type="checkbox" data-col-idx="' + i + '"' + (state[i] ? ' checked' : '') +
        '><span>' + esc(col[1]) + '</span></label>'
    ).join('');
    colPanel.querySelectorAll('input[type=checkbox]').forEach(cb => {
        cb.addEventListener('change', e => {
            const idx = parseInt(e.target.dataset.colIdx);
            const s = getColumnState();
            s[idx] = e.target.checked;
            saveColumnState(s);
            renderHead(); renderBody();
        });
    });
}
colToggleBtn.addEventListener('click', e => { e.stopPropagation(); colPanel.classList.toggle('open'); });
document.addEventListener('click', e => {
    if (!colPanel.contains(e.target) && e.target !== colToggleBtn) colPanel.classList.remove('open');
});

/* ---------------- table head / sort ---------------- */
function renderHead() {
    let html = '<tr><th class="checkbox-col"><input type="checkbox" id="select-all"></th>';
    for (const [key, label, type] of getVisibleColumns()) {
        let cls = 'sortable';
        if (sortKey === key) cls += sortAsc ? ' sorted-asc' : ' sorted-desc';
        html += '<th class="' + cls + '" data-key="' + key + '" data-type="' + type + '">' + esc(label) + '</th>';
    }
    thead.innerHTML = html + '</tr>';

    thead.querySelectorAll('th.sortable').forEach(th => {
        th.addEventListener('click', () => {
            const key = th.dataset.key;
            if (sortKey === key) sortAsc = !sortAsc;
            else { sortKey = key; sortAsc = true; }
            applySort(); renderHead(); renderBody();
        });
    });
    document.getElementById('select-all').addEventListener('change', e => {
        if (e.target.checked) filtered.forEach(r => selected.add(r.accession));
        else filtered.forEach(r => selected.delete(r.accession));
        renderBody();
    });
}

function sortNum(v) {
    const m = String(v ?? '').match(/^(?:ST|O)?(\d+(?:\.\d+)?)$/);
    return m ? parseFloat(m[1]) : NaN;
}
function applySort() {
    if (!sortKey) return;
    filtered.sort((a, b) => {
        const av = a[sortKey] ?? '', bv = b[sortKey] ?? '';
        const an = sortNum(av), bn = sortNum(bv);
        const aOk = !isNaN(an), bOk = !isNaN(bn);
        if (aOk && bOk) return sortAsc ? an - bn : bn - an;
        if (aOk !== bOk) return aOk ? -1 : 1;           // numbers before text
        return sortAsc ? String(av).localeCompare(String(bv)) : String(bv).localeCompare(String(av));
    });
}

/* ---------------- search / filters ---------------- */
function rowMatches(row, term) {
    if (!term) return true;
    const tokens = term.toLowerCase().trim().split(/\s+/).filter(Boolean);
    for (const tok of tokens) {
        if (/^st\d+$/.test(tok)) {                       // exact ST
            if (String(row.ST_display ?? '').toLowerCase() !== tok) return false;
            continue;
        }
        if (/^o\d+$/.test(tok)) {                        // exact O-antigen
            if (String(row.O_Serotype ?? '').toLowerCase() !== tok) return false;
            continue;
        }
        let found = false;
        for (const [k] of COLUMNS) {
            if (String(row[k] ?? '').toLowerCase().includes(tok)) { found = true; break; }
        }
        if (!found) return false;
    }
    return true;
}

function applyFilters() {
    const term = searchInput.value.trim();
    const active = {};
    document.querySelectorAll('.filter-select').forEach(sel => {
        const key = sel.dataset.filterKey;
        const raw = (sel.value || '').trim();
        if (!raw) return;
        if (sel.classList.contains('filter-datalist')) {
            const dl = document.getElementById('dl-' + key);
            const valid = dl ? Array.from(dl.options).some(o => o.value === raw) : true;
            if (!valid) return;
        }
        active[key] = raw;
    });
    filtered = DATA.filter(row => {
        if (!rowMatches(row, term)) return false;
        for (const [k, v] of Object.entries(active)) {
            if (String(row[k] ?? '') !== v) return false;
        }
        return true;
    });
    applySort();
    currentPage = 1;
    renderBody();
    renderPagination();
}

function resetFilters() {
    searchInput.value = '';
    document.querySelectorAll('.filter-select').forEach(s => { s.value = ''; });
    applyFilters();
}

/* ---------------- body ---------------- */
function getVisibleRows() {
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}

function renderBody() {
    const cols = getVisibleColumns();
    const rows = getVisibleRows();
    if (rows.length === 0) {
        tbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '"><div class="empty-state">' +
            '<div class="icon">🔍</div><div>No matching rows</div></div></td></tr>';
        updateSelCounter(); updateSelectAll(); return;
    }
    tbody.innerHTML = rows.map(row => {
        const isSel = selected.has(row.accession);
        let cells = '<td class="checkbox-col"><input type="checkbox" class="row-check" data-acc="' +
            esc(row.accession) + '"' + (isSel ? ' checked' : '') + '></td>';
        for (const [key] of cols) cells += '<td>' + formatCell(key, row[key]) + '</td>';
        return '<tr class="' + (isSel ? 'selected' : '') + '" data-acc="' + esc(row.accession) + '">' + cells + '</tr>';
    }).join('');

    tbody.querySelectorAll('.row-check').forEach(cb => {
        cb.addEventListener('change', e => {
            const acc = e.target.dataset.acc;
            if (e.target.checked) selected.add(acc); else selected.delete(acc);
            e.target.closest('tr').classList.toggle('selected', e.target.checked);
            updateSelCounter(); updateSelectAll();
        });
    });
    updateSelCounter(); updateSelectAll();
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
    const dash = '<span class="cc-na">—</span>';

    if (key === 'ST_display') {
        if (!v || v === 'Not Assigned') return '<span class="cc-na">Not Assigned</span>';
        return '<span class="' + (HIGH_RISK.has(v) ? 'st-hr' : 'st-pill') + '">' + esc(v) + '</span>';
    }
    if (key === 'O_Serotype') {
        if (!v || v === 'Not Assigned') return '<span class="cc-na">Not Assigned</span>';
        return '<span class="' + (CLINICAL_OS.has(v) ? 'o-clinical' : 'o-pill') + '">' + esc(v) + '</span>';
    }
    if (key === 'typing_status') {
        const cls = v === 'ST + O' ? 'ty-both' : (v === 'Neither' ? 'ty-none' : 'ty-part');
        return '<span class="' + cls + '">' + esc(v) + '</span>';
    }
    if (key === 'MLST_Status' || key === 'Past_Status') {
        if (!v || v === '—') return dash;
        return '<span class="' + (v === 'Assigned' ? 'status-assigned' : 'status-missing') + '">' + esc(v) + '</span>';
    }
    if (key === 'Confidence') {
        const u = v.toUpperCase();
        const cls = u === 'HIGH' ? 'conf-high' : u === 'MEDIUM' ? 'conf-medium' : u === 'LOW' ? 'conf-low' : '';
        if (!v || v === '—') return dash;
        return cls ? '<span class="' + cls + '">' + esc(v) + '</span>' : esc(v);
    }
    if (key === 'Coverage') {
        const f = parseFloat(v);
        if (isNaN(f)) return dash;
        const cls = f >= 100 ? 'cov-100' : f >= 95 ? 'cov-high' : 'cov-low';
        return '<span class="' + cls + '">' + f.toFixed(2) + '%</span>';
    }
    if (key === 'Hits') {
        const n = parseInt(v, 10);
        if (isNaN(n)) return dash;
        return n > 1 ? '<span class="hits-multi">' + n + '</span>' : '<span class="mono-cell">' + n + '</span>';
    }
    if (key === 'Allele_Profile') return (!v || v === '—') ? dash : '<span class="allele-profile">' + esc(v) + '</span>';
    if (key === 'country') return (!v || v === '—') ? dash : '<span class="country-pill">' + esc(v) + '</span>';
    if (key === 'source')  return (!v || v === '—') ? dash : '<span class="source-pill">' + esc(v) + '</span>';
    if (key === 'year')    return (!v || v === '—') ? dash : '<span class="year-pill">' + esc(v) + '</span>';
    if (key === 'gcf_status') return v === 'Yes' ? '<span class="gcf-yes">✓ Yes</span>' : dash;
    if (key === 'checkm_completeness') {
        const f = parseFloat(v);
        if (isNaN(f)) return dash;
        return '<span class="' + (f >= 95 ? 'qc-pass' : f >= 80 ? 'qc-mid' : 'qc-fail') + '">' + f.toFixed(1) + '</span>';
    }
    if (key === 'checkm_contamination') {
        const f = parseFloat(v);
        if (isNaN(f)) return dash;
        return '<span class="' + (f > 10 ? 'qc-fail' : f > 5 ? 'qc-mid' : 'qc-pass') + '">' + f.toFixed(1) + '</span>';
    }
    if (['gc_percent','total_length','n_contigs','n_scaffolds','n50_contig','n50_scaffold',
         'checkm_marker_set','busco_complete','busco_duplicated','busco_fragmented','busco_lineage',
         'biosample','bioproject','gca_accession','gcf_accession','wgs_project'].includes(key)) {
        return (!v || v === '—') ? dash : '<span class="mono-cell">' + esc(v) + '</span>';
    }
    return (!v || v === '—') ? dash : esc(v);
}

/* ---------------- pagination ---------------- */
function renderPagination() {
    const totalPages = Math.max(1, Math.ceil(filtered.length / pageSize));
    paginationEl.innerHTML =
        '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>← Prev</button>' +
        '<span class="page-info">Page ' + currentPage + ' / ' + totalPages + ' · ' +
        filtered.length.toLocaleString() + ' rows</span>' +
        '<button id="next-page"' + (currentPage === totalPages ? ' disabled' : '') + '>Next →</button>' +
        '<label class="page-size-label">Show <select id="page-size">' +
        [20, 50, 100, 500].map(n => '<option value="' + n + '"' + (pageSize === n ? ' selected' : '') + '>' + n + '</option>').join('') +
        '</select> per page</label>';
    document.getElementById('prev-page').addEventListener('click', () => {
        if (currentPage > 1) { currentPage--; renderBody(); renderPagination(); }
    });
    document.getElementById('next-page').addEventListener('click', () => {
        if (currentPage < totalPages) { currentPage++; renderBody(); renderPagination(); }
    });
    document.getElementById('page-size').addEventListener('change', e => {
        pageSize = parseInt(e.target.value); currentPage = 1; renderBody(); renderPagination();
    });
}
function updateSelCounter() { selCounter.textContent = selected.size.toLocaleString() + ' selected'; }

/* ---------------- tabs ---------------- */
function showTab(name) {
    document.querySelectorAll('.tab-btn').forEach(b => b.classList.toggle('active', b.dataset.tab === name));
    document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === 'tab-' + name));
}
document.querySelectorAll('.tab-btn').forEach(btn => btn.addEventListener('click', () => showTab(btn.dataset.tab)));

/* ---------------- ST x O matrix ---------------- */
function jumpTo(st, o) {
    searchInput.value = '';
    document.querySelectorAll('.filter-select').forEach(s => { s.value = ''; });
    if (st) {
        const el = document.querySelector('[data-filter-key="ST_display"]');
        if (el) el.value = st;
    }
    if (o) {
        const el = document.querySelector('[data-filter-key="O_Serotype"]');
        if (el) el.value = o;
    }
    applyFilters();
    showTab('master');
    window.scrollTo({ top: 0, behavior: 'smooth' });
}

function renderMatrix() {
    const n = parseInt(document.getElementById('matrix-topn').value, 10);
    const rows = n > 0 ? MATRIX.st_rows.slice(0, n) : MATRIX.st_rows;
    const cols = MATRIX.o_cols;

    let maxCell = 1;
    rows.forEach(r => cols.forEach(o => { maxCell = Math.max(maxCell, r.counts[o] || 0); }));

    let html = '<thead><tr><th>ST</th><th>Total</th>';
    cols.forEach(o => { html += '<th>' + esc(o) + '</th>'; });
    html += '<th>Not typed</th><th>Dominant O</th><th>% dominant</th></tr></thead><tbody>';

    rows.forEach(r => {
        const stCls = HIGH_RISK.has(r.st) ? 'st-hr' : 'st-pill';
        html += '<tr><td><span class="' + stCls + '">' + esc(r.st) + '</span></td>' +
                '<td><b>' + r.total.toLocaleString() + '</b></td>';
        cols.forEach(o => {
            const c = r.counts[o] || 0;
            if (!c) { html += '<td class="heat-zero">·</td>'; return; }
            const a = Math.min(1, 0.12 + 0.88 * Math.sqrt(c / maxCell));
            const fg = a > 0.55 ? '#fff' : '#155e75';
            html += '<td class="heat" data-st="' + esc(r.st) + '" data-o="' + esc(o) + '" ' +
                    'style="background:rgba(6,182,212,' + a.toFixed(2) + ');color:' + fg + ';" ' +
                    'title="' + esc(r.st) + ' × ' + esc(o) + ': ' + c + ' genomes">' + c + '</td>';
        });
        html += r.untyped
            ? '<td class="heat" data-st="' + esc(r.st) + '" data-o="Not Assigned" style="color:#92400e;">' + r.untyped + '</td>'
            : '<td class="heat-zero">·</td>';
        const dom = r.dominant === '—' ? '<span class="cc-na">—</span>'
            : '<span class="' + (CLINICAL_OS.has(r.dominant) ? 'o-clinical' : 'o-pill') + '">' + esc(r.dominant) + '</span>';
        html += '<td>' + dom + '</td><td>' +
                (r.dominant === '—' ? '' : '<b>' + r.dominant_pct.toFixed(1) + '%</b>' +
                 '<div class="pct-bar"><div class="pct-fill" style="width:' + r.dominant_pct + '%"></div></div>') +
                '</td></tr>';
    });
    html += '</tbody>';
    const tbl = document.getElementById('matrix-table');
    tbl.innerHTML = html;
    tbl.querySelectorAll('td.heat').forEach(td =>
        td.addEventListener('click', () => jumpTo(td.dataset.st, td.dataset.o)));
    document.getElementById('matrix-count').textContent =
        'Showing ' + rows.length.toLocaleString() + ' of ' + MATRIX.st_rows.length.toLocaleString() + ' STs';
}

function renderOSummary() {
    const rows = MATRIX.o_rows;
    let html = '<thead><tr><th>O-Antigen</th><th>Genomes</th><th>% of typed</th><th>STs</th><th>Top STs (click to filter)</th></tr></thead><tbody>';
    rows.forEach(r => {
        const cls = CLINICAL_OS.has(r.o) ? 'o-clinical' : 'o-pill';
        const chips = r.top_sts.map(([st, c]) =>
            '<span class="top-st-chip" data-st="' + esc(st) + '" data-o="' + esc(r.o) + '"><b>' + esc(st) + '</b> ' + c + '</span>'
        ).join('');
        html += '<tr><td><span class="' + cls + '">' + esc(r.o) + '</span></td>' +
                '<td><b>' + r.total.toLocaleString() + '</b></td>' +
                '<td>' + r.pct.toFixed(1) + '%<div class="pct-bar"><div class="pct-fill" style="width:' + r.pct + '%"></div></div></td>' +
                '<td>' + r.n_st + '</td><td style="text-align:left;">' + chips + '</td></tr>';
    });
    html += '</tbody>';
    const tbl = document.getElementById('o-summary-table');
    tbl.innerHTML = html;
    tbl.querySelectorAll('.top-st-chip').forEach(ch =>
        ch.addEventListener('click', () => jumpTo(ch.dataset.st, ch.dataset.o)));
}
document.getElementById('matrix-topn').addEventListener('change', renderMatrix);

/* ---------------- export ---------------- */
function getExportRows() {
    const scope = document.getElementById('export-scope').value;
    return scope === 'selected' ? DATA.filter(r => selected.has(r.accession)) : filtered;
}
function download(filename, content, mime) {
    const blob = new Blob([content], { type: mime + ';charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    URL.revokeObjectURL(url);
}
function uniqueList(rows, key) {
    return [...new Set(rows.map(r => String(r[key] ?? '').trim()).filter(v => v && v !== '—'))].sort();
}
document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        const fmt = btn.dataset.fmt;
        const rows = getExportRows();
        const base = 'pseuda_master_' + new Date().toISOString().slice(0, 10);
        const cols = getVisibleColumns();
        const keys = cols.map(c => c[0]);
        const headers = cols.map(c => c[1]);

        if (fmt === 'tsv') {
            const lines = [headers.join('\t')];
            rows.forEach(r => lines.push(keys.map(k => String(r[k] ?? '').replace(/\t/g, ' ')).join('\t')));
            download(base + '.tsv', lines.join('\n'), 'text/tab-separated-values');
        } else if (fmt === 'csv') {
            const lines = [headers.map(h => '"' + h + '"').join(',')];
            rows.forEach(r => lines.push(keys.map(k => '"' + String(r[k] ?? '').replace(/"/g, '""') + '"').join(',')));
            download(base + '.csv', lines.join('\n'), 'text/csv');
        } else if (fmt === 'json') {
            const out = rows.map(r => { const o = {}; keys.forEach(k => { o[k] = r[k]; }); return o; });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        } else if (fmt === 'accessions') {
            download(base + '_accessions.txt', rows.map(r => r.accession).join('\n') + '\n', 'text/plain');
        } else if (fmt === 'biosample') {
            download(base + '_biosamples.txt', uniqueList(rows, 'biosample').join('\n') + '\n', 'text/plain');
        } else if (fmt === 'bioproject') {
            download(base + '_bioprojects.txt', uniqueList(rows, 'bioproject').join('\n') + '\n', 'text/plain');
        }
    });
});

/* ---------------- wiring ---------------- */
searchInput.addEventListener('input', () => {
    clearTimeout(window._searchTimer);
    window._searchTimer = setTimeout(applyFilters, 180);
});
document.querySelectorAll('.filter-select').forEach(sel => {
    sel.addEventListener('change', applyFilters);
    if (sel.classList.contains('filter-datalist')) sel.addEventListener('input', applyFilters);
});
document.getElementById('reset-btn').addEventListener('click', resetFilters);

renderStats();
renderHead();
applyFilters();
renderColumnPanel();
renderMatrix();
renderOSummary();
"""


# ---------------------------------------------------------------------------
# HTML builder
# ---------------------------------------------------------------------------
def js_json(obj):
    """JSON safe for embedding inside a <script> block."""
    return json.dumps(obj, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")


def build_html(rows, stats, matrix, out_path):
    keep_keys = [k for k, _, _ in ALL_COLUMNS]
    slim_rows = [{k: r.get(k, "") for k in keep_keys} for r in rows]

    js = (JS.replace("__DATA__", js_json(slim_rows))
            .replace("__STATS__", js_json(stats))
            .replace("__COLUMNS__", js_json(ALL_COLUMNS))
            .replace("__MATRIX__", js_json(matrix))
            .replace("__HIDDEN__", js_json(HIDDEN_KEYS)))
    css = CSS.replace("__ACCENT__", MODULE_ACCENT)

    esc = htmllib.escape
    filter_html = ""
    for key, label in FILTER_COLUMNS:
        vals = stats["filter_values"].get(key, [])
        if key in DATALIST_FIELDS:
            opts = "".join(f'<option value="{esc(v)}">' for v in vals)
            filter_html += (
                f'<label class="filter-label"><span>{label}</span>'
                f'<input class="filter-select filter-datalist" type="text" '
                f'list="dl-{key}" data-filter-key="{key}" '
                f'placeholder="All — type to search" autocomplete="off">'
                f'<datalist id="dl-{key}">{opts}</datalist></label>'
            )
        else:
            opts = "".join(f'<option value="{esc(v)}">{esc(v)}</option>' for v in vals)
            filter_html += (
                f'<label class="filter-label"><span>{label}</span>'
                f'<select class="filter-select" data-filter-key="{key}">'
                f'<option value="">All</option>{opts}</select></label>'
            )

    nav = [
        ("../index.html", "Home", False),
        ("../pages/mlst.html", "MLST", False),
        ("../pages/past.html", "PAST", False),
        ("../pages/master.html", "MASTER", True),
        ("../pages/amr.html", "AMR", False),
        ("../pages/vir.html", "Virulence", False),
        ("../geography.html", "Geography", False),
        ("../statistics.html", "Statistics", False),
        ("../downloads.html", "Downloads", False),
        ("../manual.html", "CLI Manual", False),
        ("../about.html", "About", False),
    ]
    nav_html = "\n        ".join(
        f'<a href="{href}"{" class=" + chr(34) + "active" + chr(34) if active else ""}>{label}</a>'
        for href, label, active in nav
    )

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{MODULE_TITLE} — PSEUDA</title>
<style>{css}</style>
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
        {nav_html}
    </div>
</nav>

<header class="page-header">
    <h1>{MODULE_TITLE}</h1>
    <div class="subtitle">{MODULE_SUBTITLE}</div>
    <div class="stat-row" id="stat-row"></div>
</header>

<main>
    <div class="tabs">
        <button class="tab-btn active" data-tab="master">Master Table</button>
        <button class="tab-btn" data-tab="matrix">ST × O-Antigen</button>
    </div>

    <div class="tab-panel active" id="tab-master">
        <div class="controls">
            <div style="flex:1;min-width:260px;">
                <div class="search-wrapper">
                    <input type="text" id="search" placeholder="Search accession, ST, O-type, country, strain...">
                </div>
                <div class="search-hint">
                    Tip: <code>ST235</code> = exact ST, <code>O11</code> = exact O-antigen, combine with a space: <code>ST235 O11</code>
                </div>
            </div>
            {filter_html}
            <button class="reset-btn" id="reset-btn">✕ Reset</button>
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
                <button class="export-btn secondary" data-fmt="biosample">🧪 BioSamples</button>
                <button class="export-btn secondary" data-fmt="bioproject">📦 BioProjects</button>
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
    </div>

    <div class="tab-panel" id="tab-matrix">
        <div class="note-block" style="margin-top:0;">
            <h3>🔬 How to read this</h3>
            <p>
                Each row is a sequence type; each coloured cell is the number of genomes with that
                ST <em>and</em> O-antigen serotype (darker = more). <strong>Click any cell</strong> to jump to the
                matching genomes in the Master Table. <strong>% dominant</strong> shows how
                strongly an ST is tied to a single serotype — values near 100% mean the ST is
                essentially serotype-restricted. <strong>Not typed</strong> counts genomes of that ST where PAST
                could not assign an O-antigen.
            </p>
        </div>

        <div class="matrix-bar">
            <label>Show top
                <select id="matrix-topn">
                    <option value="15">15</option>
                    <option value="30" selected>30</option>
                    <option value="60">60</option>
                    <option value="0">all</option>
                </select> STs
            </label>
            <span id="matrix-count"></span>
        </div>

        <div class="matrix-wrap">
            <h3>Sequence Type × O-Antigen</h3>
            <div class="matrix-scroll"><table id="matrix-table"></table></div>
        </div>

        <div class="matrix-wrap">
            <h3>O-Antigen Summary</h3>
            <div class="matrix-scroll"><table id="o-summary-table"></table></div>
        </div>
    </div>

    <div class="note-block">
        <h3>📖 About this data</h3>
        <p>
            This page joins the <strong>Pasteur MLST</strong> result (sequence type) and the
            <strong>PAST</strong> O-antigen serotype from <strong>PseudoScope</strong> with assembly
            metadata for every genome. Genomes missing from either typing file appear with
            <em>Not Assigned</em> for that field; the <strong>Typing</strong> column summarises which of the two
            calls succeeded (<code>ST + O</code>, <code>ST only</code>, <code>O only</code>, <code>Neither</code>).
        </p>
        <p style="margin-top:10px;">
            <strong style="color:#d97706;">Amber ST pills</strong> mark the high-risk MDR clones
            ({", ".join(HIGH_RISK_STS)}); <strong style="color:#6d28d9;">filled purple O pills</strong> mark the
            clinically dominant serotypes ({", ".join(CLINICAL_SEROTYPES)}).
            Click <strong>⚙ Columns</strong> for allele profile and assembly QC fields; your choice is saved in this browser.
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
        <a href="../about.html">About</a> ·
        <a href="mailto:brownbeckley94@gmail.com">Contact</a>
    </div>
</footer>

<script>{js}</script>
</body>
</html>'''
    out_path.write_text(html, encoding="utf-8")
    return out_path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description=f"Generate the {MODULE_TITLE} page for PSEUDA")
    parser.add_argument("--metadata", default=str(METADATA_FILE))
    parser.add_argument("--mlst", default=str(MLST_FILE))
    parser.add_argument("--past", default=str(PAST_FILE))
    parser.add_argument("-o", "--output", default=str(DEFAULT_OUTPUT))
    args = parser.parse_args()

    mlst_path, past_path = Path(args.mlst), Path(args.past)
    meta_path, out_path = Path(args.metadata), Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    if not mlst_path.exists() and not past_path.exists():
        print("❌ Neither MLST nor PAST input found", file=sys.stderr)
        sys.exit(1)

    print("=" * 60)
    print("PSEUDA MASTER PAGE GENERATOR")
    print("=" * 60)
    print(f"📖 Reading metadata: {meta_path}")
    meta = load_metadata(meta_path)
    print(f"   {len(meta):,} metadata records")
    print(f"📖 Reading MLST:     {mlst_path}")
    mlst = load_mlst(mlst_path)
    print(f"   {len(mlst):,} MLST rows")
    print(f"📖 Reading PAST:     {past_path}")
    past = load_past(past_path)
    print(f"   {len(past):,} PAST rows")

    print("🔗 Merging...")
    rows = merge_all(mlst, past, meta)
    print(f"   {len(rows):,} unique accessions")
    missing_meta = sum(1 for r in rows if r["accession"] not in meta)
    if missing_meta:
        print(f"   ⚠️  {missing_meta:,} accessions have no metadata record")

    print("📊 Computing stats + ST×O matrix...")
    stats = compute_stats(rows)
    matrix = compute_matrix(rows)
    print(f"   Typed ST + O:   {stats['both']:,} ({stats['both_rate']}%)")
    print(f"   ST assigned:    {stats['st_assigned']:,} ({stats['st_rate']}%)")
    print(f"   O assigned:     {stats['o_assigned']:,} ({stats['o_rate']}%)")
    print(f"   Unique STs/Os:  {stats['unique_sts']:,} / {stats['unique_os']:,}")
    print(f"   Top ST / O:     {stats['top_st']} ({stats['top_st_count']:,}) / {stats['top_o']} ({stats['top_o_count']:,})")
    print(f"   Top combo:      {stats['top_combo']} ({stats['top_combo_count']:,})")
    print(f"   High-risk:      {stats['high_risk']:,}")

    print("🎨 Building HTML...")
    build_html(rows, stats, matrix, out_path)
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
