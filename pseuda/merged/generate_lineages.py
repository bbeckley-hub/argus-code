#!/usr/bin/env python3
"""
generate_lineages.py — PSEUDA Lineage Explorer (ST Clone Catalogue, v1).

P. aeruginosa has NO validated international-clone scheme in PSEUDA yet.
So this page inverts the SAURUS/ABYSS pattern: the catalogue is fully
data-derived, with the top-50 Pasteur sequence types (by genome count)
as the lineage units — and every card says plainly that these are
data-derived groupings, NOT validated clones, with no backing references.

Per-ST card (e.g. ST235):
  * genome count + share of the typed dataset
  * PAST O-serotype distribution (O6 / O11 highlighted)
  * top isolation sources, countries, continents
  * genomes-per-year mini histogram (pure CSS)
  * acquired determinants: top AMR genes, virulence factors, plasmid
    replicons observed among that ST's genomes
  * client-side exports: accessions .txt, O-serotype counts .csv,
    gene counts .csv

ST_ANNOTATIONS below is the future-curation overlay (same pattern as the
ABYSS IC_ANNOTATIONS dict): add validated aliases / notes / references
there and the cards upgrade in place — counts stay data-derived.

Reads:   merged/mlst_all.tsv, past_all.tsv, metadata.tsv,
         amr_all.tsv, vir_all.tsv, plasmid_all.tsv  (each optional)
Writes:  docs/lineages.html  (self-contained: no chart library, no fetch)

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import re
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# =========================================================================
# CONFIG
# =========================================================================
ROOT = Path(__file__).resolve().parent.parent
MERGED = ROOT / "merged"
DOCS = ROOT / "docs"

PAGE_ACCENT = "#06b6d4"          # color law: cyan everywhere ...
GOLD = "#d4af37"                 # ... gold ONLY for the ARGUS family mention

TOP_N_DEFAULT = 50               # clones shown (CLI --top)

# chip budgets (collapsed / expanded share the same stored list)
TOP_OTYPES   = 16
TOP_SOURCES  = 16
TOP_COUNTRIES= 20
TOP_CONTS    = 8
TOP_AMR      = 24
TOP_VIR      = 24
TOP_REP      = 16

NA = "\N{EM DASH}"

NULL_SET = {
    "", NA, "NA", "ND", "not collected", "not provided", "missing",
    "unknown", "na", "n/a", "none", "not applicable", "Not Assigned",
}

# Future-curation overlay. Example:
# ST_ANNOTATIONS = {
#     "ST235": {"aliases": ["Global Clone 235"],
#               "brief": "Dominant MDR lineage in this dataset."},
# }
ST_ANNOTATIONS = {}

GENE_FILES = [
    ("amr",     "amr_all.tsv",     "AMR genes"),
    ("vir",     "vir_all.tsv",     "Virulence factors"),
    ("rep",     "plasmid_all.tsv", "Plasmid replicons"),
]

# O6 / O11 are the vaccine-target serotypes (semantic colors, allowed)
OTYPE_COLORS = {"O6": "#dc2626", "O11": "#f97316"}


# =========================================================================
# HELPERS  (THE BETTER WAY: junk never enters counters)
# =========================================================================
def _top(counter, n):
    """Deterministic top-N: count desc, then label asc. Never most_common()."""
    return sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))[:n]


def norm_acc(raw):
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


def clean_st(raw):
    """Well-formed ST tokens only: '235' / 'ST235' -> 'ST235'; junk -> ''."""
    s = str(raw or "").strip()
    m = re.fullmatch(r"(?:ST)?(\d+)", s, re.IGNORECASE)
    return ("ST" + m.group(1)) if m else ""


def clean_o(raw):
    """Well-formed O tokens only: '6' / 'O6' -> 'O6'; junk -> ''."""
    s = str(raw or "").strip()
    m = re.fullmatch(r"O?(\d+)", s, re.IGNORECASE)
    return ("O" + m.group(1)) if m else ""


def clean_str(raw):
    s = str(raw or "").strip()
    if s in NULL_SET:
        return None
    return s


def clean_year(raw):
    s = str(raw or "").strip()
    if s.isdigit() and 1900 <= int(s) <= datetime.now().year:
        return s
    return None


def st_num(st):
    return int(st[2:]) if st.startswith("ST") and st[2:].isdigit() else 99999


# =========================================================================
# COUNTRY -> CONTINENT  (injected verbatim from generate_geography.py)
# =========================================================================
CONTINENT = CONTINENT = {"Algeria": "Africa", "Angola": "Africa", "Benin": "Africa", "Botswana": "Africa", "Burkina Faso": "Africa", "Burundi": "Africa", "Cameroon": "Africa", "Cape Verde": "Africa", "Central African Republic": "Africa", "Chad": "Africa", "Comoros": "Africa", "Congo": "Africa", "DR Congo": "Africa", "Democratic Republic of the Congo": "Africa", "Djibouti": "Africa", "Egypt": "Africa", "Equatorial Guinea": "Africa", "Eritrea": "Africa", "Eswatini": "Africa", "Ethiopia": "Africa", "Gabon": "Africa", "Gambia": "Africa", "Ghana": "Africa", "Guinea": "Africa", "Guinea-Bissau": "Africa", "Ivory Coast": "Africa", "Côte d'Ivoire": "Africa", "Kenya": "Africa", "Lesotho": "Africa", "Liberia": "Africa", "Libya": "Africa", "Madagascar": "Africa", "Malawi": "Africa", "Mali": "Africa", "Mauritania": "Africa", "Mauritius": "Africa", "Morocco": "Africa", "Mozambique": "Africa", "Namibia": "Africa", "Niger": "Africa", "Nigeria": "Africa", "Rwanda": "Africa", "Senegal": "Africa", "Seychelles": "Africa", "Sierra Leone": "Africa", "Somalia": "Africa", "South Africa": "Africa", "South Sudan": "Africa", "Sudan": "Africa", "Tanzania": "Africa", "Togo": "Africa", "Tunisia": "Africa", "Uganda": "Africa", "Zambia": "Africa", "Zimbabwe": "Africa", "Afghanistan": "Asia", "Armenia": "Asia", "Azerbaijan": "Asia", "Bahrain": "Asia", "Bangladesh": "Asia", "Bhutan": "Asia", "Brunei": "Asia", "Cambodia": "Asia", "China": "Asia", "Cyprus": "Asia", "Georgia": "Asia", "Hong Kong": "Asia", "India": "Asia", "Indonesia": "Asia", "Iran": "Asia", "Iraq": "Asia", "Israel": "Asia", "Japan": "Asia", "Jordan": "Asia", "Kazakhstan": "Asia", "Kuwait": "Asia", "Kyrgyzstan": "Asia", "Laos": "Asia", "Lebanon": "Asia", "Macau": "Asia", "Malaysia": "Asia", "Maldives": "Asia", "Mongolia": "Asia", "Myanmar": "Asia", "Nepal": "Asia", "North Korea": "Asia", "Oman": "Asia", "Pakistan": "Asia", "Palestine": "Asia", "Philippines": "Asia", "Qatar": "Asia", "Saudi Arabia": "Asia", "Singapore": "Asia", "South Korea": "Asia", "Sri Lanka": "Asia", "Syria": "Asia", "Taiwan": "Asia", "Tajikistan": "Asia", "Thailand": "Asia", "Timor-Leste": "Asia", "Turkey": "Asia", "Turkmenistan": "Asia", "United Arab Emirates": "Asia", "Uzbekistan": "Asia", "Vietnam": "Asia", "Yemen": "Asia", "Albania": "Europe", "Andorra": "Europe", "Austria": "Europe", "Belarus": "Europe", "Belgium": "Europe", "Bosnia and Herzegovina": "Europe", "Bulgaria": "Europe", "Croatia": "Europe", "Czechia": "Europe", "Denmark": "Europe", "Estonia": "Europe", "Finland": "Europe", "France": "Europe", "Germany": "Europe", "Greece": "Europe", "Hungary": "Europe", "Iceland": "Europe", "Ireland": "Europe", "Italy": "Europe", "Kosovo": "Europe", "Latvia": "Europe", "Liechtenstein": "Europe", "Lithuania": "Europe", "Luxembourg": "Europe", "Malta": "Europe", "Moldova": "Europe", "Monaco": "Europe", "Montenegro": "Europe", "Netherlands": "Europe", "North Macedonia": "Europe", "Norway": "Europe", "Poland": "Europe", "Portugal": "Europe", "Romania": "Europe", "Russia": "Europe", "San Marino": "Europe", "Serbia": "Europe", "Slovakia": "Europe", "Slovenia": "Europe", "Spain": "Europe", "Sweden": "Europe", "Switzerland": "Europe", "Ukraine": "Europe", "United Kingdom": "Europe", "Vatican City": "Europe", "Antigua and Barbuda": "North America", "Bahamas": "North America", "Barbados": "North America", "Belize": "North America", "Canada": "North America", "Costa Rica": "North America", "Cuba": "North America", "Dominica": "North America", "Dominican Republic": "North America", "El Salvador": "North America", "Grenada": "North America", "Guatemala": "North America", "Haiti": "North America", "Honduras": "North America", "Jamaica": "North America", "Mexico": "North America", "Nicaragua": "North America", "Panama": "North America", "Puerto Rico": "North America", "Saint Kitts and Nevis": "North America", "Saint Lucia": "North America", "Trinidad and Tobago": "North America", "United States": "North America", "Argentina": "South America", "Bolivia": "South America", "Brazil": "South America", "Chile": "South America", "Colombia": "South America", "Ecuador": "South America", "Guyana": "South America", "Paraguay": "South America", "Peru": "South America", "Suriname": "South America", "Uruguay": "South America", "Venezuela": "South America", "Australia": "Oceania", "Fiji": "Oceania", "Kiribati": "Oceania", "Marshall Islands": "Oceania", "Micronesia": "Oceania", "Nauru": "Oceania", "New Zealand": "Oceania", "Palau": "Oceania", "Papua New Guinea": "Oceania", "Samoa": "Oceania", "Solomon Islands": "Oceania", "Tonga": "Oceania", "Tuvalu": "Oceania", "Vanuatu": "Oceania"}


# =========================================================================
# LOADERS
# =========================================================================
def load_csv(path):
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_typing(mlst_rows, past_rows):
    st_map, o_map = {}, {}
    for r in mlst_rows:
        acc = norm_acc(r.get("accession"))
        if acc and acc not in st_map:
            st_map[acc] = clean_st(r.get("ST"))
    for r in past_rows:
        acc = norm_acc(r.get("accession"))
        if acc and acc not in o_map:
            o_map[acc] = clean_o(r.get("O_Serotype"))
    return st_map, o_map


def load_metadata(rows):
    meta = {}
    for r in rows:
        acc = norm_acc(r.get("accession"))
        if not acc:
            continue
        meta[acc] = {
            "country": clean_str(r.get("country")),
            "source":  clean_str(r.get("source")),
            "year":    clean_year(r.get("year")),
        }
    return meta


def load_genes(path):
    """acc -> set of gene names (one row per hit; duplicates collapse)."""
    genes = defaultdict(set)
    if not path.exists():
        return genes
    for r in load_csv(path):
        acc = norm_acc(r.get("accession"))
        g = str(r.get("gene") or "").strip()
        if acc and g and g not in NULL_SET:
            genes[acc].add(g)
    return genes


# =========================================================================
# AGGREGATE
# =========================================================================
def aggregate(mlst_rows, past_rows, meta_rows, gene_maps, top_n):
    st_map, o_map = load_typing(mlst_rows, past_rows)
    meta = load_metadata(meta_rows)

    # per-accession profile
    accs = {}
    for acc, st in st_map.items():
        if st:
            accs.setdefault(acc, {})["st"] = st
    for acc, o in o_map.items():
        if o:
            accs.setdefault(acc, {})["o"] = o
    for acc, m in meta.items():
        info = accs.setdefault(acc, {})
        if m["country"]:
            info["country"] = m["country"]
            info["cont"] = CONTINENT.get(m["country"], "Unknown")
        if m["source"]:
            info["source"] = m["source"]
        if m["year"]:
            info["year"] = m["year"]

    st_counter = Counter(i["st"] for i in accs.values() if "st" in i)
    typed_total = sum(st_counter.values())
    top_sts = _top(st_counter, top_n)
    top_set = {st for st, _ in top_sts}

    st_to_accs = defaultdict(list)
    for acc, i in accs.items():
        if i.get("st") in top_set:
            st_to_accs[i["st"]].append(acc)

    records = []
    for st, n in top_sts:
        acc_list = sorted(st_to_accs.get(st, []))
        o_c, src_c, ctry_c, cont_c, year_c = Counter(), Counter(), Counter(), Counter(), Counter()
        amr_c, vir_c, rep_c = Counter(), Counter(), Counter()
        gene_counters = {"amr": amr_c, "vir": vir_c, "rep": rep_c}

        for acc in acc_list:
            i = accs[acc]
            if "o" in i:
                o_c[i["o"]] += 1
            if "country" in i:
                ctry_c[i["country"]] += 1
            if "cont" in i:
                cont_c[i["cont"]] += 1
            if "source" in i:
                src_c[i["source"]] += 1
            if "year" in i:
                year_c[i["year"]] += 1
            for key, gmap in zip(("amr", "vir", "rep"), gene_maps):
                gset = gmap.get(acc)
                if gset:
                    gene_counters[key].update(gset)

        ann = ST_ANNOTATIONS.get(st, {})
        top_o = _top(o_c, 1)
        dom_o = (top_o[0][0], round(top_o[0][1] / sum(o_c.values()) * 100, 1)) if top_o else ("", 0.0)
        years_sorted = sorted(year_c.items())

        records.append({
            "st":         st,
            "n":          n,
            "share":      round(n / typed_total * 100, 1) if typed_total else 0.0,
            "aliases":    ann.get("aliases", []),
            "brief":      ann.get("brief", ""),
            "otypes":     _top(o_c, TOP_OTYPES),
            "n_otypes":   len(o_c),
            "dom_o":      dom_o[0],
            "dom_o_pct":  dom_o[1],
            "sources":    _top(src_c, TOP_SOURCES),
            "n_sources":  len(src_c),
            "countries":  _top(ctry_c, TOP_COUNTRIES),
            "n_countries": len(ctry_c),
            "conts":      _top(cont_c, TOP_CONTS),
            "years":      years_sorted,
            "year_min":   years_sorted[0][0] if years_sorted else "",
            "year_max":   years_sorted[-1][0] if years_sorted else "",
            "amr":        _top(amr_c, TOP_AMR),
            "n_amr":      len(amr_c),
            "vir":        _top(vir_c, TOP_VIR),
            "n_vir":      len(vir_c),
            "rep":        _top(rep_c, TOP_REP),
            "n_rep":      len(rep_c),
        })

    stats = {
        "total":       len(meta_rows),
        "n_typed":     typed_total,
        "n_unique":    len(st_counter),
        "n_clones":    len(records),
        "top_st":      records[0]["st"] if records else NA,
        "top_st_n":    records[0]["n"] if records else 0,
        "top_st_pct":  records[0]["share"] if records else 0.0,
    }
    accs_by_st = {r["st"]: st_to_accs.get(r["st"], []) for r in records}
    return records, stats, accs_by_st


# =========================================================================
# CSS  (page-specific; chrome comes from CSS_BASE)
# =========================================================================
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

CSS_LIN = """
main { max-width: 1500px; margin: 0 auto; padding: 24px 32px 60px; }

.controls { background: var(--card); border-radius: 12px; padding: 16px 20px;
    border: 1px solid var(--border); box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    margin-bottom: 22px; display: flex; flex-wrap: wrap; gap: 12px; align-items: center; }
.search-wrap { position: relative; flex: 1; min-width: 260px; }
.search-wrap input { width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none; }
.search-wrap input:focus { border-color: #06b6d4; box-shadow: 0 0 0 3px rgba(6,182,212,0.15); }
.search-wrap::before { content: '\\1F50D'; position: absolute; left: 14px; top: 50%;
    transform: translateY(-50%); opacity: 0.6; }
.filter-label { display: flex; flex-direction: column; gap: 4px;
    font-size: 0.72em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.4px; }
.filter-select { padding: 9px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.9em; font-family: inherit; color: var(--text);
    min-width: 150px; cursor: pointer; outline: none; }
.filter-select:focus { border-color: #06b6d4; }
.result-count { font-size: 0.85em; color: var(--muted); font-weight: 700; margin-left: auto; }

.lineage-grid { display: grid;
    grid-template-columns: repeat(auto-fill, minmax(400px, 1fr)); gap: 18px; }
.card { background: var(--card); border-radius: 14px;
    border: 1px solid var(--border); overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); transition: all 0.2s; }
.card:hover { box-shadow: 0 8px 24px rgba(0,0,0,0.1); transform: translateY(-2px); }

.card-head { padding: 16px 18px 12px; display: flex; align-items: flex-start; gap: 12px;
    border-bottom: 1px solid var(--border);
    background: linear-gradient(135deg, #ecfeff 0%, #ffffff 100%);
    cursor: pointer; user-select: none; }
.card-head:hover { background: linear-gradient(135deg, #cffafe 0%, #ecfeff 100%); }
.st-badge { display: inline-flex; align-items: center; justify-content: center;
    padding: 6px 12px; border-radius: 8px; font-weight: 900; font-size: 0.95em;
    font-family: 'SF Mono', Monaco, monospace; white-space: nowrap;
    background: #06b6d4; color: white; flex-shrink: 0; }
.card-title { flex: 1; }
.card-name { font-weight: 800; color: var(--navy); font-size: 1.05em; line-height: 1.2; }
.card-sub { font-size: 0.82em; color: var(--muted); margin-top: 3px; font-weight: 600; }
.card-n { font-size: 1.35em; font-weight: 900; color: #06b6d4;
    font-family: 'SF Mono', Monaco, monospace; text-align: right; flex-shrink: 0; line-height: 1; }
.card-n-lbl { font-size: 0.65em; color: var(--muted); text-transform: uppercase;
    letter-spacing: 0.5px; font-weight: 700; text-align: right; margin-top: 2px; }

.card-share { height: 6px; background: #e2e8f0; border-radius: 3px;
    overflow: hidden; margin: 0 18px 4px; }
.card-share .fill { height: 100%; border-radius: 3px;
    background: linear-gradient(90deg, #06b6d4, #22d3ee); }
.share-lbl { font-size: 0.68em; color: var(--muted); font-weight: 700;
    text-align: right; padding: 0 18px 8px; }

.card-body { padding: 14px 18px; }
.badges { display: flex; flex-wrap: wrap; gap: 5px; margin-bottom: 12px; }
.badge { display: inline-block; padding: 3px 10px; border-radius: 10px;
    font-size: 0.75em; font-weight: 700; letter-spacing: 0.2px; }
.badge.alias { background: #06b6d4; color: white; }
.badge.unvalidated { background: #fef3c7; color: #92400e; }

.summary-row { font-size: 0.88em; color: #475569; margin-bottom: 12px;
    display: flex; flex-wrap: wrap; gap: 14px; }
.summary-row span strong { color: #155e75; font-weight: 800;
    font-family: 'SF Mono', Monaco, monospace; }

.detail-label { font-size: 0.72em; font-weight: 800; color: var(--muted);
    text-transform: uppercase; letter-spacing: 0.5px; margin-bottom: 6px; }
.detail-section { margin: 12px 0; padding-top: 10px; border-top: 1px dashed var(--border); }
.detail-text { font-size: 0.88em; color: #475569; line-height: 1.55; }

.tag-list { display: flex; flex-wrap: wrap; gap: 4px; }
.tag { display: inline-block; padding: 2px 8px; border-radius: 8px;
    background: #f1f5f9; color: #334155;
    font-size: 0.75em; font-weight: 600;
    font-family: 'SF Mono', Monaco, monospace; }
.tag .n { opacity: 0.65; margin-left: 3px; }
.tag.otype { background: #cffafe; color: #155e75; }
.tag.o6  { background: #fee2e2; color: #991b1b; font-weight: 800; }
.tag.o11 { background: #ffedd5; color: #9a3412; font-weight: 800; }
.tag.amr { background: #fee2e2; color: #991b1b; }
.tag.vir { background: #ede9fe; color: #5b21b6; }
.tag.rep { background: #ccfbf1; color: #115e59; }
.tag.src { background: #dcfce7; color: #166534; }
.tag.geo { background: #fef3c7; color: #78350f; }
.tag.cont { background: #fde68a; color: #78350f; }
.tag.more { background: #e2e8f0; color: #475569; }

.mini-hist { display: flex; align-items: flex-end; gap: 2px; height: 44px; }
.mini-hist .bh { flex: 1 0 auto; min-width: 5px; max-width: 26px;
    background: #06b6d4; border-radius: 2px 2px 0 0; opacity: 0.85;
    transition: opacity 0.15s; }
.mini-hist .bh:hover { opacity: 1; background: #0891b2; }
.hist-range { font-size: 0.72em; color: var(--muted); margin-top: 4px; font-weight: 600; }

.expand-btn { display: block; width: 100%; padding: 8px;
    background: transparent; border: none; border-top: 1px solid var(--border);
    color: #0891b2; font-weight: 700; font-size: 0.82em;
    cursor: pointer; font-family: inherit; transition: background 0.15s; }
.expand-btn:hover { background: #ecfeff; }
.card-expanded { display: none; }
.card.expanded .card-expanded { display: block; }
.card.expanded .expand-btn::after { content: ' \\25B2'; }
.card:not(.expanded) .expand-btn::after { content: ' \\25BC'; }

.export-row { display: flex; gap: 8px; flex-wrap: wrap; }
.export-btn { display: inline-block; padding: 6px 14px; border-radius: 8px;
    background: #06b6d4; color: white; text-decoration: none;
    font-size: 0.82em; font-weight: 700; border: none; cursor: pointer;
    font-family: inherit; transition: all 0.15s; }
.export-btn.gene-export { background: #0891b2; }
.export-btn.otype-export { background: #155e75; }
.export-btn:hover { transform: translateY(-1px);
    box-shadow: 0 4px 12px rgba(6,182,212,0.35); }
.export-btn:disabled { opacity: 0.4; cursor: not-allowed; }

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted);
    grid-column: 1/-1; }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }

@media (max-width: 900px) {
    .lineage-grid { grid-template-columns: 1fr; }
}
@media (max-width: 700px) {
    main { padding: 20px 16px 40px; }
}
"""


# =========================================================================
# JS
# =========================================================================
JS = r"""
const RECORDS = __RECORDS__;
const ACCESSIONS = __ACCESSIONS__;
const STATS = __STATS__;

function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

function chips(entries, cls, max) {
    if (!entries || !entries.length) return '';
    const shown = entries.slice(0, max);
    const extra = entries.length - shown.length;
    let html = shown.map(function(e) {
        const label = String(e[0]);
        let klass = cls;
        if (cls === 'otype') {
            if (label === 'O6') klass = 'o6';
            else if (label === 'O11') klass = 'o11';
        }
        return '<span class="tag ' + klass + '">' + esc(label) +
               '<span class="n">' + e[1].toLocaleString() + '</span></span>';
    }).join('');
    if (extra > 0) {
        html += '<span class="tag more">+' + extra + ' more</span>';
    }
    return html;
}

function miniHist(years) {
    if (!years || !years.length) return '';
    const maxC = Math.max.apply(null, years.map(function(e) { return e[1]; }));
    const bars = years.map(function(e) {
        const h = Math.max(6, Math.round(e[1] / maxC * 40));
        return '<div class="bh" style="height:' + h + 'px;" title="' +
               esc(e[0]) + ': ' + e[1].toLocaleString() + '"></div>';
    }).join('');
    return '<div class="mini-hist">' + bars + '</div>' +
           '<div class="hist-range">' + esc(years[0][0]) + ' → ' +
           esc(years[years.length - 1][0]) + ' · ' +
           years.length + ' year' + (years.length === 1 ? '' : 's') + '</div>';
}

function download(name, text, mime) {
    const blob = new Blob([text], { type: mime || 'text/plain' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = name; a.click();
    URL.revokeObjectURL(url);
}

window.toggleCard = function(head) {
    const card = head.parentNode;
    card.classList.toggle('expanded');
    const btn = card.querySelector('.expand-btn');
    btn.textContent = card.classList.contains('expanded') ? 'Hide details' : 'Show all details';
};

function renderCard(e) {
    const n = e.n || 0;
    const yearRange = (e.year_min && e.year_max) ? e.year_min + '–' + e.year_max : '—';

    const summary = '<div class="summary-row">' +
        '<span><strong>' + e.n_otypes + '</strong> O-serotypes</span>' +
        '<span><strong>' + e.n_sources + '</strong> sources</span>' +
        '<span><strong>' + e.n_countries + '</strong> countries</span>' +
        '<span><strong>' + e.n_amr + '</strong> AMR genes</span>' +
        '<span><strong>' + e.n_vir + '</strong> VF genes</span>' +
        '<span><strong>' + e.n_rep + '</strong> replicons</span>' +
        '<span>Years <strong>' + esc(yearRange) + '</strong></span>' +
    '</div>';

    const domO = e.dom_o
        ? '<span class="badge unvalidated">Dominant: ' + esc(e.dom_o) + ' · ' +
          e.dom_o_pct + '% of serotyped</span>'
        : '';

    const aliasBadges = (e.aliases || []).length
        ? e.aliases.map(function(a) {
              return '<span class="badge alias">' + esc(a) + '</span>';
          }).join('')
        : '';

    const oCollapsed = e.otypes.length
        ? '<div class="detail-label">Top PAST O-serotypes</div>' +
          '<div class="tag-list">' + chips(e.otypes, 'otype', 4) + '</div>'
        : '';

    const oSection = e.otypes.length
        ? '<div class="detail-section"><div class="detail-label">PAST O-serotypes (' +
          e.n_otypes + ' distinct)</div><div class="tag-list">' +
          chips(e.otypes, 'otype', 20) + '</div></div>'
        : '';

    const srcSection = e.sources.length
        ? '<div class="detail-section"><div class="detail-label">Isolation sources</div>' +
          '<div class="tag-list">' + chips(e.sources, 'src', 16) + '</div></div>'
        : '';

    const geoSection = e.countries.length
        ? '<div class="detail-section"><div class="detail-label">Countries</div>' +
          '<div class="tag-list">' + chips(e.countries, 'geo', 20) + '</div></div>'
        : '';

    const contSection = e.conts.length
        ? '<div class="detail-section"><div class="detail-label">Continents</div>' +
          '<div class="tag-list">' + chips(e.conts, 'cont', 8) + '</div></div>'
        : '';

    const histSection = (e.years && e.years.length)
        ? '<div class="detail-section"><div class="detail-label">Genomes per year</div>' +
          miniHist(e.years) + '</div>'
        : '';

    const amrSection = e.amr.length
        ? '<div class="detail-section"><div class="detail-label">AMR genes observed (' +
          e.n_amr + ' distinct)</div><div class="tag-list">' +
          chips(e.amr, 'amr', 24) + '</div></div>'
        : '';

    const virSection = e.vir.length
        ? '<div class="detail-section"><div class="detail-label">Virulence factors observed (' +
          e.n_vir + ' distinct)</div><div class="tag-list">' +
          chips(e.vir, 'vir', 24) + '</div></div>'
        : '';

    const repSection = e.rep.length
        ? '<div class="detail-section"><div class="detail-label">Plasmid replicons observed (' +
          e.n_rep + ' distinct)</div><div class="tag-list">' +
          chips(e.rep, 'rep', 16) + '</div></div>'
        : '';

    const brief = e.brief
        ? '<div class="detail-section"><div class="detail-label">Curated note</div>' +
          '<div class="detail-text">' + esc(e.brief) + '</div></div>'
        : '';

    const exports = '<div class="export-row">' +
        '<button class="export-btn" data-st="' + esc(e.st) + '" data-kind="accs">🧬 Export ' +
            n.toLocaleString() + ' accessions</button>' +
        (e.otypes.length
            ? '<button class="export-btn otype-export" data-st="' + esc(e.st) +
              '" data-kind="otype">★ Export O-serotypes</button>'
            : '') +
        (e.amr.length || e.vir.length || e.rep.length
            ? '<button class="export-btn gene-export" data-st="' + esc(e.st) +
              '" data-kind="genes">🧪 Export genes</button>'
            : '') +
    '</div>';

    return '<div class="card" data-st="' + esc(e.st) + '" data-n="' + n + '">' +
        '<div class="card-head" onclick="toggleCard(this)">' +
            '<span class="st-badge">' + esc(e.st) + '</span>' +
            '<div class="card-title">' +
                '<div class="card-name">' + esc(e.st) + '</div>' +
                '<div class="card-sub">Pasteur MLST · data-derived clone</div>' +
            '</div>' +
            '<div>' +
                '<div class="card-n">' + n.toLocaleString() + '</div>' +
                '<div class="card-n-lbl">genomes</div>' +
            '</div>' +
        '</div>' +
        '<div class="card-share"><div class="fill" style="width:' +
            (e.share || 0) + '%;"></div></div>' +
        '<div class="share-lbl">' + (e.share || 0) + '% of ST-typed dataset</div>' +
        '<div class="card-body">' +
            ((aliasBadges || domO) ? '<div class="badges">' + aliasBadges + domO + '</div>' : '') +
            summary +
            oCollapsed +
            '<div class="card-expanded">' +
                oSection +
                srcSection +
                geoSection +
                contSection +
                histSection +
                amrSection +
                virSection +
                repSection +
                brief +
                '<div class="detail-section">' + exports + '</div>' +
            '</div>' +
        '</div>' +
        '<button class="expand-btn" onclick="toggleCard(this.parentNode.querySelector(\'.card-head\'))">Show all details</button>' +
    '</div>';
}

function renderStats() {
    const el = document.getElementById('stat-row');
    if (!el) return; // stat cards are baked into the header at build time
    const cards = [
        { v: STATS.total.toLocaleString(),     l: 'Total Genomes' },
        { v: STATS.n_typed.toLocaleString(),   l: 'ST-Typed Genomes' },
        { v: STATS.n_unique.toLocaleString(),  l: 'Unique STs' },
        { v: STATS.n_clones.toLocaleString(),  l: 'Clones Shown' },
        { v: STATS.top_st,                     l: 'Top Clone' },
        { v: STATS.top_st_pct + '%',           l: 'Top Clone Share' },
    ];
    el.innerHTML = cards.map(function(c) {
        return '<div class="stat-card"><div class="value">' + esc(String(c.v)) +
               '</div><div class="label">' + esc(c.l) + '</div></div>';
    }).join('');
}

function applyFilters() {
    const term = (document.getElementById('search').value || '').toLowerCase().trim();
    const sort = document.getElementById('sort').value;

    let list = RECORDS.filter(function(e) {
        if (!term) return true;
        const hay = (e.st + ' ' + (e.aliases || []).join(' ') + ' ' +
            (e.otypes || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
            (e.sources || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
            (e.countries || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
            (e.amr || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
            (e.vir || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
            (e.rep || []).map(function(x) { return x[0]; }).join(' ')).toLowerCase();
        return hay.indexOf(term) !== -1;
    });

    list.sort(function(a, b) {
        if (sort === 'st') return stNum(a.st) - stNum(b.st);
        if (sort === 'otypes') return b.n_otypes - a.n_otypes;
        if (sort === 'amr') return b.n_amr - a.n_amr;
        return b.n - a.n;
    });

    const grid = document.getElementById('grid');
    if (list.length === 0) {
        grid.innerHTML = '<div class="empty-state"><div class="icon">🔍</div>' +
                         '<div>No clones match your search</div></div>';
    } else {
        grid.innerHTML = list.map(renderCard).join('');
        grid.querySelectorAll('.export-btn[data-st]').forEach(function(b) {
            b.addEventListener('click', function(ev) {
                ev.stopPropagation();
                const st = b.dataset.st;
                const rec = RECORDS.find(function(r) { return r.st === st; });
                if (!rec) return;
                if (b.dataset.kind === 'otype') {
                    const lines = ['ST\tO_serotype\tgenomes'];
                    rec.otypes.forEach(function(x) {
                        lines.push(st + '\t' + x[0] + '\t' + x[1]);
                    });
                    download('pseuda_' + st + '_oserotypes.csv', lines.join('\n'), 'text/csv');
                } else if (b.dataset.kind === 'genes') {
                    const lines = ['ST\tlayer\tgene\tgenomes'];
                    [['AMR', rec.amr], ['VF', rec.vir], ['replicon', rec.rep]].forEach(function(p) {
                        p[1].forEach(function(x) {
                            lines.push(st + '\t' + p[0] + '\t' + x[0] + '\t' + x[1]);
                        });
                    });
                    download('pseuda_' + st + '_genes.csv', lines.join('\n'), 'text/csv');
                } else {
                    const accs = ACCESSIONS[st] || [];
                    if (!accs.length) return;
                    download('pseuda_' + st + '_accessions.txt', accs.join('\n'), 'text/plain');
                }
            });
        });
    }
    document.getElementById('result-count').textContent =
        list.length + ' of ' + RECORDS.length + ' clones shown';
}

function stNum(st) {
    const m = String(st).match(/^ST(\d+)$/);
    return m ? parseInt(m[1], 10) : 99999;
}

document.getElementById('search').addEventListener('input', function() {
    clearTimeout(window._t);
    window._t = setTimeout(applyFilters, 150);
});
document.getElementById('sort').addEventListener('change', applyFilters);

try {
    renderStats();
    applyFilters();
} catch (err) {
    document.getElementById('grid').innerHTML =
        '<div class="empty-state"><div class="icon">⚠️</div><div>Render error: ' +
        esc(err.message) + '</div></div>';
    console.error(err);
}
"""


# =========================================================================
# HTML
# =========================================================================
HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Lineage Explorer — PSEUDA</title>
<meta name="description" content="Data-derived catalogue of the major Pseudomonas aeruginosa Pasteur sequence types with live PSEUDA genome counts, PAST O-serotypes, geography and acquired-gene profiles.">
<style>
__CSS_BASE__
__CSS_LIN__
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
        <a href="statistics.html">Statistics</a>
        <a href="lineages.html" class="active">Lineages</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="eyebrow">ST CLONE CATALOGUE · DATA-DERIVED · NOT VALIDATED</div>
        <h1>🧬 Lineage Explorer</h1>
        <div class="subtitle">The __NCLONES__ most common Pasteur sequence types in PSEUDA, each with its PAST
        serotype profile, geography and acquired-gene repertoire — computed live from the merged typing tables.</div>
        <div class="stat-row">
            <div class="stat-card"><div class="value">__TOTAL__</div><div class="label">Total Genomes</div></div>
            <div class="stat-card"><div class="value">__NTYPED__</div><div class="label">ST-Typed Genomes</div></div>
            <div class="stat-card"><div class="value">__NUNIQ__</div><div class="label">Unique STs</div></div>
            <div class="stat-card highlight"><div class="value">__NCLONES__</div><div class="label">Clones Shown (top __NTOPVAL__)</div></div>
            <div class="stat-card"><div class="value">__TOPST__</div><div class="label">Top Clone (__TOPSTN__ genomes)</div></div>
            <div class="stat-card"><div class="value">__TOPSTPCT__%</div><div class="label">Top Clone Share</div></div>
        </div>
    </div>
</header>

<main>

    <div class="controls">
        <div class="search-wrap">
            <input type="text" id="search" placeholder="Search by ST, O-serotype, country, source or gene (e.g. ST235, O11, blaPDC, exoU)...">
        </div>
        <label class="filter-label">
            <span>Sort</span>
            <select class="filter-select" id="sort">
                <option value="samples">By genome count</option>
                <option value="st">By ST number</option>
                <option value="otypes">By O-serotype diversity</option>
                <option value="amr">By AMR gene diversity</option>
            </select>
        </label>
        <span class="result-count" id="result-count"></span>
    </div>

    <div class="lineage-grid" id="grid"></div>

    <div class="note-block">
        <h3>⚠️ Read this first — these are NOT validated international clones</h3>
        <p>
            <em>P. aeruginosa</em> has no agreed IC-style clonal-complex scheme in PSEUDA yet.
            Every card on this page is a <strong>data-derived grouping</strong>: the genomes sharing a
            Pasteur MLST sequence type, computed live from the merged typing tables. Nothing is
            hand-curated and <strong>no backing references are attached</strong> — serotype and gene
            associations (e.g. the ST235–O11 pairing) are observations in this dataset, not lineage
            definitions. Please cite the typing layers, not "lineages", until curated annotations land.
        </p>
        <p style="margin-top:10px;">
            <strong>Methods:</strong> Pasteur MLST via
            <a href="https://pubmlst.org/organisms/pseudomonas-aeruginosa" target="_blank" rel="noopener">PubMLST</a>
            (PseudoScope calls) · PAST O-antigen serotyping · AMR genes via AMRFinderPlus +
            ABRicate (CARD, ResFinder, NCBI_AMR, MEGARes, ARG-ANNOT) · virulence factors via
            ABRicate/VFDB · plasmid replicons via PlasmidFinder. Per-clone exports (accessions,
            O-serotypes, genes) download straight from your browser.
        </p>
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

<script>
__JS__
</script>

</body>
</html>
"""


# =========================================================================
# BUILD
# =========================================================================
def _json(obj):
    '''Compact JSON; escape "<" (chr 92 + "u003c") so script-close can never occur.'''
    return json.dumps(obj, ensure_ascii=False, separators=(",", ":")) \
             .replace("<", chr(92) + "u003c")


def build_html(records, stats, accs_by_st, out_path):
    js = (JS
          .replace("__RECORDS__", _json([{k: v for k, v in r.items() if k != "accs"} for r in records]))
          .replace("__ACCESSIONS__", _json(accs_by_st))
          .replace("__STATS__", _json(stats)))
    assert "__RECORDS__" not in js and "__ACCESSIONS__" not in js and "__STATS__" not in js

    html = (HTML
            .replace("__CSS_BASE__", CSS_BASE)
            .replace("__CSS_LIN__", CSS_LIN)
            .replace("__JS__", js)
            .replace("__TOTAL__", f"{stats['total']:,}")
            .replace("__NTYPED__", f"{stats['n_typed']:,}")
            .replace("__NUNIQ__", f"{stats['n_unique']:,}")
            .replace("__NCLONES__", str(stats["n_clones"]))
            .replace("__NTOPVAL__", str(stats["n_clones"]))
            .replace("__TOPST__", stats["top_st"])
            .replace("__TOPSTN__", f"{stats['top_st_n']:,}")
            .replace("__TOPSTPCT__", str(stats["top_st_pct"]))
            .replace("__ACCENT__", PAGE_ACCENT))

    for ph in ("__CSS_BASE__", "__CSS_LIN__", "__JS__", "@@NAV@@", "@@FOOTER@@"):
        assert ph not in html, f"unreplaced placeholder {ph} in HTML"
    assert "__ACCENT__" not in html, "accent placeholder leaked"
    assert html.count('class="active"') == 1, "nav must have exactly one active link"
    assert html.count(GOLD) == 1, "gold must appear exactly once (ARGUS mention)"

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    print(f"   Page:              {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    return out_path


# =========================================================================
# MAIN
# =========================================================================
def main():
    ap = argparse.ArgumentParser(description="Generate the PSEUDA Lineage Explorer (v1)")
    ap.add_argument("--top", type=int, default=TOP_N_DEFAULT, help="Number of top STs to show")
    ap.add_argument("-o", "--output", default="lineages.html", help="Output HTML path")
    args = ap.parse_args()

    out_path = (Path(args.output) if Path(args.output).is_absolute()
                else (DOCS / args.output))
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("PSEUDA LINEAGE EXPLORER GENERATOR (v1)")
    print("=" * 60)

    print("📖 Loading data...")
    mlst_rows = load_csv(MERGED / "mlst_all.tsv")
    past_rows = load_csv(MERGED / "past_all.tsv")
    meta_rows = load_csv(MERGED / "metadata.tsv")
    print(f"   MLST:            {len(mlst_rows):,} rows")
    print(f"   PAST:            {len(past_rows):,} rows")
    print(f"   Metadata:        {len(meta_rows):,} rows")

    gene_maps = []
    for key, fname, label in GENE_FILES:
        gmap = load_genes(MERGED / fname)
        gene_maps.append(gmap)
        n_accs = len(gmap)
        n_genes = len(set().union(*gmap.values())) if gmap else 0
        print(f"   {label:<18} {n_accs:>7,} genomes · {n_genes:>5,} distinct ({fname})")

    print(f"\n🧬 Building top-{args.top} ST clone records...")
    records, stats, accs_by_st = aggregate(mlst_rows, past_rows, meta_rows, gene_maps, args.top)
    for r in records[:10]:
        print(f"   {r['st']:<8} n={r['n']:>7,}  O-types={r['n_otypes']:>3}  "
              f"AMR={r['n_amr']:>3}  VF={r['n_vir']:>3}  REP={r['n_rep']:>3}  "
              f"{r['year_min']}–{r['year_max']}")
    print(f"   Top clone:   {stats['top_st']} ({stats['top_st_n']:,} · {stats['top_st_pct']}%)")

    print("\n🎨 Building HTML...")
    build_html(records, stats, accs_by_st, out_path)
    print("✅ Done. Self-contained page — opens from file:// or any web server.")


if __name__ == "__main__":
    main()
