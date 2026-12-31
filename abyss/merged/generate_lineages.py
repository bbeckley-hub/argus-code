#!/usr/bin/env python3
"""
generate_lineages.py — ABYSS international clone catalogue (v2).

Fully data-driven: every count, ST, OXA variant, KL/OCL association, country,
year and ST-K:O class is extracted live from the ABYSS TSVs. No curated
lineage database is consulted (an IC_ANNOTATIONS overlay exists for future
curation).

v2 highlights (upgrades over v1):
  • Reads the NEW mlst_all.tsv schema (Accession, ST_pasteur, IC, OXA_variant,
    …) with automatic fallback to legacy column names AND legacy case
    ('accession' vs 'Accession')
  • Reads the NEW kaptive_all.tsv (Kaptive 3 — KL_locus/KL_name/…) with
    fallback to legacy capsule_all.tsv (KL_type/OCL_type)
  • Country / source / host / year now come from abyss_metadata.tsv (the new
    MLST table no longer carries them)
  • Signature ST-K:O combination classes per IC (fully typed genomes only)
  • Continent roll-up per IC + dataset-share bar on every card
  • Year mini-histogram on every card (pure CSS, no chart library)
  • Per-IC exports: accessions .txt AND ST-K:O class counts .csv

Reads:   mlst_all.tsv, kaptive_all.tsv (fallback capsule_all.tsv),
         abyss_metadata.tsv
Writes:  ../docs/lineages.html

Credits: Pasteur MLST via pubmlst.org · Capsule typing via
         github.com/klebgenomics/Kaptive

Author:  Brown Beckley — ABYSS (ARGUS family)
"""

import csv
import json
import re
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# ═══════════════════════════════════════════════════════════════════════════
# CONFIG
# ═══════════════════════════════════════════════════════════════════════════
MODULE_TITLE    = "International Clones"
MODULE_SUBTITLE = "IC1–IC12 catalogue — counts, STs, OXA variants, capsule and ST-K:O classes, all derived live from ABYSS data"
MODULE_ACCENT   = "#0d9488"
MLST_TSV        = "mlst_all.tsv"
KAPTIVE_TSV     = "kaptive_all.tsv"      # NEW schema (Kaptive 3)
CAPSULE_TSV     = "capsule_all.tsv"      # legacy fallback
METADATA_TSV    = "abyss_metadata.tsv"
OUT_HTML        = "../docs/lineages.html"
NA              = "—"

TOP_N_COLLAPSED  = 6
TOP_N_EXPANDED   = 30
TOP_N_KOMBI      = 8
TOP_N_CONT       = 8

# ─────────────────────────────────────────────────────────────────────────
# OPTIONAL ANNOTATION OVERLAY for future curation
# "IC2": {"aliases": ["Global Clone II"],
#         "brief": "Globally dominant carbapenem-resistant lineage."},
# ─────────────────────────────────────────────────────────────────────────
IC_ANNOTATIONS = {
    # "IC1": {"aliases": [], "brief": ""},
    # "IC2": {"aliases": ["Global Clone II"], "brief": ""},
}

IC_COLORS = {
    "IC1":  "#dc2626", "IC2":  "#991b1b", "IC3":  "#f59e0b",
    "IC4":  "#0891b2", "IC5":  "#7c3aed", "IC6":  "#ec4899",
    "IC7":  "#10b981", "IC8":  "#06b6d4", "IC9":  "#64748b",
    "IC10": "#a855f7", "IC11": "#f97316", "IC12": "#84cc16",
    "NOIC": "#94a3b8",
}

CONTINENT = {
    "Algeria":"Africa","Angola":"Africa","Benin":"Africa","Botswana":"Africa",
    "Burkina Faso":"Africa","Burundi":"Africa","Cameroon":"Africa",
    "Cape Verde":"Africa","Central African Republic":"Africa","Chad":"Africa",
    "Comoros":"Africa","Congo":"Africa","DR Congo":"Africa",
    "Democratic Republic of the Congo":"Africa","Djibouti":"Africa",
    "Egypt":"Africa","Equatorial Guinea":"Africa","Eritrea":"Africa",
    "Eswatini":"Africa","Ethiopia":"Africa","Gabon":"Africa","Gambia":"Africa",
    "Ghana":"Africa","Guinea":"Africa","Guinea-Bissau":"Africa",
    "Ivory Coast":"Africa","Côte d'Ivoire":"Africa","Kenya":"Africa",
    "Lesotho":"Africa","Liberia":"Africa","Libya":"Africa","Madagascar":"Africa",
    "Malawi":"Africa","Mali":"Africa","Mauritania":"Africa","Mauritius":"Africa",
    "Morocco":"Africa","Mozambique":"Africa","Namibia":"Africa","Niger":"Africa",
    "Nigeria":"Africa","Rwanda":"Africa","Senegal":"Africa","Seychelles":"Africa",
    "Sierra Leone":"Africa","Somalia":"Africa","South Africa":"Africa",
    "South Sudan":"Africa","Sudan":"Africa","Tanzania":"Africa","Togo":"Africa",
    "Tunisia":"Africa","Uganda":"Africa","Zambia":"Africa","Zimbabwe":"Africa",
    "Afghanistan":"Asia","Armenia":"Asia","Azerbaijan":"Asia","Bahrain":"Asia",
    "Bangladesh":"Asia","Bhutan":"Asia","Brunei":"Asia","Cambodia":"Asia",
    "China":"Asia","Cyprus":"Asia","Georgia":"Asia","Hong Kong":"Asia",
    "India":"Asia","Indonesia":"Asia","Iran":"Asia","Iraq":"Asia",
    "Israel":"Asia","Japan":"Asia","Jordan":"Asia","Kazakhstan":"Asia",
    "Kuwait":"Asia","Kyrgyzstan":"Asia","Laos":"Asia","Lebanon":"Asia",
    "Macau":"Asia","Malaysia":"Asia","Maldives":"Asia","Mongolia":"Asia",
    "Myanmar":"Asia","Nepal":"Asia","North Korea":"Asia","Oman":"Asia",
    "Pakistan":"Asia","Palestine":"Asia","Philippines":"Asia","Qatar":"Asia",
    "Saudi Arabia":"Asia","Singapore":"Asia","South Korea":"Asia",
    "Sri Lanka":"Asia","Syria":"Asia","Taiwan":"Asia","Tajikistan":"Asia",
    "Thailand":"Asia","Timor-Leste":"Asia","Turkey":"Asia","Turkmenistan":"Asia",
    "United Arab Emirates":"Asia","Uzbekistan":"Asia","Vietnam":"Asia","Yemen":"Asia",
    "Albania":"Europe","Andorra":"Europe","Austria":"Europe","Belarus":"Europe",
    "Belgium":"Europe","Bosnia and Herzegovina":"Europe","Bulgaria":"Europe",
    "Croatia":"Europe","Czechia":"Europe","Denmark":"Europe","Estonia":"Europe",
    "Finland":"Europe","France":"Europe","Germany":"Europe","Greece":"Europe",
    "Hungary":"Europe","Iceland":"Europe","Ireland":"Europe","Italy":"Europe",
    "Kosovo":"Europe","Latvia":"Europe","Liechtenstein":"Europe","Lithuania":"Europe",
    "Luxembourg":"Europe","Malta":"Europe","Moldova":"Europe","Monaco":"Europe",
    "Montenegro":"Europe","Netherlands":"Europe","North Macedonia":"Europe",
    "Norway":"Europe","Poland":"Europe","Portugal":"Europe","Romania":"Europe",
    "Russia":"Europe","San Marino":"Europe","Serbia":"Europe","Slovakia":"Europe",
    "Slovenia":"Europe","Spain":"Europe","Sweden":"Europe","Switzerland":"Europe",
    "Ukraine":"Europe","United Kingdom":"Europe","Vatican City":"Europe",
    "Antigua and Barbuda":"North America","Bahamas":"North America",
    "Barbados":"North America","Belize":"North America","Canada":"North America",
    "Costa Rica":"North America","Cuba":"North America","Dominica":"North America",
    "Dominican Republic":"North America","El Salvador":"North America",
    "Grenada":"North America","Guatemala":"North America","Haiti":"North America",
    "Honduras":"North America","Jamaica":"North America","Mexico":"North America",
    "Nicaragua":"North America","Panama":"North America","Puerto Rico":"North America",
    "Saint Kitts and Nevis":"North America","Saint Lucia":"North America",
    "Trinidad and Tobago":"North America","United States":"North America",
    "Argentina":"South America","Bolivia":"South America","Brazil":"South America",
    "Chile":"South America","Colombia":"South America","Ecuador":"South America",
    "Guyana":"South America","Paraguay":"South America","Peru":"South America",
    "Suriname":"South America","Uruguay":"South America","Venezuela":"South America",
    "Australia":"Oceania","Fiji":"Oceania","Kiribati":"Oceania",
    "Marshall Islands":"Oceania","Micronesia":"Oceania","Nauru":"Oceania",
    "New Zealand":"Oceania","Palau":"Oceania","Papua New Guinea":"Oceania",
    "Samoa":"Oceania","Solomon Islands":"Oceania","Tonga":"Oceania",
    "Tuvalu":"Oceania","Vanuatu":"Oceania",
}

NA_VALUES = ("", "—", "-", "?", "NA", "ND", "N/A", "NONE", "NAN", "NULL",
             "NOT ASSIGNED", "NOT DETERMINED", "NOT COLLECTED", "NOT PROVIDED",
             "NOT APPLICABLE", "UNKNOWN", "MISSING")


# ─── helpers ───────────────────────────────────────────────────────────
def _typed(raw):
    """Strip junk FIRST (Kaptive emits 'None-', 'KL3?-'…), then NA-guard."""
    s = str(raw or "").strip()
    s = s.rstrip("-?").strip()
    if not s or s.upper() in NA_VALUES:
        return None
    return s


def clean_st(s):
    s = str(s or "").strip()
    if not s or s.upper() in NA_VALUES:
        return None
    m = re.match(r"^ST\s*(\d+)$", s, re.I)
    if m:
        return f"ST{m.group(1)}"
    if re.match(r"^\d+$", s):
        return f"ST{s}"
    return s


def clean_ic(raw):
    """'IC2?' → 'IC2'; junk → 'NOIC'."""
    s = str(raw or "").strip().upper().rstrip("?-").strip()
    if not s or s in NA_VALUES or s == "NOIC":
        return "NOIC"
    m = re.match(r"^IC\s*(\d+)$", s)
    return f"IC{m.group(1)}" if m else "NOIC"


def clean_kl(raw):
    s = _typed(raw)
    return None if (s is None or s == "KL") else s


def clean_ocl(raw):
    s = _typed(raw)
    return None if (s is None or s == "OCL") else s


def clean_str(raw):
    s = str(raw or "").strip()
    if not s or s.upper() in NA_VALUES:
        return None
    return s


def normalize_acc(raw):
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa", ".gz"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    m = re.match(r"^(GC[AF]_\d+\.\d+)", s)
    return m.group(1) if m else s


def ic_sort_key(ic):
    if ic == "NOIC":
        return (999, 0)
    m = re.match(r"^IC(\d+)$", ic)
    return (int(m.group(1)), 0) if m else (998, 0)


# ═══════════════════════════════════════════════════════════════════════════
# LOADERS — tolerant to both header generations
# ═══════════════════════════════════════════════════════════════════════════
def load_mlst(path):
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(r.get("accession") or r.get("Accession") or "")
            if not acc:
                continue
            oxa_raw = r.get("OXA_variant") or r.get("OXA51_variant")
            out[acc] = {
                "st":   clean_st(r.get("ST_pasteur")  or r.get("Pasteur_ST")),
                "stox": clean_st(r.get("ST_oxford")   or r.get("Oxford_ST")),
                "ic":   clean_ic(r.get("IC")),
                "oxa":  clean_str(oxa_raw) or NA,
                # legacy MLST tables carried these columns; v2 gets them from
                # metadata — kept as fallback only.
                "c":    clean_str(r.get("country")),
                "s":    clean_str(r.get("source")),
                "y":    clean_str(r.get("year")),
                "h":    clean_str(r.get("host")),
            }
    return out


def load_kaptive(path, legacy):
    """
    Capsule typing. Prefers kaptive_all.tsv (Kaptive 3 — KL_locus/KL_name/…);
    falls back to legacy capsule_all.tsv (KL_type/OCL_type).
    Returns (rows, source_name).
    """
    out = {}
    src, p = "none", Path(path)
    if not p.exists() and Path(legacy).exists():
        p = Path(legacy)
    if not p.exists():
        return out, src
    src = p.name
    with open(p, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(r.get("accession") or r.get("Accession") or "")
            if not acc:
                continue
            kl  = r.get("KL_locus")  if r.get("KL_locus")  else r.get("KL_type")
            ocl = r.get("OCL_locus") if r.get("OCL_locus") else r.get("OCL_type")
            out[acc] = {"kl": clean_kl(kl), "ocl": clean_ocl(ocl)}
    return out, src


def load_metadata(path):
    out = {}
    if not path.exists():
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(r.get("accession") or r.get("Accession") or "")
            if not acc:
                continue
            out[acc] = {
                "c": clean_str(r.get("country")),
                "s": clean_str(r.get("source")),
                "y": clean_str(r.get("year")),
                "h": clean_str(r.get("host")),
            }
    return out


# ═══════════════════════════════════════════════════════════════════════════
# MERGE — one row per accession (same shape the pages share)
# ═══════════════════════════════════════════════════════════════════════════
def merge_all(mlst, kaptive, meta):
    all_accs = sorted(set(mlst) | set(kaptive) | set(meta))
    rows = []
    for acc in all_accs:
        m  = mlst.get(acc, {})
        k  = kaptive.get(acc, {})
        md = meta.get(acc, {})

        st  = m.get("st") or "Not Assigned"
        ic  = m.get("ic") or "NOIC"
        kl  = k.get("kl") or "Not Assigned"
        ocl = k.get("ocl") or "Not Assigned"
        c   = (md.get("c") or m.get("c") or "")
        cont = CONTINENT.get(c, None) if c else None

        n = 0
        if st != "Not Assigned":  n += 1
        if ic != "NOIC":          n += 1
        if kl != "Not Assigned":  n += 1
        if ocl != "Not Assigned": n += 1

        kombi = (f"{st if st != 'Not Assigned' else 'ST?'}-"
                 f"{kl if kl != 'Not Assigned' else 'KL?'}:"
                 f"{ocl if ocl != 'Not Assigned' else 'OCL?'}")

        rows.append({
            "a":     acc,
            "st":    st,
            "stox":  m.get("stox") or "Not Assigned",
            "ic":    ic,
            "oxa":   m.get("oxa") or NA,
            "kl":    kl,
            "ocl":   ocl,
            "kombi": kombi,
            "cov":   n,
            "cont":  cont or "Unknown",
            "c":     c or NA,
            "s":     (md.get("s") or m.get("s") or NA),
            "y":     (md.get("y") or m.get("y") or NA),
            "h":     (md.get("h") or m.get("h") or NA),
        })
    return rows


# ═══════════════════════════════════════════════════════════════════════════
# IC RECORDS
# ═══════════════════════════════════════════════════════════════════════════
def build_ic_records(rows):
    per_ic = defaultdict(lambda: {
        "accessions": [], "sts": Counter(), "oxa": Counter(),
        "kl": Counter(), "ocl": Counter(), "kombis": Counter(),
        "countries": Counter(), "conts": Counter(),
        "sources": Counter(), "hosts": Counter(),
        "years": Counter(), "full": 0,
    })
    total = len(rows)
    for r in rows:
        e = per_ic[r["ic"]]
        e["accessions"].append(r["a"])
        if r["st"]  != "Not Assigned": e["sts"][r["st"]]  += 1
        if r["oxa"] != NA:             e["oxa"][r["oxa"]] += 1
        if r["kl"]  != "Not Assigned": e["kl"][r["kl"]]   += 1
        if r["ocl"] != "Not Assigned": e["ocl"][r["ocl"]] += 1
        if "?" not in r["kombi"]:      e["kombis"][r["kombi"]] += 1
        if r["c"]   != NA:             e["countries"][r["c"]]  += 1
        if r["cont"] != "Unknown":     e["conts"][r["cont"]]   += 1
        if r["s"]   != NA:             e["sources"][r["s"]]    += 1
        if r["h"]   != NA:             e["hosts"][r["h"]]      += 1
        if r["y"].isdigit() and 1900 <= int(r["y"]) <= datetime.now().year:
            e["years"][r["y"]] += 1
        if r["cov"] == 4:              e["full"] += 1

    records = []
    for ic, live in per_ic.items():
        note = IC_ANNOTATIONS.get(ic, {})
        years = live["years"]
        records.append({
            "ic":          ic,
            "label":       "Unclassified (NOIC)" if ic == "NOIC" else ic,
            "aliases":     note.get("aliases", []),
            "brief":       note.get("brief", ""),
            "n":           len(live["accessions"]),
            "share":       round(len(live["accessions"]) / total * 100, 1) if total else 0,
            "full":        live["full"],
            "unique_sts":  len(live["sts"]),
            "sts":         live["sts"].most_common(TOP_N_EXPANDED),
            "oxa":         live["oxa"].most_common(TOP_N_EXPANDED),
            "kl":          live["kl"].most_common(TOP_N_EXPANDED),
            "ocl":         live["ocl"].most_common(TOP_N_EXPANDED),
            "kombis":      live["kombis"].most_common(TOP_N_KOMBI),
            "countries":   live["countries"].most_common(TOP_N_EXPANDED),
            "conts":       live["conts"].most_common(TOP_N_CONT),
            "sources":     live["sources"].most_common(TOP_N_EXPANDED),
            "hosts":       live["hosts"].most_common(TOP_N_EXPANDED),
            "yearhist":    sorted(years.items()),
            "year_min":    min(years) if years else None,
            "year_max":    max(years) if years else None,
            "accessions":  live["accessions"],
        })
    records.sort(key=lambda r: ic_sort_key(r["ic"]))
    return records

# ─── NAV ───────────────────────────────────────────────────────────────
NAV = [
    ("index.html",         "Home",       False),
    ("pages/mlst.html",    "MLST",       False),
    ("pages/capsule.html", "Capsule",    False),
    ("master.html",        "Master",     False),
    ("pages/amr.html",     "AMR",        False),
    ("pages/vfdb.html",    "Virulence",  False),
    ("pages/plasmid.html", "Plasmid",    False),
    ("statistics.html",    "Statistics", False),
    ("geography.html",     "Geography",  False),
    ("trends.html",        "Trends",     False),
    ("compare.html",       "Compare",    False),
    ("lineages.html",      "Lineages",   True),
    ("downloads.html",     "Downloads",  False),
    ("manual.html",        "CLI Manual", False),
    ("about.html",         "About",      False),
]

BRAND_NAME_HTML = (
    '<span style="color:#0d9488">A</span>'
    '<span style="color:#14b8a6">B</span>'
    '<span style="color:#06b6d4">Y</span>'
    '<span style="color:#0891b2">S</span>'
    '<span style="color:#155e75">S</span>'
)


# ═══════════════════════════════════════════════════════════════════════════
# CSS
# ═══════════════════════════════════════════════════════════════════════════
CSS = r"""
:root {
    --gold:#d4af37; --navy:#0a1628;
    --accent:#0d9488; --accent-dark:#115e59; --accent-light:#ccfbf1;
    --bg:#f8fafc; --card:#ffffff; --text:#1e293b;
    --muted:#64748b; --border:#e2e8f0;
}
* { margin:0; padding:0; box-sizing:border-box; }
html { scroll-behavior:smooth; }
body { font-family:'Inter',-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;
       background:var(--bg); color:var(--text); line-height:1.55;
       -webkit-font-smoothing:antialiased; }

.argus-nav { background:var(--navy); color:white; padding:20px 32px;
    display:flex; align-items:center; justify-content:space-between; gap:24px;
    box-shadow:0 2px 12px rgba(0,0,0,0.15); position:sticky; top:0; z-index:100;
    border-bottom:2px solid #0d948844; }
.argus-nav .brand { display:flex; align-items:center; gap:20px; text-decoration:none; flex-shrink:0; }
.argus-nav .brand-emoji { font-size:5.6em; line-height:1;
    filter:drop-shadow(0 0 14px #0d9488aa); flex-shrink:0; }
.argus-nav .brand-text { display:flex; flex-direction:column; gap:3px; }
.argus-nav .brand-name { font-weight:900; font-size:3.45em; letter-spacing:2px;
    color:var(--gold); line-height:1; }
.argus-nav .brand-tagline { font-size:1em; font-weight:400; color:#94a3b8;
    line-height:1.15; max-width:520px; }
.argus-nav .links { display:flex; gap:3px; align-items:center; flex-wrap:wrap; }
.argus-nav .links a { color:#cbd5e1; text-decoration:none;
    padding:7px 12px; border-radius:6px; font-size:0.84em; font-weight:500;
    transition:all 0.15s; white-space:nowrap; }
.argus-nav .links a:hover { background:rgba(255,255,255,0.08); color:white; }
.argus-nav .links a.active { background:#0d9488; color:white; font-weight:700;
    box-shadow:0 3px 10px #0d948866; }

.page-header {
    background:
        radial-gradient(circle at 20% 30%, #0d948826 0%, transparent 55%),
        radial-gradient(circle at 80% 70%, #06b6d41a 0%, transparent 45%),
        linear-gradient(135deg, #0a1628 0%, #042f2e 55%, #134e4a 100%);
    color:white; padding:44px 32px 36px;
    position:relative; overflow:hidden; }
.page-header::before { content:''; position:absolute; inset:0;
    background-image:radial-gradient(circle,rgba(255,255,255,0.08) 1px,transparent 1px);
    background-size:36px 36px; opacity:0.6; pointer-events:none; }
.page-header .inner { position:relative; z-index:1; max-width:1500px; }
.page-header .eyebrow { display:inline-flex; align-items:center; gap:8px;
    font-size:0.78em; font-weight:800; letter-spacing:1.5px;
    text-transform:uppercase; color:#5eead4;
    padding:5px 14px; border-radius:20px;
    background:#0d948822; border:1px solid #0d948844; margin-bottom:12px; }
.page-header h1 { font-size:2.6em; margin-bottom:6px; font-weight:900;
    letter-spacing:-0.5px; line-height:1.1; }
.page-header .subtitle { color:#cbd5e1; font-size:1.05em; margin-bottom:26px;
    max-width:900px; }
.stat-row { display:grid;
    grid-template-columns:repeat(auto-fit,minmax(150px,1fr));
    gap:12px; max-width:1500px; }
.stat-card { background:rgba(255,255,255,0.055);
    border:1px solid rgba(255,255,255,0.1);
    border-radius:10px; padding:14px 16px;
    backdrop-filter:blur(8px); }
.stat-card .value { font-size:1.65em; font-weight:900; color:#5eead4;
    line-height:1.1; letter-spacing:-0.5px; }
.stat-card .label { font-size:0.74em; color:#cbd5e1;
    text-transform:uppercase; letter-spacing:0.6px;
    margin-top:4px; font-weight:600; }

main { max-width:1500px; margin:0 auto; padding:24px 32px 60px; }

/* ── Controls ── */
.controls { background:var(--card); border-radius:12px; padding:16px 20px;
    border:2px solid #0d948833; box-shadow:0 2px 8px rgba(0,0,0,0.04);
    margin-bottom:22px; display:flex; flex-wrap:wrap; gap:12px; align-items:center; }
.search-wrap { position:relative; flex:1; min-width:240px; }
.search-wrap input { width:100%; padding:10px 14px 10px 40px;
    border:2px solid var(--border); border-radius:8px;
    font-size:0.95em; font-family:inherit; outline:none; }
.search-wrap input:focus { border-color:var(--accent); box-shadow:0 0 0 3px #0d948822; }
.search-wrap::before { content:'🔍'; position:absolute; left:14px; top:50%;
    transform:translateY(-50%); opacity:0.6; }
.filter-label { display:flex; flex-direction:column; gap:4px;
    font-size:0.72em; color:var(--muted); font-weight:700;
    text-transform:uppercase; letter-spacing:0.4px; }
.filter-select { padding:9px 12px; border:2px solid var(--border); border-radius:8px;
    background:white; font-size:0.9em; font-family:inherit; color:var(--text);
    min-width:130px; cursor:pointer; outline:none; }
.filter-select:focus { border-color:var(--accent); }
.toggle-wrap { display:flex; align-items:center; gap:8px; font-size:0.85em;
    font-weight:600; color:var(--text); padding:8px 12px;
    background:#f1f5f9; border-radius:8px; cursor:pointer; }
.result-count { font-size:0.85em; color:var(--muted); font-weight:700;
    margin-left:auto; }

/* ── Grid ── */
.lineage-grid { display:grid;
    grid-template-columns:repeat(auto-fill,minmax(400px,1fr)); gap:18px; }
.card { background:var(--card); border-radius:14px;
    border:1px solid var(--border); overflow:hidden;
    box-shadow:0 2px 8px rgba(0,0,0,0.04); transition:all 0.2s; }
.card:hover { box-shadow:0 8px 24px rgba(0,0,0,0.1); transform:translateY(-2px); }
.card.no-samples { opacity:0.6; }
.card.no-samples:hover { opacity:1; }
.card.is-noic { border-color:#cbd5e1; background:linear-gradient(135deg,#f8fafc 0%,#ffffff 100%); }

.card-head { padding:16px 18px 12px; display:flex; align-items:flex-start; gap:12px;
    border-bottom:1px solid var(--border);
    background:linear-gradient(135deg,#f0fdfa 0%,#ffffff 100%);
    cursor:pointer; user-select:none; }
.card-head:hover { background:linear-gradient(135deg,#ccfbf1 0%,#f0fdfa 100%); }
.card.is-noic .card-head {
    background:linear-gradient(135deg,#f1f5f9 0%,#ffffff 100%); }
.ic-badge { display:inline-flex; align-items:center; justify-content:center;
    padding:6px 12px; border-radius:8px; font-weight:900; font-size:0.95em;
    font-family:'SF Mono',Monaco,monospace; white-space:nowrap;
    flex-shrink:0; color:white; }
.card-title { flex:1; }
.card-name { font-weight:800; color:var(--navy); font-size:1.05em; line-height:1.2; }
.card-sub { font-size:0.82em; color:var(--muted); margin-top:3px; font-weight:600; }
.card-n { font-size:1.35em; font-weight:900; color:var(--accent);
    font-family:'SF Mono',Monaco,monospace; text-align:right; flex-shrink:0; line-height:1; }
.card.is-noic .card-n { color:#64748b; }
.card-n-lbl { font-size:0.65em; color:var(--muted); text-transform:uppercase;
    letter-spacing:0.5px; font-weight:700; text-align:right; margin-top:2px; }

/* NEW: dataset-share bar */
.card-share { height:6px; background:#e2e8f0; border-radius:3px;
    overflow:hidden; margin:0 18px 4px; }
.card-share .fill { height:100%; border-radius:3px;
    background:linear-gradient(90deg,#0d9488,#14b8a6); }
.card.is-noic .card-share .fill { background:#94a3b8; }
.share-lbl { font-size:0.68em; color:var(--muted); font-weight:700;
    text-align:right; padding:0 18px 8px; }

.card-body { padding:14px 18px; }
.badges { display:flex; flex-wrap:wrap; gap:5px; margin-bottom:12px; }
.badge { display:inline-block; padding:3px 10px; border-radius:10px;
    font-size:0.75em; font-weight:700; letter-spacing:0.2px; }
.badge.alias { background:#0d9488; color:white; }

.summary-row { font-size:0.88em; color:#475569; margin-bottom:12px;
    display:flex; flex-wrap:wrap; gap:14px; }
.summary-row span strong { color:var(--accent-dark); font-weight:800;
    font-family:'SF Mono',Monaco,monospace; }

.detail-label { font-size:0.72em; font-weight:800; color:var(--muted);
    text-transform:uppercase; letter-spacing:0.5px; margin-bottom:6px; }
.detail-label .kombi-mark { color:#7c3aed; }
.detail-section { margin:12px 0; padding-top:10px; border-top:1px dashed var(--border); }
.detail-text { font-size:0.88em; color:#475569; line-height:1.55; }

.st-list { display:flex; flex-wrap:wrap; gap:4px; margin-bottom:4px; }
.st-chip { display:inline-block; padding:2px 8px; border-radius:8px;
    background:#ccfbf1; color:#115e59;
    font-family:'SF Mono',Monaco,monospace;
    font-weight:700; font-size:0.75em; }
.st-chip .n { opacity:0.65; margin-left:3px; }
.st-chip.more { background:#e2e8f0; color:#475569; }

.tag-list { display:flex; flex-wrap:wrap; gap:4px; }
.tag { display:inline-block; padding:2px 8px; border-radius:8px;
    background:#f1f5f9; color:#334155;
    font-size:0.75em; font-weight:600;
    font-family:'SF Mono',Monaco,monospace; }
.tag .n { opacity:0.65; margin-left:3px; }
.tag.oxa { background:#fee2e2; color:#991b1b; }
.tag.kl  { background:#ede9fe; color:#5b21b6; }
.tag.ocl { background:#cffafe; color:#155e75; }
.tag.kombi { background:#7c3aed; color:white; font-weight:800; }
.tag.cont { background:#fde68a; color:#78350f; }
.tag.geo { background:#fef3c7; color:#78350f; }
.tag.src { background:#dcfce7; color:#166534; }
.tag.host { background:#fce7f3; color:#9d174d; }
.tag.more { background:#e2e8f0; color:#475569; }

/* NEW: year mini-histogram (pure CSS) */
.mini-hist { display:flex; align-items:flex-end; gap:2px; height:44px; }
.mini-hist .bh { flex:1 0 auto; min-width:5px; max-width:26px;
    background:#14b8a6; border-radius:2px 2px 0 0; opacity:0.85;
    transition:opacity 0.15s; }
.mini-hist .bh:hover { opacity:1; background:#0d9488; }
.hist-range { font-size:0.72em; color:var(--muted); margin-top:4px; font-weight:600; }

.expand-btn { display:block; width:100%; padding:8px;
    background:transparent; border:none; border-top:1px solid var(--border);
    color:var(--accent); font-weight:700; font-size:0.82em;
    cursor:pointer; font-family:inherit; transition:background 0.15s; }
.expand-btn:hover { background:#f0fdfa; }
.card-expanded { display:none; }
.card.expanded .card-expanded { display:block; }
.card.expanded .expand-btn::after { content:' ▲'; }
.card:not(.expanded) .expand-btn::after { content:' ▼'; }

.export-row { display:flex; gap:8px; flex-wrap:wrap; }
.export-btn { display:inline-block; padding:6px 14px; border-radius:8px;
    background:var(--accent); color:white; text-decoration:none;
    font-size:0.82em; font-weight:700; border:none; cursor:pointer;
    font-family:inherit; transition:all 0.15s; margin-top:8px; }
.export-btn.kombi-export { background:#7c3aed; }
.export-btn:hover { transform:translateY(-1px);
    box-shadow:0 4px 12px #0d948855; }
.export-btn:disabled { opacity:0.4; cursor:not-allowed; }

.empty-state { text-align:center; padding:60px 20px; color:var(--muted);
    grid-column:1/-1; }
.empty-state .icon { font-size:3em; opacity:0.4; margin-bottom:12px; }

.note-block { background:#f0fdfa; border:1px solid #99f6e4;
    border-radius:12px; padding:18px 22px; margin-top:26px;
    font-size:0.9em; color:#134e4a; }
.note-block h3 { font-size:1em; margin-bottom:8px; color:#0f766e; }
.note-block p { margin:6px 0; }
.note-block code { background:#ccfbf1; padding:1px 6px; border-radius:4px;
    font-family:'SF Mono',Monaco,monospace; font-size:0.88em; }
.note-block a { color:#0f766e; font-weight:700; }

.argus-footer { background:var(--navy); color:#94a3b8; padding:32px;
    text-align:center; font-size:0.86em; margin-top:60px;
    border-top:2px solid #0d948833; }
.argus-footer a { color:var(--gold); text-decoration:none; }
.argus-footer a:hover { text-decoration:underline; }
.argus-footer .footer-line { margin:6px 0; }
.argus-footer .full-name { color:#cbd5e1; font-size:0.95em;
    letter-spacing:0.2px; font-weight:600; }
.argus-footer .full-name strong { color:var(--gold); }

@media (max-width:900px) {
    .argus-nav { flex-direction:column; align-items:flex-start; gap:12px; }
    .argus-nav .brand-emoji { font-size:3.6em; }
    .argus-nav .brand-name { font-size:2.2em; }
    .lineage-grid { grid-template-columns:1fr; }
}
@media (max-width:700px) {
    .page-header { padding:28px 20px 24px; }
    .page-header h1 { font-size:1.8em; }
    main { padding:20px 16px 40px; }
    .argus-nav { padding:14px 16px; }
}
"""

# ═══════════════════════════════════════════════════════════════════════════
# DATASET STATS
# ═══════════════════════════════════════════════════════════════════════════
def compute_stats(rows, records):
    total = len(rows)
    all_sts = {r["st"] for r in rows if r["st"] != "Not Assigned"}
    kombis = {r["kombi"] for r in rows if "?" not in r["kombi"]}
    top = max(records, key=lambda r: r["n"]) if records else None
    return {
        "total_ics":     len([r for r in records if r["ic"] != "NOIC"]),
        "total_samples": total,
        "unique_sts":    len(all_sts),
        "unique_kombis": len(kombis),
        "full_4":        sum(1 for r in rows if r["cov"] == 4),
        "top_ic":        top["ic"] if top else "—",
        "top_ic_n":      top["n"] if top else 0,
        "top_ic_pct":    top["share"] if top else 0,
    }


# ═══════════════════════════════════════════════════════════════════════════
# JS
# ═══════════════════════════════════════════════════════════════════════════
JS = r"""
const RECORDS = __RECORDS__;
const IC_COLORS = __IC_COLORS__;
const STATS = __STATS__;
const ACCESSIONS = __ACCESSIONS__;
const TOP_N_COLLAPSED = __TOP_N_COLLAPSED__;
const TOP_N_KOMBI = __TOP_N_KOMBI__;

function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g,'&amp;').replace(/</g,'&lt;')
        .replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}

function chips(entries, cls, max) {
    if (!entries || !entries.length) return '';
    const shown = entries.slice(0, max);
    const extra = entries.length - shown.length;
    let html = shown.map(function(e) {
        return '<span class="tag ' + cls + '">' + esc(e[0]) +
               '<span class="n">' + e[1] + '</span></span>';
    }).join('');
    if (extra > 0) {
        html += '<span class="tag more">+' + extra + ' more</span>';
    }
    return html;
}

function stChips(entries, max) {
    if (!entries || !entries.length) return '';
    const shown = entries.slice(0, max);
    const extra = entries.length - shown.length;
    let html = shown.map(function(e) {
        return '<span class="st-chip">' + esc(e[0]) +
               '<span class="n">' + e[1] + '</span></span>';
    }).join('');
    if (extra > 0) {
        html += '<span class="st-chip more">+' + extra + ' more</span>';
    }
    return html;
}

// NEW: pure-CSS year mini-histogram
function miniHist(yearhist) {
    if (!yearhist || !yearhist.length) return '';
    const maxC = Math.max.apply(null, yearhist.map(function(e) { return e[1]; }));
    const bars = yearhist.map(function(e) {
        const h = Math.max(6, Math.round(e[1] / maxC * 40));
        return '<div class="bh" style="height:' + h + 'px;" title="' +
               e[0] + ': ' + e[1] + '"></div>';
    }).join('');
    return '<div class="mini-hist">' + bars + '</div>' +
           '<div class="hist-range">' + yearhist[0][0] + ' → ' +
           yearhist[yearhist.length - 1][0] + ' · ' +
           yearhist.length + ' year' + (yearhist.length === 1 ? '' : 's') + '</div>';
}

function downloadTxt(name, text, mime) {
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
    const color = IC_COLORS[e.ic] || '#64748b';
    const isNoic = e.ic === 'NOIC';
    const nSamples = e.n || 0;
    const hasSamples = nSamples > 0;

    const yearRange = (e.year_min && e.year_max)
        ? e.year_min + '–' + e.year_max
        : '—';

    // ── summary row ──
    const summary = '<div class="summary-row">' +
        '<span><strong>' + e.unique_sts.toLocaleString() + '</strong> unique STs</span>' +
        '<span><strong>' + (e.oxa.length || 0) + '</strong> OXA-51 variants</span>' +
        '<span><strong>' + (e.kl.length  || 0) + '</strong> KL types</span>' +
        '<span><strong>' + (e.ocl.length || 0) + '</strong> OCL types</span>' +
        '<span><strong>' + (e.countries.length || 0) + '</strong> countries</span>' +
        '<span><strong>' + (e.full || 0).toLocaleString() + '</strong> fully typed (4/4)</span>' +
        '<span>Years <strong>' + yearRange + '</strong></span>' +
    '</div>';

    // ── collapsed: top STs ──
    const topStsCollapsed = e.sts.length
        ? '<div class="detail-label">Top Pasteur STs</div>' +
          '<div class="st-list">' + stChips(e.sts, TOP_N_COLLAPSED) + '</div>'
        : '';

    // ── expanded sections ──
    const stsExpanded = e.sts.length
        ? '<div class="detail-section"><div class="detail-label">All Pasteur STs (' + e.unique_sts + ')</div>' +
          '<div class="st-list">' + stChips(e.sts, 60) + '</div></div>'
        : '';

    const kombiSection = e.kombis.length
        ? '<div class="detail-section"><div class="detail-label">' +
          '<span class="kombi-mark">★</span> Top ST-K:O classes (fully typed)</div>' +
          '<div class="tag-list">' + chips(e.kombis, 'kombi', TOP_N_KOMBI) + '</div></div>'
        : '';

    const contSection = e.conts.length
        ? '<div class="detail-section"><div class="detail-label">Continents</div>' +
          '<div class="tag-list">' + chips(e.conts, 'cont', 8) + '</div></div>'
        : '';

    const oxaSection = e.oxa.length
        ? '<div class="detail-section"><div class="detail-label">OXA-51-like variants observed</div>' +
          '<div class="tag-list">' + chips(e.oxa, 'oxa', 30) + '</div></div>'
        : '';

    const klSection = e.kl.length
        ? '<div class="detail-section"><div class="detail-label">KL capsule types</div>' +
          '<div class="tag-list">' + chips(e.kl, 'kl', 30) + '</div></div>'
        : '';

    const oclSection = e.ocl.length
        ? '<div class="detail-section"><div class="detail-label">OCL outer-core types</div>' +
          '<div class="tag-list">' + chips(e.ocl, 'ocl', 30) + '</div></div>'
        : '';

    const histSection = (e.yearhist && e.yearhist.length)
        ? '<div class="detail-section"><div class="detail-label">Genomes per year</div>' +
          miniHist(e.yearhist) + '</div>'
        : '';

    const geoSect = e.countries.length
        ? '<div class="detail-section"><div class="detail-label">Countries in dataset</div>' +
          '<div class="tag-list">' + chips(e.countries, 'geo', 30) + '</div></div>'
        : '';

    const srcSect = e.sources.length
        ? '<div class="detail-section"><div class="detail-label">Isolation sources</div>' +
          '<div class="tag-list">' + chips(e.sources, 'src', 30) + '</div></div>'
        : '';

    const hostSect = e.hosts.length
        ? '<div class="detail-section"><div class="detail-label">Hosts</div>' +
          '<div class="tag-list">' + chips(e.hosts, 'host', 30) + '</div></div>'
        : '';

    const brief = e.brief
        ? '<div class="detail-section"><div class="detail-label">Note</div>' +
          '<div class="detail-text">' + esc(e.brief) + '</div></div>'
        : '';

    const exports = hasSamples
        ? '<div class="export-row">' +
          '<button class="export-btn" data-ic="' + esc(e.ic) + '" data-kind="accs">🧬 Export ' +
              nSamples.toLocaleString() + ' accessions</button>' +
          (e.kombis.length
              ? '<button class="export-btn kombi-export" data-ic="' + esc(e.ic) +
                '" data-kind="kombi">★ Export ST-K:O classes</button>'
              : '') +
          '</div>'
        : '<button class="export-btn" disabled>No samples</button>';

    const aliasBadges = (e.aliases || []).length
        ? '<span class="badge alias">' + e.aliases.map(esc).join(' · ') + '</span>'
        : '';

    const share = '<div class="card-share"><div class="fill" style="width:' +
                  (e.share || 0) + '%;"></div></div>' +
                  '<div class="share-lbl">' + (e.share || 0) + '% of dataset</div>';

    return '<div class="card ' + (hasSamples ? '' : 'no-samples') +
                (isNoic ? ' is-noic' : '') + '" data-ic="' + esc(e.ic) + '" data-n="' + nSamples + '">' +
        '<div class="card-head" onclick="toggleCard(this)">' +
            '<span class="ic-badge" style="background:' + color + ';">' + esc(e.label) + '</span>' +
            '<div class="card-title">' +
                '<div class="card-name">' + esc(e.label) + '</div>' +
                '<div class="card-sub">' + (isNoic ? 'Genomes outside IC1–IC12' : 'International Clone') + '</div>' +
            '</div>' +
            '<div>' +
                '<div class="card-n">' + nSamples.toLocaleString() + '</div>' +
                '<div class="card-n-lbl">samples</div>' +
            '</div>' +
        '</div>' +
        share +
        '<div class="card-body">' +
            (aliasBadges ? '<div class="badges">' + aliasBadges + '</div>' : '') +
            summary +
            topStsCollapsed +
            '<div class="card-expanded">' +
                stsExpanded +
                kombiSection +
                histSection +
                oxaSection +
                klSection +
                oclSection +
                contSection +
                geoSect +
                srcSect +
                hostSect +
                brief +
                (hasSamples ? '<div class="detail-section">' + exports + '</div>' : '') +
            '</div>' +
        '</div>' +
        '<button class="expand-btn" onclick="toggleCard(this.parentNode.querySelector(\'.card-head\'))">Show all details</button>' +
    '</div>';
}

function renderStats() {
    const el = document.getElementById('stat-row');
    const cards = [
        { v: STATS.total_ics.toLocaleString(),       l: 'International Clones' },
        { v: STATS.total_samples.toLocaleString(),   l: 'Accessions in catalogue' },
        { v: STATS.unique_sts.toLocaleString(),      l: 'Unique Pasteur STs' },
        { v: STATS.unique_kombis.toLocaleString(),   l: 'Unique ST-K:O classes' },
        { v: STATS.full_4.toLocaleString(),          l: 'Fully Typed (4/4)' },
        { v: STATS.top_ic,                           l: 'Most common IC' },
        { v: STATS.top_ic_pct + '%',                 l: 'Top IC share' },
    ];
    el.innerHTML = cards.map(function(c) {
        return '<div class="stat-card"><div class="value">' + esc(String(c.v)) +
               '</div><div class="label">' + esc(c.l) + '</div></div>';
    }).join('');
}

function applyFilters() {
    const term = (document.getElementById('search').value || '').toLowerCase().trim();
    const sort = document.getElementById('sort').value;
    const showNoic = document.getElementById('show-noic').checked;

    let list = RECORDS.filter(function(e) {
        if (!showNoic && e.ic === 'NOIC') return false;
        if (term) {
            const stJoined = (e.sts || []).map(function(x) { return x[0]; }).join(' ');
            const klJoined = (e.kl || []).map(function(x) { return x[0]; }).join(' ');
            const kombiJoined = (e.kombis || []).map(function(x) { return x[0]; }).join(' ');
            const geoJoined  = (e.countries || []).map(function(x) { return x[0]; }).join(' ');
            const contJoined = (e.conts || []).map(function(x) { return x[0]; }).join(' ');
            const hay = (e.ic + ' ' + e.label + ' ' + (e.aliases || []).join(' ') + ' ' +
                         stJoined + ' ' + klJoined + ' ' + kombiJoined + ' ' +
                         geoJoined + ' ' + contJoined).toLowerCase();
            if (hay.indexOf(term) === -1) return false;
        }
        return true;
    });

    list.sort(function(a, b) {
        if (sort === 'samples') return b.n - a.n;
        if (sort === 'ic') {
            function key(x) {
                if (x === 'NOIC') return 999;
                const m = x.match(/^IC(\d+)$/);
                return m ? parseInt(m[1], 10) : 998;
            }
            return key(a.ic) - key(b.ic);
        }
        if (sort === 'sts') return b.unique_sts - a.unique_sts;
        if (sort === 'full') return b.full - a.full;
        return 0;
    });

    const grid = document.getElementById('grid');
    if (list.length === 0) {
        grid.innerHTML = '<div class="empty-state"><div class="icon">🔍</div>' +
                         '<div>No ICs match your filters</div></div>';
    } else {
        grid.innerHTML = list.map(renderCard).join('');
        grid.querySelectorAll('.export-btn[data-ic]').forEach(function(b) {
            b.addEventListener('click', function(ev) {
                ev.stopPropagation();
                const ic = b.dataset.ic;
                if (b.dataset.kind === 'kombi') {
                    const rec = RECORDS.find(function(r) { return r.ic === ic; });
                    if (!rec || !rec.kombis.length) return;
                    const lines = ['IC\tST-K:O class\tcount'];
                    rec.kombis.forEach(function(x) {
                        lines.push(ic + '\t' + x[0] + '\t' + x[1]);
                    });
                    downloadTxt('abyss_' + ic + '_stko_classes.csv', lines.join('\n'), 'text/csv');
                } else {
                    const accs = ACCESSIONS[ic] || [];
                    if (!accs.length) return;
                    downloadTxt('abyss_' + ic + '_accessions.txt', accs.join('\n'), 'text/plain');
                }
            });
        });
    }
    document.getElementById('result-count').textContent =
        list.length + ' of ' + RECORDS.length + ' ICs shown';
}

document.getElementById('search').addEventListener('input', function() {
    clearTimeout(window._t);
    window._t = setTimeout(applyFilters, 150);
});
document.getElementById('sort').addEventListener('change', applyFilters);
document.getElementById('show-noic').addEventListener('change', applyFilters);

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
# ═══════════════════════════════════════════════════════════════════════════
# HTML TEMPLATE
# ═══════════════════════════════════════════════════════════════════════════
HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>International Clones — ABYSS</title>
<meta name="description" content="Data-derived catalogue of A. baumannii international clones IC1–IC12 with live ABYSS sample counts, STs, OXA-51 variants, KL/OCL capsule associations and ST-K:O classes.">
<style>__CSS__</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">🌊</span>
        <span class="brand-text">
            <span class="brand-name">__BRAND__</span>
            <span class="brand-tagline">Acinetobacter baumannii Yielding Surveillance System</span>
        </span>
    </a>
    <div class="links">__NAV__</div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="eyebrow">👑 INTERNATIONAL CLONE CATALOGUE · v2</div>
        <h1>IC1 – IC12</h1>
        <div class="subtitle">
            __SUBTITLE__ Every card is derived live from the ABYSS typing tables —
            click a card to expand its full profile, including the signature
            <strong style="color:#fcd34d;">ST-K:O classes</strong>.
        </div>
        <div class="stat-row" id="stat-row"></div>
    </div>
</header>

<main>
    <div class="controls">
        <div class="search-wrap">
            <input type="text" id="search" placeholder="Search by IC, alias, ST, KL, country, continent or ST-K:O class...">
        </div>
        <label class="filter-label">
            <span>Sort</span>
            <select class="filter-select" id="sort">
                <option value="ic">By IC number</option>
                <option value="samples">By sample count</option>
                <option value="sts">By unique ST count</option>
                <option value="full">By fully typed (4/4)</option>
            </select>
        </label>
        <label class="toggle-wrap">
            <input type="checkbox" id="show-noic">
            Show Unclassified (NOIC)
        </label>
        <span class="result-count" id="result-count"></span>
    </div>

    <div class="lineage-grid" id="grid"></div>

    <div class="note-block">
        <h3>About this catalogue</h3>
        <p>Every count on this page is computed live from the ABYSS typing tables — nothing is hand-curated.
        International clones IC1–IC12 are assigned from <strong>Pasteur MLST</strong> (IC1 = ST1, IC2 = ST2, …);
        genomes falling outside those schemes are grouped under <em>Unclassified (NOIC)</em> and can be toggled
        with the switch above. The signature <code>ST-K:O classes</code> (e.g. <code>ST2-KL2:OCL1</code>) combine
        Pasteur ST with the Kaptive K-locus and OCL calls of fully typed genomes — the resolution at which
        outbreak clusters become visible.</p>
        <p><strong>Pasteur MLST</strong> is via <a href="https://pubmlst.org/organisms/acinetobacter-baumannii" target="_blank" rel="noopener">PubMLST</a>
        (7 housekeeping genes: <em>cpn60, fusA, gltA, pyrG, recA, rplB, rpoB</em>).
        <strong>K-locus + OCL capsule typing</strong> runs with
        <a href="https://github.com/klebgenomics/Kaptive" target="_blank" rel="noopener">Kaptive 3 — github.com/klebgenomics/Kaptive</a>.</p>
        <p>Try it: search <code>KL49</code> to see which ICs carry that capsule, sort by
        <em>fully typed</em> to find the best-characterized clones, and use the
        <em>★ Export ST-K:O classes</em> button for a ready-to-cite class table.</p>
    </div>
</main>

<style>
/* ── Comprehensive footer v1 (SAURUS layout, teal/white) ── */
.argus-footer{background:linear-gradient(160deg,#042f2e 0%,#0a1628 100%);color:#a7f3d0;margin-top:40px;padding:0;text-align:left;font-size:0.88em;line-height:1.6;}
.argus-footer a{color:#cbd5e1;text-decoration:none;}
.argus-footer .sf-star{display:inline-block;background:rgba(13,148,136,0.15);border:1px solid rgba(94,234,212,0.35);color:#5eead4;padding:7px 14px;border-radius:8px;text-decoration:none;font-weight:700;font-size:0.9em;transition:background 0.15s;}
.argus-footer .sf-star:hover{background:rgba(13,148,136,0.3);}
.sf-wrap{max-width:1180px;margin:0 auto;padding:0 32px;}
.sf-grid{display:grid;grid-template-columns:1.35fr 1fr 1.1fr 1fr;gap:32px;padding:46px 0 38px;}
.sf-logo{font-size:1.55em;font-weight:900;color:#5eead4;letter-spacing:1.5px;margin-bottom:10px;}
.sf-fullname{color:#e2e8f0;font-weight:600;line-height:1.5;margin-bottom:12px;}
.sf-mission{color:#94a3b8;margin-bottom:12px;}
.sf-mission em{color:#cbd5e1;font-style:italic;}
.sf-affil{color:#64748b;font-size:0.92em;margin-bottom:14px;}
.sf-head{color:#5eead4;font-weight:800;font-size:0.78em;text-transform:uppercase;letter-spacing:1.2px;margin-bottom:13px;padding-bottom:8px;border-bottom:1px solid rgba(94,234,212,0.2);}
.sf-col ul{list-style:none;margin:0;padding:0;}
.sf-col li{margin-bottom:9px;}
.sf-col a{color:#cbd5e1;text-decoration:none;font-weight:500;border-bottom:1px dotted rgba(203,213,225,0.3);transition:color 0.15s;}
.sf-col a:hover{color:#5eead4;border-bottom-color:#5eead4;}
.sf-band{background:rgba(255,255,255,0.03);border-top:1px solid rgba(94,234,212,0.12);padding:15px 0;}
.sf-band strong{color:#5eead4;font-weight:800;}
.sf-band a{color:#5eead4;text-decoration:none;font-weight:600;}
.sf-band a:hover{text-decoration:underline;}
.sf-bottom{border-top:1px solid rgba(94,234,212,0.15);margin-top:2px;padding:18px 0 26px;display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px 20px;align-items:baseline;}
.sf-legal{color:#64748b;font-size:0.9em;}
.sf-legal a{color:#94a3b8;text-decoration:none;}
.sf-legal a:hover{color:#5eead4;}
.sf-argus{color:var(--gold);font-weight:800;}
@media (max-width:900px){.sf-grid{grid-template-columns:1fr 1fr;}}
@media (max-width:600px){.sf-grid{grid-template-columns:1fr;}.sf-bottom{flex-direction:column;text-align:center;}}
</style>
<footer class="argus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">ABYSS</div>
        <div class="sf-fullname">Acinetobacter baumannii Yielding Surveillance System</div>
        <p class="sf-mission">Over 59,000 publicly sequenced <em>A. baumannii</em> genomes —
        Pasteur MLST, Kaptive&nbsp;3 K-locus/OCL capsule typing, and a curated AMR gene layer,
        queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley · University of Ghana Medical School<br>Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/abyss">⭐ Star the ABYSS repo</a>
      </div>
      <div class="sf-col">
        <div class="sf-head">🛠️ Tools &amp; Pipelines</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/argus-cli">ARGUS-CLI</a> — ESKAPEE-wide accession access</li>
          <li><a href="https://github.com/bbeckley-hub/argus-fsspec">ARGUS-fsspec</a> — stream data bundles from anywhere</li>
          <li><a href="https://github.com/bbeckley-hub/acinetoscope">AcinetoScope</a> — HPC typing pipeline</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">📚 Data Sources &amp; Schema</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/argus-data">argus-data</a> — data bundle</li>
          <li><a href="https://pubmlst.org/organisms/acinetobacter-baumannii">PubMLST</a> — Pasteur &amp; Oxford MLST</li>
          <li><a href="https://github.com/klebgenomics/Kaptive">Kaptive 3</a> — KL/OCL · <em>Microb Genom</em> 2025;11(6):001428</li>
          <li><a href="https://www.mgc.ac.cn/cgi-bin/VFs/v5main.cgi">VFDB</a> — virulence factors</li>
          <li><a href="https://cge.food.dtu.dk/services/PlasmidFinder/">PlasmidFinder (CGE)</a> — plasmid replicons</li>
          <li>Gene annotations: Shelenkov et al. (2024)</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">✉️ Cite &amp; Contact</div>
        <ul>
          <li><a href="mailto:brownbeckley94@gmail.com">brownbeckley94@gmail.com</a></li>
          <li><a href="https://github.com/bbeckley-hub/abyss/issues">Report an issue</a></li>
          <li><a href="manual.html">CLI manual</a> · <a href="about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> — The authors wish to acknowledge the University of Ghana for providing the computing resource for this work. Typing was performed on the <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> — ABYSS is an independent, unfunded project, developed and maintained by a single author. Part of the <span class="sf-argus">ARGUS</span> family.</div>
    <div class="sf-bottom">
      <span class="sf-legal">© 2026 Brown Beckley · <a href="https://github.com/bbeckley-hub/abyss/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Data updated 2026-12-04</span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script>__JS__</script>
</body>
</html>
"""


# ═══════════════════════════════════════════════════════════════════════════
# BUILD
# ═══════════════════════════════════════════════════════════════════════════
def build_html(records, stats, accessions_by_ic, out_path):
    nav_html = "\n".join(
        f'<a href="{href}"' + (' class="active"' if active else '') + f'>{label}</a>'
        for href, label, active in NAV
    )

    js = (JS
          .replace("__RECORDS__",         json.dumps([{k: v for k, v in r.items() if k != "accessions"} for r in records], ensure_ascii=True).replace("<", "\\u003c"))
          .replace("__IC_COLORS__",       json.dumps(IC_COLORS))
          .replace("__STATS__",           json.dumps(stats, ensure_ascii=True))
          .replace("__ACCESSIONS__",      json.dumps(accessions_by_ic, ensure_ascii=True).replace("<", "\\u003c"))
          .replace("__TOP_N_COLLAPSED__", str(TOP_N_COLLAPSED))
          .replace("__TOP_N_KOMBI__",     str(TOP_N_KOMBI)))

    generated = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    html = (HTML_TEMPLATE
            .replace("__CSS__",         CSS)
            .replace("__JS__",          js)
            .replace("__BRAND__",       BRAND_NAME_HTML)
            .replace("__NAV__",         nav_html)
            .replace("__SUBTITLE__",    MODULE_SUBTITLE)
            .replace("__GENERATED__",   generated))

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    return out_path


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════
def main():
    ap = argparse.ArgumentParser(description="Generate the ABYSS IC catalogue (v2, data-driven)")
    ap.add_argument("--mlst",     default=MLST_TSV)
    ap.add_argument("--kaptive",  default=KAPTIVE_TSV)
    ap.add_argument("--capsule",  default=CAPSULE_TSV,
                    help="legacy fallback if kaptive_all.tsv is missing")
    ap.add_argument("--metadata", default=METADATA_TSV)
    ap.add_argument("-o", "--output", default=OUT_HTML)
    args = ap.parse_args()

    print("=" * 60)
    print("ABYSS INTERNATIONAL CLONE CATALOGUE GENERATOR (v2)")
    print("=" * 60)

    print(f"📖 Loading MLST from {args.mlst}")
    mlst = load_mlst(Path(args.mlst))
    print(f"   {len(mlst):,} MLST calls")

    print(f"📖 Loading capsule typing (Kaptive 3)")
    kaptive, ksrc = load_kaptive(Path(args.kaptive), Path(args.capsule))
    if ksrc == "none":
        print(f"   ⚠️  No kaptive/capsule TSV found — KL/OCL/ST-K:O classes will be empty")
    else:
        print(f"   {len(kaptive):,} capsule calls  (source: {ksrc})")

    print(f"📖 Loading metadata from {args.metadata}")
    meta = load_metadata(Path(args.metadata))
    print(f"   {len(meta):,} metadata records")

    print("🔗 Merging per-accession rows...")
    rows = merge_all(mlst, kaptive, meta)
    print(f"   {len(rows):,} unique accessions")

    print("🧬 Building IC records from data...")
    records = build_ic_records(rows)
    for r in records:
        print(f"   {r['ic']:<5}  n={r['n']:>7,}  STs={r['unique_sts']:>5,}  "
              f"OXA={len(r['oxa']):>3}  KL={len(r['kl']):>3}  OCL={len(r['ocl']):>3}  "
              f"Kombi={len(r['kombis']):>3}")

    stats = compute_stats(rows, records)
    print(f"   Top IC:       {stats['top_ic']}  ({stats['top_ic_n']:,} · {stats['top_ic_pct']}%)")
    print(f"   Unique ST-K:O classes across dataset: {stats['unique_kombis']:,}")

    accessions_by_ic = {r["ic"]: r["accessions"] for r in records if r["accessions"]}

    print("🎨 Building HTML")
    out_path = Path(args.output).resolve()
    build_html(records, stats, accessions_by_ic, out_path)
    print(f"   ✅ {out_path.name}  ({out_path.stat().st_size / 1024:.0f} KB)")
    print("✅ Done.")


if __name__ == "__main__":
    main()