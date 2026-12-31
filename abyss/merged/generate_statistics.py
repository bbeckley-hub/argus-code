#!/usr/bin/env python3
"""
generate_statistics.py — ABYSS interactive statistics dashboard (v3).

v3 highlights (5 NEW visuals + consistency pass, MLST/Capsule/Master v3 standard):
  • NEW Top-15 Oxford STs bar (Oxford scheme plotted for the first time)
  • NEW St-K and St-O classes — two-segment ST×KL / ST×OCL combination bars
  • NEW KL diversity by International Clone (top 8 ICs × top 6 KLs, stacked)
  • NEW typing-completeness-over-time line (% fully typed 4/4 per year)
  • 📖 How-to panel · teal brand-name (color law) · Kaptive 3 citation block

Embeds all merged typing + metadata as inline JSON and renders everything
client-side with Chart.js. All filtering and charting happens in the browser.

v2 highlights (upgrades over v1):
  • Reads the NEW kaptive_all.tsv schema (Kaptive 3 — 11 columns:
    KL_locus…OCL_identity) with automatic fallback to the legacy
    capsule_all.tsv (KL_type/OCL_type) and full None/NAN/NULL junk hardening
  • Signature ST-K:O combination classes (kombi, ST?-KL?:OCL? partial-aware):
    NEW Top-20 combinations bar chart + new Crosstab dimension
  • NEW plots: Continent donut · OXA-51 variants bar · Platform donut ·
    GC% × Contig-N50 scatter · Genome-size histogram · cumulative genome
    curve on the timeline
  • Filter bar gains OCL + Continent filters; every donut/bar remains a
    click-to-filter toggle with live chips
  • Crosstab explorer gains Continent and ST-K:O dimensions

Reads:   mlst_all.tsv, kaptive_all.tsv (fallback capsule_all.tsv),
         abyss_metadata.tsv
Writes:  ../docs/statistics.html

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
from collections import Counter

# ═══════════════════════════════════════════════════════════════════════════
# CONFIG
# ═══════════════════════════════════════════════════════════════════════════
MODULE_TITLE    = "Statistics"
MODULE_SUBTITLE = "Interactive dashboard — filter, combine, explore"
MLST_TSV        = "mlst_all.tsv"
KAPTIVE_TSV     = "kaptive_all.tsv"      # NEW schema (Kaptive 3)
CAPSULE_TSV     = "capsule_all.tsv"      # legacy fallback
METADATA_TSV    = "abyss_metadata.tsv"
ASSETS_JS       = "assets/chart.min.js"
OUT_HTML        = "../docs/statistics.html"
NA              = "—"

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

CONTINENT_COLORS = {
    "Africa":"#f59e0b", "Asia":"#dc2626", "Europe":"#3b82f6",
    "North America":"#10b981", "South America":"#8b5cf6",
    "Oceania":"#06b6d4", "Other":"#94a3b8", "Unknown":"#cbd5e1",
}

IC_COLORS = {
    "IC1":"#dc2626", "IC2":"#991b1b", "IC3":"#f59e0b",
    "IC4":"#0891b2", "IC5":"#7c3aed", "IC6":"#ec4899",
    "IC7":"#10b981", "IC8":"#06b6d4", "IC9":"#64748b",
    "IC10":"#a855f7", "IC11":"#f97316", "IC12":"#84cc16",
    "NOIC":"#94a3b8",
}

PLATFORM_TOKENS = [
    (r"illumina|miseq|hiseq|nextseq|novaseq|miniseq|iseq", "Illumina"),
    (r"nanopore|minion|gridion|promethion|guppy|ont\b",    "Oxford Nanopore"),
    (r"pacbio|smrt|sequel|revio",                          "PacBio"),
    (r"ion\s?torrent|ion(?!torch)|pgm|^\s*s5\b",           "Ion Torrent"),
    (r"454|pyrosequenc|roche",                             "454/Roche"),
    (r"sanger|capillary|\babl?\b",                         "Sanger"),
]

NA_VALUES = ("", "—", "-", "?", "NA", "ND", "N/A", "NONE", "NAN", "NULL",
             "NOT ASSIGNED", "UNKNOWN", "MISSING")


# ─── helpers ───────────────────────────────────────────────────────────
def norm_platform(raw):
    s = str(raw or "").strip()
    if not s or s.upper() in NA_VALUES:
        return NA
    low = s.lower()
    for pat, name in PLATFORM_TOKENS:
        if re.search(pat, low):
            return name
    return s


def _typed(raw):
    """Raw cleaner: strip junk FIRST (Kaptive emits 'None-', 'KL3?-'…), then NA-guard."""
    s = str(raw or "").strip()
    s = s.rstrip("-?").strip()
    if not s or s.upper() in NA_VALUES:
        return None
    return s


def clean_kl(raw):
    """'KL3-' → 'KL3'; 'KL12?-' → 'KL12'; junk → 'Not Assigned'."""
    s = _typed(raw)
    if s is None or s == "KL":
        return "Not Assigned"
    return s


def clean_ocl(raw):
    """'OCL2?-' → 'OCL2'; 'OCL1' → 'OCL1'; junk → 'Not Assigned'."""
    s = _typed(raw)
    if s is None or s == "OCL":
        return "Not Assigned"
    return s


def clean_ic(raw):
    """'IC2?' → 'IC2'; ' ic2 ' → 'IC2'; junk → 'NOIC'."""
    s = str(raw or "").strip().upper().rstrip("?-").strip()
    if not s or s in ("—", "-", "?", "NA", "ND", "NOIC", "NONE", "NAN", "NULL",
                      "NOT ASSIGNED", "UNKNOWN"):
        return "NOIC"
    m = re.match(r"^IC(\d+)$", s)
    return f"IC{m.group(1)}" if m else s


def clean_st(s):
    """Normalize Pasteur/Oxford ST — tables may use bare numerics or ST-prefixed."""
    s = str(s or "").strip()
    if not s or s.upper() in NA_VALUES:
        return "Not Assigned"
    m = re.match(r"^ST\s*(\d+)$", s, re.I)
    if m:
        return f"ST{m.group(1)}"
    if re.match(r"^\d+$", s):
        return f"ST{s}"
    return s


def normalize_acc(raw):
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa", ".gz"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    m = re.match(r"^(GC[AF]_\d+\.\d+)", s)
    return m.group(1) if m else s


def _num(raw, scale=1.0, nd=2):
    s = str(raw or "").strip()
    if not s or s.upper() in NA_VALUES:
        return None
    try:
        return round(float(re.sub(r"[^0-9.\-]", "", s)) * scale, nd)
    except ValueError:
        return None


def load_metadata(path):
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(r.get("accession") or r.get("Accession") or "")
            if not acc:
                continue
            out[acc] = {
                "c":    (r.get("country") or "").strip(),
                "s":    (r.get("source")  or "").strip(),
                "y":    (r.get("year")    or "").strip(),
                "h":    (r.get("host")    or "").strip(),
                "gl":   _num(r.get("total_length"), scale=1e-6),
                "ct":   _num(r.get("contigs"), scale=1.0, nd=0),
                "n50":  _num(r.get("contig_n50"), scale=1.0, nd=0),
                "gc":   _num(r.get("gc_percent") or r.get("gc")),
                "plat": norm_platform(r.get("sequencing_tech")),
            }
    return out


def load_mlst(path):
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(r.get("accession") or r.get("Accession") or "")
            if not acc:
                continue
            out[acc] = {
                "st":   clean_st(r.get("ST_pasteur")),
                "stox": clean_st(r.get("ST_oxford")),
                "ic":   clean_ic(r.get("IC")),
                "oxa":  (r.get("OXA_variant") or "").strip() or NA,
            }
    return out


def load_kaptive(path, legacy):
    """
    Load capsule typing. Prefers the NEW kaptive_all.tsv (Kaptive 3 —
    KL_locus/KL_name/…/OCL_identity); falls back to legacy capsule_all.tsv
    (KL_type/OCL_type). Returns (rows, source_name).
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
            out[acc] = {
                "kl":   clean_kl(kl),
                "ocl":   clean_ocl(ocl),
                "kln":  (r.get("KL_name")  or "").strip() or NA,
                "ocln": (r.get("OCL_name") or "").strip() or NA,
            }
    return out, src


# ═══════════════════════════════════════════════════════════════════════════
# MERGE — one row per accession, typing + metadata + continent + kombi
# ═══════════════════════════════════════════════════════════════════════════
def merge_all(mlst, kaptive, meta):
    all_accs = sorted(set(mlst) | set(kaptive) | set(meta))
    rows = []
    for acc in all_accs:
        m  = mlst.get(acc, {})
        k  = kaptive.get(acc, {})
        md = meta.get(acc, {})

        st   = m.get("st", "Not Assigned")
        ic   = m.get("ic", "NOIC")
        kl   = k.get("kl", "Not Assigned")
        ocl  = k.get("ocl", "Not Assigned")
        c    = md.get("c") or ""
        cont = CONTINENT.get(c, None) if c else None
        oxa  = m.get("oxa", NA)

        n = 0
        if st  != "Not Assigned": n += 1
        if ic  != "NOIC":         n += 1
        if kl  != "Not Assigned": n += 1
        if ocl != "Not Assigned": n += 1

        kombi = (f"{st if st != 'Not Assigned' else 'ST?'}-"
                 f"{kl if kl != 'Not Assigned' else 'KL?'}:"
                 f"{ocl if ocl != 'Not Assigned' else 'OCL?'}")

        rows.append({
            "a":     acc,
            "st":    st,
            "stox":  m.get("stox", "Not Assigned"),
            "ic":    ic,
            "oxa":   oxa,
            "kl":    kl,
            "ocl":   ocl,
            "kombi": kombi,
            "cov":   n,
            "cont":  cont or "Unknown",
            "c":     (md.get("c") or NA),
            "s":     (md.get("s") or NA),
            "y":     (md.get("y") or NA),
            "h":     (md.get("h") or NA),
            "gl":    md.get("gl"),
            "ct":    md.get("ct"),
            "n50":   md.get("n50"),
            "gc":    md.get("gc"),
            "plat":  md.get("plat") or NA,
        })
    return rows


def compute_stats(rows):
    st_c  = Counter(r["st"]  for r in rows if r["st"]  != "Not Assigned")
    kl_c  = Counter(r["kl"]  for r in rows if r["kl"]  != "Not Assigned")
    ocl_c = Counter(r["ocl"] for r in rows if r["ocl"] != "Not Assigned")
    kombi_c = Counter(r["kombi"] for r in rows if "?" not in r["kombi"])
    cov_c = Counter(r["cov"] for r in rows)
    return {
        "total":        len(rows),
        "st_typed":     sum(st_c.values()),
        "kl_typed":     sum(kl_c.values()),
        "ocl_typed":    sum(ocl_c.values()),
        "kombi_typed":  sum(kombi_c.values()),
        "unique_st":    len(st_c),
        "unique_kl":    len(kl_c),
        "unique_ocl":   len(ocl_c),
        "unique_kombi": len(kombi_c),
        "top_st":       st_c.most_common(1)[0]   if st_c    else ("—", 0),
        "top_kombi":    kombi_c.most_common(1)[0] if kombi_c else ("—", 0),
        "cov_dist":     sorted(cov_c.items(), reverse=True),
        "countries":    len({r["c"] for r in rows if r["c"] != NA}),
        "continents":   sorted({r["cont"] for r in rows if r["cont"] != "Unknown"}),
        "generated":    datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }


# ─── NAV ───────────────────────────────────────────────────────────────
NAV = [
    ("index.html",         "Home",       False),
    ("pages/mlst.html",    "MLST",       False),
    ("pages/capsule.html", "Capsule",    False),
    ("master.html",        "Master",     False),
    ("pages/amr.html",     "AMR",        False),
    ("pages/vfdb.html",    "Virulence",  False),
    ("pages/plasmid.html", "Plasmid",    False),
    ("statistics.html",    "Statistics", True),
    ("geography.html",     "Geography",  False),
    ("trends.html",        "Trends",     False),
    ("compare.html",       "Compare",    False),
    ("lineages.html",      "Lineages",   False),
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
# CSS (family standard — unchanged from v1)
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
    color:var(--accent); line-height:1; }
.argus-nav .brand-tagline { font-size:1.0em; font-weight:400; color:#94a3b8;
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
.page-header .subtitle { color:#cbd5e1; font-size:1.05em; margin-bottom:26px; }
.stat-row { display:grid;
    grid-template-columns:repeat(auto-fit,minmax(150px,1fr));
    gap:12px; max-width:1500px; }
.stat-card { background:rgba(255,255,255,0.055);
    border:1px solid rgba(255,255,255,0.1);
    border-radius:10px; padding:14px 16px;
    backdrop-filter:blur(8px); transition:all 0.2s; }
.stat-card:hover { background:rgba(255,255,255,0.09);
    border-color:#0d948866; transform:translateY(-2px); }
.stat-card .value { font-size:1.65em; font-weight:900; color:#5eead4;
    line-height:1.1; letter-spacing:-0.5px; }
.stat-card .label { font-size:0.74em; color:#cbd5e1;
    text-transform:uppercase; letter-spacing:0.6px;
    margin-top:4px; font-weight:600; }

main { max-width:1500px; margin:0 auto; padding:24px 32px 60px; }

.filter-bar { background:var(--card); border-radius:14px;
    padding:16px 20px; box-shadow:0 2px 12px rgba(0,0,0,0.06);
    border:2px solid #0d948833; margin-bottom:22px;
    display:flex; flex-wrap:wrap; gap:12px; align-items:center; }
.filter-bar .title { font-size:0.82em; font-weight:800;
    color:var(--accent-dark); letter-spacing:1px;
    text-transform:uppercase; margin-right:6px; }
.filter-label { display:flex; flex-direction:column; gap:4px;
    font-size:0.72em; color:var(--muted); font-weight:700;
    text-transform:uppercase; letter-spacing:0.4px; }
.filter-select { padding:9px 12px; border:2px solid var(--border);
    border-radius:8px; background:white; font-size:0.9em;
    font-family:inherit; color:var(--text); min-width:130px;
    cursor:pointer; outline:none; }
.filter-select:focus { border-color:var(--accent); }
.filter-clear { padding:9px 16px; border:2px solid var(--border);
    border-radius:8px; background:white; font-family:inherit;
    font-size:0.85em; font-weight:700; color:var(--muted);
    cursor:pointer; transition:all 0.15s;
    text-transform:uppercase; letter-spacing:0.4px; margin-left:auto; }
.filter-clear:hover:not(:disabled) { border-color:#ef4444; color:#991b1b; }
.filter-clear:disabled { opacity:0.4; cursor:not-allowed; }

.filter-chips { display:flex; flex-wrap:wrap; gap:8px; margin-bottom:20px; }
.chip { display:inline-flex; align-items:center; gap:8px;
    padding:6px 12px; border-radius:20px;
    background:#0d948822; color:var(--accent-dark);
    font-size:0.82em; font-weight:700; border:1px solid #0d948844; }
.chip button { background:none; border:none; cursor:pointer;
    color:var(--accent-dark); font-size:1.15em; line-height:1;
    padding:0; font-weight:900; }

.section-title { font-size:1.25em; color:var(--navy); margin:30px 0 8px;
    font-weight:800; padding-bottom:8px;
    border-bottom:3px solid var(--accent); display:inline-block; }
.section-desc { color:var(--muted); font-size:0.92em;
    margin-bottom:20px; max-width:900px; }
.section-desc code { background:#f1f5f9; padding:1px 6px; border-radius:4px;
    font-family:'SF Mono',Monaco,monospace; font-size:0.85em; }

.chart-grid { display:grid; gap:20px; margin-bottom:24px; }
.chart-grid.four  { grid-template-columns:repeat(auto-fit,minmax(280px,1fr)); }
.chart-grid.two   { grid-template-columns:repeat(auto-fit,minmax(440px,1fr)); }
.chart-grid.full  { grid-template-columns:1fr; }
.chart-card { background:var(--card); border-radius:14px;
    border:1px solid var(--border); box-shadow:0 2px 8px rgba(0,0,0,0.04);
    padding:18px 20px; transition:all 0.2s; }
.chart-card:hover { box-shadow:0 8px 24px rgba(0,0,0,0.08); }
.chart-card h3 { font-size:1.0em; color:var(--navy);
    font-weight:800; margin-bottom:4px; }
.chart-card .chart-sub { font-size:0.78em; color:var(--muted);
    margin-bottom:14px; }
.chart-canvas-wrap { position:relative; height:280px; }
.chart-canvas-wrap.tall { height:420px; }
.chart-canvas-wrap.short { height:240px; }

/* ── Crosstab explorer ── */
.combo-panel {
    background:linear-gradient(135deg, #042f2e 0%, #0a1628 100%);
    color:white; border-radius:16px; padding:26px 30px;
    margin-bottom:24px; box-shadow:0 12px 32px rgba(4,47,46,0.35);
    position:relative; overflow:hidden; }
.combo-panel::before { content:''; position:absolute; inset:0;
    background-image:radial-gradient(circle,rgba(94,234,212,0.12) 1px,transparent 1px);
    background-size:30px 30px; opacity:0.5; pointer-events:none; }
.combo-panel .combo-head { position:relative; z-index:1;
    display:flex; align-items:center; gap:12px; margin-bottom:16px; }
.combo-panel .combo-head h2 { font-size:1.3em; font-weight:900;
    color:#5eead4; letter-spacing:0.3px; }
.combo-panel .combo-head .badge { background:#0d9488; color:white;
    padding:3px 12px; border-radius:12px;
    font-size:0.72em; font-weight:900; letter-spacing:0.6px; }
.combo-controls { position:relative; z-index:1;
    display:flex; flex-wrap:wrap; gap:14px; margin-bottom:18px; }
.combo-control { display:flex; flex-direction:column; gap:5px; }
.combo-control label { font-size:0.7em; font-weight:800;
    text-transform:uppercase; letter-spacing:0.8px; color:#a7f3d0; }
.combo-control select { padding:10px 14px; border:2px solid #10b98155;
    border-radius:8px; background:rgba(255,255,255,0.1);
    color:white; font-family:inherit; font-size:0.92em; font-weight:700;
    cursor:pointer; outline:none; min-width:160px; transition:all 0.15s; }
.combo-control select:hover,
.combo-control select:focus { border-color:#6ee7b7; background:rgba(255,255,255,0.15); }
.combo-control select option { background:#042f2e; color:white; }

.combo-result { position:relative; z-index:1;
    background:rgba(255,255,255,0.05);
    border:1px solid rgba(255,255,255,0.1);
    border-radius:12px; padding:20px;
    backdrop-filter:blur(8px); overflow-x:auto; }
.combo-empty { text-align:center; padding:40px 20px;
    color:#a7f3d0; font-size:0.95em; }
.xtab-table { border-collapse:separate; border-spacing:3px; font-size:0.82em; }
.xtab-table th { font-weight:700; color:#d1fae5; padding:8px 10px;
    font-family:'SF Mono',Monaco,monospace; font-size:0.82em;
    text-align:center; white-space:nowrap; }
.xtab-table th.row-header { text-align:right; padding-right:12px;
    color:white; font-weight:800; }
.xtab-table td { width:60px; height:38px;
    text-align:center; vertical-align:middle;
    font-weight:700; border-radius:5px; color:white; font-size:0.8em;
    font-family:'SF Mono',Monaco,monospace; transition:transform 0.12s; }
.xtab-table td:hover { transform:scale(1.1); z-index:2;
    box-shadow:0 4px 12px rgba(0,0,0,0.3); }

/* ── How-to (first-timer panel, MLST v3 style) ── */
.howto {
    background: var(--card); border: 1px solid var(--border); border-radius: 12px;
    margin-bottom: 20px; box-shadow: 0 2px 8px rgba(0,0,0,0.04); overflow: hidden;
}
.howto summary {
    cursor: pointer; padding: 13px 20px; font-weight: 700; font-size: 0.95em;
    color: var(--text); user-select: none; list-style: none;
    display: flex; align-items: center; gap: 8px;
}
.howto summary::-webkit-details-marker { display: none; }
.howto summary::after {
    content: '\25B8'; margin-left: auto; color: var(--muted);
    transition: transform 0.15s; font-size: 1.1em;
}
.howto[open] summary::after { transform: rotate(90deg); }
.howto summary:hover { color: var(--accent); }
.howto-body {
    padding: 6px 20px 16px; font-size: 0.9em; color: #334155;
    border-top: 1px solid var(--border);
}
.howto-body ul { margin: 10px 0 4px; padding-left: 20px; }
.howto-body li { margin-bottom: 7px; font-weight: 500; }
.howto-body strong { color: var(--accent-dark); }
.howto-body code {
    background: #ecfdf5; color: #0f766e; font-weight: 800;
    padding: 1px 6px; border-radius: 4px; font-size: 0.92em;
    border: 1px solid #99f6e4;
    font-family: 'SF Mono', Monaco, monospace;
}

/* ── Note block ── */
.note-block { background:#f0fdfa; border:1px solid #99f6e4;
    border-radius:12px; padding:18px 22px; margin-top:26px;
    font-size:0.9em; color:#134e4a; }
.note-block h3 { font-size:1em; margin-bottom:8px; color:#0f766e; }
.note-block p { margin:6px 0; }
.note-block code { background:#ccfbf1; padding:1px 6px; border-radius:4px;
    font-family:'SF Mono',Monaco,monospace; font-size:0.88em; }
.note-block a { color:#0f766e; font-weight:700; }
.note-block .cite { margin-top:10px; padding-top:10px; border-top:1px dashed #99f6e4; }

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
    .argus-nav .brand-tagline { max-width:100%; }
    .argus-nav .brand-emoji { font-size:3.6em; }
    .argus-nav .brand-name { font-size:2.2em; }
    .chart-grid.four, .chart-grid.two { grid-template-columns:1fr; }
}
@media (max-width:700px) {
    .page-header { padding:28px 20px 24px; }
    .page-header h1 { font-size:1.8em; }
    main { padding:20px 16px 40px; }
    .argus-nav { padding:14px 16px; }
    .filter-bar { padding:12px 14px; }
    .combo-panel { padding:20px; }
}
"""


# ═══════════════════════════════════════════════════════════════════════════
# JS (v2 — combo classes, continents, QC scatter, histogram, cumulative)
# ═══════════════════════════════════════════════════════════════════════════
JS = r"""
const ALL = __ROWS_JSON__;
const IC_COLORS = __IC_COLORS__;
const CONTINENT_COLORS = __CONTINENT_COLORS__;

const state = { ic: '', kl: '', ocl: '', c: '', s: '', y: '', cont: '' };
const charts = {};

function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g,'&amp;').replace(/</g,'&lt;')
        .replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}
function destroy(id) { if (charts[id]) { charts[id].destroy(); delete charts[id]; } }

function getFiltered() {
    return ALL.filter(r => {
        if (state.ic   && r.ic   !== state.ic)   return false;
        if (state.kl   && r.kl   !== state.kl)   return false;
        if (state.ocl  && r.ocl  !== state.ocl)  return false;
        if (state.c    && r.c    !== state.c)    return false;
        if (state.s    && r.s    !== state.s)    return false;
        if (state.y    && r.y    !== state.y)    return false;
        if (state.cont && r.cont !== state.cont) return false;
        return true;
    });
}

function counter(rows, field, exclude) {
    const c = new Map();
    for (const r of rows) {
        const v = r[field];
        if (!v || v === '—' || (exclude && exclude.has(v))) continue;
        c.set(v, (c.get(v) || 0) + 1);
    }
    return [...c.entries()].sort((a, b) => b[1] - a[1]);
}

// ── stats strip ──
function renderStats(filtered) {
    const total = filtered.length;
    const ic2 = filtered.filter(r => r.ic === 'IC2').length;
    const full = filtered.filter(r => r.cov === 4).length;
    const kombis = filtered.filter(r => r.kombi.indexOf('?') === -1);
    const uniqueCombos = new Set(kombis.map(r => r.kombi)).size;
    const countries = new Set(filtered.map(r => r.c).filter(v => v && v !== '—')).size;

    const cards = [
        { v: total.toLocaleString(),     l: 'Accessions' },
        { v: full.toLocaleString(),      l: 'Fully Typed (4/4)' },
        { v: (total ? (full/total*100).toFixed(1) : 0) + '%', l: 'Full Coverage' },
        { v: uniqueCombos.toLocaleString(), l: 'Unique ST-K:O' },
        { v: countries.toLocaleString(), l: 'Countries' },
        { v: ic2.toLocaleString(),       l: 'IC2 (Global Clone)' },
        { v: (total ? (ic2/total*100).toFixed(1) : 0) + '%', l: 'IC2 %' },
    ];
    document.getElementById('stat-row').innerHTML = cards.map(c =>
        `<div class="stat-card"><div class="value">${esc(c.v)}</div><div class="label">${esc(c.l)}</div></div>`
    ).join('');
}

// ── filters UI ──
function buildFilters() {
    const specs = [
        ['ic',   'IC',              ALL.map(r => r.ic)],
        ['kl',   'KL Type',         ALL.map(r => r.kl)],
        ['ocl',  'OCL Type',       ALL.map(r => r.ocl)],
        ['c',    'Country',         ALL.map(r => r.c)],
        ['s',    'Source',          ALL.map(r => r.s)],
        ['y',    'Collection Year', ALL.map(r => r.y)],
        ['cont', 'Continent',       ALL.map(r => r.cont)],
    ];
    const bar = document.getElementById('filter-bar');
    const html = specs.map(([key, label, vals]) => {
        const uniq = [...new Set(vals.filter(v =>
            v && v !== '—' && v !== 'Not Assigned' && v !== 'NOIC' && v !== 'Unknown'))];
        uniq.sort(key === 'ic' || key === 'kl' || key === 'ocl'
            ? numericPrefixedSort
            : key === 'y' ? yearSort : alphaSort);
        const opts = uniq.map(v =>
            `<option value="${esc(v)}">${esc(v)}</option>`).join('');
        return `<label class="filter-label"><span>${label}</span>
            <select class="filter-select" data-key="${key}">
                <option value="">All (${uniq.length})</option>${opts}
            </select></label>`;
    }).join('');
    bar.insertAdjacentHTML('afterbegin', `<span class="title">🎛️ Filter</span>${html}`);
    bar.querySelectorAll('.filter-select').forEach(sel => {
        sel.addEventListener('change', () => {
            state[sel.dataset.key] = sel.value;
            render();
        });
    });
    document.getElementById('flt-clear').addEventListener('click', () => {
        for (const k in state) state[k] = '';
        document.querySelectorAll('.filter-select').forEach(s => s.value = '');
        render();
    });
}
function alphaSort(a, b) { return a.toLowerCase().localeCompare(b.toLowerCase()); }
function yearSort(a, b) { return (parseInt(a) || 99999) - (parseInt(b) || 99999); }
function numericPrefixedSort(a, b) {
    const ma = String(a).match(/^([A-Za-z]+)(\d+)/);
    const mb = String(b).match(/^([A-Za-z]+)(\d+)/);
    if (ma && mb) {
        if (ma[1] !== mb[1]) return ma[1].localeCompare(mb[1]);
        return parseInt(ma[2]) - parseInt(mb[2]);
    }
    return String(a).localeCompare(String(b));
}

// ── chips ──
function renderChips() {
    const labels = { ic: 'IC', kl: 'KL', ocl: 'OCL', c: 'Country',
                     s: 'Source', y: 'Year', cont: 'Continent' };
    const active = Object.entries(state).filter(([, v]) => v);
    const el = document.getElementById('filter-chips');
    el.innerHTML = active.map(([k, v]) =>
        `<span class="chip">${labels[k]}: <strong>${esc(v)}</strong>
         <button data-key="${k}" aria-label="Clear ${labels[k]}">×</button></span>`
    ).join('');
    el.querySelectorAll('.chip button').forEach(btn => {
        btn.addEventListener('click', () => {
            const k = btn.dataset.key;
            state[k] = '';
            const sel = document.querySelector(`.filter-select[data-key="${k}"]`);
            if (sel) sel.value = '';
            render();
        });
    });
}

// ── shared helpers ──
const GENERIC_PALETTE = ['#0d9488','#14b8a6','#06b6d4','#0891b2','#155e75',
                         '#7c3aed','#ec4899','#f59e0b','#dc2626','#84cc16',
                         '#64748b','#a855f7'];

function topN(entries, n) {
    if (entries.length <= n) return entries.slice();
    const top  = entries.slice(0, n);
    const rest = entries.slice(n).reduce((a, [, c]) => a + c, 0);
    top.push([`Other (${entries.length - n})`, rest]);
    return top;
}

function toggleChip(field, value) {
    if (!field) return;
    state[field] = (state[field] === value) ? '' : value;
    const sel = document.querySelector(`.filter-select[data-key="${field}"]`);
    if (sel) sel.value = state[field];
    render();
}

// ── donut ──
function makeDonut(canvasId, entries, colors, opts) {
    opts = opts || {};
    destroy(canvasId);
    const ctx = document.getElementById(canvasId);
    if (!ctx) return;
    charts[canvasId] = new Chart(ctx, {
        type: 'doughnut',
        data: {
            labels: entries.map(e => e[0]),
            datasets: [{
                data: entries.map(e => e[1]),
                backgroundColor: colors,
                borderColor: '#fff',
                borderWidth: 2,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '58%',
            plugins: {
                legend: {
                    position: 'right',
                    labels: {
                        boxWidth: 12, padding: 10, font: { size: 11 },
                        generateLabels: chart => {
                            const d = chart.data;
                            const t = d.datasets[0].data.reduce((a, b) => a + b, 0);
                            return d.labels.map((l, i) => {
                                const count = d.datasets[0].data[i];
                                const pct   = t ? ((count / t) * 100).toFixed(1) : 0;
                                return {
                                    text: `${l} (${pct}%)`,
                                    fillStyle: d.datasets[0].backgroundColor[i],
                                    strokeStyle: '#fff', lineWidth: 1, index: i,
                                };
                            });
                        },
                    },
                    onClick: (e, item, legend) => {
                        if (!item || !opts.filterKey) return;
                        toggleChip(opts.filterKey, legend.chart.data.labels[item.index]);
                    },
                },
                tooltip: {
                    callbacks: {
                        label: c => {
                            const t = c.dataset.data.reduce((a, b) => a + b, 0);
                            const pct = t ? ((c.parsed / t) * 100).toFixed(1) : 0;
                            return `${c.label}: ${c.parsed.toLocaleString()} (${pct}%)`;
                        },
                    },
                },
            },
            onHover: (e, item) => {
                e.native.target.style.cursor =
                    (item.length && opts.filterKey) ? 'pointer' : 'default';
            },
        },
    });
}

// ── horizontal bar ──
function makeBar(canvasId, entries, colors, filterKey) {
    destroy(canvasId);
    const ctx = document.getElementById(canvasId);
    if (!ctx) return;
    charts[canvasId] = new Chart(ctx, {
        type: 'bar',
        data: {
            labels: entries.map(e => e[0]),
            datasets: [{ data: entries.map(e => e[1]),
                         backgroundColor: colors, borderRadius: 5 }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: {
                legend: { display: false },
                tooltip: { callbacks: { label: c => `${c.parsed.x.toLocaleString()} genomes` } },
            },
            onClick: (e, items) => {
                if (!items.length || !filterKey) return;
                toggleChip(filterKey, entries[items[0].index][0]);
            },
            onHover: (e, items) => {
                e.native.target.style.cursor =
                    (items.length && filterKey) ? 'pointer' : 'default';
            },
            scales: {
                x: { beginAtZero: true, grid: { color: '#f1f5f9' },
                     ticks: { callback: v => v >= 1000 ? (v/1000) + 'k' : v } },
                y: { grid: { display: false }, ticks: { font: { size: 11 }, autoSkip: false } },
            },
        },
    });
}

// ── year line (with NEW cumulative curve) ──
function makeYearLine(rows) {
    const counts = new Map();
    for (const r of rows) {
        const y = r.y;
        if (!y || !/^\d{4}$/.test(y)) continue;
        counts.set(y, (counts.get(y) || 0) + 1);
    }
    const years = [...counts.keys()].sort();
    destroy('c-year');
    const ctx = document.getElementById('c-year');
    if (!ctx || !years.length) return;
    let acc = 0;
    const cumulative = years.map(y => (acc += counts.get(y)));
    charts['c-year'] = new Chart(ctx, {
        type: 'line',
        data: {
            labels: years,
            datasets: [
                {
                    label: 'Genomes per year',
                    data: years.map(y => counts.get(y)),
                    borderColor: '#0d9488', backgroundColor: '#0d948822',
                    borderWidth: 2.5, pointRadius: 3, pointHoverRadius: 6,
                    tension: 0.25, fill: true,
                },
                {
                    label: 'Cumulative',
                    data: cumulative,
                    borderColor: '#f59e0b', backgroundColor: 'transparent',
                    borderWidth: 2, borderDash: [6, 4],
                    pointRadius: 0, pointHoverRadius: 5,
                    tension: 0.25, fill: false,
                },
            ],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: {
                legend: { position: 'top', labels: { boxWidth: 14, font: { size: 11 } } },
                tooltip: { mode: 'index', intersect: false },
            },
            scales: {
                y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                x: { grid: { display: false },
                     ticks: { maxRotation: 60, autoSkip: true, maxTicksLimit: 30 } },
            },
        },
    });
}

// ── NEW: GC% × N50 scatter ──
function makeScatter(rows) {
    const id = 'c-qc';
    destroy(id);
    const ctx = document.getElementById(id);
    if (!ctx) return;
    const pts = rows
        .map(r => ({ x: r.gc, y: r.n50, a: r.a }))
        .filter(p => isFinite(p.x) && isFinite(p.y) && p.x > 0 && p.y > 0);
    if (!pts.length) return;
    charts[id] = new Chart(ctx, {
        type: 'scatter',
        data: {
            datasets: [{
                label: 'Genomes',
                data: pts,
                backgroundColor: '#0d9488aa',
                pointRadius: 4, pointHoverRadius: 7,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: {
                legend: { display: false },
                tooltip: {
                    callbacks: {
                        label: c => `${c.raw.a}: ${c.raw.x}% GC · N50 ${c.raw.y.toLocaleString()} bp`,
                    },
                },
            },
            scales: {
                x: { title: { display: true, text: 'GC content (%)' },
                     grid: { color: '#f1f5f9' } },
                y: { title: { display: true, text: 'Contig N50 (bp)' },
                     grid: { color: '#f1f5f9' },
                     ticks: { callback: v => v >= 1000 ? (v/1000) + 'k' : v } },
            },
        },
    });
}

// ── NEW: genome-size histogram ──
function makeLengthHist(rows) {
    const id = 'c-size';
    destroy(id);
    const ctx = document.getElementById(id);
    if (!ctx) return;
    const vals = rows.map(r => Number(r.gl))
        .filter(v => isFinite(v) && v > 0);
    if (!vals.length) return;
    const binW = 0.2;
    const min = Math.floor(Math.min(...vals) / binW) * binW;
    const max = Math.ceil(Math.max(...vals) / binW) * binW;
    const nb  = Math.max(1, Math.round((max - min) / binW));
    const counts = new Array(nb).fill(0);
    for (const v of vals) {
        let i = Math.floor((v - min) / binW);
        if (i < 0) i = 0;
        if (i >= nb) i = nb - 1;
        counts[i]++;
    }
    charts[id] = new Chart(ctx, {
        type: 'bar',
        data: {
            labels: counts.map((_, i) => (min + i * binW + binW / 2).toFixed(2)),
            datasets: [{ data: counts, backgroundColor: '#14b8a6', borderRadius: 4 }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: {
                legend: { display: false },
                tooltip: { callbacks: { label: c => ' ' + c.parsed.y.toLocaleString() + ' genomes' } },
            },
            scales: {
                x: { title: { display: true, text: 'Genome size (Mbp)' },
                     grid: { display: false } },
                y: { beginAtZero: true, grid: { color: '#f1f5f9' },
                     title: { display: true, text: 'Genomes' } },
            },
        },
    });
}

// ── NEW (v3): stacked horizontal bar ──
function makeStackedBar(canvasId, labels, datasets) {
    destroy(canvasId);
    const ctx = document.getElementById(canvasId);
    if (!ctx) return;
    charts[canvasId] = new Chart(ctx, {
        type: 'bar',
        data: { labels: labels, datasets: datasets },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: {
                legend: { position: 'top', labels: { boxWidth: 12, font: { size: 11 } } },
                tooltip: { callbacks: { label: c =>
                    ` ${c.dataset.label}: ${c.parsed.x.toLocaleString()} genomes` } },
            },
            scales: {
                x: { stacked: true, beginAtZero: true, grid: { color: '#f1f5f9' },
                     ticks: { callback: v => v >= 1000 ? (v/1000) + 'k' : v } },
                y: { stacked: true, grid: { display: false },
                     ticks: { font: { size: 11 }, autoSkip: false } },
            },
        },
    });
}

// ── NEW (v3): typing completeness over time (% fully typed 4/4 per year) ──
function makeCoverageLine(rows) {
    const id = 'c-covyear';
    destroy(id);
    const ctx = document.getElementById(id);
    if (!ctx) return;
    const tot = new Map(), full = new Map();
    for (const r of rows) {
        const y = r.y;
        if (!y || !/^\d{4}$/.test(y)) continue;
        tot.set(y, (tot.get(y) || 0) + 1);
        if (r.cov === 4) full.set(y, (full.get(y) || 0) + 1);
    }
    const years = [...tot.keys()].sort();
    if (!years.length) return;
    charts[id] = new Chart(ctx, {
        type: 'line',
        data: {
            labels: years,
            datasets: [{
                label: 'Fully typed (4/4)',
                data: years.map(y =>
                    tot.get(y) ? +(((full.get(y) || 0) / tot.get(y)) * 100).toFixed(1) : 0),
                borderColor: '#0d9488', backgroundColor: '#0d948822',
                borderWidth: 2.5, pointRadius: 3, pointHoverRadius: 6,
                tension: 0.25, fill: true,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: {
                legend: { display: false },
                tooltip: { callbacks: { label: c => ` ${c.parsed.y}% fully typed` } },
            },
            scales: {
                y: { min: 0, max: 100, grid: { color: '#f1f5f9' },
                     ticks: { callback: v => v + '%' } },
                x: { grid: { display: false },
                     ticks: { maxRotation: 60, autoSkip: true, maxTicksLimit: 30 } },
            },
        },
    });
}

// ── crosstab explorer ──
const CROSS_FIELDS = [
    ['ic',    'IC'],
    ['st',    'Pasteur ST'],
    ['stox',  'Oxford ST'],
    ['oxa',   'OXA-51 variant'],
    ['kl',    'KL type'],
    ['ocl',   'OCL type'],
    ['kombi', 'ST-K:O combination'],
    ['c',     'Country'],
    ['s',     'Source'],
    ['y',     'Year'],
    ['cont',  'Continent'],
];

const CROSS_STATE = { x: 'ic', y: 'cont', metric: 'count', topn: 10 };

function buildCrosstab() {
    const opts = CROSS_FIELDS.map(([k, l]) =>
        `<option value="${k}">${l}</option>`).join('');
    const xSel = document.getElementById('cross-x');
    const ySel = document.getElementById('cross-y');
    xSel.innerHTML = opts; ySel.innerHTML = opts;
    xSel.value = CROSS_STATE.x; ySel.value = CROSS_STATE.y;

    xSel.addEventListener('change', () => { CROSS_STATE.x = xSel.value; renderCrosstab(); });
    ySel.addEventListener('change', () => { CROSS_STATE.y = ySel.value; renderCrosstab(); });
    document.getElementById('cross-metric').addEventListener('change', e => {
        CROSS_STATE.metric = e.target.value; renderCrosstab();
    });
    document.getElementById('cross-topn').addEventListener('change', e => {
        CROSS_STATE.topn = parseInt(e.target.value, 10); renderCrosstab();
    });
}

function renderCrosstab() {
    const filtered = getFiltered();
    const out = document.getElementById('cross-result');
    const xf = CROSS_STATE.x, yf = CROSS_STATE.y;

    if (filtered.length === 0) {
        out.innerHTML = '<div class="combo-empty">No data with current filters</div>';
        return;
    }

    const xVals = counter(filtered, xf).slice(0, CROSS_STATE.topn).map(e => e[0]);
    const yVals = counter(filtered, yf).slice(0, CROSS_STATE.topn).map(e => e[0]);

    const grid = {};
    for (const y of yVals) { grid[y] = {}; for (const x of xVals) grid[y][x] = 0; }
    for (const r of filtered) {
        const x = r[xf], y = r[yf];
        if (!x || !y || !(y in grid) || !(x in grid[y])) continue;
        grid[y][x] += 1;
    }

    const rowTotals = {}, colTotals = {};
    for (const y of yVals) rowTotals[y] = xVals.reduce((a, x) => a + grid[y][x], 0);
    for (const x of xVals) colTotals[x] = yVals.reduce((a, y) => a + grid[y][x], 0);

    let maxVal = 0;
    for (const y of yVals) for (const x of xVals)
        if (grid[y][x] > maxVal) maxVal = grid[y][x];

    const stops = [[19,78,74],[15,118,110],[13,148,136],[20,184,166],[94,234,212],[204,251,241]];
    function colorFor(v) {
        if (v === 0) return 'rgba(255,255,255,0.06)';
        const t = Math.pow(v / maxVal, 0.55);
        const idx = Math.min(stops.length - 1, Math.floor(t * stops.length));
        const s = stops[idx];
        return `rgb(${s[0]},${s[1]},${s[2]})`;
    }
    function textColorFor(v) {
        if (v === 0) return '#64748b';
        return Math.pow(v / maxVal, 0.55) > 0.5 ? '#ffffff' : '#042f2e';
    }
    function cellDisplay(v, rTot, cTot) {
        if (CROSS_STATE.metric === 'count')   return v.toLocaleString();
        if (CROSS_STATE.metric === 'pct-row') return rTot ? ((v / rTot) * 100).toFixed(0) + '%' : '0%';
        if (CROSS_STATE.metric === 'pct-col') return cTot ? ((v / cTot) * 100).toFixed(0) + '%' : '0%';
        return v;
    }

    let html = '<table class="xtab-table"><thead><tr><th></th>';
    for (const x of xVals) html += `<th>${esc(x)}</th>`;
    html += '<th style="padding-left:14px;color:#5eead4;">Total</th></tr></thead><tbody>';

    for (const y of yVals) {
        html += `<tr><th class="row-header">${esc(y)}</th>`;
        for (const x of xVals) {
            const v = grid[y][x];
            html += `<td style="background:${colorFor(v)};color:${textColorFor(v)};"
                          title="${esc(y)} × ${esc(x)}: ${v}">${cellDisplay(v, rowTotals[y], colTotals[x])}</td>`;
        }
        html += `<td style="padding-left:14px;color:#a7f3d0;font-weight:800;">${rowTotals[y].toLocaleString()}</td></tr>`;
    }
    html += '<tr><th class="row-header" style="color:#5eead4;">Total</th>';
    for (const x of xVals) {
        html += `<td style="color:#a7f3d0;font-weight:800;background:rgba(255,255,255,0.08);">${colTotals[x].toLocaleString()}</td>`;
    }
    html += `<td style="padding-left:14px;color:#5eead4;font-weight:900;background:rgba(255,255,255,0.12);">${filtered.length.toLocaleString()}</td>`;
    html += '</tr></tbody></table>';

    out.innerHTML = html;
}

// Set of partial ST-K:O classes (any '?' segment) — used to exclude them
// from the signature combinations bar.
function partialKombis(rows) {
    const s = new Set();
    for (const r of rows) if (String(r.kombi).indexOf('?') !== -1) s.add(r.kombi);
    return s;
}

// ── v3: two-segment combo classes ──
function kskOf(r) {
    return (r.st !== 'Not Assigned' ? r.st : 'ST?') + '-' +
           (r.kl !== 'Not Assigned' ? r.kl : 'KL?');
}
function ksoOf(r) {
    return (r.st !== 'Not Assigned' ? r.st : 'ST?') + '-' +
           (r.ocl !== 'Not Assigned' ? r.ocl : 'OCL?');
}
function countBy(rows, fn) {
    const m = new Map();
    for (const r of rows) {
        const v = fn(r);
        if (v.indexOf('?') !== -1) continue;
        m.set(v, (m.get(v) || 0) + 1);
    }
    return [...m.entries()].sort((a, b) => b[1] - a[1]);
}

// ── render orchestrator ──
function render() {
    const filtered = getFiltered();
    renderStats(filtered);
    renderChips();

    document.getElementById('flt-clear').disabled = !Object.values(state).some(v => v);

    // Donut: IC
    const icTop = topN(counter(filtered, 'ic', new Set(['NOIC'])), 10);
    makeDonut('c-ic', icTop,
        icTop.map(([k]) => IC_COLORS[k] || '#64748b'),
        { filterKey: 'ic' });

    // Donut: KL
    const klTop = topN(counter(filtered, 'kl', new Set(['Not Assigned'])), 8);
    makeDonut('c-kl', klTop,
        klTop.map((_, i) => GENERIC_PALETTE[i % GENERIC_PALETTE.length]),
        { filterKey: 'kl' });

    // Donut: OCL (NEW — now click-filterable via the OCL filter)
    const oclTop = topN(counter(filtered, 'ocl', new Set(['Not Assigned'])), 8);
    makeDonut('c-ocl', oclTop,
        oclTop.map((_, i) => GENERIC_PALETTE[(i + 4) % GENERIC_PALETTE.length]),
        { filterKey: 'ocl' });

    // Donut: coverage
    const cov = [0, 0, 0, 0, 0];
    for (const r of filtered) cov[r.cov]++;
    const covEntries = [
        ['4/4', cov[4]], ['3/4', cov[3]], ['2/4', cov[2]],
        ['1/4', cov[1]], ['0/4', cov[0]],
    ].filter(e => e[1] > 0);
    const covColors = { '4/4':'#0d9488','3/4':'#14b8a6','2/4':'#5eead4',
                        '1/4':'#f59e0b','0/4':'#ef4444' };
    makeDonut('c-coverage', covEntries, covEntries.map(([k]) => covColors[k]), null);

    // Bar: top Pasteur STs
    const stTop = counter(filtered, 'st', new Set(['Not Assigned'])).slice(0, 20);
    makeBar('c-st', stTop, stTop.map(() => '#0d9488'), null);

    // Bar: NEW — top ST-K:O combination classes (signature ABYSS feature,
    // fully-typed classes only; partials would just flatten the picture)
    const kombiTop = counter(filtered, 'kombi',
        partialKombis(filtered)).slice(0, 20);
    makeBar('c-kombi', kombiTop, kombiTop.map(() => '#7c3aed'), null);

    // NEW (v3): top Oxford STs
    const stoxTop = counter(filtered, 'stox', new Set(['Not Assigned'])).slice(0, 15);    makeBar('c-stox', stoxTop, stoxTop.map(() => '#155e75'), null);

    // NEW (v3): two-segment combo classes — St-K and St-O
    const kskTop = topN(countBy(filtered, kskOf), 15);
    makeBar('c-ksk', kskTop, kskTop.map(() => '#7c3aed'), null);
    const ksoTop = topN(countBy(filtered, ksoOf), 15);
    makeBar('c-kso', ksoTop, ksoTop.map(() => '#a855f7'), null);

    // NEW (v3): KL diversity across the dominant ICs (stacked)
    const icOrder = counter(filtered, 'ic', new Set(['NOIC'])).slice(0, 8);
    const klOrder = counter(filtered, 'kl', new Set(['Not Assigned'])).slice(0, 6);
    const klSet = new Set(klOrder.map(([k]) => k));
    const klxic = {};
    for (const [ic] of icOrder) {
        klxic[ic] = {};
        for (const [k] of klOrder) klxic[ic][k] = 0;
        klxic[ic]['Other KL'] = 0;
    }
    for (const r of filtered) {
        if (r.ic === 'NOIC' || r.kl === 'Not Assigned') continue;
        if (!(r.ic in klxic)) continue;
        klxic[r.ic][klSet.has(r.kl) ? r.kl : 'Other KL'] += 1;
    }
    const klxicLabels = icOrder.map(([ic]) => ic);
    const klxicSets = klOrder.map(([k], i) => ({
        label: k,
        data: icOrder.map(([ic]) => klxic[ic][k]),
        backgroundColor: GENERIC_PALETTE[i % GENERIC_PALETTE.length],
        borderRadius: 4,
    }));
    klxicSets.push({
        label: 'Other KL',
        data: icOrder.map(([ic]) => klxic[ic]['Other KL']),
        backgroundColor: '#94a3b8',
        borderRadius: 4,
    });
    makeStackedBar('c-klxic', klxicLabels, klxicSets);

    // NEW (v3): typing completeness over time
    makeCoverageLine(filtered);

    // Bar: NEW — top OXA-51 variants
    const oxaTop = counter(filtered, 'oxa', new Set(['—'])).slice(0, 15);
    makeBar('c-oxa', oxaTop, oxaTop.map(() => '#5b21b6'), null);

    // Bar: top sources (click filters by source)
    const sTop = counter(filtered, 's', new Set(['—'])).slice(0, 15);
    makeBar('c-source', sTop, sTop.map(() => '#0891b2'), 's');

    // Donut: NEW — continents (click filters by continent)
    const contTop = topN(counter(filtered, 'cont', new Set(['Unknown'])), 8);
    makeDonut('c-cont', contTop,
        contTop.map(([k]) => CONTINENT_COLORS[k] || '#94a3b8'),
        { filterKey: 'cont' });

    // Bar: top countries (click filters by country)
    const cTop = counter(filtered, 'c', new Set(['—'])).slice(0, 20);
    makeBar('c-country', cTop, cTop.map(() => '#14b8a6'), 'c');

    // Timeline (per-year + NEW cumulative curve)
    makeYearLine(filtered);

    // Donut: NEW — sequencing platforms
    const platTop = topN(counter(filtered, 'plat', new Set(['—'])), 6);
    makeDonut('c-plat', platTop,
        platTop.map((_, i) => GENERIC_PALETTE[(i + 2) % GENERIC_PALETTE.length]),
        null);

    // NEW: GC × N50 scatter
    makeScatter(filtered);

    // NEW: genome-size histogram
    makeLengthHist(filtered);

    // Crosstab
    renderCrosstab();
}

// ── Init ──
Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';

buildFilters();
buildCrosstab();
render();
"""


# ═══════════════════════════════════════════════════════════════════════════
# HTML body (v2 — new chart sections + note block with credits)
# ═══════════════════════════════════════════════════════════════════════════
HTML_BODY = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Statistics — ABYSS</title>
<meta name="description" content="Interactive statistics dashboard for the ABYSS A. baumannii genomic resource — typing distributions, ST-K:O combination classes, geography and assembly QC.">
<style>
__CSS__
</style>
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
        <div class="eyebrow">📊 STATISTICS DASHBOARD · v3</div>
        <h1>Interactive Statistics</h1>
        <div class="subtitle">Filter, combine, explore — every chart on this page responds to your filters</div>
        <div class="stat-row" id="stat-row"></div>
    </div>
</header>

<main>

    <details class="howto">
        <summary>📖 How to read this page</summary>
        <div class="howto-body">
            <ul>
                <li><strong>Every chart is a filter.</strong> Click a bar, slice or legend
                    item to narrow the whole dashboard; click again — or use the ✕ chips /
                    Clear filters — to release it.</li>
                <li><strong>Combination classes explained:</strong> the signature
                    <code>ST-K:O</code> class joins Pasteur ST × K-locus × OCL (e.g.
                    <code>ST2-KL2:OCL1</code>). The NEW <code>St-K</code> and
                    <code>St-O</code> charts show the two-segment versions, and a missing
                    typing never hides a genome — partial classes are simply excluded from
                    the rankings so every bar is fully typed.</li>
                <li><strong>Crosstab explorer</strong> (bottom, dark panel) crosses any two
                    dimensions with counts or row/column percentages. Try
                    <em>KL type × Country</em> after filtering <em>Continent: Europe</em>.</li>
                <li><strong>Typing completeness</strong> counts how many of the four typings
                    (Pasteur ST, IC, KL, OCL) resolved per genome — the NEW timeline chart
                    tracks the fully-typed 4/4 share by collection year. Data provenance:
                    Pasteur MLST (PubMLST) + Kaptive 3 capsule calls, joined with assembly
                    metadata.</li>
            </ul>
        </div>
    </details>

    <div class="filter-bar" id="filter-bar">
        <button class="filter-clear" id="flt-clear" disabled>✕ Clear filters</button>
    </div>
    <div class="filter-chips" id="filter-chips"></div>

    <h2 class="section-title">📐 Typing distributions</h2>
    <p class="section-desc">
        Click any slice or legend item to <strong>filter the whole page</strong>. Click again to remove.
        Active filters show as chips above. NEW: OCL is now a filter too.
    </p>

    <div class="chart-grid four">
        <div class="chart-card">
            <h3>International Clone</h3>
            <div class="chart-sub">IC assignment (Pasteur MLST)</div>
            <div class="chart-canvas-wrap"><canvas id="c-ic"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>KL capsule type</h3>
            <div class="chart-sub">Kaptive 3 KL calls</div>
            <div class="chart-canvas-wrap"><canvas id="c-kl"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>OCL type</h3>
            <div class="chart-sub">Outer core LPS locus · click to filter</div>
            <div class="chart-canvas-wrap"><canvas id="c-ocl"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Typing coverage</h3>
            <div class="chart-sub">Dimensions typed per accession (of 4)</div>
            <div class="chart-canvas-wrap"><canvas id="c-coverage"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">🏆 Rankings</h2>
    <p class="section-desc">Top sequence types and — NEW — the signature
        <strong>ST-K:O classes</strong>: one bar per Pasteur ST × K-locus × OCL combination,
        fully typed genomes only.</p>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top 20 Pasteur STs</h3>
            <div class="chart-sub">Sequence type call counts</div>
            <div class="chart-canvas-wrap tall"><canvas id="c-st"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Top 20 ST-K:O combinations</h3>
            <div class="chart-sub">ST × K-locus × OCL classes · what hides the outbreak clusters</div>
            <div class="chart-canvas-wrap tall"><canvas id="c-kombi"></canvas></div>
        </div>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top OXA-51 variants</h3>
            <div class="chart-sub">Intrinsic OXA-51/-66 allele calls</div>
            <div class="chart-canvas-wrap"><canvas id="c-oxa"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Top sources</h3>
            <div class="chart-sub">Clinical vs environmental isolation sites · click to filter</div>
            <div class="chart-canvas-wrap"><canvas id="c-source"></canvas></div>
        </div>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top 15 Oxford STs</h3>
            <div class="chart-sub">Oxford MLST scheme — cross-scheme view</div>
            <div class="chart-canvas-wrap tall"><canvas id="c-stox"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Top 15 St-K classes</h3>
            <div class="chart-sub">Pasteur ST × K-locus · two-segment combo</div>
            <div class="chart-canvas-wrap tall"><canvas id="c-ksk"></canvas></div>
        </div>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top 15 St-O classes</h3>
            <div class="chart-sub">Pasteur ST × OCL · two-segment combo</div>
            <div class="chart-canvas-wrap tall"><canvas id="c-kso"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>KL diversity by International Clone</h3>
            <div class="chart-sub">Top 8 ICs × top 6 KLs — stacked genome counts</div>
            <div class="chart-canvas-wrap tall"><canvas id="c-klxic"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">🌍 Geography</h2>
    <p class="section-desc">Continents are derived from country of collection. Click either chart to filter.</p>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>By continent</h3>
            <div class="chart-sub">Click a slice to filter by continent</div>
            <div class="chart-canvas-wrap"><canvas id="c-cont"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Top 20 countries</h3>
            <div class="chart-sub">Click a bar to filter by country</div>
            <div class="chart-canvas-wrap tall"><canvas id="c-country"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">📅 Collection timeline</h2>
    <p class="section-desc">Genome count by collection year, with the NEW cumulative curve showing how the resource has grown.</p>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>Year-by-year + cumulative</h3>
            <div class="chart-sub">Sparse years reflect sparse submission, not absence</div>
            <div class="chart-canvas-wrap short"><canvas id="c-year"></canvas></div>
        </div>
    </div>

    <div class="chart-grid full">
        <div class="chart-card">
            <h3>Typing completeness over time</h3>
            <div class="chart-sub">% of genomes fully typed (4/4) per collection year · NEW</div>
            <div class="chart-canvas-wrap short"><canvas id="c-covyear"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">🧪 Assembly QC</h2>
    <p class="section-desc">NEW — sequencing landscape and assembly quality from joined metadata.</p>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Sequencing platforms</h3>
            <div class="chart-sub">Normalized from sequencing_tech</div>
            <div class="chart-canvas-wrap"><canvas id="c-plat"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Genome size distribution</h3>
            <div class="chart-sub">200 kbp bins · A. baumannii ~3.9–4.3 Mbp expected</div>
            <div class="chart-canvas-wrap"><canvas id="c-size"></canvas></div>
        </div>
    </div>
    <div class="chart-grid full">
        <div class="chart-card">
            <h3>GC content × Contig N50</h3>
            <div class="chart-sub">One dot per genome · hover for accession · outliers may flag contamination or gaps</div>
            <div class="chart-canvas-wrap tall"><canvas id="c-qc"></canvas></div>
        </div>
    </div>

    <div class="combo-panel">
        <div class="combo-head">
            <h2>🎯 Crosstab Explorer</h2>
            <span class="badge">INTERACTIVE · NEW DIMENSIONS</span>
        </div>
        <p style="color:#a7f3d0;font-size:0.92em;margin-bottom:20px;position:relative;z-index:1;">
            Pick any two dimensions — now including <strong>Continent</strong> and the signature
            <strong>ST-K:O combination classes</strong> — and a metric. The crosstab recomputes live,
            respecting the filters above.
        </p>
        <div class="combo-controls">
            <div class="combo-control">
                <label>X-axis (columns)</label>
                <select id="cross-x"></select>
            </div>
            <div class="combo-control">
                <label>Y-axis (rows)</label>
                <select id="cross-y"></select>
            </div>
            <div class="combo-control">
                <label>Metric</label>
                <select id="cross-metric">
                    <option value="count">Count</option>
                    <option value="pct-row">% of row</option>
                    <option value="pct-col">% of column</option>
                </select>
            </div>
            <div class="combo-control">
                <label>Top N per axis</label>
                <select id="cross-topn">
                    <option value="5">Top 5</option>
                    <option value="10" selected>Top 10</option>
                    <option value="15">Top 15</option>
                    <option value="20">Top 20</option>
                </select>
            </div>
        </div>
        <div class="combo-result" id="cross-result">
            <div class="combo-empty">Loading…</div>
        </div>
    </div>

    <div class="note-block">
        <h3>About this dashboard</h3>
        <p>Every chart is a live view of the same filtered set — click a slice, bar or legend item to
        filter the whole page, click again to release. The <strong>Typing coverage</strong> donut counts how
        many of the four typings (Pasteur ST, IC, KL, OCL) resolved per genome; the signature
        <code>ST-K:O classes</code> (e.g. <code>ST2-KL2:OCL1</code>) combine all three loci of fully typed genomes.</p>
        <p><strong>Pasteur MLST</strong> is via <a href="https://pubmlst.org/organisms/acinetobacter-baumannii" target="_blank" rel="noopener">PubMLST</a>
        (7 housekeeping genes: <em>cpn60, fusA, gltA, pyrG, recA, rplB, rpoB</em>; IC1 = ST1, IC2 = ST2).
        <strong>K-locus + OCL capsule typing</strong> runs with
        <a href="https://github.com/klebgenomics/Kaptive" target="_blank" rel="noopener">Kaptive 3 — github.com/klebgenomics/Kaptive</a>.
        Geography and assembly QC are joined from <code>abyss_metadata.tsv</code> (country → continent mapping in-page).</p>
        <p>Try it: filter <em>Continent: Europe</em>, then set the crosstab to
        <em>KL type × Country</em> with <em>% of column</em> to see how K-loci distribute across national collections.</p>
        <p class="cite">📚 <strong>Please cite:</strong> Pasteur MLST via
        <a href="https://pubmlst.org/organisms/acinetobacter-baumannii" target="_blank" rel="noopener">PubMLST</a>
        · K-locus/OCL capsule typing with
        <a href="https://github.com/klebgenomics/Kaptive" target="_blank" rel="noopener">Kaptive 3</a> —
        Stanton TD, Holt KE, Wyres KL <em>et al.</em>
        <em>Microb Genom</em> 2025;11(6):001428.</p>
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

<script src="__ASSETS_JS__"></script>
<script>
__JS__
</script>
</body>
</html>
"""


# ═══════════════════════════════════════════════════════════════════════════
# HTML assembler
# ═══════════════════════════════════════════════════════════════════════════
def build_html(rows):
    rows_json     = json.dumps(rows, ensure_ascii=False).replace("</", "<\\/")
    ic_json       = json.dumps(IC_COLORS)
    cont_col_json = json.dumps(CONTINENT_COLORS)

    js = (JS
          .replace("__ROWS_JSON__",        rows_json)
          .replace("__IC_COLORS__",        ic_json)
          .replace("__CONTINENT_COLORS__", cont_col_json))

    nav_html = "\n".join(
        f'<a href="{href}"'
        + (' class="active"' if active else '')
        + f'>{label}</a>'
        for href, label, active in NAV
    )

    generated = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    return (HTML_BODY
            .replace("__CSS__",       CSS)
            .replace("__JS__",        js)
            .replace("__BRAND__",     BRAND_NAME_HTML)
            .replace("__NAV__",       nav_html)
            .replace("__GENERATED__", generated)
            .replace("__ASSETS_JS__", ASSETS_JS))


# ═══════════════════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════════════════
def main():
    ap = argparse.ArgumentParser(description="Generate the ABYSS statistics dashboard (v3)")
    ap.add_argument("--mlst",     default=MLST_TSV)
    ap.add_argument("--kaptive",  default=KAPTIVE_TSV)
    ap.add_argument("--capsule",  default=CAPSULE_TSV,
                    help="legacy fallback if kaptive_all.tsv is missing")
    ap.add_argument("--metadata", default=METADATA_TSV)
    ap.add_argument("-o", "--output", default=OUT_HTML)
    args = ap.parse_args()

    print("=" * 60)
    print("ABYSS STATISTICS DASHBOARD GENERATOR (v3)")
    print("=" * 60)

    print(f"📖 Loading metadata from {args.metadata}")
    meta = load_metadata(Path(args.metadata))
    print(f"   {len(meta):,} metadata records")

    print(f"📖 Loading MLST from {args.mlst}")
    mlst = load_mlst(Path(args.mlst))
    print(f"   {len(mlst):,} MLST calls")

    print(f"📖 Loading capsule typing (Kaptive 3)")
    kaptive, ksrc = load_kaptive(Path(args.kaptive), Path(args.capsule))
    if ksrc == "none":
        print(f"   ⚠️  No kaptive/capsule TSV found — KL/OCL/combo charts will be empty")
    else:
        print(f"   {len(kaptive):,} capsule calls  (source: {ksrc})")

    print("🔗 Merging per-accession rows...")
    rows = merge_all(mlst, kaptive, meta)
    print(f"   {len(rows):,} unique accessions")

    print("📊 Summary")
    st = compute_stats(rows)
    print(f"   ST typed:      {st['st_typed']:,}  ({st['unique_st']:,} unique)")
    print(f"   KL typed:      {st['kl_typed']:,}  ({st['unique_kl']:,} unique)")
    print(f"   OCL typed:     {st['ocl_typed']:,}  ({st['unique_ocl']:,} unique)")
    print(f"   Kombi typed:   {st['kombi_typed']:,}  ({st['unique_kombi']:,} unique ST-K:O)")
    print(f"   Top ST:        {st['top_st'][0]}  ({st['top_st'][1]:,})")
    print(f"   Top ST-K:O:    {st['top_kombi'][0]}  ({st['top_kombi'][1]:,})")
    print(f"   Countries:     {st['countries']:,}  ({len(st['continents'])} continents)")
    for c, n in st["cov_dist"]:
        print(f"   Coverage {c}/4: {n:>6,}")

    print("🎨 Building HTML...")
    html = build_html(rows)
    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    print("✅ Done.")


if __name__ == "__main__":
    main()