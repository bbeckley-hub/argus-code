#!/usr/bin/env python3
"""
generate_master.py — ABYSS Master table page (v3).

v3 upgrade (matches MLST v3 + Capsule v3):
  • FIXED: the 🧩 Combination filter now works in EVERY 🔗 Combo mode
    (St-K:O / St-K / St-O) — previously St-K and St-O selections returned
    zero rows because the combo select leaked into the generic filter loop.
  • Export emojis consistent with MLST: 🧬 Accessions is the FIRST,
    primary button (core deliverable); 🧪 BioSample / 📦 BioProject.
  • Pasteur ST, KL, OCL, OXA-51 and Source are searchable datalist inputs
    (exact match to apply) — no more 400-type cap.
  • NEW Region column (sub-country region), like MLST v3.
  • NEW collapsible "How to read this page" panel.
  • Search tips bigger + bold (MLST v3 style).
  • Nav brand-name teal (ABYSS color law).
  • Column-visibility storage key: abyss_master_cols_v3.

v2 upgrade (matches MLST v2 + Capsule v2 + Geography v4 standard):
  • Merges mlst_all.tsv + kaptive_all.tsv into ONE row per accession, then
    joins abyss_metadata.tsv for geography + assembly-QC context and the
    BioSample / BioProject accessions.
  • 36 table columns — including the signature ABYSS COMBO columns:
      Combo  = per-genome combination class "ST2-KL2:OCL1" (the full class)
      ksk    = ST-K   class  "ST2-KL2"
      kso    = ST-OCL class  "ST2-OCL1"
    missing segments show as ?, e.g. "ST2-?:OCL1". Combo + KSK + KSO are
    columns, filter dropdowns AND searchable tokens — the combination view
    other surveillance sites do not show.
  • Filter dropdowns: Continent, Country, IC, Pasteur ST, KL, OCL, OXA-51,
    Platform, Year + 3 combo dropdowns (St-K:O mode / St-K mode / St-O mode)
    populated live from the loaded data with counts.
  • Token search: st2, ost2164, ic2, noic, kl2, ocl1 exacts + universal
    substring, combinable: "st2 ic1 kl2 blood".
  • Numeric-aware sorting (ST, Year, QC columns; blanks sink to bottom).
  • Interactive charts: IC donut, top STs, top KLs, OXA-51 variants,
    top ST-K:O combinations, collection timeline — click any slice or bar
    to filter the table; charts update live with search + filters.
  • Export bar (v2d pattern): TSV / CSV / JSON always carry all 36 fields,
    plus deduplicated Accessions / BioSample / BioProject text exports.
  • Column-visibility storage key: abyss_master_cols_v2.
  • Pasteur MLST + Kaptive credits in the note block and footer.

Reads:   mlst_all.tsv          (typing columns, Pasteur ST / IC / OXA)
         kaptive_all.tsv       (KL + OCL typing from Kaptive 3)
         abyss_metadata.tsv    (joined metadata + QC + bs/bp accessions)
Writes:  ../docs/master.html
         ../docs/data/master_samples.json

Run from ~/abyss/merged:
    python3 generate_master.py

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import html
import json
import re
import argparse
import sys
from pathlib import Path
from datetime import datetime
from collections import Counter

# ═══════════════════════════════════════════════════════════════════════════
# CONFIG
# ═══════════════════════════════════════════════════════════════════════════
MODULE_TITLE    = "Master Table"
MODULE_SUBTITLE = ("Pasteur ST · IC · OXA-51 · K-locus (Kaptive 3) · OCL · "
                   "one row per accession · ST-K:O combination classes")
MODULE_ACCENT   = "#0d9488"
MODULE_ACCENT_D = "#115e59"
MLST_TSV        = "mlst_all.tsv"
KAPTIVE_TSV     = "kaptive_all.tsv"
METADATA_FILE   = "abyss_metadata.tsv"
OUT_HTML        = "../docs/master.html"
OUT_JSON        = "../docs/data/master_samples.json"
ASSETS_JS       = "assets/chart.min.js"
NA              = "—"


# ═══════════════════════════════════════════════════════════════════════════
# IC + PLATFORM normalization  (mirrors MLST v2 / Geography v4)
# ═══════════════════════════════════════════════════════════════════════════
IC_COLORS = {
    "IC1":   "#dc2626",
    "IC2":   "#991b1b",
    "IC3":   "#f59e0b",
    "IC4":   "#0891b2",
    "IC5":   "#7c3aed",
    "IC6":   "#ec4899",
    "IC7":   "#10b981",
    "IC8":   "#06b6d4",
    "IC9":   "#64748b",
    "IC10":  "#a855f7",
    "IC11":  "#f97316",
    "IC12":  "#84cc16",
    "NOIC":  "#94a3b8",
}

PLATFORM_TOKENS = [
    ("ILLUMINA",          "Illumina"),
    ("OXFORD_NANOPORE",   "Oxford Nanopore"),
    ("NANOPORE",          "Oxford Nanopore"),
    ("PACBIO_SMRT",       "PacBio"),
    ("PACBIO",            "PacBio"),
    ("ION_TORRENT",       "Ion Torrent"),
    ("ABI_SOLID",         "SOLiD"),
    ("BGISEQ",            "BGI"),
    ("DNBSEQ",            "BGI"),
    ("CAPILLARY",         "Capillary"),
    ("LS454",             "454"),
    ("COMPLETE_GENOMICS", "Complete Genomics"),
    ("ELEMENT",           "Element AVITI"),
]


def norm_platform(raw):
    """'ILLUMINA' -> 'Illumina'; unknown values pass through."""
    v = (raw or "").strip()
    if not v or v == NA:
        return NA
    u = v.upper()
    for token, label in PLATFORM_TOKENS:
        if token in u:
            return label
    return v


def _clean_typed(v):
    """Typed cell: '', ND, UNKNOWN, NA, None, nan -> None."""
    v = (v or "").strip()
    if not v or v.upper() in ("ND", "UNKNOWN", "NA", "NOT ASSIGNED",
                              "NONE", "NAN", "NULL"):
        return None
    return v


def clean_kl(raw):
    s = str(raw or "").strip()
    s = s.rstrip("-?").strip()          # 'None-' / 'KL3-' / 'KL12?-' first
    if not s or s.upper() in (NA, "-", "?", "NA", "ND", "NONE", "NAN", "NULL",
                              "NOT ASSIGNED", "UNKNOWN", "KL"):
        return None
    return s


def clean_ocl(raw):
    s = str(raw or "").strip()
    s = s.rstrip("-?").strip()          # 'None-' / 'OCL1-' / 'OCL2?-' first
    if not s or s.upper() in (NA, "-", "?", "NA", "ND", "NONE", "NAN", "NULL",
                              "NOT ASSIGNED", "UNKNOWN", "OCL"):
        return None
    return s


def clean_ic(raw):
    """IC cell: '', ND, None, nan, bare 'IC' -> NOIC; 'IC2?' -> 'IC2'."""
    s = str(raw or "").strip()
    if not s or s.upper() in ("ND", "NONE", "NAN", "NULL", "UNKNOWN", "NA"):
        return "NOIC"
    s = s.rstrip("?-").strip()
    if not s or s.upper() in ("IC", "NOIC"):
        return "NOIC"
    m = re.match(r"^IC(\d+)$", s)
    return f"IC{m.group(1)}" if m else s


def _conf(raw):
    """Confidence cell: '', ND, UNKNOWN -> NA (keep Typeable/Weapons-grade…)."""
    v = (raw or "").strip()
    if not v or v.upper() in ("ND", "UNKNOWN", "NA"):
        return NA
    return v


def _pct(raw):
    """'99.46%' -> 99.46 (float) or None."""
    v = (raw or "").strip().rstrip("%")
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


# abyss_metadata.tsv quality columns — accept several plausible header
# names, resolved against the real header at load time.
QUALITY_ALIASES = {
    "total_length":         ["total_length", "genome_length", "total_len", "length"],
    "contigs":              ["contigs", "contig_count"],
    "contig_n50":           ["contig_n50", "n50"],
    "gc":                   ["gc", "gc_percent", "gc_content", "gc_pct"],
    "sequencing_tech":      ["sequencing_tech", "platform"],
    "checkm_completeness":  ["checkm_completeness", "checkm_comp", "checkm_compl"],
    "checkm_contamination": ["checkm_contamination", "checkm_contam", "checkm_cont"],
}


def _resolve_quality_columns(header):
    found, missing = {}, []
    for canon, aliases in QUALITY_ALIASES.items():
        for a in aliases:
            if a in header:
                found[canon] = a
                break
        else:
            missing.append(canon)
    return found, missing


def _int_or_none(v):
    v = (v or "").strip()
    return int(v) if v.lstrip("-").isdigit() else None


def _float_or_none(v):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return None


# ═══════════════════════════════════════════════════════════════════════════
# CONTINENT MAP (same table as Geography v4 / MLST v2)
# ═══════════════════════════════════════════════════════════════════════════
CONTINENT = {
    # Africa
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
    "Reunion":"Africa","Mayotte":"Africa",
    # Asia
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
    "Thailand":"Asia","Timor-Leste":"Asia","Turkey":"Asia",
    "Turkmenistan":"Asia","United Arab Emirates":"Asia","Uzbekistan":"Asia",
    "Vietnam":"Asia","Yemen":"Asia","Gaza Strip":"Asia","West Bank":"Asia",
    # Europe
    "Albania":"Europe","Andorra":"Europe","Austria":"Europe","Belarus":"Europe",
    "Belgium":"Europe","Bosnia and Herzegovina":"Europe","Bulgaria":"Europe",
    "Croatia":"Europe","Czechia":"Europe","Denmark":"Europe",
    "Estonia":"Europe","Finland":"Europe","France":"Europe","Germany":"Europe",
    "Greece":"Europe","Hungary":"Europe","Iceland":"Europe","Ireland":"Europe",
    "Italy":"Europe","Kosovo":"Europe","Latvia":"Europe",
    "Liechtenstein":"Europe","Lithuania":"Europe","Luxembourg":"Europe",
    "Malta":"Europe","Moldova":"Europe","Monaco":"Europe",
    "Montenegro":"Europe","Netherlands":"Europe","North Macedonia":"Europe",
    "Norway":"Europe","Poland":"Europe","Portugal":"Europe","Romania":"Europe",
    "Russia":"Europe","San Marino":"Europe","Serbia":"Europe",
    "Slovakia":"Europe","Slovenia":"Europe","Spain":"Europe","Sweden":"Europe",
    "Switzerland":"Europe","Ukraine":"Europe","United Kingdom":"Europe",
    "Vatican City":"Europe","Jersey":"Europe",
    # North America
    "Antigua and Barbuda":"North America","Bahamas":"North America",
    "Barbados":"North America","Belize":"North America","Canada":"North America",
    "Costa Rica":"North America","Cuba":"North America",
    "Dominica":"North America","Dominican Republic":"North America",
    "El Salvador":"North America","Grenada":"North America",
    "Guatemala":"North America","Haiti":"North America",
    "Honduras":"North America","Jamaica":"North America",
    "Mexico":"North America","Nicaragua":"North America",
    "Panama":"North America","Puerto Rico":"North America",
    "Saint Kitts and Nevis":"North America","Saint Lucia":"North America",
    "Trinidad and Tobago":"North America","United States":"North America",
    "Greenland":"North America","Martinique":"North America",
    "Guadeloupe":"North America",
    # South America
    "Argentina":"South America","Bolivia":"South America",
    "Brazil":"South America","Chile":"South America","Colombia":"South America",
    "Ecuador":"South America","Guyana":"South America",
    "Paraguay":"South America","Peru":"South America",
    "Suriname":"South America","Uruguay":"South America",
    "Venezuela":"South America","French Guiana":"South America",
    # Oceania
    "Australia":"Oceania","Fiji":"Oceania","Kiribati":"Oceania",
    "Marshall Islands":"Oceania","Micronesia":"Oceania","Nauru":"Oceania",
    "New Zealand":"Oceania","Palau":"Oceania","Papua New Guinea":"Oceania",
    "Samoa":"Oceania","Solomon Islands":"Oceania","Tonga":"Oceania",
    "Tuvalu":"Oceania","Vanuatu":"Oceania",
}


# Spellings seen in metadata that don't match the continent table
COUNTRY_FIXES = {
    "united kingdom of great britain and northern ireland": "United Kingdom",
    "united kingdom (great britain)": "United Kingdom",
    "uk": "United Kingdom",
    "russian federation": "Russia",
    "czech republic": "Czechia",
    "republic of the congo": "Congo",
    "congo (brazzaville)": "Congo",
    "congo (kinshasa)": "DR Congo",
    "democratic republic of the congo": "DR Congo",
    "united states of america": "United States",
    "usa": "United States",
    "viet nam": "Vietnam",
    "the netherlands": "Netherlands",
}


def continent_of(country):
    if not country or country == NA:
        return NA
    c = COUNTRY_FIXES.get(country.lower(), country)
    return CONTINENT.get(c, "Other")


# ═══════════════════════════════════════════════════════════════════════════
# NAV
# ═══════════════════════════════════════════════════════════════════════════
NAV = [
    ("index.html",      "Home",       False),
    ("pages/mlst.html",          "MLST",       False),
    ("pages/capsule.html",       "Capsule",    False),
    ("master.html",     "Master",     True),
    ("pages/amr.html",           "AMR",        False),
    ("pages/vfdb.html",          "Virulence",  False),
    ("pages/plasmid.html",       "Plasmid",    False),
    ("statistics.html", "Statistics", False),
    ("geography.html",  "Geography",  False),
    ("trends.html",     "Trends",     False),
    ("compare.html",    "Compare",    False),
    ("lineages.html",   "Lineages",   False),
    ("downloads.html",  "Downloads",  False),
    ("manual.html",     "CLI Manual", False),
    ("about.html",      "About",      False),
]

BRAND_NAME_HTML = (
    '<span style="color:#0d9488">A</span>'
    '<span style="color:#14b8a6">B</span>'
    '<span style="color:#06b6d4">Y</span>'
    '<span style="color:#0891b2">S</span>'
    '<span style="color:#155e75">S</span>'
)


# ═══════════════════════════════════════════════════════════════════════════
# LOAD: metadata side-table (abyss_metadata.tsv)
# ═══════════════════════════════════════════════════════════════════════════
def load_metadata_table(path):
    """abyss_metadata.tsv -> {accession: {c, cont, s, h, y, gl, ct, n50, gc,
    plat, cm, cc, bs, bp}}. Returns (meta, missing_quality)."""
    meta = {}
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        qcols, missing = _resolve_quality_columns(reader.fieldnames or [])
        acc_key = "accession" if "accession" in (reader.fieldnames or []) else "Accession"
        for r in reader:
            acc = (r.get(acc_key) or "").strip()
            if not acc:
                continue
            country = (r.get("country") or "").strip()
            meta[acc] = {
                "c":    country or NA,
                "cont": continent_of(country),
                "s":    (r.get("source") or "").strip() or NA,
                "rg":   (r.get("region") or "").strip() or NA,
                "h":    (r.get("host") or "").strip() or NA,
                "y":    (r.get("year") or "").strip() or NA,
                "gl":   _int_or_none(r.get(qcols.get("total_length", ""))),
                "ct":   _int_or_none(r.get(qcols.get("contigs", ""))),
                "n50":  _int_or_none(r.get(qcols.get("contig_n50", ""))),
                "gc":   _float_or_none(r.get(qcols.get("gc", ""))),
                "plat": norm_platform(r.get(qcols.get("sequencing_tech", ""))),
                "cm":   _float_or_none(r.get(qcols.get("checkm_completeness", ""))),
                "cc":   _float_or_none(r.get(qcols.get("checkm_contamination", ""))),
                "bs":   (r.get("biosample") or "").strip() or NA,
                "bp":   (r.get("bioproject") or "").strip() or NA,
            }
    return meta, missing


# ═══════════════════════════════════════════════════════════════════════════
# LOAD + MERGE: mlst_all.tsv + kaptive_all.tsv, one row per accession
# ═══════════════════════════════════════════════════════════════════════════
def load_mlst(path):
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fns = reader.fieldnames or []
        acc_key = "Accession" if "Accession" in fns else "accession"
        st_key  = "ST_pasteur" if "ST_pasteur" in fns else "ST"
        for r in reader:
            acc = (r.get(acc_key) or "").strip()
            if not acc:
                continue
            st = _clean_typed(r.get(st_key))
            out[acc] = {
                "st":   st if st else "Not Assigned",
                "ic":   clean_ic(r.get("IC")),
                "oxa":  (r.get("OXA_variant") or "").strip() or NA,
                "stox": _clean_typed(r.get("ST_oxford")) or NA,
                "pr":   (r.get("Pasteur_allele") or "").strip() or NA,
                "po":   (r.get("Oxford_allele") or "").strip() or NA,
            }
    return out


def load_kaptive(path):
    out = {}
    if not path.exists():
        return out
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fns = reader.fieldnames or []
        acc_key = "Accession" if "Accession" in fns else "accession"
        f_alt = (("KL_locus" in fns or "KL_type" in fns),
                 ("OCL_locus" in fns or "OCL_type" in fns))
        k_key = "KL_locus" if "KL_locus" in fns else "KL_type"
        o_key = "OCL_locus" if "OCL_locus" in fns else "OCL_type"
        del f_alt
        for r in reader:
            acc = (r.get(acc_key) or "").strip()
            if not acc:
                continue
            out[acc] = {
                "kl":    clean_kl(r.get(k_key)),
                "kln":   (r.get("KL_name") or "").strip() or NA,
                "kc":    _conf(r.get("KL_confidence")),
                "kcov":  _pct(r.get("KL_coverage")),
                "kid":   _pct(r.get("KL_identity")),
                "ocl":   clean_ocl(r.get(o_key)),
                "ocln":  (r.get("OCL_name") or "").strip() or NA,
                "occ":   _conf(r.get("OCL_confidence")),
                "occov": _pct(r.get("OCL_coverage")),
                "ocid":  _pct(r.get("OCL_identity")),
            }
    return out


def combo_full(st, kl, ocl):
    """Full ST-K:O combination class. Missing segment -> '?'."""
    s = f"ST{st}" if st != "Not Assigned" else "ST?"
    k = kl if kl else "KL?"
    o = ocl if ocl else "OCL?"
    return f"{s}-{k}:{o}"


def merge_rows(mlst, kaptive, meta):
    all_accs = sorted(set(mlst) | set(kaptive))
    rows = []
    for acc in all_accs:
        m = mlst.get(acc, {})
        k = kaptive.get(acc, {})
        md = meta.get(acc)
        if md:
            mrow = dict(md)
        else:
            mrow = {kk: NA for kk in ("c", "cont", "s", "rg", "h", "y", "plat", "bs", "bp")}
            mrow.update({kk: None for kk in ("gl", "ct", "n50", "gc", "cm", "cc")})

        st  = m.get("st",  "Not Assigned")
        ic  = m.get("ic",  "NOIC")
        kl  = k.get("kl",  None)
        ocl = k.get("ocl", None)

        # Coverage = how many of 4 typing dimensions resolved
        n = 0
        if st  != "Not Assigned": n += 1
        if ic  and ic != "NOIC":  n += 1
        if kl:                    n += 1
        if ocl:                   n += 1

        rows.append({
            "a":    acc,
            "st":   st,
            "ic":   ic,
            "oxa":  m.get("oxa", NA),
            "kl":   kl if kl else "Not Assigned",
            "ocl":  ocl if ocl else "Not Assigned",
            "Combo": combo_full(st, kl, ocl),
            "ksk":  (f"ST{st if st != 'Not Assigned' else '?'}-"
                     f"{kl if kl else 'KL?'}"),
            "kso":  (f"ST{st if st != 'Not Assigned' else '?'}-"
                     f"{ocl if ocl else 'OCL?'}"),
            "cov":  f"{n}/4",
            "kln":  k.get("kln",  NA),
            "kc":   k.get("kc",   NA),
            "kcov": k.get("kcov"),
            "kid":  k.get("kid"),
            "ocln": k.get("ocln", NA),
            "occ":  k.get("occ",  NA),
            "occov": k.get("occov"),
            "ocid": k.get("ocid"),
            "stox": m.get("stox", NA),
            "pr":   m.get("pr", NA),
            "po":   m.get("po", NA),
            "c":    mrow["c"],
            "rg":   mrow["rg"],
            "cont": mrow["cont"],
            "s":    mrow["s"],
            "h":    mrow["h"],
            "y":    mrow["y"],
            "gl":   mrow["gl"],
            "ct":   mrow["ct"],
            "n50":  mrow["n50"],
            "gc":   mrow["gc"],
            "plat": mrow["plat"],
            "cm":   mrow["cm"],
            "cc":   mrow["cc"],
            "bs":   mrow["bs"],
            "bp":   mrow["bp"],
        })
    return rows


# ═══════════════════════════════════════════════════════════════════════════
# STATS
# ═══════════════════════════════════════════════════════════════════════════
def compute_stats(rows):
    total = len(rows)
    cov_counter  = Counter(r["cov"] for r in rows)
    st_counter   = Counter(r["st"] for r in rows if r["st"] != "Not Assigned")
    ic_counter   = Counter(r["ic"] for r in rows if r["ic"] and r["ic"] != "NOIC")
    kl_counter   = Counter(r["kl"] for r in rows if r["kl"] != "Not Assigned")
    ocl_counter  = Counter(r["ocl"] for r in rows if r["ocl"] != "Not Assigned")
    oxa_counter  = Counter(r["oxa"] for r in rows if r["oxa"] and r["oxa"] != NA)
    Combo_counter = Counter(r["Combo"] for r in rows
                            if "?" not in r["Combo"])          # fully typed
    ksk_counter  = Counter(r["ksk"] for r in rows if "?" not in r["ksk"])
    kso_counter  = Counter(r["kso"] for r in rows if "?" not in r["kso"])
    cont_counter = Counter(r["cont"] for r in rows if r["cont"] and r["cont"] != NA)
    platforms    = Counter(r["plat"] for r in rows if r["plat"] and r["plat"] != NA)

    full  = cov_counter.get("4/4", 0)
    top_st = st_counter.most_common(1)[0] if st_counter else (NA, 0)
    top_ic = ic_counter.most_common(1)[0] if ic_counter else (NA, 0)
    top_kl = kl_counter.most_common(1)[0] if kl_counter else (NA, 0)
    top_ocl = ocl_counter.most_common(1)[0] if ocl_counter else (NA, 0)
    top_Combo = Combo_counter.most_common(1)[0] if Combo_counter else (NA, 0)
    ic2 = ic_counter.get("IC2", 0)

    n_country = sum(1 for r in rows if r["c"] != NA)
    n_source  = sum(1 for r in rows if r["s"] != NA)
    n_year    = sum(1 for r in rows if r["y"] != NA and str(r["y"]).isdigit())
    n_kl      = sum(1 for r in rows if r["kl"] != "Not Assigned")
    n_ocl     = sum(1 for r in rows if r["ocl"] != "Not Assigned")
    n_Combo   = sum(Combo_counter.values())

    year_counter = Counter()
    total_bases = 0
    checkm_count = 0
    for r in rows:
        if r["y"] != NA and str(r["y"]).isdigit():
            yi = int(r["y"])
            if 1900 <= yi <= datetime.now().year:
                year_counter[yi] += 1
        if r["gl"]:
            total_bases += r["gl"]
        if r["cm"] is not None and r["cm"] > 0:
            checkm_count += 1

    return {
        "total":          total,
        "full_4":         full,
        "full_pct":       round(full / total * 100, 1) if total else 0,
        "unique_sts":     len(st_counter),
        "unique_ics":     len(ic_counter),
        "unique_kls":     len(kl_counter),
        "unique_ocls":    len(ocl_counter),
        "unique_Combo":   len(Combo_counter),
        "unique_ksk":     len(ksk_counter),
        "unique_kso":     len(kso_counter),
        "kl_typed":       n_kl,
        "kl_rate":        round(n_kl / total * 100, 1) if total else 0,
        "ocl_typed":      n_ocl,
        "ocl_rate":       round(n_ocl / total * 100, 1) if total else 0,
        "Combo_typed":    n_Combo,
        "Combo_rate":     round(n_Combo / total * 100, 1) if total else 0,
        "top_st":         top_st[0],
        "top_st_n":       top_st[1],
        "top_ic":         top_ic[0],
        "top_ic_n":       top_ic[1],
        "top_kl":         top_kl[0],
        "top_kl_n":       top_kl[1],
        "top_ocl":        top_ocl[0],
        "top_ocl_n":      top_ocl[1],
        "top_Combo":      top_Combo[0],
        "top_Combo_n":    top_Combo[1],
        "ic2_n":          ic2,
        "ic2_pct":        round(ic2 / total * 100, 1) if total else 0,
        "cov_dist":       cov_counter.most_common(),
        "country_pct":    round(n_country / total * 100, 1) if total else 0,
        "source_pct":     round(n_source / total * 100, 1) if total else 0,
        "year_pct":       round(n_year / total * 100, 1) if total else 0,
        "continents":     len(cont_counter),
        "continent_dist": cont_counter.most_common(),
        "platforms":      len(platforms),
        "platform_pct":   round(sum(platforms.values()) / total * 100, 1) if total else 0,
        "total_bases":    total_bases,
        "checkm_count":   checkm_count,
        "checkm_pct":     round(checkm_count / total * 100, 1) if total else 0,
        "st_top25":       st_counter.most_common(25),
        "ic_all":         ic_counter.most_common(),
        "kl_top20":       kl_counter.most_common(20),
        "ocl_top15":      ocl_counter.most_common(15),
        "Combo_top20":    Combo_counter.most_common(20),
        "oxa_top15":      oxa_counter.most_common(15),
        "year_dist":      sorted(year_counter.items()),
        "generated":      datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }


# ═══════════════════════════════════════════════════════════════════════════
# FILTER OPTIONS (server-rendered, geography-v4 style)
# ═══════════════════════════════════════════════════════════════════════════
def build_filter_html(rows):
    def uniq(key, exclude=("", NA, "Not Assigned")):
        return {r[key] for r in rows if r[key] and r[key] not in exclude}

    def st_key(v):
        try:
            return (0, int(v))
        except (TypeError, ValueError):
            return (1, str(v).lower())

    def ic_key(v):
        m = re.match(r"^IC(\d+)$", v)
        return (0, int(m.group(1))) if m else (1, v.lower())

    def prefix_key(prefix):
        def key(v):
            m = re.match(rf"^{prefix}(\d+)", v)
            return (0, int(m.group(1))) if m else (1, v.lower())
        return key

    def year_key(v):
        return int(v) if str(v).isdigit() else 99999

    cont_vals = sorted(uniq("cont"))
    c_vals    = sorted(uniq("c"), key=lambda v: v.lower())
    st_vals   = sorted(uniq("st"), key=st_key)
    ic_vals   = sorted(uniq("ic", exclude=("", "NOIC")), key=ic_key)
    kl_vals   = sorted(uniq("kl"), key=prefix_key("KL"))
    ocl_vals  = sorted(uniq("ocl"), key=prefix_key("OCL"))
    oxa_vals  = sorted(uniq("oxa"))
    plat_vals = [p for p, _n in Counter(
        r["plat"] for r in rows if r["plat"] and r["plat"] != NA
    ).most_common()]
    y_vals    = sorted(uniq("y", exclude=("", NA)), key=year_key)

    # Cap ST/KL/OCL dropdowns (can be hundreds) — search + combo still find all.
    st_disp  = st_vals[:400]
    kl_disp  = kl_vals[:400]
    ocl_disp = ocl_vals[:400]

    specs = [
        ("cont", "Continent",  cont_vals),
        ("c",    "Country",    c_vals),
        ("ic",   "IC",         ic_vals),
        ("st",   "Pasteur ST", st_vals),
        ("kl",   "KL Type",    kl_vals),
        ("ocl",  "OCL Type",   ocl_vals),
        ("oxa",  "OXA-51",     oxa_vals),
        ("plat", "Platform",   plat_vals),
        ("y",    "Year",       y_vals),
    ]
    parts = []
    DLF = {"st", "kl", "ocl", "oxa", "s"}
    all_specs = specs + [("s", "Source",
        sorted({r["s"] for r in rows if r["s"] and r["s"] != NA},
               key=lambda v: v.lower()))]
    for key, label, vals in all_specs:
        if key in DLF:
            opts = "".join('<option value="%s"></option>' % html.escape(v, quote=True)
                           for v in vals)
            parts.append(
                '<label class="filter-label">'
                '<span>' + label + '</span>'
                '<input class="filter-select filter-datalist" type="text"'
                ' list="dl-' + key + '" data-filter-key="' + key + '"'
                ' placeholder="All (' + str(len(vals)) + ') \u2014 type to search"'
                ' autocomplete="off">'
                '<datalist id="dl-' + key + '">' + opts + '</datalist>'
                '</label>'
            )
        else:
            opts = "".join(f'<option value="{v}">{v}</option>' for v in vals)
            parts.append(
                f'<label class="filter-label"><span>{label}</span>'
                f'<select class="filter-select" data-filter-key="{key}">'
                f'<option value="">All ({len(vals)})</option>{opts}</select></label>'
            )

    # ── COMBO dropdowns (live-populated from data client-side) ──
    parts.append(
        '<label class="filter-label combo-label"><span>🔗 Combo mode</span>'
        '<select class="combo-mode" id="combo-mode">'
        '<option value="Combo" selected>St-K:O (full)</option>'
        '<option value="ksk">St-K</option>'
        '<option value="kso">St-O</option>'
        '</select></label>'
    )
    parts.append(
        '<label class="filter-label combo-label"><span>🧩 Combination</span>'
        '<select class="filter-select" id="combo-class" data-filter-key="Combo">'
        '<option value="">All combinations</option>'
        '</select></label>'
    )
    return "\n        ".join(parts)

# ═══════════════════════════════════════════════════════════════════════════
# CSS
# ═══════════════════════════════════════════════════════════════════════════
CSS = r"""
:root {
    --gold: #d4af37; --navy: #0a1628;
    --accent: __ACCENT__; --accent-dark: __ACCENT_D__;
    --accent-light: __ACCENT__22;
    --bg: #f8fafc; --card: #ffffff; --text: #1e293b;
    --muted: #64748b; --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
html { scroll-behavior: smooth; }
body { font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
       background: var(--bg); color: var(--text); line-height: 1.55;
       -webkit-font-smoothing: antialiased; }

/* ── Nav ── */
.argus-nav { background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 100;
    border-bottom: 2px solid __ACCENT__44; }
.argus-nav .brand { display: flex; align-items: center; gap: 20px;
    text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji { font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px __ACCENT__aa); flex-shrink: 0; }
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name { font-weight: 900; font-size: 3.45em;
    letter-spacing: 2px; color: var(--accent); line-height: 1; }
.argus-nav .brand-tagline { font-size: 1.0em; font-weight: 400;
    color: #94a3b8; line-height: 1.15; max-width: 520px; }
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a { color: #cbd5e1; text-decoration: none;
    padding: 7px 12px; border-radius: 6px; font-size: 0.84em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap; }
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active { background: __ACCENT__; color: white;
    font-weight: 700; box-shadow: 0 3px 10px __ACCENT__66; }

/* ── Header ── */
.page-header {
    background: radial-gradient(circle at 15% 30%, __ACCENT__26 0%, transparent 55%),
                radial-gradient(circle at 85% 70%, __ACCENT__14 0%, transparent 45%),
                linear-gradient(135deg, #0a1628 0%, #042f2e 55%, #134e4a 100%);
    color: white; padding: 44px 32px 36px;
    position: relative; overflow: hidden; }
.page-header::before { content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 36px 36px; opacity: 0.6; pointer-events: none; }
.page-header .inner { position: relative; z-index: 1; max-width: 1500px; }
.page-header .eyebrow { display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.78em; font-weight: 800; letter-spacing: 1.5px;
    text-transform: uppercase; color: #5eead4;
    padding: 5px 14px; border-radius: 20px;
    background: __ACCENT__22; border: 1px solid __ACCENT__44; margin-bottom: 12px; }
.page-header h1 { font-size: 2.6em; margin-bottom: 6px; font-weight: 900;
    letter-spacing: -0.5px; line-height: 1.1; }
.page-header .subtitle { color: #cbd5e1; font-size: 1.05em; margin-bottom: 26px; }

.stat-row { display: grid;
    grid-template-columns: repeat(auto-fit, minmax(150px, 1fr));
    gap: 12px; max-width: 1500px; }
.stat-card { background: rgba(255,255,255,0.055);
    border: 1px solid rgba(255,255,255,0.1);
    border-radius: 10px; padding: 14px 16px;
    backdrop-filter: blur(8px); transition: all 0.2s; }
.stat-card:hover { background: rgba(255,255,255,0.09);
    border-color: __ACCENT__66; transform: translateY(-2px); }
.stat-card .value { font-size: 1.65em; font-weight: 900;
    color: #5eead4; line-height: 1.1; letter-spacing: -0.5px; }
.stat-card .label { font-size: 0.74em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.6px;
    margin-top: 4px; font-weight: 600; }

main { max-width: 1600px; margin: 0 auto; padding: 24px 32px 60px; }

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

/* ── Charts ── */
.section-title { font-size: 1.25em; color: var(--navy); margin: 26px 0 10px;
    font-weight: 800; padding-bottom: 8px;
    border-bottom: 3px solid var(--accent); display: inline-block; }
.section-title-wrap { margin-top: 8px; }
.section-desc { color: var(--muted); font-size: 0.93em; margin-bottom: 16px;
    max-width: 900px; }
.section-desc code { background: #f1f5f9; padding: 1px 6px; border-radius: 4px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; }
.chart-grid { display: grid; gap: 18px; margin-bottom: 20px;
    grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); }
@media (max-width: 960px) { .chart-grid { grid-template-columns: 1fr; } }
.chart-card { background: var(--card); border-radius: 14px;
    border: 1px solid var(--border); box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    padding: 18px 20px; }
.chart-card h3 { font-size: 1.02em; color: var(--navy); font-weight: 800;
    margin-bottom: 4px; }
.chart-sub { font-size: 0.8em; color: var(--muted); margin-bottom: 12px; }
.chart-canvas-wrap { position: relative; height: 300px; }

/* ── Controls ── */
.controls { background: var(--card); border-radius: 12px;
    padding: 16px 20px; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border); margin-bottom: 18px;
    display: flex; flex-wrap: wrap; gap: 10px; align-items: center; }
.search-wrapper { position: relative; flex: 1 1 100%; }
.search-wrapper input { width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none;
    transition: all 0.15s; }
.search-wrapper input:focus { border-color: var(--accent);
    box-shadow: 0 0 0 3px __ACCENT__22; }
.search-wrapper::before { content: '\1F50D'; position: absolute;
    left: 14px; top: 50%; transform: translateY(-50%);
    font-size: 14px; opacity: 0.6; }
/* v3: search tips are BIG and BOLD — users could not read the old ones */
.search-hint { font-size: 0.88em; color: #334155; font-weight: 700;
    margin-top: 6px; padding-left: 2px; line-height: 1.6; }
.search-hint code { background: #ecfdf5; color: #0f766e; font-weight: 800;
    padding: 1px 7px; border-radius: 5px; font-size: 0.94em;
    border: 1px solid #99f6e4;
    font-family: 'SF Mono', Monaco, monospace; }

.filter-label { display: flex; flex-direction: column; gap: 4px;
    font-size: 0.72em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.4px; }
.filter-label.combo-label span { color: var(--accent-dark); }
.filter-select.combo-active, .filter-label.combo-label select { border-color: #f59e0b; }
.filter-select { padding: 9px 12px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-size: 0.9em;
    font-family: inherit; color: var(--text); min-width: 120px;
    max-width: 240px; cursor: pointer; outline: none; transition: all 0.15s; }
.filter-select:focus { border-color: var(--accent); }
/* v3: searchable datalist filters (MLST v3 style) */
.filter-datalist { cursor: text; }
.filter-datalist::placeholder { color: #94a3b8; font-style: italic; }

.filter-clear { padding: 9px 14px; border: 2px solid #fecaca;
    border-radius: 8px; background: #fef2f2; color: #b91c1c;
    font-family: inherit; font-size: 0.85em; font-weight: 700;
    cursor: pointer; transition: all 0.15s; }
.filter-clear:hover:not(:disabled) { background: #fee2e2; }
.filter-clear:disabled { opacity: 0.4; cursor: not-allowed; }

.col-toggle-wrap { position: relative; }
.col-toggle-btn { padding: 9px 14px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-family: inherit;
    font-size: 0.88em; font-weight: 700; color: var(--muted);
    cursor: pointer; transition: all 0.15s; }
.col-toggle-btn:hover { border-color: var(--accent); color: var(--accent); }
.col-panel { position: absolute; right: 0; top: calc(100% + 6px);
    background: white; border: 1px solid var(--border);
    border-radius: 10px; box-shadow: 0 10px 30px rgba(0,0,0,0.12);
    padding: 10px 14px; min-width: 260px; max-height: 380px;
    overflow-y: auto; z-index: 50; display: none; }
.col-panel.open { display: block; }
.col-panel label { display: flex; align-items: center; gap: 8px;
    padding: 6px 4px; font-size: 0.88em; cursor: pointer; border-radius: 4px; }
.col-panel label:hover { background: #f8fafc; }
.col-panel .col-panel-actions { display: flex; gap: 8px; margin-bottom: 8px; }
.col-panel .col-panel-actions button { flex: 1; padding: 6px 10px;
    border: 1px solid var(--border); border-radius: 6px; background: white;
    font-family: inherit; font-size: 0.8em; font-weight: 700;
    color: var(--muted); cursor: pointer; transition: all 0.15s; }
.col-panel .col-panel-actions button:hover { border-color: var(--accent);
    color: var(--accent); }
.col-panel .cols-note { font-size: 0.72em; color: var(--muted);
    border-top: 1px solid var(--border); margin-top: 8px; padding-top: 8px;
    line-height: 1.5; }

.export-bar { display: flex; gap: 6px; align-items: center;
    flex-wrap: wrap; margin-left: auto; }
.scope-select { padding: 8px 12px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-size: 0.85em;
    font-family: inherit; cursor: pointer; font-weight: 600;
    color: var(--muted); }
.export-btn { padding: 9px 14px; border: none; border-radius: 8px;
    font-size: 0.85em; font-weight: 700; cursor: pointer;
    transition: all 0.15s; color: white; background: var(--accent);
    font-family: inherit; }
.export-btn:hover:not(:disabled) { transform: translateY(-1px);
    box-shadow: 0 4px 12px __ACCENT__66; }
.export-btn:disabled { opacity: 0.4; cursor: not-allowed; }
.export-btn.secondary { background: #64748b; }
.sel-counter { padding: 6px 12px; background: var(--accent-light);
    color: var(--accent-dark); border-radius: 20px;
    font-size: 0.78em; font-weight: 800; white-space: nowrap; }

/* ── Table ── */
.table-wrap { background: var(--card); border-radius: 12px;
    border: 1px solid var(--border); overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.table-scroll { max-height: 72vh; overflow: auto; }
table { width: 100%; border-collapse: collapse; font-size: 0.88em; }
thead th { background: #f1f5f9; padding: 11px 13px; text-align: left;
    font-weight: 800; color: #334155; font-size: 0.78em;
    text-transform: uppercase; letter-spacing: 0.5px;
    position: sticky; top: 0; z-index: 5; cursor: pointer;
    user-select: none; border-bottom: 2px solid var(--border);
    white-space: nowrap; }
thead th:hover { background: #e2e8f0; }
thead th.sortable::after { content: ' \21C5'; opacity: 0.35; font-size: 0.85em; }
thead th.sorted-asc::after { content: ' \25B2'; opacity: 1; color: var(--accent); }
thead th.sorted-desc::after { content: ' \25BC'; opacity: 1; color: var(--accent); }
thead th.checkbox-col, tbody td.checkbox-col { width: 38px; text-align: center; padding: 8px; }
tbody td { padding: 10px 13px; border-bottom: 1px solid #f1f5f9; vertical-align: middle; }
tbody tr:hover td { background: #fafbfc; }
tbody tr.selected td { background: var(--accent-light) !important; }

.accession-cell { font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; color: var(--navy); font-size: 0.85em; }

/* NCBI outbound links (patch: ncbi-links) */
.acc-link {
    color: var(--accent-dark); text-decoration: none; font-weight: 700;
    border-bottom: 1px dotted #94a3b8;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em;
}
.acc-link:hover { color: var(--accent); border-bottom-color: var(--accent); }
.ext-link {
    color: var(--accent-dark); text-decoration: none;
    border-bottom: 1px dotted #94a3b8;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em;
}
.ext-link:hover { color: var(--accent); border-bottom-color: var(--accent); }
.mono-cell { font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; color: #0f172a; }
.dim { color: #cbd5e1; font-style: italic; }
.year-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #e0f2fe; color: #075985; font-weight: 700; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace; }
.meta-cell { font-size: 0.85em; color: #475569; }

/* ── Pills ── */
.st-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #ccfbf1; color: #115e59;
    font-weight: 800; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace; }
.st-pill.st-na { background: #f1f5f9; color: #94a3b8;
    font-style: italic; font-weight: 600; }
.ic-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    font-weight: 800; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace; color: white; }
.oxa-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #ede9fe; color: #5b21b6;
    font-weight: 700; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace; }
.kl-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #fef3c7; color: #92400e;
    font-weight: 800; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace; }
.kl-pill.kl-na { background: #f1f5f9; color: #94a3b8;
    font-style: italic; font-weight: 600; }
.ocl-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #f3e8ff; color: #6b21a8;
    font-weight: 800; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace; }
.komb-pill { display: inline-flex; align-items: center; gap: 4px;
    padding: 3px 10px; border-radius: 12px;
    background: linear-gradient(90deg, __ACCENT__1f, #fef3c7cc);
    border: 1px solid __ACCENT__44;
    font-weight: 800; font-size: 0.8em;
    font-family: 'SF Mono', Monaco, monospace; color: var(--accent-dark); }
.komb-pill.komb-q { background: #f1f5f9; color: #94a3b8;
    border: 1px dashed #cbd5e1; font-style: italic; font-weight: 600; }
.ksk-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #fff7ed; color: #7c2d12;
    font-weight: 800; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace; }
.ksk-pill.ksk-q { background: #f1f5f9; color: #94a3b8;
    font-style: italic; font-weight: 600; }
.ksk-pill .seg-o { color: #6b21a8; }
.cov-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    font-weight: 800; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace; }
.cov-4 { background: #d1fae5; color: #065f46; }
.cov-3 { background: #fef3c7; color: #92400e; }
.cov-2 { background: #fed7aa; color: #9a3412; }
.cov-1 { background: #fee2e2; color: #991b1b; }
.cov-0 { background: #f1f5f9; color: #64748b; }
.plat-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #ccfbf1; color: #0f766e;
    font-weight: 700; font-size: 0.8em; }

/* ── Profile expander ── */
.profile-expander { font-size: 0.85em; }
.profile-expander summary { cursor: pointer; color: var(--accent-dark);
    font-weight: 700; padding: 2px 10px; background: var(--accent-light);
    border-radius: 6px; display: inline-block; list-style: none; }
.profile-expander summary::-webkit-details-marker { display: none; }
.profile-expander summary::before { content: '\25B8 '; }
.profile-expander[open] summary::before { content: '\25BE '; }
.profile-expander .profile-body {
    margin-top: 6px; display: flex; flex-wrap: wrap; gap: 4px;
    max-width: 500px; padding: 8px;
    background: #f8fafc; border-radius: 6px; border: 1px solid #e2e8f0; }
.profile-body .gene-chip-sm {
    display: inline-block; padding: 2px 8px; border-radius: 10px;
    background: #ccfbf1; color: #115e59;
    font-size: 0.85em; font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; }

/* ── Note ── */
.note-block { background: #f0fdfa; border: 1px solid #99f6e4;
    border-radius: 12px; padding: 18px 22px; margin-top: 24px;
    font-size: 0.9em; color: #134e4a; }
.note-block h3 { font-size: 1em; margin-bottom: 8px; color: #0f766e; }
.note-block p { margin: 6px 0; }
.note-block code { background: #ccfbf1; padding: 1px 6px; border-radius: 4px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.88em; }
.note-block a { color: #0f766e; font-weight: 700; }
.note-block .cite { margin-top: 10px; padding-top: 10px; border-top: 1px dashed #99f6e4; }

/* ── Pagination ── */
.pagination { display: flex; gap: 12px; align-items: center;
    justify-content: center; padding: 14px 18px; background: #f8fafc;
    border-top: 1px solid var(--border); font-size: 0.88em; flex-wrap: wrap; }
.pagination button { padding: 7px 14px; border: 1px solid var(--border);
    background: white; border-radius: 6px; cursor: pointer;
    font-weight: 600; color: var(--text); font-family: inherit; }
.pagination button:hover:not(:disabled) { background: var(--accent);
    color: white; border-color: var(--accent); }
.pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.pagination .page-info { color: var(--muted); font-weight: 600; }
.page-size-label { display: flex; align-items: center; gap: 6px;
    font-size: 0.85em; color: var(--muted); font-weight: 700;
    margin-left: auto; white-space: nowrap; }
.page-size-label select { padding: 5px 8px; border: 1px solid var(--border);
    border-radius: 6px; background: white; font-family: inherit;
    font-size: 1em; cursor: pointer; font-weight: 700; color: var(--text); }
.empty-state { text-align: center; padding: 60px 20px; color: var(--muted); }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }

/* ── Footer ── */
.argus-footer { background: var(--navy); color: #94a3b8; padding: 32px;
    text-align: center; font-size: 0.86em; margin-top: 60px;
    border-top: 2px solid __ACCENT__33; }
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
}
@media (max-width: 700px) {
    .controls { flex-direction: column; align-items: stretch; }
    .export-bar { margin-left: 0; }
    .page-header { padding: 28px 20px 24px; }
    .page-header h1 { font-size: 1.8em; }
    main { padding: 20px 16px 40px; }
    .argus-nav { padding: 14px 16px; }
    .page-size-label { margin-left: 0; }
}
"""
# ═══════════════════════════════════════════════════════════════════════════
# JS
# ═══════════════════════════════════════════════════════════════════════════
JS = r"""
"use strict";
const STATS      = __STATS__;
const DATA_URL   = "__DATA_URL__";
const IC_COLORS  = __IC_COLORS__;
const ACCENT     = "__ACCENT__";
const PALETTE    = ["#0d9488","#0891b2","#3b82f6","#6366f1","#8b5cf6","#a855f7",
                    "#ec4899","#f43f5e","#f97316","#f59e0b","#84cc16","#10b981",
                    "#14b8a6","#64748b"];
const CONTINENT_COLORS = {
    'Africa': '#f59e0b', 'Asia': '#dc2626', 'Europe': '#3b82f6',
    'North America': '#10b981', 'South America': '#8b5cf6',
    'Oceania': '#06b6d4', 'Other': '#94a3b8', 'Unknown': '#cbd5e1'
};
const charts = {};

let DATA = [];
let filtered = [];
let currentPage = 1;
let pageSize = 100;
let sortKey = null;
let sortAsc = true;
let loaded = false;
let comboMode = 'Combo';
let comboClass = '';
const selected = new Set();

const tbody = document.getElementById('table-body');
const thead = document.getElementById('table-head');
const searchEl = document.getElementById('search');
const paginationEl = document.getElementById('pagination');
const selCounter = document.getElementById('sel-counter');
const colPanel = document.getElementById('col-panel');
const colBtn = document.getElementById('col-toggle-btn');
const comboModeSel = document.getElementById('combo-mode');
const comboClassSel = document.getElementById('combo-class');

const COLUMNS = [
    { key: 'a',    label: 'Accession',            default_visible: true  },
    { key: 'Combo', label: 'Combo St-K:O',        default_visible: true  },
    { key: 'st',   label: 'Pasteur ST',           default_visible: true  },
    { key: 'ic',   label: 'IC',                   default_visible: true  },
    { key: 'kl',   label: 'KL Type',              default_visible: true  },
    { key: 'ocl',  label: 'OCL Type',             default_visible: true  },
    { key: 'cov',  label: 'Coverage',             default_visible: true  },
    { key: 'bs',   label: 'BioSample',            default_visible: true  },
    { key: 'bp',   label: 'BioProject',           default_visible: true  },
    { key: 'c',    label: 'Country',              default_visible: true  },
    { key: 'rg',   label: 'Region',               default_visible: true  },
    { key: 's',    label: 'Source',               default_visible: true  },
    { key: 'y',    label: 'Year',                 default_visible: true  },
    { key: 'ksk',  label: 'Combo St-K',           default_visible: false },
    { key: 'kso',  label: 'Combo St-O',           default_visible: false },
    { key: 'oxa',  label: 'OXA-51 variant',       default_visible: true  },
    { key: 'stox', label: 'Oxford ST',            default_visible: false },
    { key: 'kln',  label: 'KL name (Kaptive)',    default_visible: false },
    { key: 'kc',   label: 'KL confidence',        default_visible: false },
    { key: 'kcov', label: 'KL coverage %',        default_visible: false },
    { key: 'kid',  label: 'KL identity %',        default_visible: false },
    { key: 'ocln', label: 'OCL name (Kaptive)',   default_visible: false },
    { key: 'occ',  label: 'OCL confidence',       default_visible: false },
    { key: 'occov', label: 'OCL coverage %',      default_visible: false },
    { key: 'ocid', label: 'OCL identity %',       default_visible: false },
    { key: 'pr',   label: 'Pasteur Profile',      default_visible: false },
    { key: 'po',   label: 'Oxford Profile',       default_visible: false },
    { key: 'cont', label: 'Continent',            default_visible: false },
    { key: 'h',    label: 'Host',                 default_visible: false },
    { key: 'gl',   label: 'Genome length',        default_visible: false },
    { key: 'ct',   label: 'Contigs',              default_visible: false },
    { key: 'n50',  label: 'Contig N50',           default_visible: false },
    { key: 'gc',   label: 'GC %',                 default_visible: false },
    { key: 'plat', label: 'Platform',             default_visible: false },
    { key: 'cm',   label: 'CheckM compl. %',      default_visible: false },
    { key: 'cc',   label: 'CheckM contam. %',     default_visible: false },
];

const NUMERIC = new Set(['st','stox','y','gl','ct','n50','gc','cm','cc',
                         'kcov','kid','occov','ocid']);
// Exports ALWAYS carry every field, visible or not.
const EXPORT_FIELDS = COLUMNS;

// ── combo engine ──
function combOf(row, mode) {
    if (mode === 'ksk') return String(row.ksk ?? '');
    if (mode === 'kso') return String(row.kso ?? '');
    return String(row.Combo ?? '');
}
function comboComplete(v) { return v.indexOf('?') === -1; }
function comboHasQ(v) { return v.indexOf('?') !== -1; }

// ── helpers ──
function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}
function fmtNum(v) {
    if (v == null || v === '' || v === '—') return '—';
    const n = Number(v);
    if (isNaN(n)) return esc(v);
    return Number.isInteger(n) ? n.toLocaleString() : n.toFixed(1);
}
function download(filename, content, mime) {
    const blob = new Blob([content], { type: mime + ';charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    URL.revokeObjectURL(url);
}
const NCBI_URLS = {
    accession:  'https://www.ncbi.nlm.nih.gov/datasets/genome/',
    biosample:  'https://www.ncbi.nlm.nih.gov/biosample/',
    bioproject: 'https://www.ncbi.nlm.nih.gov/bioproject/',
    sra:        'https://www.ncbi.nlm.nih.gov/sra/',
    wgs:        'https://www.ncbi.nlm.nih.gov/nuccore/'
};
function ncbiLink(v, base) {
    if (!v || v === '—' || v === 'NA') return '<span class="dim">—</span>';
    return '<a class="ext-link" target="_blank" rel="noopener" href="'
        + base + encodeURIComponent(v) + '">' + esc(v) + '</a>';
}

function setFilter(key, value) {
    const sel = document.querySelector('.filter-select[data-filter-key="' + key + '"]');
    if (sel) sel.value = value;
    applyFilters();
    const ctl = document.querySelector('.controls');
    if (ctl) ctl.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

// ── column state (v2: 35 columns) ──
function getColState() {
    const KEY = 'abyss_master_cols_v3';
    const saved = localStorage.getItem(KEY);
    if (saved) {
        try {
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === COLUMNS.length) return arr;
        } catch (e) {}
    }
    return COLUMNS.map(c => !!c.default_visible);
}
function saveColState(state) { localStorage.setItem('abyss_master_cols_v3', JSON.stringify(state)); }
function visibleCols() {
    const st = getColState();
    return COLUMNS.filter((c, i) => st[i]);
}

// ── stats strip ──
function renderStats() {
    const cards = [
        { v: STATS.total.toLocaleString(),       l: 'Accessions' },
        { v: STATS.full_4.toLocaleString(),      l: 'Fully Typed (4/4)' },
        { v: STATS.full_pct + '%',               l: 'Full Coverage' },
        { v: STATS.unique_Combo.toLocaleString(),l: 'Unique Combinations' },
        { v: STATS.unique_sts.toLocaleString(),  l: 'Unique STs' },
        { v: STATS.unique_kls.toLocaleString(),  l: 'Unique KL Types' },
        { v: STATS.unique_ocls.toLocaleString(), l: 'Unique OCL Types' },
        { v: STATS.top_Combo,                    l: 'Top ST-K:O (' + STATS.top_Combo_n.toLocaleString() + ')' },
        { v: STATS.Combo_rate + '%',             l: 'Combo Coverage' },
        { v: STATS.ic2_pct + '%',                l: 'IC2 (Global Clone)' },
    ];
    document.getElementById('stat-row').innerHTML = cards.map(c =>
        `<div class="stat-card"><div class="value">${esc(c.v)}</div><div class="label">${esc(c.l)}</div></div>`
    ).join('');
    { const _ga = document.getElementById('generated-at'); if (_ga) _ga.textContent = STATS.generated; }
}

// ── lazy load ──
async function loadData() {
    if (loaded) return;
    try {
        const r = await fetch(DATA_URL);
        if (!r.ok) throw new Error('HTTP ' + r.status);
        DATA = await r.json();
        loaded = true;
        populateComboDropdown(comboClass);
        applyFilters();
    } catch (e) {
        tbody.innerHTML = `<tr><td colspan="36"><div class="empty-state"><div class="icon">⚠️</div><div>Could not load data: ${esc(e.message)}</div><div style="margin-top:8px;font-size:0.85em;">Refresh to retry.</div></div></td></tr>`;
    }
}

// ── combo dropdown (live, per mode) ──
function populateComboDropdown(selectedValue) {
    if (!comboClassSel) return;
    const counts = {};
    for (const r of DATA) {
        const v = combOf(r, comboMode);
        counts[v] = (counts[v] || 0) + 1;
    }
    const entries = Object.entries(counts)
        .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]));
    let html = '<option value="">All combinations</option>';
    const complete = entries.filter(e => comboComplete(e[0]));
    const partial = entries.filter(e => comboHasQ(e[0]));
    function grp(title, list) {
        if (!list.length) return '';
        return '<optgroup label="' + title + '">' + list.map(([v, n]) =>
            `<option value="${esc(v)}"${v === selectedValue ? ' selected' : ''}>${esc(v)} · ${n.toLocaleString()}</option>`
        ).join('') + '</optgroup>';
    }
    html += grp(comboMode === 'Combo' ? 'Fully typed — St-K:O'
             : (comboMode === 'ksk' ? 'Fully typed — St-K' : 'Fully typed — St-O'),
                complete);
    html += grp('Partially typed', partial);
    comboClassSel.innerHTML = html;
    let found = false;
    if (selectedValue) {
        for (const opt of comboClassSel.options) {
            if (opt.value === selectedValue) { found = true; break; }
        }
    }
    if (!found) { comboClassSel.value = ''; window._comboClass = ''; }
    else comboClassSel.value = selectedValue;
}

// ── head ──
function renderHead() {
    const cols = visibleCols();
    let html = '<tr><th class="checkbox-col">'
        + '<input type="checkbox" id="select-all" aria-label="Select all rows on this page">'
        + '</th>';
    for (const c of cols) {
        html += `<th class="sortable" data-key="${c.key}" aria-sort="none">${esc(c.label)}</th>`;
    }
    html += '</tr>';
    thead.innerHTML = html;

    thead.querySelectorAll('th.sortable').forEach(th => {
        th.addEventListener('click', () => {
            const k = th.dataset.key;
            if (sortKey === k) sortAsc = !sortAsc;
            else { sortKey = k; sortAsc = !NUMERIC.has(k); }
            applySort(); renderBody(); updateAriaSort();
        });
    });
    const sa = document.getElementById('select-all');
    if (sa) sa.addEventListener('change', e => {
        if (e.target.checked) filtered.forEach(r => selected.add(r.a));
        else filtered.forEach(r => selected.delete(r.a));
        renderBody(); updateSelCounter();
    });
}
function updateAriaSort() {
    document.querySelectorAll('#table-head th[data-key]').forEach(th => {
        if (th.dataset.key === sortKey) th.setAttribute('aria-sort', sortAsc ? 'ascending' : 'descending');
        else th.setAttribute('aria-sort', 'none');
    });
}

// ── search (token + exact prefixes st/ost/ic/kl/ocl + combo exact) ──
function combParses(tok, row) {
    // 'st2-kl2:ocl1'  |  'st2-kl2'  |  'st2-ocl1'  — exact class match
    const modes = [ { re: /^st(\d+)-kl(\d+):ocl(\d+)$/i, f: 'Combo' },
                    { re: /^st(\d+)-kl(\d+)$/i,          f: 'ksk'   },
                    { re: /^st(\d+)-ocl(\d+)$/i,         f: 'kso'   } ];
    for (const m0 of modes) {
        const m = tok.match(m0.re);
        if (m) {
            if (m0.f === 'Combo') {
                return row.Combo === 'ST' + m[1] + '-KL' + m[2] + ':OCL' + m[3];
            }
            if (m0.f === 'ksk') {
                return row.ksk === 'ST' + m[1] + '-KL' + m[2];
            }
            return row.kso === 'ST' + m[1] + '-OCL' + m[2];
        }
    }
    return null;
}
function rowMatches(row, term) {
    if (!term) return true;
    const tokens = term.toLowerCase().trim().split(/\s+/).filter(Boolean);
    for (const tok of tokens) {
        // exact Pasteur ST  ("st2" matches ST 2, not ST 21 / ST 216)
        let m = tok.match(/^st(\d+)$/);
        if (m) {
            if (row.st === 'Not Assigned' || parseInt(String(row.st).replace(/[^0-9]/g, ''), 10) !== parseInt(m[1], 10)) return false;
            continue;
        }
        // exact Oxford ST
        m = tok.match(/^ost(\d+)$/i);
        if (m) {
            if (row.stox == null || row.stox === '—' || parseInt(String(row.stox).replace(/[^0-9]/g, ''), 10) !== parseInt(m[1], 10)) return false;
            continue;
        }
        // exact IC (int compare -> IC2 ≠ IC21)
        m = tok.match(/^ic(\d+)$/i);
        if (m) {
            const n = parseInt(String(row.ic || '').replace(/[^0-9]/g, ''), 10);
            if (isNaN(n) || n !== parseInt(m[1], 10)) return false;
            continue;
        }
        if (tok === 'noic') { if (String(row.ic) !== 'NOIC') return false; continue; }
        // exact KL / OCL types
        m = tok.match(/^kl(\d+)$/i);
        if (m) {
            if (row.kl === 'Not Assigned' || parseInt(String(row.kl).replace(/[^0-9]/g, ''), 10) !== parseInt(m[1], 10)) return false;
            continue;
        }
        m = tok.match(/^ocl(\d+)$/i);
        if (m) {
            if (row.ocl === 'Not Assigned' || parseInt(String(row.ocl).replace(/[^0-9]/g, ''), 10) !== parseInt(m[1], 10)) return false;
            continue;
        }
        // combo class tokens: st2-kl2:ocl1 / st2-kl2 / st2-ocl1
        const cres = combParses(tok, row);
        if (cres !== null) { if (!cres) return false; continue; }
        // substring across ALL columns (visible or hidden)
        let found = false;
        for (const c of COLUMNS) {
            if (String(row[c.key] ?? '').toLowerCase().includes(tok)) { found = true; break; }
        }
        if (!found) return false;
    }
    return true;
}

// ── sort (numeric-aware, blanks sink) ──
function applySort() {
    if (!sortKey) return;
    const numeric = NUMERIC.has(sortKey);
    const val = r => {
        let v = r[sortKey];
        if (v == null || v === '' || v === '—'
            || ((sortKey === 'st' || sortKey === 'kl' || sortKey === 'ocl') && v === 'Not Assigned')
            || (sortKey === 'ic' && v === 'NOIC')) return null;
        return v;
    };
    filtered.sort((a, b) => {
        const rawA = val(a), rawB = val(b);
        if (rawA == null && rawB == null) return 0;
        if (rawA == null) return 1;
        if (rawB == null) return -1;
        if (numeric) {
            const an = parseFloat(String(rawA).replace(/^ST/i, '').replace(/[^0-9.\-]/g, ''));
            const bn = parseFloat(String(rawB).replace(/^ST/i, '').replace(/[^0-9.\-]/g, ''));
            if (!isNaN(an) && !isNaN(bn)) return sortAsc ? an - bn : bn - an;
            if (!isNaN(an)) return -1;
            if (!isNaN(bn)) return 1;
        }
        return sortAsc ? String(rawA).localeCompare(String(rawB))
                       : String(rawB).localeCompare(String(rawA));
    });
}

// ── filters ──
function applyFilters() {
    if (!loaded) return;
    const term = searchEl.value.trim().toLowerCase();
    const active = {};
    document.querySelectorAll('.filter-select').forEach(sel => {
        // v3 FIX: the combo select is applied mode-aware below — it must NOT
        // leak into this generic loop (in St-K / St-O modes its value is a
        // ksk / kso class, which never equals row.Combo -> zero rows).
        if (sel.id === 'combo-class') return;
        if (!sel.value) return;
        if (sel.classList.contains('filter-datalist')) {
            // Partial typing must never empty the table: accept the value
            // only when it exactly matches one of the datalist options.
            const dl = document.getElementById('dl-' + sel.dataset.filterKey);
            const raw = sel.value.trim();
            const valid = dl ? Array.from(dl.options).some(o => o.value === raw) : true;
            if (!valid) return;
            active[sel.dataset.filterKey] = raw;
        } else {
            active[sel.dataset.filterKey] = sel.value;
        }
    });
    if (comboClassSel && comboClassSel.value) {
        active.comb = comboClassSel.value;      // mode-aware, handled below
    }
    filtered = DATA.filter(row => {
        if (!rowMatches(row, term)) return false;
        if (active.comb !== undefined
            && combOf(row, comboMode) !== active.comb) return false;
        for (const k in active) {
            if (k === 'comb') continue;
            if (String(row[k] ?? '') !== active[k]) return false;
        }
        return true;
    });
    applySort();
    currentPage = 1;
    const fltClear = document.getElementById('flt-clear');
    if (fltClear) fltClear.disabled = !(term !== '' || Object.keys(active).length > 0);
    renderBody(); renderPagination(); renderCharts(filtered);
}

// ── charts (click → filter) ──
function makeDonut(id, entries, onClick) {
    const old = charts[id]; if (old) old.destroy();
    const cv = document.getElementById(id);
    if (!cv || !entries.length) return;
    const total = entries.reduce((s, e) => s + e.n, 0) || 1;
    charts[id] = new Chart(cv, {
        type: 'doughnut',
        data: {
            labels: entries.map(e => e.label),
            datasets: [{
                data: entries.map(e => e.n),
                backgroundColor: entries.map(e => e.color),
                borderColor: '#ffffff', borderWidth: 2,
            }]
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, font: { size: 11 } } },
                tooltip: { callbacks: {
                    label: c => ' ' + c.label + ': ' + c.parsed.toLocaleString()
                              + ' (' + (c.parsed / total * 100).toFixed(1) + '%)'
                } }
            },
            onClick: (evt, elems) => { if (onClick && elems.length) onClick(entries[elems[0].index]); }
        }
    });
}
function makeHBar(id, entries, onClick) {
    const old = charts[id]; if (old) old.destroy();
    const cv = document.getElementById(id);
    if (!cv || !entries.length) return;
    charts[id] = new Chart(cv, {
        type: 'bar',
        data: {
            labels: entries.map(e => e.label),
            datasets: [{
                data: entries.map(e => e.n),
                backgroundColor: entries.map((e, i) => e.color || PALETTE[i % PALETTE.length]),
                borderRadius: 4,
            }]
        },
        options: {
            indexAxis: 'y', responsive: true, maintainAspectRatio: false,
            plugins: {
                legend: { display: false },
                tooltip: { callbacks: { label: c => ' ' + c.parsed.x.toLocaleString() + ' genomes' } }
            },
            scales: {
                x: { grid: { color: '#f1f5f9' }, ticks: { font: { size: 10 },
                     callback: v => v >= 1000 ? (v / 1000) + 'k' : v } },
                y: { grid: { display: false }, ticks: { font: { size: 10 }, autoSkip: false } }
            },
            onClick: (evt, elems) => { if (onClick && elems.length) onClick(entries[elems[0].index]); }
        }
    });
}
function renderCharts(live) {
    live = live || [];
    // 1 · IC donut
    const icCount = {};
    for (const r of live) { const k = r.ic || 'NOIC'; icCount[k] = (icCount[k] || 0) + 1; }
    const icEntries = Object.entries(icCount).sort((x, y) => y[1] - x[1])
        .map(([label, n], i) => ({
            label, n,
            color: label === 'NOIC' ? '#94a3b8'
                 : (IC_COLORS[label] || PALETTE[i % PALETTE.length])
        }))
        .sort((a, b) => (a.label === 'NOIC') - (b.label === 'NOIC'));
    makeDonut('icChart', icEntries, e => setFilter('ic', e.label));
    // 2 · Top Pasteur STs (live, top 25)
    const stCount = {};
    for (const r of live) {
        if (r.st && r.st !== 'Not Assigned') stCount[r.st] = (stCount[r.st] || 0) + 1;
    }
    const stEntries = Object.entries(stCount).sort((a, b) => b[1] - a[1]).slice(0, 25)
        .map(([v, n]) => ({ label: 'ST' + v, value: v, n }));
    makeHBar('stChart', stEntries, e => setFilter('st', e.value));
    // 3 · Top KL types (live, top 20, amber)
    const klCount = {};
    for (const r of live) {
        if (r.kl && r.kl !== 'Not Assigned') klCount[r.kl] = (klCount[r.kl] || 0) + 1;
    }
    const klEntries = Object.entries(klCount).sort((a, b) => b[1] - a[1]).slice(0, 20)
        .map(([v, n]) => ({ label: v, value: v, n, color: '#f59e0b' }));
    makeHBar('klChart', klEntries, e => setFilter('kl', e.value));
    // 4 · Top ST-K:O combinations (live, top 15, purple family)
    const ComboCount = {};
    for (const r of live) {
        if (comboComplete(r.Combo)) ComboCount[r.Combo] = (ComboCount[r.Combo] || 0) + 1;
    }
    const ComboEntries = Object.entries(ComboCount).sort((a, b) => b[1] - a[1]).slice(0, 15)
        .map(([v, n]) => ({ label: v, value: v, n, color: ACCENT }));
    makeHBar('ComboChart', ComboEntries, e => setComboClass('Combo', e.value));
    // 5 · OXA-51 variants (live, top 15)
    const oxaCount = {};
    for (const r of live) {
        if (r.oxa && r.oxa !== '—') oxaCount[r.oxa] = (oxaCount[r.oxa] || 0) + 1;
    }
    const oxaEntries = Object.entries(oxaCount).sort((a, b) => b[1] - a[1]).slice(0, 15)
        .map(([v, n]) => ({ label: v, value: v, n }));
    makeHBar('oxaChart', oxaEntries, e => setFilter('oxa', e.value));
    // 6 · Collection years (line)
    const yCount = {};
    for (const r of live) {
        const yi = parseInt(String(r.y), 10);
        if (!isNaN(yi) && yi >= 1900 && yi <= 2100) yCount[yi] = (yCount[yi] || 0) + 1;
    }
    const years = Object.keys(yCount).map(Number).sort((a, b) => a - b);
    const old = charts['yearChart']; if (old) old.destroy();
    const cv = document.getElementById('yearChart');
    if (cv && years.length) {
        charts['yearChart'] = new Chart(cv, {
            type: 'line',
            data: {
                labels: years.map(String),
                datasets: [{
                    data: years.map(y => yCount[y]),
                    borderColor: ACCENT, backgroundColor: 'rgba(13,148,136,0.15)',
                    fill: true, tension: 0.3, pointRadius: 2, pointHitRadius: 8,
                }]
            },
            options: {
                responsive: true, maintainAspectRatio: false,
                plugins: { legend: { display: false },
                           tooltip: { callbacks: { label: c => ' ' + c.parsed.y.toLocaleString() + ' genomes' } } },
                scales: {
                    x: { grid: { display: false }, ticks: { font: { size: 10 }, maxRotation: 0, autoSkip: true } },
                    y: { grid: { color: '#f1f5f9' }, beginAtZero: true,
                         ticks: { font: { size: 10 }, callback: v => v >= 1000 ? (v / 1000) + 'k' : v } }
                }
            }
        });
    }
}

// ── combo filter helpers ──
function setComboClass(mode, value) {
    comboMode = mode;
    if (comboModeSel) comboModeSel.value = mode;
    populateComboDropdown(value);
    comboClass = comboClassSel ? comboClassSel.value : '';
    applyFilters();
    const ctl = document.querySelector('.controls');
    if (ctl) ctl.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

// ── table cells ──
function formatCell(key, val) {
    const v = val == null ? '' : String(val);
    if (!v || v === '—') return '<span class="dim">—</span>';
    if (key === 'a')   return '<a class="acc-link" target="_blank" rel="noopener" href="'
        + NCBI_URLS.accession + encodeURIComponent(v) + '">' + esc(v) + '</a>';
    if (key === 'bs')  return ncbiLink(v, NCBI_URLS.biosample);
    if (key === 'bp')  return ncbiLink(v, NCBI_URLS.bioproject);
    if (key === 'st') {
        if (v === 'Not Assigned') return '<span class="st-pill st-na">Not Assigned</span>';
        return '<span class="st-pill">ST' + esc(v) + '</span>';
    }
    if (key === 'stox') return '<span class="st-pill">' + esc(v) + '</span>';
    if (key === 'ic') {
        if (v === 'NOIC') return '<span class="ic-pill" style="background:#94a3b8;">NOIC</span>';
        const color = IC_COLORS[v] || '#64748b';
        return '<span class="ic-pill" style="background:' + color + ';">' + esc(v) + '</span>';
    }
    if (key === 'oxa') return '<span class="oxa-pill">' + esc(v) + '</span>';
    if (key === 'kl') {
        if (v === 'Not Assigned') return '<span class="kl-pill kl-na">Not Assigned</span>';
        return '<span class="kl-pill">' + esc(v) + '</span>';
    }
    if (key === 'ocl') {
        if (v === 'Not Assigned') return '<span class="dim">—</span>';
        return '<span class="ocl-pill">' + esc(v) + '</span>';
    }
    if (key === 'Combo') {
        if (comboHasQ(v)) return '<span class="komb-pill komb-q">' + esc(v) + '</span>';
        return '<span class="komb-pill">' + esc(v) + '</span>';
    }
    if (key === 'ksk' || key === 'kso') {
        const cls = comboHasQ(v) ? 'ksk-pill ksk-q' : 'ksk-pill';
        return '<span class="' + cls + '">' + esc(v) + '</span>';
    }
    if (key === 'cov') {
        const n = v.charAt(0);
        return '<span class="cov-pill cov-' + n + '">' + esc(v) + '</span>';
    }
    if (key === 'y')   return '<span class="year-pill">' + esc(v) + '</span>';
    if (key === 'cont') {
        const bg = CONTINENT_COLORS[v] || '#94a3b8';
        return '<span class="cont-pill" style="background:' + bg + '22;color:' + bg + ';">' + esc(v) + '</span>';
    }
    if (key === 'plat') return '<span class="plat-pill">' + esc(v) + '</span>';
    if (key === 'pr' || key === 'po') {
        if (v === '—') return '<span class="dim">—</span>';
        const parts = v.split('-');
        const tags = parts.map(p => `<span class="gene-chip-sm">${esc(p)}</span>`).join('');
        return `<details class="profile-expander"><summary>${parts.length} alleles</summary><div class="profile-body">${tags}</div></details>`;
    }
    if (key === 'c' || key === 's' || key === 'h' || key === 'kln' || key === 'ocln') {
        return `<span class="meta-cell">${esc(v)}</span>`;
    }
    if (NUMERIC.has(key)) return '<span class="mono-cell">' + fmtNum(v) + '</span>';
    return esc(v);
}

function getVisibleRows() {
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}
function renderBody() {
    if (!loaded) {
        tbody.innerHTML = `<tr><td colspan="36"><div class="empty-state"><div class="icon">⏳</div><div>Loading ${STATS.total.toLocaleString()} accessions…</div></div></td></tr>`;
        return;
    }
    const cols = visibleCols();
    const rows = getVisibleRows();
    if (rows.length === 0) {
        const term = esc(searchEl.value.trim());
        tbody.innerHTML = `<tr><td colspan="${cols.length + 1}"><div class="empty-state"><div class="icon">🔍</div><div>No matching rows${term ? ' for “' + term + '”' : ''}</div></div></td></tr>`;
        updateSelCounter(); updateSelectAll(); return;
    }
    tbody.innerHTML = rows.map(row => {
        const isSel = selected.has(row.a);
        let cells = `<td class="checkbox-col"><input type="checkbox" class="row-check" data-acc="${esc(row.a)}" aria-label="Select ${esc(row.a)}"${isSel ? ' checked' : ''}></td>`;
        for (const c of cols) cells += `<td>${formatCell(c.key, row[c.key])}</td>`;
        return `<tr class="${isSel ? 'selected' : ''}" data-acc="${esc(row.a)}">${cells}</tr>`;
    }).join('');
    tbody.querySelectorAll('.row-check').forEach(cb => {
        cb.addEventListener('change', e => {
            const a = e.target.dataset.acc;
            if (e.target.checked) selected.add(a); else selected.delete(a);
            e.target.closest('tr').classList.toggle('selected', e.target.checked);
            updateSelCounter(); updateSelectAll();
        });
    });
    updateSelCounter(); updateSelectAll();
}
function updateSelectAll() {
    const cb = document.getElementById('select-all');
    if (!cb) return;
    const pageRows = getVisibleRows();
    const allSel = pageRows.length > 0 && pageRows.every(r => selected.has(r.a));
    const anySel = pageRows.some(r => selected.has(r.a));
    cb.checked = allSel;
    cb.indeterminate = anySel && !allSel;
}
function updateSelCounter() {
    selCounter.textContent = selected.size.toLocaleString() + ' selected';
}

// ── pagination ──
function renderPagination() {
    const totalPages = Math.max(1, Math.ceil(filtered.length / pageSize));
    paginationEl.innerHTML = `
        <button id="prev-page" ${currentPage === 1 ? 'disabled' : ''}>← Prev</button>
        <span class="page-info" aria-live="polite">Page ${currentPage} / ${totalPages} · ${filtered.length.toLocaleString()} rows</span>
        <button id="next-page" ${currentPage === totalPages ? 'disabled' : ''}>Next →</button>
        <label class="page-size-label">Show
            <select id="page-size" aria-label="Rows per page">
                <option value="20"  ${pageSize === 20  ? 'selected' : ''}>20</option>
                <option value="50"  ${pageSize === 50  ? 'selected' : ''}>50</option>
                <option value="100" ${pageSize === 100 ? 'selected' : ''}>100</option>
                <option value="500" ${pageSize === 500 ? 'selected' : ''}>500</option>
            </select> per page
        </label>`;
    document.getElementById('prev-page').addEventListener('click', () => {
        if (currentPage > 1) { currentPage--; renderBody(); renderPagination(); }
    });
    document.getElementById('next-page').addEventListener('click', () => {
        if (currentPage < totalPages) { currentPage++; renderBody(); renderPagination(); }
    });
    document.getElementById('page-size').addEventListener('change', e => {
        pageSize = parseInt(e.target.value, 10); currentPage = 1;
        renderBody(); renderPagination();
    });
}

// ── columns panel ──
function renderColPanel() {
    const st = getColState();
    const defs = COLUMNS.map(c => c.key);
    colPanel.innerHTML = '<div class="cols-note">Kaptive QC + joined columns hidden by default — exports always include all ' + COLUMNS.length + ' fields.</div>'
        + '<div class="col-panel-actions">'
        + '<button type="button" id="col-show-all">Show all</button>'
        + '<button type="button" id="col-reset">Reset</button>'
        + '</div>'
        + COLUMNS.map((c, i) =>
            `<label><input type="checkbox" data-idx="${i}"${st[i] ? ' checked' : ''}><span>${esc(c.label)}</span></label>`
        ).join('');
    colPanel.querySelectorAll('input[type=checkbox]').forEach(cb => {
        cb.addEventListener('change', e => {
            const i = parseInt(e.target.dataset.idx, 10);
            const s = getColState(); s[i] = e.target.checked; saveColState(s);
            renderHead(); renderBody();
        });
    });
    document.getElementById('col-show-all').addEventListener('click', () => {
        saveColState(defs.map(() => true));
        renderHead(); renderBody(); renderColPanel();
    });
    document.getElementById('col-reset').addEventListener('click', () => {
        saveColState(COLUMNS.map(c => !!c.default_visible));
        renderHead(); renderBody(); renderColPanel();
    });
}
colBtn.addEventListener('click', e => {
    e.stopPropagation(); colPanel.classList.toggle('open');
});
document.addEventListener('click', e => {
    if (!colPanel.contains(e.target) && e.target !== colBtn) colPanel.classList.remove('open');
});

// ── exports (ALL fields, always) ──
function getExportRows() {
    const scope = document.getElementById('export-scope').value;
    if (scope === 'selected') return DATA.filter(r => selected.has(r.a));
    return filtered;
}
function scopeSelected() {
    return document.getElementById('export-scope').value === 'selected';
}
document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        const fmt = btn.dataset.fmt;
        const rows = getExportRows();
        if (!rows.length) return;
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'abyss_master_' + stamp + (scopeSelected() ? '_selected' : '');
        const keys = EXPORT_FIELDS.map(c => c.key);
        const headers = EXPORT_FIELDS.map(c => c.label);

        if (fmt === 'tsv' || fmt === 'csv') {
            const sep = fmt === 'tsv' ? '\t' : ',';
            const q = fmt === 'csv';
            const hdr = q ? headers.map(x => '"' + x + '"').join(sep) : headers.join(sep);
            const lines = [hdr];
            for (const r of rows) {
                const vals = keys.map(k => {
                    const v = r[k] == null ? '' : String(r[k]);
                    if (q) return '"' + v.replace(/"/g, '""') + '"';
                    return v.replace(/\t/g, ' ');
                });
                lines.push(vals.join(sep));
            }
            download(base + '.' + fmt, lines.join('\n'),
                fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
        } else if (fmt === 'json') {
            const out = rows.map(r => {
                const o = {};
                for (const c of EXPORT_FIELDS) o[c.key] = r[c.key];
                return o;
            });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        } else if (fmt === 'accessions') {
            download(base + '_accessions.txt', rows.map(r => r.a).join('\n'), 'text/plain');
        } else if (fmt === 'biosamples') {
            const vals = [...new Set(rows.map(r => r.bs).filter(v => v && v !== '—'))];
            download(base + '_biosamples.txt', vals.join('\n'), 'text/plain');
        } else if (fmt === 'bioprojects') {
            const vals = [...new Set(rows.map(r => r.bp).filter(v => v && v !== '—'))];
            download(base + '_bioprojects.txt', vals.join('\n'), 'text/plain');
        }
    });
});

// ── wire up ──
searchEl.addEventListener('input', () => {
    clearTimeout(window._t);
    window._t = setTimeout(applyFilters, 180);
});
document.querySelectorAll('.filter-select').forEach(sel => {
    if (sel.id === 'combo-class') return;
    sel.addEventListener('change', applyFilters);
});
if (comboModeSel) comboModeSel.addEventListener('change', () => {
    comboMode = comboModeSel.value;
    window._comboClass = '';
    populateComboDropdown('');
    applyFilters();
});
if (comboClassSel) comboClassSel.addEventListener('change', () => {
    window._comboClass = comboClassSel.value;
    applyFilters();
});
const fltClear = document.getElementById('flt-clear');
if (fltClear) fltClear.addEventListener('click', () => {
    searchEl.value = '';
    document.querySelectorAll('.filter-select').forEach(sel => { sel.value = ''; });
    if (comboModeSel) comboModeSel.value = 'Combo';
    comboMode = 'Combo';
    window._comboClass = '';
    populateComboDropdown('');
    applyFilters();
});

// ── init ──
renderStats();
renderHead();
renderColPanel();
renderBody();
loadData();
"""
# ═══════════════════════════════════════════════════════════════════════════
# HTML
# ═══════════════════════════════════════════════════════════════════════════
HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>__MODULE_TITLE__ — ABYSS</title>
<meta name="description" content="Combined ABYSS master table — Pasteur MLST, IC, OXA-51, K-locus and OCL (Kaptive 3) plus searchable ST-K:O combination classes for Acinetobacter baumannii.">
<style>__CSS__</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">🌊</span>
        <span class="brand-text">
            <span class="brand-name">__BRAND_NAME__</span>
            <span class="brand-tagline">Acinetobacter baumannii Yielding Surveillance System</span>
        </span>
    </a>
    <div class="links">__NAV__</div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="eyebrow">📋 MASTER VIEW</div>
        <h1>__MODULE_TITLE__</h1>
        <div class="subtitle">__MODULE_SUBTITLE__</div>
        <div class="stat-row" id="stat-row"></div>
    </div>
</header>

<main>
    <details class="howto">
        <summary>📖 How to read this page</summary>
        <div class="howto-body">
            <ul>
                <li><strong>What am I looking at?</strong> One row per <em>A. baumannii</em>
                    genome, carrying four typings: <strong>Pasteur ST</strong>,
                    <strong>IC</strong> (international clone), <strong>KL</strong> (capsule
                    K-locus, Kaptive 3) and <strong>OCL</strong> (outer-core locus) — plus
                    ABYSS's signature <strong>ST-K:O combination class</strong> that joins
                    them into one searchable label per genome.</li>
                <li><strong>Combination classes explained:</strong> a missing typing shows
                    as <code>?</code> — <code>ST2-?:OCL1</code> means Pasteur ST2 and OCL1
                    typed but no KL result. Use the <strong>🔗 Combo mode</strong> dropdown
                    to switch between the full <strong>St-K:O</strong> class, the reduced
                    <strong>St-K</strong> and <strong>St-O</strong> classes, then pick a
                    class in the <strong>🧩 Combination</strong> dropdown — counts update
                    live. You can also type a class into search: <code>st2-kl2:ocl1</code>.</li>
                <li><strong>To explore:</strong> the <strong>Pasteur ST</strong>,
                    <strong>KL type</strong>, <strong>OCL type</strong>, <strong>OXA-51</strong>
                    and <strong>Source</strong> boxes are searchable — click in and start
                    typing. Click any chart slice or bar to filter. Open
                    <strong>⚙ Columns</strong> to show hidden fields like Kaptive confidence,
                    coverage, identity, allele profiles and QC metrics.</li>
                <li><strong>Accessions are the core deliverable:</strong> filter to the subset
                    you want, then hit <strong>🧬 Accessions</strong> — a plain list ready
                    for NCBI. 🧪 BioSample and 📦 BioProject exports follow the same
                    filters. Every <strong>Accession</strong>, <strong>BioSample</strong> and
                    <strong>BioProject</strong> cell is also a clickable link to that record
                    at NCBI (opens in a new tab).</li>
            </ul>
        </div>
    </details>

    <div class="section-title-wrap">
        <h2 class="section-title">📊 Typing + combination overview</h2>
        <p class="section-desc">Click any slice or bar to filter the table · charts update live with your search and filters. The <strong>ST-K:O combinations</strong> panel is what hides the outbreak clusters — one bar per Pasteur ST × K-locus × OCL class.</p>
    </div>
    <div class="chart-grid">
        <div class="chart-card">
            <h3>International Clones</h3>
            <div class="chart-canvas-wrap"><canvas id="icChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Top Pasteur STs</h3>
            <div class="chart-canvas-wrap"><canvas id="stChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid">
        <div class="chart-card">
            <h3>Top K-loci (Kaptive 3)</h3>
            <div class="chart-canvas-wrap"><canvas id="klChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Top ST-K:O combinations</h3>
            <div class="chart-canvas-wrap"><canvas id="ComboChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid">
        <div class="chart-card">
            <h3>OXA-51 variants</h3>
            <div class="chart-canvas-wrap"><canvas id="oxaChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Collection years</h3>
            <div class="chart-canvas-wrap"><canvas id="yearChart"></canvas></div>
        </div>
    </div>

    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="search" placeholder="🔍 Search — accession, ST, IC, KL, OCL, combo, country, source, platform...">
            </div>
            <div class="search-hint">
                💡 <code>st2</code> exact Pasteur ST · <code>ic2</code> exact IC ·
                <code>kl2</code> exact KL · <code>ocl1</code> exact OCL ·
                combinations: <code>st2-kl2:ocl1</code> (St-K:O) ·
                <code>st2-kl2</code> (St-K) · <code>st2-ocl1</code> (St-O) ·
                combine: <code>st2 ic1 kl2 blood</code> — the <strong>Pasteur ST</strong>,
                <strong>KL type</strong>, <strong>OCL type</strong>, <strong>OXA-51</strong>
                and <strong>Source</strong> boxes below are searchable too: type to
                narrow, pick an option
            </div>
        </div>
        __FILTERS__
        <button class="filter-clear" id="flt-clear" disabled>✕ Clear filters</button>
        <div class="col-toggle-wrap">
            <button class="col-toggle-btn" id="col-toggle-btn">⚙ Columns</button>
            <div class="col-panel" id="col-panel"></div>
        </div>
        <div class="export-bar">
            <span class="sel-counter" id="sel-counter">0 selected</span>
            <select class="scope-select" id="export-scope">
                <option value="filtered">Filtered rows</option>
                <option value="selected">Selected rows</option>
            </select>
            <button class="export-btn" data-fmt="accessions" title="Core deliverable — filtered accession list">🧬 Accessions</button>
            <button class="export-btn secondary" data-fmt="tsv">⬇ TSV</button>
            <button class="export-btn secondary" data-fmt="csv">⬇ CSV</button>
            <button class="export-btn secondary" data-fmt="json">⬇ JSON</button>
            <button class="export-btn secondary" data-fmt="biosamples" title="Unique BioSample accessions">🧪 BioSample</button>
            <button class="export-btn secondary" data-fmt="bioprojects" title="Unique BioProject accessions">📦 BioProject</button>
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
        <h3>ABYSS combination classes — St-K:O</h3>
        <p>Every row carries the joint class of its typings: <code>St-K:O</code> full form (e.g. <code>ST2-KL2:OCL1</code>), plus the reduced <strong>St-K</strong> and <strong>St-O</strong> forms. A missing typing shows as <code>?</code> — <code>ST2-?:OCL1</code> means Pasteur ST2 and OCL1 typed but no KL result. Switch the <strong>🔗 Combo mode</strong> dropdown, then pick a class in the <strong>🧩 Combination</strong> dropdown; counts in the dropdown update live from the data. You can also type a full class into search: <code>st2-kl2:ocl1</code>.</p>
        <p><strong>Pasteur scheme</strong> — 7 housekeeping genes (<em>cpn60, fusA, gltA, pyrG, recA, rplB, rpoB</em>); <strong>IC1–IC12</strong> are the major global lineages (IC1 = ST1, IC2 = ST2); the <strong>OXA-51/-66 allele</strong> backs up the clonal call. <strong>K-locus + OCL</strong> capsule typing runs with <a href="https://github.com/klebgenomics/Kaptive" target="_blank" rel="noopener">Kaptive 3 — github.com/klebgenomics/Kaptive</a>, which assigns the K-locus (KL), the outer-core locus (OCL), name, confidence, coverage and identity per genome. The <strong>Coverage</strong> column counts how many of the four typings (ST, IC, KL, OCL) resolved per genome.</p>
        <p>Geography (country, <strong>region</strong>, continent, source, host, year) and assembly QC
        (genome length, contigs, N50, GC %, platform, CheckM) are joined from <code>abyss_metadata.tsv</code>.
        All 36 fields — including every hidden one — are always present in TSV/CSV/JSON exports;
        🧬 Accessions / 🧪 BioSample / 📦 BioProject export deduplicated ID lists for
        bulk-fetching genomes from NCBI.</p>
        <p class="cite">
            📚 <strong>Please cite</strong> — Pasteur MLST via
            <a href="https://pubmlst.org/organisms/acinetobacter-baumannii" target="_blank" rel="noopener">PubMLST</a>
            · Kaptive 3: Stanton TD, Holt KE, Wyres KL, et al. Design and principles of the Kaptive 3
            web tool for quickly analysing capsule and lipooligosaccharide loci.
            <em>Microb Genom</em> 2025;11(6):001428 ·
            <a href="https://github.com/klebgenomics/Kaptive" target="_blank" rel="noopener">github.com/klebgenomics/Kaptive</a>
        </p>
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
<script>__JS__</script>
</body>
</html>
"""


# ═══════════════════════════════════════════════════════════════════════════
# BUILD
# ═══════════════════════════════════════════════════════════════════════════
def build(stats, rows, out_html, out_json):
    # Lazy-load data file: full rows, single JSON
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(rows, ensure_ascii=False, separators=(",", ":")),
                        encoding="utf-8")

    stats_json = json.dumps(stats, ensure_ascii=False)
    ic_colors_json = json.dumps(IC_COLORS, ensure_ascii=False)

    css = (CSS
        .replace("__ACCENT__", MODULE_ACCENT)
        .replace("__ACCENT_D__", MODULE_ACCENT_D))
    js = (JS
        .replace("__STATS__", stats_json)
        .replace("__DATA_URL__", "data/" + out_json.name)
        .replace("__IC_COLORS__", ic_colors_json)
        .replace("__ACCENT__", MODULE_ACCENT))

    nav_html = "".join(
        '<a href="' + href + '"' + (' class="active"' if active else '') + '>' + label + '</a>'
        for href, label, active in NAV
    )
    filter_html = build_filter_html(rows)

    html = (HTML
        .replace("__CSS__", css)
        .replace("__BRAND_NAME__", BRAND_NAME_HTML)
        .replace("__NAV__", nav_html)
        .replace("__MODULE_TITLE__", MODULE_TITLE)
        .replace("__MODULE_SUBTITLE__", MODULE_SUBTITLE)
        .replace("__FILTERS__", filter_html)
        .replace("__ASSETS_JS__", ASSETS_JS)
        .replace("__JS__", js))

    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(html, encoding="utf-8")
    return out_html, out_json


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════
def main():
    ap = argparse.ArgumentParser(description="Generate the ABYSS master table page (v3)")
    ap.add_argument("--mlst", default=MLST_TSV)
    ap.add_argument("--kaptive", default=KAPTIVE_TSV)
    ap.add_argument("-m", "--metadata", default=METADATA_FILE)
    ap.add_argument("-o", "--output", default=OUT_HTML)
    ap.add_argument("--json", default=OUT_JSON)
    args = ap.parse_args()

    mlst_path = Path(args.mlst)
    kaptive_path = Path(args.kaptive)
    if not mlst_path.exists():
        raise SystemExit(f"❌ MLST file not found: {mlst_path}")

    print("=" * 64)
    print("ABYSS MASTER TABLE GENERATOR (v3)")
    print("=" * 64)

    print(f"📖 Reading typing data  {mlst_path.name}")
    meta_path = Path(args.metadata)
    if meta_path.exists():
        meta, missing_q = load_metadata_table(meta_path)
        print(f"   Metadata joined:    {meta_path.name}  ({len(meta):,} accessions)")
        for col in missing_q:
            print(f"      ⚠️  Quality column not found: {col}")
    else:
        meta, missing_q = {}, []
        print(f"   ⚠️  Metadata not found: {meta_path.name} — geography + QC "
              f"columns will be empty (run merge/update_metadata first)")

    mlst = load_mlst(mlst_path)
    print(f"   MLST records:       {len(mlst):,}")

    kaptive = load_kaptive(kaptive_path)
    if kaptive_path.exists():
        print(f"   Kaptive records:    {len(kaptive):,}  ({kaptive_path.name})")
    else:
        print(f"   ⚠️  Kaptive file not found: {kaptive_path.name} — KL/OCL/combo "
              f"columns will be Not Assigned")

    rows = merge_rows(mlst, kaptive, meta)
    print(f"   Merged rows:        {len(rows):,}")

    print("📊 Computing stats")
    stats = compute_stats(rows)
    print(f"   Total:              {stats['total']:,}")
    print(f"   Fully typed (4/4):  {stats['full_4']:,}  ({stats['full_pct']}%)")
    print(f"   KL typed:           {stats['kl_typed']:,}  ({stats['kl_rate']}%)")
    print(f"   OCL typed:          {stats['ocl_typed']:,}  ({stats['ocl_rate']}%)")
    print(f"   Combo typed:        {stats['Combo_typed']:,}  ({stats['Combo_rate']}%)")
    print(f"   Unique STs:         {stats['unique_sts']:,}")
    print(f"   Unique ICs:         {stats['unique_ics']}")
    print(f"   Unique KL:          {stats['unique_kls']:,}")
    print(f"   Unique OCL:         {stats['unique_ocls']}")
    print(f"   Unique ST-K:O:      {stats['unique_Combo']:,}")
    print(f"   Top ST:             {stats['top_st']}  ({stats['top_st_n']:,})")
    print(f"   Top KL:             {stats['top_kl']}  ({stats['top_kl_n']:,})")
    print(f"   Top ST-K:O:         {stats['top_Combo']}  ({stats['top_Combo_n']:,})")
    print(f"   IC2 (global):       {stats['ic2_n']:,}  ({stats['ic2_pct']}%)")
    print(f"   Continents:         {stats['continents']}  ·  Country coverage: {stats['country_pct']}%")
    print(f"   Platforms:          {stats['platforms']}  ({stats['platform_pct']}% coverage)")
    print(f"   Total sequenced:    {stats['total_bases'] / 1e9:,.1f} Gbp")

    print("🎨 Building HTML")
    out_html, out_json = build(stats, rows, Path(args.output), Path(args.json))
    print(f"   ✅ {out_html}  ({out_html.stat().st_size / 1024:.0f} KB)")
    print(f"   ✅ {out_json}  ({out_json.stat().st_size / 1024:.0f} KB)")
    print("✅ Done.")


if __name__ == "__main__":
    main()
