#!/usr/bin/env python3
"""
generate_geography.py — ABYSS geography & epidemiological analytics (v4).

v4 additions (user-reported fixes from the v3 build):
  • Assembly-quality columns read from abyss_metadata.tsv (genome length,
    contigs, contig N50, GC %, sequencing platform, CheckM completeness /
    contamination) — shown in the genome retrieval table, hidden by default,
    toggleable via the ▦ Columns menu, and always present in the exports.
    Quality column names are auto-detected from the TSV header.
  • Retrieval search is now a SAURUS-style token search across accession,
    strain, country, source (raw + normalised), host, year and platform.
  • World map rebuilt: proper sizing (invalidateSize), continent legend with
    genome counts that filters when clicked, marker popups with a working
    filter button, and a zoom cap so single-country views stay sane.
  • New sequencing visuals: sequencing-platform donut, genome-size histogram,
    GC-content histogram, and a Country × Platform crosstab.
  • Platform filter in both filter shells + new header stat cards
    (platforms, total sequenced bp, CheckM QC genomes).

v3 additions (all preserved):
  • Raw columns (source / country / region) hidden by default in the
    retrieval table, togglable via ▦ Columns, always in exports.
  • Leaflet bubble world map with click-to-filter.
  • Retrieval table: accession search, row selection, export scope,
    column-toggle menu, ICU lens, dual synced filters, chips, heatmap,
    country table.

v3 changes (SAURUS/KLEOS-style upgrade):
  • Raw metadata columns — Source (raw), Country (raw), Region — are now
    HIDDEN by default in the retrieval table. They stay in the Columns
    menu, so any user can switch them back on per-session.
  • Default visible columns are the clean, curated set:
    Country · Source (norm.) · Syndrome · Host · Year · Strain · Assembly.
  • Exports (TSV/CSV/JSON) still carry every column including the hidden
    raws, so download files lose nothing.

v2 additions retained:
  • Leaflet world map with bubble markers, sized by genome count, colored by
    continent, clickable to filter the whole page.
  • Retrieval table: working accession search, row selection (checkboxes,
    select-page / clear), export scope (filtered vs selected), and a
    column-toggle menu.
All v1 functionality preserved: ICU lens, source super-groups, dual synced
filters, filter chips, country × source heatmap, country table.

Reads:   abyss_metadata.tsv
Writes:  ../docs/geography.html

Fully self-contained — all rows embedded as JSON. All filtering and
charting happens client-side. Map tiles come from OpenStreetMap (CDN);
everything else works from GitHub Pages, local HTTP, or file://.
"""

import csv
import json
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# ═══════════════════════════════════════════════════════════════════════════
# CONFIG
# ═══════════════════════════════════════════════════════════════════════════
MODULE_TITLE    = "Geography & Epidemiology"
MODULE_SUBTITLE = "Where carbapenem-resistant Acinetobacter baumannii comes from"
MODULE_ACCENT   = "#0d9488"
METADATA_FILE   = "abyss_metadata.tsv"
ASSETS_JS       = "assets/chart.min.js"
LEAFLET_CSS     = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.css"
LEAFLET_JS      = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"
NA              = "—"


# ═══════════════════════════════════════════════════════════════════════════
# COUNTRY → CONTINENT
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
    "Thailand":"Asia","Timor-Leste":"Asia","Turkey":"Asia","Turkmenistan":"Asia",
    "United Arab Emirates":"Asia","Uzbekistan":"Asia","Vietnam":"Asia",
    "Yemen":"Asia",
    # Europe
    "Albania":"Europe","Andorra":"Europe","Austria":"Europe","Belarus":"Europe",
    "Belgium":"Europe","Bosnia and Herzegovina":"Europe","Bulgaria":"Europe",
    "Croatia":"Europe","Czechia":"Europe","Denmark":"Europe","Estonia":"Europe",
    "Finland":"Europe","France":"Europe","Germany":"Europe","Greece":"Europe",
    "Hungary":"Europe","Iceland":"Europe","Ireland":"Europe","Italy":"Europe",
    "Kosovo":"Europe","Latvia":"Europe","Liechtenstein":"Europe",
    "Lithuania":"Europe","Luxembourg":"Europe","Malta":"Europe","Moldova":"Europe",
    "Monaco":"Europe","Montenegro":"Europe","Netherlands":"Europe",
    "North Macedonia":"Europe","Norway":"Europe","Poland":"Europe",
    "Portugal":"Europe","Romania":"Europe","Russia":"Europe","San Marino":"Europe",
    "Serbia":"Europe","Slovakia":"Europe","Slovenia":"Europe","Spain":"Europe",
    "Sweden":"Europe","Switzerland":"Europe","Ukraine":"Europe",
    "United Kingdom":"Europe","Vatican City":"Europe",
    # North America
    "Antigua and Barbuda":"North America","Bahamas":"North America",
    "Barbados":"North America","Belize":"North America","Canada":"North America",
    "Costa Rica":"North America","Cuba":"North America","Dominica":"North America",
    "Dominican Republic":"North America","El Salvador":"North America",
    "Grenada":"North America","Guatemala":"North America","Haiti":"North America",
    "Honduras":"North America","Jamaica":"North America","Mexico":"North America",
    "Nicaragua":"North America","Panama":"North America",
    "Puerto Rico":"North America","Saint Kitts and Nevis":"North America",
    "Saint Lucia":"North America","Trinidad and Tobago":"North America",
    "United States":"North America",
    # South America
    "Argentina":"South America","Bolivia":"South America","Brazil":"South America",
    "Chile":"South America","Colombia":"South America","Ecuador":"South America",
    "Guyana":"South America","Paraguay":"South America","Peru":"South America",
    "Suriname":"South America","Uruguay":"South America","Venezuela":"South America",
    # Oceania
    "Australia":"Oceania","Fiji":"Oceania","Kiribati":"Oceania",
    "Marshall Islands":"Oceania","Micronesia":"Oceania","Nauru":"Oceania",
    "New Zealand":"Oceania","Palau":"Oceania","Papua New Guinea":"Oceania",
    "Samoa":"Oceania","Solomon Islands":"Oceania","Tonga":"Oceania",
    "Tuvalu":"Oceania","Vanuatu":"Oceania",
}

CONTINENT_COLORS = {
    "Africa":        "#f59e0b",
    "Asia":          "#dc2626",
    "Europe":        "#3b82f6",
    "North America": "#10b981",
    "South America": "#8b5cf6",
    "Oceania":       "#06b6d4",
    "Other":         "#94a3b8",
}

# ═══════════════════════════════════════════════════════════════════════════
# COUNTRY CENTROIDS — bubble map anchors (shared KLEOS/PSEUDA/ABYSS)
# ═══════════════════════════════════════════════════════════════════════════
COUNTRY_CENTROIDS = {
    "United States": (37.09, -95.71), "Canada": (56.13, -106.35), "Mexico": (23.63, -102.55),
    "Guatemala": (15.78, -90.23), "Honduras": (15.20, -86.24), "El Salvador": (13.79, -88.90),
    "Nicaragua": (12.87, -85.21), "Costa Rica": (9.75, -83.75), "Panama": (8.54, -80.78),
    "Cuba": (21.52, -77.78), "Dominican Republic": (18.74, -70.16), "Haiti": (18.97, -72.29),
    "Jamaica": (18.11, -77.30), "Puerto Rico": (18.22, -66.59), "Trinidad and Tobago": (10.69, -61.22),
    "Bahamas": (25.03, -77.40), "Barbados": (13.19, -59.54),
    "Brazil": (-14.24, -51.93), "Argentina": (-38.42, -63.62), "Colombia": (4.57, -74.30),
    "Peru": (-9.19, -75.02), "Venezuela": (6.42, -66.59), "Chile": (-35.68, -71.54),
    "Ecuador": (-1.83, -78.18), "Bolivia": (-16.29, -63.59), "Paraguay": (-23.44, -58.44),
    "Uruguay": (-32.52, -55.77), "Guyana": (4.86, -58.93), "Suriname": (3.92, -56.03),
    "United Kingdom": (55.38, -3.44), "Ireland": (53.41, -8.24), "France": (46.23, 2.21),
    "Germany": (51.17, 10.45), "Netherlands": (52.13, 5.29), "Belgium": (50.50, 4.47),
    "Luxembourg": (49.82, 6.13), "Switzerland": (46.82, 8.23), "Austria": (47.52, 14.55),
    "Italy": (41.87, 12.57), "Spain": (40.46, -3.75), "Portugal": (39.40, -8.22),
    "Greece": (39.07, 21.82), "Poland": (51.92, 19.15), "Czechia": (49.82, 15.47),
    "Slovakia": (48.67, 19.70), "Hungary": (47.16, 19.50), "Romania": (45.94, 24.97),
    "Bulgaria": (42.73, 25.49), "Serbia": (44.02, 21.01), "Croatia": (45.10, 15.20),
    "Slovenia": (46.15, 14.99), "Bosnia and Herzegovina": (43.92, 17.68),
    "Montenegro": (42.71, 19.37), "North Macedonia": (41.61, 21.75), "Albania": (41.15, 20.17),
    "Kosovo": (42.60, 20.90), "Denmark": (56.26, 9.50), "Sweden": (60.13, 18.64),
    "Norway": (60.47, 8.47), "Finland": (61.92, 25.75), "Iceland": (64.96, -19.02),
    "Estonia": (58.60, 25.01), "Latvia": (56.88, 24.60), "Lithuania": (55.17, 23.88),
    "Belarus": (53.71, 27.95), "Ukraine": (48.38, 31.17), "Moldova": (47.41, 28.37),
    "Russia": (61.52, 105.32), "Turkey": (38.96, 35.24), "Cyprus": (35.13, 33.43),
    "Malta": (35.94, 14.37),
    "China": (35.86, 104.20), "Japan": (36.20, 138.25), "South Korea": (35.91, 127.77),
    "North Korea": (40.34, 127.51), "India": (20.59, 78.96), "Pakistan": (30.38, 69.35),
    "Bangladesh": (23.68, 90.36), "Sri Lanka": (7.87, 80.77), "Nepal": (28.39, 84.12),
    "Bhutan": (27.51, 90.43), "Afghanistan": (33.94, 67.71), "Iran": (32.43, 53.69),
    "Iraq": (33.22, 43.68), "Saudi Arabia": (23.89, 45.08), "Yemen": (15.55, 48.52),
    "Oman": (21.51, 55.92), "United Arab Emirates": (23.42, 53.85), "Qatar": (25.35, 51.18),
    "Kuwait": (29.31, 47.48), "Bahrain": (25.93, 50.64), "Jordan": (30.59, 36.24),
    "Lebanon": (33.85, 35.86), "Syria": (34.80, 38.99), "Israel": (31.05, 34.85),
    "Palestine": (31.95, 35.23), "Singapore": (1.35, 103.82), "Malaysia": (4.21, 101.98),
    "Indonesia": (-0.79, 113.92), "Philippines": (12.88, 121.77), "Thailand": (15.87, 100.99),
    "Vietnam": (14.06, 108.28), "Cambodia": (12.57, 104.99), "Laos": (19.86, 102.50),
    "Myanmar": (21.91, 95.96), "Brunei": (4.54, 114.73), "Timor-Leste": (-8.87, 125.73),
    "Mongolia": (46.86, 103.85), "Kazakhstan": (48.02, 66.92), "Uzbekistan": (41.38, 64.59),
    "Turkmenistan": (38.97, 59.56), "Kyrgyzstan": (41.20, 74.77), "Tajikistan": (38.86, 71.28),
    "Azerbaijan": (40.14, 47.58), "Armenia": (40.07, 45.04), "Georgia": (42.32, 43.36),
    "Hong Kong": (22.32, 114.17), "Macau": (22.20, 113.54), "Taiwan": (23.70, 120.96),
    "Egypt": (26.82, 30.80), "Libya": (26.34, 17.23), "Tunisia": (33.89, 9.54),
    "Algeria": (28.03, 1.66), "Morocco": (31.79, -7.09), "Sudan": (12.86, 30.22),
    "South Sudan": (6.88, 31.31), "Ethiopia": (9.15, 40.49), "Eritrea": (15.18, 39.78),
    "Djibouti": (11.83, 42.59), "Somalia": (5.15, 46.20), "Kenya": (-0.02, 37.91),
    "Uganda": (1.37, 32.29), "Tanzania": (-6.37, 34.89), "Rwanda": (-1.94, 29.87),
    "Burundi": (-3.37, 29.92), "DR Congo": (-4.04, 21.76),
    "Democratic Republic of the Congo": (-4.04, 21.76), "Congo": (-0.23, 15.83),
    "Central African Republic": (6.61, 20.94), "Cameroon": (7.37, 12.35),
    "Chad": (15.45, 18.73), "Niger": (17.61, 8.08), "Nigeria": (9.08, 8.68),
    "Benin": (9.31, 2.32), "Togo": (8.62, 0.82), "Ghana": (7.95, -1.02),
    "Ivory Coast": (7.54, -5.55), "Côte d'Ivoire": (7.54, -5.55), "Liberia": (6.43, -9.43),
    "Sierra Leone": (8.46, -11.78), "Guinea": (9.95, -9.70), "Guinea-Bissau": (11.80, -15.18),
    "Senegal": (14.50, -14.45), "Gambia": (13.44, -15.31), "Mauritania": (21.01, -10.94),
    "Mali": (17.57, -4.00), "Burkina Faso": (12.24, -1.56), "Gabon": (-0.80, 11.61),
    "Equatorial Guinea": (1.65, 10.27), "Angola": (-11.20, 17.87), "Zambia": (-13.13, 27.85),
    "Malawi": (-13.25, 34.30), "Mozambique": (-18.67, 35.53), "Zimbabwe": (-19.02, 29.15),
    "Botswana": (-22.33, 24.68), "Namibia": (-22.96, 18.49), "South Africa": (-30.56, 22.94),
    "Lesotho": (-29.61, 28.23), "Eswatini": (-26.52, 31.47), "Madagascar": (-18.77, 46.87),
    "Mauritius": (-20.35, 57.55), "Seychelles": (-4.68, 55.49), "Comoros": (-11.88, 43.87),
    "Cape Verde": (16.54, -24.01),
    "Australia": (-25.27, 133.78), "New Zealand": (-40.90, 174.89),
    "Papua New Guinea": (-6.31, 143.96), "Fiji": (-17.71, 178.06), "Samoa": (-13.76, -172.10),
    "Tonga": (-21.18, -175.20), "Vanuatu": (-15.38, 166.96), "Solomon Islands": (-9.65, 160.16),
    "Micronesia": (7.43, 150.55), "Marshall Islands": (7.13, 171.18), "Palau": (7.51, 134.58),
    "Nauru": (-0.52, 166.93), "Kiribati": (-3.37, -168.73), "Tuvalu": (-7.11, 177.65),
}


# ═══════════════════════════════════════════════════════════════════════════
# SOURCE GROUPS — the ABYSS clinical lens
# ═══════════════════════════════════════════════════════════════════════════
SUPER_GROUPS = {
    # ── Clinical · ICU (VAP + bacteremia + device + healthcare env) ──
    "respiratory":            "Clinical · ICU",
    "blood":                  "Clinical · ICU",
    "catheter/device":        "Clinical · ICU",
    "healthcare setting":     "Clinical · ICU",
    # ── Clinical · other ──
    "skin/wound":             "Clinical · other",
    "urinary":                "Clinical · other",
    "gastrointestinal":       "Clinical · other",
    "clinical (unspecified)": "Clinical · other",
    "tissue (unspecified)":   "Clinical · other",
    "bodily fluid":           "Clinical · other",
    "nasal/screening":        "Clinical · other",
    "oral":                   "Clinical · other",
    "bone/joint":             "Clinical · other",
    "csf":                    "Clinical · other",
    "aspirate":               "Clinical · other",
    "ot":                     "Clinical · other",
    "operating theatre":      "Clinical · other",
    # ── Other super-groups ──
    "surveillance":           "Surveillance",
    "environmental":          "Environmental",
    "food":                   "Food",
    "animal/livestock":       "Animal",
    "culture/lab":            "Lab",
}

SUPER_GROUP_COLORS = {
    "Clinical · ICU":  "#dc2626",
    "Clinical · other":"#f59e0b",
    "Surveillance":    "#8b5cf6",
    "Environmental":   "#10b981",
    "Food":            "#f97316",
    "Animal":          "#06b6d4",
    "Lab":             "#94a3b8",
    "Other":           "#cbd5e1",
}

ICU_SOURCES = {"respiratory", "blood", "catheter/device", "healthcare setting"}

# ═══════════════════════════════════════════════════════════════════════════
# SEQUENCING PLATFORM normalisation + ASSEMBLY-QUALITY column aliases
# ═══════════════════════════════════════════════════════════════════════════
PLATFORM_TOKENS = [
    ("ILLUMINA",         "Illumina"),
    ("OXFORD_NANOPORE",  "Oxford Nanopore"),
    ("NANOPORE",         "Oxford Nanopore"),
    ("PACBIO_SMRT",      "PacBio"),
    ("PACBIO",           "PacBio"),
    ("ION_TORRENT",      "Ion Torrent"),
    ("ABI_SOLID",        "SOLiD"),
    ("BGISEQ",           "BGI"),
    ("DNBSEQ",           "BGI"),
    ("CAPILLARY",        "Capillary"),
    ("LS454",            "454"),
    ("COMPLETE_GENOMICS","Complete Genomics"),
    ("ELEMENT",          "Element AVITI"),
]


def norm_platform(raw):
    """'ILLUMINA' → 'Illumina'; unknown values pass through."""
    v = (raw or "").strip()
    if not v or v == NA:
        return NA
    u = v.upper()
    for token, label in PLATFORM_TOKENS:
        if token in u:
            return label
    return v


# abyss_metadata.tsv quality columns — accept several plausible header names,
# resolved against the real header at load time.
QUALITY_ALIASES = {
    "total_length":        ["total_length", "genome_length", "total_len", "length"],
    "contigs":             ["contigs", "contig_count"],
    "contig_n50":          ["contig_n50", "n50"],
    "gc":                  ["gc", "gc_percent", "gc_content", "gc_pct"],
    "sequencing_tech":     ["sequencing_tech", "platform", "sequencing_tech_raw"],
    "checkm_completeness": ["checkm_completeness", "checkm_comp", "checkm_compl"],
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
    v = (v or "").strip().replace(",", "")
    return int(v) if v.lstrip("-").isdigit() else None


def _float_or_none(v):
    try:
        return float(str(v).strip().replace(",", ""))
    except (TypeError, ValueError):
        return None


# ═══════════════════════════════════════════════════════════════════════════
# LOAD
# ═══════════════════════════════════════════════════════════════════════════
def load_metadata(path):
    """Read abyss_metadata.tsv (15 core + 8 assembly-quality columns).

    Returns (rows, qcols, missing) where qcols maps canonical quality names
    to the actual header names found in the file.
    """
    rows = []
    qcols, missing = {}, []
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        header = reader.fieldnames or []
        qcols, missing = _resolve_quality_columns(header)
        if missing:
            print(f"   ⚠️  Quality columns not found in header: {', '.join(missing)}")

        def q(r, canon):
            real = qcols.get(canon)
            return (r.get(real) or "").strip() if real else ""

        for r in reader:
            src      = (r.get("source")     or "").strip().lower()
            src_raw  = (r.get("source_raw") or "").strip()
            plat_raw = q(r, "sequencing_tech")
            rows.append({
                "a":    (r.get("accession") or "").strip(),
                "c":    (r.get("country")   or "").strip(),
                "s":    src,
                "sr":   src_raw or src or NA,
                "g":    SUPER_GROUPS.get(src, "Other"),
                "h":    (r.get("host")      or "").strip(),
                "y":    (r.get("year")      or "").strip(),
                "t":    (r.get("strain")    or "").strip(),
                "cr":   (r.get("country_raw")     or "").strip(),
                "rg":   (r.get("region")          or "").strip(),
                "bs":   (r.get("biosample")       or "").strip(),
                "bp":   (r.get("bioproject")      or "").strip(),
                "al":   (r.get("assembly_level")  or "").strip(),
                "sd":   (r.get("seq_rel_date")    or "").strip(),
                "su":   (r.get("submitter")       or "").strip(),
                "rc":   (r.get("refseq_category") or "").strip(),
                # ── v4: assembly-quality columns ──
                "gl":   q(r, "total_length"),
                "ct":   q(r, "contigs"),
                "n50":  q(r, "contig_n50"),
                "gc":   q(r, "gc"),
                "plat": norm_platform(plat_raw),
                "pr":   plat_raw,
                "cm":   q(r, "checkm_completeness"),
                "cc":   q(r, "checkm_contamination"),
            })
    return rows, qcols, missing


def clean_year(y, y_min=1900, y_max=None):
    if y_max is None:
        y_max = datetime.now().year
    if not y or not y.isdigit():
        return None
    yi = int(y)
    return yi if y_min <= yi <= y_max else None


# ═══════════════════════════════════════════════════════════════════════════
# AGGREGATE
# ═══════════════════════════════════════════════════════════════════════════
def _bin_hist(counter, max_bins, fmt):
    """Bin a Counter of floats into ≤ max_bins histogram buckets."""
    if not counter:
        return []
    vals = sorted(counter)
    lo, hi = vals[0], vals[-1]
    if hi == lo:
        return [[fmt(lo, hi), counter[lo]]]
    width = (hi - lo) / max_bins
    bins = defaultdict(int)
    for v, n in counter.items():
        idx = min(int((v - lo) / width), max_bins - 1)
        bins[idx] += n
    out = []
    for idx in sorted(bins):
        b_lo = lo + idx * width
        b_hi = lo + (idx + 1) * width
        out.append([fmt(b_lo, b_hi), bins[idx]])
    return out


def build_data(rows):
    total = len(rows)

    country_c   = Counter(r["c"] for r in rows if r["c"] and r["c"] != NA)
    source_c    = Counter(r["s"] for r in rows if r["s"] and r["s"] != NA)
    super_c     = Counter(r["g"] for r in rows if r["g"])
    host_c      = Counter(r["h"] for r in rows if r["h"] and r["h"] != NA)
    platform_c  = Counter(r["plat"] for r in rows if r["plat"] and r["plat"] != NA)

    year_c = Counter()
    decade_c = Counter()
    for r in rows:
        yi = clean_year(r["y"])
        if yi is not None:
            year_c[str(yi)] += 1
            decade_c[str((yi // 10) * 10) + "s"] += 1

    continent_c = Counter()
    for c, n in country_c.items():
        continent_c[CONTINENT.get(c, "Other")] += n

    icu_count = sum(n for s, n in source_c.items() if s in ICU_SOURCES)
    icu_pct   = round(icu_count / total * 100, 1) if total else 0.0

    n_country = sum(country_c.values())
    n_source  = sum(source_c.values())
    n_host    = sum(host_c.values())
    n_year    = sum(year_c.values())

    heat_cs = defaultdict(Counter)
    heat_cp = defaultdict(Counter)
    size_counter = Counter()
    gc_counter   = Counter()
    total_bases  = 0
    checkm_count = 0
    for r in rows:
        c, s = r["c"], r["s"]
        if c and s and c != NA and s != NA:
            heat_cs[c][s] += 1
        if c and c != NA and r["plat"] and r["plat"] != NA:
            heat_cp[c][r["plat"]] += 1
        gl = _int_or_none(r["gl"])
        if gl and gl > 0:
            total_bases += gl
            size_counter[gl / 1e6] += 1
        gc = _float_or_none(r["gc"])
        if gc is not None and gc > 0:
            gc_counter[gc] += 1
        cm = _float_or_none(r["cm"])
        if cm is not None and cm > 0:
            checkm_count += 1
    top_countries_heat = [k for k, _ in country_c.most_common(15)]
    top_sources_heat   = [k for k, _ in source_c.most_common(10)]
    top_countries_cp   = [k for k, _ in country_c.most_common(12)]
    top_platforms_cp   = [k for k, _ in platform_c.most_common(8)]
    heatmap = {
        "rows": top_countries_heat,
        "cols": top_sources_heat,
        "data": [[heat_cs.get(c, {}).get(s, 0) for s in top_sources_heat]
                 for c in top_countries_heat],
    }
    heatmap_cp = {
        "rows": top_countries_cp,
        "cols": top_platforms_cp,
        "data": [[heat_cp.get(c, {}).get(p, 0) for p in top_platforms_cp]
                 for c in top_countries_cp],
    }
    size_dist = _bin_hist(size_counter, 30, lambda lo, hi: f"{lo:.1f}–{hi:.1f} Mb")
    gc_dist   = _bin_hist(gc_counter,   24, lambda lo, hi: f"{lo:.1f}–{hi:.1f}%")

    country_table = []
    for c, n in country_c.most_common():
        country_table.append({
            "country":   c,
            "continent": CONTINENT.get(c, "Other"),
            "count":     n,
            "pct":       round(n / total * 100, 2) if total else 0,
        })

    # Country markers for world map
    markers, skipped = [], []
    for c, n in country_c.most_common():
        if c in COUNTRY_CENTROIDS:
            lat, lng = COUNTRY_CENTROIDS[c]
            markers.append({
                "country": c, "count": n, "lat": lat, "lng": lng,
                "continent": CONTINENT.get(c, "Other"),
            })
        else:
            skipped.append(c)

    years_sorted = sorted(int(y) for y in year_c)
    year_min = years_sorted[0]  if years_sorted else None
    year_max = years_sorted[-1] if years_sorted else None

    stats = {
        "total":       total,
        "countries":   len(country_c),
        "sources":     len(source_c),
        "hosts":       len(host_c),
        "year_min":    year_min,
        "year_max":    year_max,
        "icu_count":   icu_count,
        "icu_pct":     icu_pct,
        "platforms":           len(platform_c),
        "platform_pct":        round(sum(platform_c.values()) / total * 100, 1) if total else 0,
        "total_bases":         total_bases,
        "checkm_count":        checkm_count,
        "checkm_pct":          round(checkm_count / total * 100, 1) if total else 0,
        "country_pct": round(n_country / total * 100, 1) if total else 0,
        "source_pct":  round(n_source  / total * 100, 1) if total else 0,
        "host_pct":    round(n_host    / total * 100, 1) if total else 0,
        "year_pct":    round(n_year    / total * 100, 1) if total else 0,
        "map_skipped": len(skipped),
        "generated":   datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }

    data = {
        "country_top":    [{"label": k, "count": v} for k, v in country_c.most_common(30)],
        "source_top":     [{"label": k, "count": v} for k, v in source_c.most_common(15)],
        "super_dist":     [{"label": k, "count": v} for k, v in super_c.most_common()],
        "host_top":       [{"label": k, "count": v} for k, v in host_c.most_common(12)],
        "year_series":    sorted([{"label": y, "count": year_c[y]} for y in year_c],
                                 key=lambda x: int(x["label"])),
        "decade_series":  sorted([{"label": d, "count": decade_c[d]} for d in decade_c],
                                 key=lambda x: int(x["label"].rstrip("s"))),
        "continent_dist": [{"label": k, "count": v} for k, v in continent_c.most_common()],
        "platform_dist":  [{"label": k, "count": v} for k, v in platform_c.most_common()],
        "size_dist":      size_dist,
        "gc_dist":        gc_dist,
        "heatmap_cp":     heatmap_cp,
        "country_markers": markers,
        "heatmap":        heatmap,
        "country_table":  country_table,
        "genomes":        [{"a": r["a"], "c": r["c"] or NA,
                            "s": r["s"] or NA,
                            "sr": r["sr"] or NA,
                            "g": r["g"],
                            "h": r["h"] or NA,
                            "y": r["y"] or NA,
                            "t": r["t"] or NA,
                            "cr": r["cr"] or NA,
                            "rg": r["rg"] or NA,
                            "bs": r["bs"] or NA,
                            "bp": r["bp"] or NA,
                            "al": r["al"] or NA,
                            "sd": r["sd"] or NA,
                            "su": r["su"] or NA,
                            "rc": r["rc"] or NA,
                            "gl": r["gl"] or NA,
                            "ct": r["ct"] or NA,
                            "n50": r["n50"] or NA,
                            "gc": r["gc"] or NA,
                            "plat": r["plat"] or NA,
                            "cm": r["cm"] or NA,
                            "cc": r["cc"] or NA}
                           for r in rows],
    }
    return stats, data


# ═══════════════════════════════════════════════════════════════════════════
# NAV
# ═══════════════════════════════════════════════════════════════════════════
NAV = [
    ("index.html",         "Home",       False),
    ("pages/mlst.html",    "MLST",       False),
    ("pages/capsule.html", "Capsule",    False),
    ("master.html",        "Master",     False),
    ("pages/amr.html",     "AMR",        False),
    ("pages/vfdb.html",    "Virulence",  False),
    ("pages/plasmid.html", "Plasmid",    False),
    ("statistics.html",    "Statistics", False),
    ("geography.html",     "Geography",  True),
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

CSS = r"""
:root {
    --gold: #d4af37;
    --navy: #0a1628;
    --accent: #0d9488;
    --accent-dark: #115e59;
    --accent-light: #ccfbf1;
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
    background: var(--bg); color: var(--text); line-height: 1.55;
    -webkit-font-smoothing: antialiased;
}

.argus-nav {
    background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 1000;
    border-bottom: 2px solid #0d948844;
}
.argus-nav .brand { display: flex; align-items: center; gap: 20px;
    text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji {
    font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px #0d9488aa); flex-shrink: 0;
}
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name {
    font-weight: 900; font-size: 3.45em; letter-spacing: 2px;
    color: var(--gold); line-height: 1;
}
.argus-nav .brand-tagline {
    font-size: 1.0em; font-weight: 400;
    color: #94a3b8; line-height: 1.15; max-width: 520px;
}
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a {
    color: #cbd5e1; text-decoration: none;
    padding: 7px 12px; border-radius: 6px;
    font-size: 0.84em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap;
}
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active {
    background: #0d9488; color: white; font-weight: 700;
    box-shadow: 0 3px 10px #0d948866;
}

.page-header {
    background:
        radial-gradient(circle at 15% 30%, #0d948826 0%, transparent 55%),
        radial-gradient(circle at 85% 70%, #06b6d41a 0%, transparent 45%),
        linear-gradient(135deg, #0a1628 0%, #042f2e 55%, #134e4a 100%);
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
.page-header .inner { position: relative; z-index: 1; max-width: 1500px; }
.page-header .eyebrow {
    display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.78em; font-weight: 800; letter-spacing: 1.5px;
    text-transform: uppercase; color: #5eead4;
    padding: 5px 14px; border-radius: 20px;
    background: #0d948822; border: 1px solid #0d948844;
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
    gap: 12px; max-width: 1500px;
}
.stat-card {
    background: rgba(255,255,255,0.055);
    border: 1px solid rgba(255,255,255,0.1);
    border-radius: 10px; padding: 14px 16px;
    backdrop-filter: blur(8px);
    transition: all 0.2s;
}
.stat-card:hover {
    background: rgba(255,255,255,0.09);
    border-color: #0d948866; transform: translateY(-2px);
}
.stat-card.highlight {
    background: #0d948822; border-color: #0d948866;
}
.stat-card .value {
    font-size: 1.65em; font-weight: 900;
    color: #5eead4; line-height: 1.1; letter-spacing: -0.5px;
}
.stat-card.highlight .value { color: #f0fdfa; }
.stat-card .label {
    font-size: 0.74em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.6px;
    margin-top: 4px; font-weight: 600;
}

main { max-width: 1500px; margin: 0 auto; padding: 24px 32px 60px; }

/* ── Filter bar ── */
.filter-shell {
    background: var(--card); border-radius: 14px;
    border: 2px solid #0d948833;
    box-shadow: 0 4px 12px rgba(13,148,136,0.08);
    padding: 18px 20px;
    margin-bottom: 14px;
}
.filter-top {
    display: flex; gap: 12px; flex-wrap: wrap; align-items: flex-end;
}
.filter-top .title {
    font-size: 0.82em; font-weight: 800;
    color: var(--accent-dark); letter-spacing: 1px;
    text-transform: uppercase; margin-right: 8px;
    padding-bottom: 10px;
}
.filter-label {
    display: flex; flex-direction: column; gap: 4px;
    font-size: 0.72em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.4px;
}
.filter-label select, .filter-label input[type=number] {
    padding: 8px 12px; border: 2px solid var(--border);
    border-radius: 8px; background: white;
    font-size: 1.15em; font-family: inherit; color: var(--text);
    min-width: 150px; cursor: pointer; outline: none;
    text-transform: none; letter-spacing: 0; font-weight: 600;
}
.filter-label select:focus, .filter-label input:focus {
    border-color: var(--accent); box-shadow: 0 0 0 3px #0d948822;
}
.filter-label.year-range input { min-width: 90px; text-align: center; }
.filter-label.year-range .range-inputs {
    display: flex; align-items: center; gap: 6px;
}
.filter-label.year-range .range-dash {
    color: var(--muted); font-weight: 700;
}
.filter-clear {
    padding: 9px 16px; border: 2px solid var(--border);
    border-radius: 8px; background: white;
    font-family: inherit; font-size: 0.85em;
    font-weight: 700; color: var(--muted);
    cursor: pointer; transition: all 0.15s;
    text-transform: uppercase; letter-spacing: 0.4px;
}
.filter-clear:hover:not(:disabled) { border-color: #ef4444; color: #991b1b; }
.filter-clear:disabled { opacity: 0.4; cursor: not-allowed; }

/* ── Filter chips ── */
.filter-chips {
    display: flex; flex-wrap: wrap; gap: 8px;
    margin-bottom: 20px; min-height: 0;
}
.chip {
    display: inline-flex; align-items: center; gap: 8px;
    padding: 6px 12px; border-radius: 20px;
    background: #0d948822; color: var(--accent-dark);
    font-size: 0.82em; font-weight: 700;
    border: 1px solid #0d948844;
}
.chip button {
    background: none; border: none; cursor: pointer;
    color: var(--accent-dark); font-size: 1.15em;
    line-height: 1; padding: 0; font-weight: 900;
}
.chip button:hover { color: #991b1b; }

/* ── Snapshot card ── */
.snapshot {
    background: linear-gradient(135deg, #f0fdfa 0%, #ccfbf1 100%);
    border-left: 5px solid var(--accent);
    border-radius: 12px;
    padding: 16px 22px;
    margin-bottom: 24px;
    font-size: 0.94em; color: #134e4a;
}
.snapshot .snap-title {
    font-size: 0.78em; font-weight: 800;
    text-transform: uppercase; letter-spacing: 1px;
    color: var(--accent-dark); margin-bottom: 6px;
}
.snapshot .snap-body { line-height: 1.7; }
.snapshot .snap-body strong { color: #0f172a; }

/* ── Section headers ── */
.section-title {
    font-size: 1.25em; color: var(--navy); margin: 30px 0 8px;
    font-weight: 800; padding-bottom: 8px;
    border-bottom: 3px solid var(--accent);
    display: inline-block;
}
.section-desc {
    color: var(--muted); font-size: 0.92em;
    margin-bottom: 20px; max-width: 900px;
}
.section-desc code {
    background: #f1f5f9; padding: 1px 6px; border-radius: 4px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em;
}

/* ── Charts ── */
.chart-grid { display: grid; gap: 20px; margin-bottom: 24px; }
.chart-grid.two   { grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); }
.chart-grid.full  { grid-template-columns: 1fr; }

.chart-card {
    background: var(--card); border-radius: 14px;
    border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    padding: 18px 20px;
    transition: all 0.2s;
}
.chart-card:hover { box-shadow: 0 8px 24px rgba(0,0,0,0.08); }
.chart-card h3 {
    font-size: 1.0em; color: var(--navy);
    font-weight: 800; margin-bottom: 4px;
}
.chart-card .chart-sub {
    font-size: 0.78em; color: var(--muted); margin-bottom: 14px;
}
.chart-canvas-wrap { position: relative; height: 300px; }
.chart-canvas-wrap.tall { height: 420px; }
.chart-canvas-wrap.short { height: 240px; }

/* ── World map ── */
.map-card { padding: 12px; }
#worldmap { width: 100%; height: 560px; border-radius: 10px; z-index: 0; }
.map-legend { display: flex; gap: 16px; flex-wrap: wrap;
    padding: 12px 8px 4px; font-size: 0.82em;
    color: var(--muted); font-weight: 600; }
.map-legend .item { display: inline-flex; align-items: center; gap: 6px; }
.map-legend .dot { width: 12px; height: 12px; border-radius: 50%;
    border: 2px solid #fff; box-shadow: 0 1px 3px rgba(0,0,0,0.2); }
.map-legend .map-link { cursor: pointer; }
.map-legend .map-link:hover { color: var(--accent-dark); }
.map-popup-btn {
    margin-top: 6px; padding: 4px 10px; border: none; border-radius: 6px;
    background: #0d9488; color: #fff; font-family: inherit;
    font-size: 0.8em; font-weight: 700; cursor: pointer;
}
.map-popup-btn:hover { background: var(--accent-dark); }

/* ── Heatmap ── */
.heatmap-wrap { overflow-x: auto; margin-top: 10px; }
.heatmap-table {
    border-collapse: separate; border-spacing: 3px;
    font-size: 0.82em;
}
.heatmap-table th {
    font-weight: 700; color: #475569;
    padding: 6px 8px;
    font-family: 'SF Mono', Monaco, monospace;
    font-size: 0.78em;
    text-align: center; white-space: nowrap;
}
.heatmap-table th.row-header {
    text-align: right; padding-right: 10px;
    font-family: inherit; font-size: 0.9em;
    color: #1e293b;
}
.heatmap-table td {
    width: 52px; height: 34px;
    text-align: center; vertical-align: middle;
    font-weight: 700; border-radius: 5px;
    color: white; font-size: 0.78em;
    font-family: 'SF Mono', Monaco, monospace;
    transition: transform 0.12s;
    cursor: default;
}
.heatmap-table td:hover {
    transform: scale(1.12); z-index: 2;
    box-shadow: 0 2px 8px rgba(0,0,0,0.2);
}
.heatmap-legend {
    display: flex; align-items: center; gap: 8px;
    margin-top: 12px; font-size: 0.82em;
    color: var(--muted); font-weight: 600;
}
.heatmap-legend .scale {
    display: flex; height: 12px;
    border-radius: 6px; overflow: hidden; width: 180px;
}
.heatmap-legend .scale span { flex: 1; }

/* ── Country table ── */
.ct-controls {
    display: flex; gap: 12px; margin-bottom: 14px;
    flex-wrap: wrap; align-items: center;
    background: var(--card); padding: 14px 18px;
    border-radius: 12px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
}
.ct-controls input, .ct-controls select {
    padding: 9px 12px; border: 2px solid var(--border);
    border-radius: 8px; font-size: 0.9em; font-family: inherit;
    color: var(--text); outline: none;
}
.ct-controls input { flex: 1; min-width: 220px; }
.ct-controls input:focus, .ct-controls select:focus { border-color: var(--accent); }

.ct-table {
    width: 100%; border-collapse: collapse;
    background: var(--card); border-radius: 12px;
    overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border);
    font-size: 0.9em;
}
.ct-table thead th {
    background: #f1f5f9; padding: 11px 14px;
    text-align: left; font-weight: 800;
    color: #334155; font-size: 0.78em;
    text-transform: uppercase; letter-spacing: 0.5px;
    border-bottom: 2px solid var(--border);
    cursor: pointer; user-select: none;
    white-space: nowrap;
}
.ct-table thead th:hover { background: #e2e8f0; }
.ct-table thead th.sortable::after { content: ' \21C5'; opacity: 0.35; font-size: 0.85em; }
.ct-table thead th.sorted-asc::after { content: ' \25B2'; opacity: 1; color: var(--accent); }
.ct-table thead th.sorted-desc::after { content: ' \25BC'; opacity: 1; color: var(--accent); }
.ct-table tbody td {
    padding: 10px 14px; border-bottom: 1px solid #f1f5f9;
}
.ct-table tbody tr:hover td { background: #fafbfc; }
.ct-table tbody tr:last-child td { border-bottom: none; }
.ct-table .num {
    font-family: 'SF Mono', Monaco, monospace;
    text-align: right; font-weight: 700; color: #0f172a;
}
.ct-table .pct {
    font-family: 'SF Mono', Monaco, monospace;
    text-align: right; color: var(--muted);
}
.ct-pill {
    display: inline-block; padding: 2px 9px; border-radius: 10px;
    font-weight: 800; font-size: 0.78em;
    font-family: 'SF Mono', Monaco, monospace;
}
.ct-bar-wrap {
    display: flex; align-items: center; gap: 8px; justify-content: flex-end;
}
.ct-bar {
    flex: 1; max-width: 140px; height: 8px;
    background: #e2e8f0; border-radius: 4px; overflow: hidden;
}
.ct-bar > span {
    display: block; height: 100%;
    background: var(--accent); border-radius: 4px;
}

/* ── Retrieval filter shell ── */
.rt-filter-shell {
    background: linear-gradient(135deg, #f0fdfa 0%, #ffffff 60%, #ecfeff 100%);
    border-radius: 14px;
    border: 2px solid #0d948833;
    box-shadow: 0 6px 20px rgba(13,148,136,0.08);
    padding: 18px 22px 14px;
    margin-bottom: 16px;
    position: relative;
    overflow: hidden;
}
.rt-filter-shell::before {
    content: '';
    position: absolute; top: 0; left: 0; right: 0; height: 3px;
    background: linear-gradient(90deg, #0d9488 0%, #14b8a6 50%, #06b6d4 100%);
}
.rt-filter-shell .filter-top {
    display: flex; gap: 12px; flex-wrap: wrap;
    align-items: flex-end; position: relative; z-index: 1;
}
.rt-filter-shell .title {
    font-size: 0.82em; font-weight: 800;
    color: var(--accent-dark); letter-spacing: 1px;
    text-transform: uppercase; margin-right: 6px;
    padding-bottom: 10px;
}
.rt-filter-shell .filter-label { font-size: 0.72em; }
.rt-filter-shell .filter-label select,
.rt-filter-shell .filter-label input[type=number] {
    padding: 9px 12px; font-size: 0.98em; min-width: 155px;
    border: 2px solid var(--border); border-radius: 8px;
    background: white; font-family: inherit; color: var(--text);
    outline: none; font-weight: 600; cursor: pointer;
    transition: all 0.15s;
}
.rt-filter-shell .filter-label select:hover { border-color: #99f6e4; }
.rt-filter-shell .filter-label select:focus,
.rt-filter-shell .filter-label input:focus {
    border-color: var(--accent); box-shadow: 0 0 0 3px #0d948822;
}
.rt-filter-shell .filter-label.year-range input { min-width: 90px; text-align: center; }
.rt-filter-shell .filter-label.year-range .range-inputs {
    display: flex; align-items: center; gap: 6px;
}
.rt-filter-shell .filter-label.year-range .range-dash {
    color: var(--muted); font-weight: 700;
}
.rt-match-badge {
    margin-left: auto; padding: 9px 18px;
    border-radius: 22px;
    background: linear-gradient(135deg, #0d9488 0%, #14b8a6 100%);
    color: white; font-size: 0.88em; font-weight: 800;
    white-space: nowrap; letter-spacing: 0.3px;
    box-shadow: 0 4px 14px #0d948855;
    display: inline-flex; align-items: baseline; gap: 6px;
}
.rt-match-badge strong {
    color: #f0fdfa; font-size: 1.2em;
    font-family: 'SF Mono', Monaco, monospace;
    letter-spacing: -0.5px;
}
.rt-filter-chips {
    display: flex; flex-wrap: wrap; gap: 6px;
    margin-top: 14px; padding-top: 14px;
    border-top: 1px dashed #cbd5e1;
    min-height: 0; position: relative; z-index: 1;
}
.rt-filter-chips:empty { display: none; margin: 0; padding: 0; border: none; }

/* ── Retrieval controls ── */
.rt-controls {
    background: var(--card); border-radius: 12px;
    padding: 14px 18px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border);
    margin-bottom: 18px;
    display: flex; flex-wrap: wrap; gap: 10px; align-items: center;
}
.rt-search {
    flex: 1; min-width: 180px;
    padding: 10px 14px; border: 2px solid var(--border);
    border-radius: 8px; font-size: 0.95em; font-family: inherit;
    outline: none;
}
.rt-search:focus { border-color: var(--accent); box-shadow: 0 0 0 3px #0d948822; }
.rt-bar { display: flex; gap: 6px; align-items: center; margin-left: auto; flex-wrap: wrap; }
.rt-scope {
    padding: 8px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.85em; font-family: inherit;
    cursor: pointer; font-weight: 600; color: var(--muted);
}
.rt-scope:focus { border-color: var(--accent); outline: none; }
.rt-btn {
    padding: 9px 14px; border: none; border-radius: 8px;
    font-size: 0.85em; font-weight: 700; cursor: pointer;
    transition: all 0.15s; color: white; background: var(--accent);
    font-family: inherit;
}
.rt-btn:hover:not(:disabled) { transform: translateY(-1px); box-shadow: 0 4px 12px #0d948866; }
.rt-btn:disabled { opacity: 0.4; cursor: not-allowed; }
.rt-btn.secondary { background: #64748b; }
.rt-btn.ghost {
    background: white; color: var(--muted);
    border: 1px solid var(--border);
}
.rt-btn.ghost:hover:not(:disabled) { border-color: var(--accent); color: var(--accent); box-shadow: none; }
.rt-counter {
    padding: 6px 12px; background: var(--accent-light); color: var(--accent-dark);
    border-radius: 20px; font-size: 0.78em; font-weight: 800;
    white-space: nowrap;
}
.rt-counter.has-selection { background: #0d9488; color: white; }

/* ── Columns toggle ── */
.rt-cols-wrap { position: relative; display: inline-block; }
.rt-cols-menu {
    display: none; position: absolute; right: 0; top: calc(100% + 6px);
    background: var(--card); border: 1px solid var(--border);
    border-radius: 10px; box-shadow: 0 8px 24px rgba(0,0,0,0.12);
    padding: 10px 14px; z-index: 3000; min-width: 200px;
}
.rt-cols-menu.open { display: block; }
.rt-cols-menu label {
    display: flex; align-items: center; gap: 8px;
    padding: 5px 2px; font-size: 0.85em; font-weight: 600;
    color: var(--text); cursor: pointer; user-select: none;
    white-space: nowrap;
}
.rt-cols-menu label:hover { color: var(--accent-dark); }
.rt-cols-menu input[type=checkbox] { accent-color: var(--accent); width: 15px; height: 15px; cursor: pointer; }
.rt-cols-menu .rt-cols-note {
    border-top: 1px dashed var(--border); margin-top: 8px; padding-top: 8px;
    font-size: 0.74em; color: var(--muted); font-weight: 500;
    white-space: normal; line-height: 1.4;
}
.rt-table-wrap { overflow-x: auto; border-radius: 12px; box-shadow: 0 2px 8px rgba(0,0,0,0.04); }

.rt-table {
    width: 100%; border-collapse: collapse;
    background: var(--card);
    border: 1px solid var(--border);
    font-size: 0.88em;
}
.rt-table thead th {
    background: #0f172a; color: #cbd5e1;
    padding: 11px 14px; text-align: left;
    font-size: 0.76em; font-weight: 800;
    text-transform: uppercase; letter-spacing: 0.5px;
    white-space: nowrap;
}
.rt-table thead th.rt-sort { cursor: pointer; user-select: none; }
.rt-table thead th.rt-sort:hover { color: #5eead4; }
.rt-table thead th.rt-sort .sorted { color: #5eead4; }
.rt-table tbody td {
    padding: 8px 14px; border-bottom: 1px solid #f1f5f9;
    white-space: nowrap; max-width: 300px;
    overflow: hidden; text-overflow: ellipsis;
}
.rt-table tbody tr:hover td { background: #f0fdfa; }
.rt-table tbody tr.row-selected td { background: #0d948814; }
.rt-table .rt-col-check { width: 34px; text-align: center; }
.rt-table .rt-row-check { accent-color: var(--accent); width: 15px; height: 15px; cursor: pointer; }
.rt-table .acc {
    font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; color: var(--accent-dark); white-space: nowrap;
}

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
.rt-table .meta { color: #475569; }
.rt-table .raw-source { font-style: italic; }
.rt-table .mono { font-family: 'SF Mono', Monaco, monospace; text-align: right;
    font-variant-numeric: tabular-nums; }
.rt-table .dim { color: #cbd5e1; }
.rt-table .strain { font-weight: 600; }
.rt-super {
    display: inline-block; padding: 2px 9px;
    border-radius: 10px; font-weight: 700; font-size: 0.85em;
    white-space: nowrap;
}
.rt-copy {
    background: none; border: 1px solid var(--border);
    border-radius: 6px; padding: 3px 7px; cursor: pointer;
    font-size: 0.85em; transition: all 0.15s;
}
.rt-copy:hover { border-color: var(--accent); background: var(--accent-light); }

.rt-pagination {
    display: flex; align-items: center; gap: 12px;
    padding: 14px 4px; font-size: 0.88em; color: var(--muted);
    flex-wrap: wrap;
}
.rt-pagination button {
    padding: 8px 14px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-family: inherit;
    font-weight: 700; color: var(--muted); cursor: pointer;
    transition: all 0.15s;
}
.rt-pagination button:hover:not(:disabled) { border-color: var(--accent); color: var(--accent); }
.rt-pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.rt-pagination .info { font-weight: 700; }
.rt-pagination .psize { margin-left: auto; display: inline-flex; align-items: center; gap: 6px; }
.rt-pagination .psize select {
    padding: 6px 10px; border: 2px solid var(--border);
    border-radius: 8px; font-family: inherit; font-weight: 600;
}

/* ── Note block ── */
.note-block {
    margin-top: 36px; background: #f8fafc;
    border: 1px solid var(--border); border-left: 5px solid var(--accent);
    border-radius: 12px; padding: 20px 24px; font-size: 0.93em;
    color: var(--muted);
}
.note-block h3 { color: var(--navy); margin-bottom: 8px; font-size: 1.0em; }
.note-block p { margin-bottom: 8px; }
.note-block code {
    background: #f1f5f9; padding: 1px 6px; border-radius: 4px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em;
}

/* ── Footer ── */
.argus-footer {
    background: var(--navy); color: #94a3b8;
    padding: 28px 32px; text-align: center;
    font-size: 0.85em; border-top: 3px solid var(--accent);
}
.argus-footer .footer-line { margin-bottom: 6px; }
.argus-footer a { color: #5eead4; text-decoration: none; }
.argus-footer a:hover { text-decoration: underline; }
.argus-footer .full-name strong { color: #d4af37; }

@media (max-width: 768px) {
    .argus-nav { padding: 14px 16px; flex-direction: column; gap: 10px; }
    .argus-nav .brand-emoji { font-size: 3.2em; }
    .argus-nav .brand-name { font-size: 2.2em; }
    .argus-nav .brand-tagline { font-size: 0.85em; }
    main { padding: 18px 16px 40px; }
    .rt-filter-shell .filter-top { flex-direction: column; align-items: stretch; }
    .rt-match-badge { margin-left: 0; }
    #worldmap { height: 380px; }
}
"""
JS = r"""
// ═══════════════════════════════════════════════════════════════════════
// DATA
// ═══════════════════════════════════════════════════════════════════════
const STATS = __STATS__;
const DATA = __DATA__;
const CONTINENT_COLORS = __CONTINENT_COLORS__;
const SUPER_COLORS = __SUPER_COLORS__;

const ACCENT  = '#0d9488';
const PALETTE = ['#0d9488','#14b8a6','#06b6d4','#0284c7','#3b82f6','#6366f1',
                 '#8b5cf6','#a855f7','#d946ef','#ec4899','#f43f5e','#ef4444',
                 '#f97316','#f59e0b','#eab308','#84cc16'];
const charts = {};

// ═══════════════════════════════════════════════════════════════════════
// HELPERS
// ═══════════════════════════════════════════════════════════════════════
function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;')
        .replace(/"/g, '&quot;').replace(/'/g, '&#39;');
}

function destroy(id) {
    if (charts[id]) { charts[id].destroy(); delete charts[id]; }
}

function counter(rows, key) {
    const m = new Map();
    for (const r of rows) {
        const v = r[key];
        if (!v || v === '—') continue;
        m.set(v, (m.get(v) || 0) + 1);
    }
    return [...m.entries()].sort((a,b) => b[1] - a[1]);
}

const NCBI_URLS = {
    accession:  'https://www.ncbi.nlm.nih.gov/datasets/genome/',
    biosample:  'https://www.ncbi.nlm.nih.gov/biosample/',
    bioproject: 'https://www.ncbi.nlm.nih.gov/bioproject/',
    sra:        'https://www.ncbi.nlm.nih.gov/sra/',
    wgs:        'https://www.ncbi.nlm.nih.gov/nuccore/'
};
function ncbiLink(v, base, cls) {
    if (!v || v === '—' || v === 'NA') return '<span class="dim">—</span>';
    return '<a class="' + (cls || 'ext-link') + '" target="_blank" rel="noopener" href="'
        + base + encodeURIComponent(v) + '">' + esc(v) + '</a>';
}

function download(name, content, mime) {
    const blob = new Blob([content], { type: mime + ';charset=utf-8' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = name;
    document.body.appendChild(a);
    a.click();
    setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 800);
}

// ═══════════════════════════════════════════════════════════════════════
// STATE + FILTERS
// ═══════════════════════════════════════════════════════════════════════
const state = {
    country: '', continent: '', source: '', category: '', host: '', platform: '',
    yearMin: null, yearMax: null,
};

function getFiltered() {
    return DATA.genomes.filter(r => {
        if (state.country  && r.c !== state.country)  return false;
        if (state.source   && r.s !== state.source)   return false;
        if (state.category && r.g !== state.category) return false;
        if (state.host     && r.h !== state.host)     return false;
        if (state.continent && (CONTINENT_MAP[r.c] || 'Other') !== state.continent) return false;
        if (state.platform && (r.plat || '—') !== state.platform) return false;
        if (state.yearMin != null || state.yearMax != null) {
            const y = parseInt(r.y);
            if (isNaN(y)) return false;
            if (state.yearMin != null && y < state.yearMin) return false;
            if (state.yearMax != null && y > state.yearMax) return false;
        }
        return true;
    });
}

function buildFilters() {
    const countries = [...new Set(DATA.genomes.map(r => r.c).filter(v => v && v !== '—'))].sort();
    const sources   = [...new Set(DATA.genomes.map(r => r.s).filter(v => v && v !== '—'))].sort();
    const cats      = [...new Set(DATA.genomes.map(r => r.g).filter(v => v && v !== '—'))].sort();
    const hosts     = [...new Set(DATA.genomes.map(r => r.h).filter(v => v && v !== '—'))].sort();
    const continents = [...new Set(DATA.genomes.map(r => CONTINENT_MAP[r.c] || 'Other'))].sort();
    const platforms = [...new Set(DATA.genomes.map(r => (r.plat || '—')).filter(v => v && v !== '—'))]
        .sort((a, b) => {
            const ca = DATA.genomes.filter(r => (r.plat || '—') === a).length;
            const cb = DATA.genomes.filter(r => (r.plat || '—') === b).length;
            return cb - ca || a.localeCompare(b);
        });

    for (const p of ['flt', 'rt']) {
        for (const [k, vals] of Object.entries(
                { country: countries, continent: continents, source: sources, category: cats, host: hosts, platform: platforms })) {
            const sel = document.getElementById(p + '-' + k);
            if (!sel) continue;
            const allLabel = sel.options[0] ? sel.options[0].textContent : 'All';
            sel.innerHTML = '<option value="">' + esc(allLabel) + '</option>' +
                vals.map(v => '<option value="' + esc(v) + '">' + esc(v) + '</option>').join('');
            sel.addEventListener('change', () => {
                state[k] = sel.value;
                syncFilterUI();
                render();
            });
        }
        const y1 = document.getElementById(p + '-y1');
        const y2 = document.getElementById(p + '-y2');
        if (y1) y1.addEventListener('change', () => {
            state.yearMin = y1.value ? parseInt(y1.value) : null;
            syncFilterUI();
            render();
        });
        if (y2) y2.addEventListener('change', () => {
            state.yearMax = y2.value ? parseInt(y2.value) : null;
            syncFilterUI();
            render();
        });
    }
}

function syncFilterUI() {
    const pair = { country: state.country, continent: state.continent,
                   source: state.source, category: state.category,
                   host: state.host, platform: state.platform };
    for (const p of ['flt', 'rt']) {
        for (const [k, v] of Object.entries(pair)) {
            const sel = document.getElementById(p + '-' + k);
            if (sel) sel.value = v;
        }
        const y1 = document.getElementById(p + '-y1');
        const y2 = document.getElementById(p + '-y2');
        if (y1) y1.value = state.yearMin != null ? state.yearMin : '';
        if (y2) y2.value = state.yearMax != null ? state.yearMax : '';
    }
}

function renderChips() {
    const chips = [];
    if (state.country)         chips.push({ label: state.country,           key: 'country' });
    if (state.source)          chips.push({ label: state.source,            key: 'source' });
    if (state.category)        chips.push({ label: state.category,          key: 'category' });
    if (state.host)            chips.push({ label: state.host,              key: 'host' });
    if (state.continent)       chips.push({ label: state.continent,         key: 'continent' });
    if (state.platform)        chips.push({ label: state.platform,          key: 'platform' });
    if (state.yearMin != null) chips.push({ label: 'from ' + state.yearMin, key: 'yearMin' });
    if (state.yearMax != null) chips.push({ label: 'to ' + state.yearMax,    key: 'yearMax' });
    const html = chips.map(c =>
        '<span class="chip">' + esc(c.label) +
        '<button data-k="' + c.key + '" title="Remove filter">✕</button></span>').join('');
    for (const id of ['filter-chips', 'rt-chips']) {
        const el = document.getElementById(id);
        if (el) el.innerHTML = html;
    }
    document.querySelectorAll('.chip button[data-k]').forEach(b => {
        b.addEventListener('click', () => {
            const k = b.dataset.k;
            if (k === 'yearMin')      state.yearMin = null;
            else if (k === 'yearMax') state.yearMax = null;
            else state[k] = '';
            syncFilterUI();
            render();
        });
    });
    const anyFilter = chips.length > 0;
    const clrF = document.getElementById('flt-clear');
    const clrR = document.getElementById('rt-clear');
    if (clrF) clrF.disabled = !anyFilter;
    if (clrR) clrR.disabled = !anyFilter;
}

function clearAllFilters() {
    state.country = ''; state.continent = ''; state.source = '';
    state.category = ''; state.host = ''; state.platform = '';
    state.yearMin = null; state.yearMax = null;
    RT.search = '';
    const rtSearchEl = document.getElementById('rt-search');
    if (rtSearchEl) rtSearchEl.value = '';
    syncFilterUI();
    render();
}

// ═══════════════════════════════════════════════════════════════════════
// STATS + SNAPSHOT
// ═══════════════════════════════════════════════════════════════════════
function renderStats() {
    const s = STATS;
    const cards = [
        { v: s.total.toLocaleString(), l: 'Genomes', hl: true },
        { v: String(s.countries),      l: 'Countries' },
        { v: String(s.sources),        l: 'Source categories' },
        { v: String(s.hosts),          l: 'Hosts' },
        { v: s.year_min ? (s.year_min + '–' + s.year_max) : '—', l: 'Year range' },
        { v: s.icu_count.toLocaleString(), l: 'ICU-associated · ' + s.icu_pct + '%', hl: true },
        { v: String(s.platforms),      l: 'Sequencing platforms · ' + s.platform_pct + '%' },
        { v: s.total_bases >= 1e9 ? (s.total_bases / 1e9).toFixed(1).replace(/\.0$/, '') + ' Gbp'
                                  : (s.total_bases / 1e6).toLocaleString() + ' Mbp', l: 'Total sequenced' },
        { v: s.checkm_count.toLocaleString(), l: 'CheckM QC genomes · ' + s.checkm_pct + '%' },
    ];
    document.getElementById('stat-row').innerHTML = cards.map(c =>
        '<div class="stat-card' + (c.hl ? ' highlight' : '') + '">' +
        '<div class="value">' + esc(c.v) + '</div>' +
        '<div class="label">' + esc(c.l) + '</div></div>').join('');
}

function renderSnapshot(filtered) {
    const el = document.getElementById('snapshot');
    if (!filtered.length) {
        el.innerHTML = '<div class="snap-title">🔎 Current view</div>' +
            '<div class="snap-body">No genomes match the current filters — ' +
            'remove a chip above to widen the view.</div>';
        return;
    }
    const topC = counter(filtered, 'c')[0];
    const topS = counter(filtered, 's')[0];
    const topP = counter(filtered, 'plat')[0];
    const parts = ['Showing <strong>' + filtered.length.toLocaleString() + '</strong> of ' +
                   DATA.genomes.length.toLocaleString() + ' genomes'];
    if (topC) parts.push('top country <strong>' + esc(topC[0]) + '</strong> (' +
                         topC[1].toLocaleString() + ')');
    if (topS) parts.push('top source <strong>' + esc(topS[0]) + '</strong> (' +
                         topS[1].toLocaleString() + ')');
    if (topP && topP[0] !== '—') parts.push('top platform <strong>' + esc(topP[0]) + '</strong> (' +
                         topP[1].toLocaleString() + ')');
    el.innerHTML = '<div class="snap-title">🔎 Current view</div>' +
                   '<div class="snap-body">' + parts.join(' · ') + '</div>';
}

// ═══════════════════════════════════════════════════════════════════════
// WORLD MAP
// ═══════════════════════════════════════════════════════════════════════
function renderWorldMap(markers) {
    // v4: rebuilt — container-size fix, counts-on-legend, working filter clicks.
    const el = document.getElementById('worldmap');
    if (!el) return;
    if (typeof L === 'undefined') {
        el.innerHTML = '<div style="padding:40px;text-align:center;color:#64748b;">'
            + '⚠️ Map requires Leaflet (CDN). Reload with an internet connection.</div>';
        return;
    }

    const map = L.map(el, {
        scrollWheelZoom: false, worldCopyJump: true,
        minZoom: 2, maxZoom: 8,
    }).setView([20, 0], 2);
    L.tileLayer('https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png', {
        attribution: '&copy; OpenStreetMap contributors', maxZoom: 12,
    }).addTo(map);
    // Leaflet measured the container before layout settled — force a re-measure
    // once ready so tiles and bubbles are drawn at the right size.
    setTimeout(() => map.invalidateSize(), 250);

    const maxN = Math.max(1, ...markers.map(m => m.count));
    const radius = n => Math.max(4, Math.sqrt(n / maxN) * 34);

    const applyCountryFilter = (country) => {
        state.country = (state.country === country) ? '' : country;
        syncFilterUI();
        render();
        document.querySelector('.filter-shell').scrollIntoView({ behavior: 'smooth', block: 'center' });
    };

    for (const m of markers) {
        const col = CONTINENT_COLORS[m.continent] || '#94a3b8';
        const marker = L.circleMarker([m.lat, m.lng], {
            radius: radius(m.count),
            color: '#ffffff', weight: 1.5,
            fillColor: col, fillOpacity: 0.72,
        }).addTo(map);
        const popupEl = document.createElement('div');
        popupEl.innerHTML =
            '<strong>' + esc(m.country) + '</strong><br>' +
            '<span style="color:#64748b;font-size:0.9em;">' + esc(m.continent) + '</span><br>' +
            '<strong style="color:#0d9488;font-size:1.1em;">' + m.count.toLocaleString() + '</strong> genomes<br>';
        const b = document.createElement('button');
        b.className = 'map-popup-btn';
        b.textContent = state.country === m.country ? '✕ Clear country filter' : 'Filter page by ' + m.country;
        b.addEventListener('click', () => {
            map.closePopup();
            applyCountryFilter(m.country);
        });
        popupEl.appendChild(b);
        marker.bindPopup(popupEl);
        marker.on('click', () => applyCountryFilter(m.country));
        marker.on('mouseover', () => marker.setStyle({ fillOpacity: 0.95 }));
        marker.on('mouseout',  () => marker.setStyle({ fillOpacity: 0.72 }));
    }

    // Legend: continent totals with counts, clickable to filter.
    const legendEl = document.getElementById('map-legend');
    if (legendEl) {
        const seen = new Map();
        for (const m of markers) {
            if (!CONTINENT_COLORS[m.continent]) continue;
            seen.set(m.continent, (seen.get(m.continent) || 0) + m.count);
        }
        legendEl.innerHTML = [...seen.entries()].sort((a, b) => b[1] - a[1]).map(([cont, cnt]) =>
            '<span class="item map-link" data-cont="' + esc(cont) + '">' +
            '<span class="dot" style="background:' + (CONTINENT_COLORS[cont] || '#94a3b8') + ';"></span>' +
            esc(cont) + ' (' + cnt.toLocaleString() + ')</span>').join('');
        legendEl.querySelectorAll('.map-link').forEach(item => {
            item.addEventListener('click', () => {
                const pts = markers.filter(m => m.continent === item.dataset.cont)
                                   .map(m => [m.lat, m.lng]);
                if (pts.length) {
                    map.fitBounds(L.latLngBounds(pts).pad(0.25), { maxZoom: 4 });
                }
            });
        });
    }

    if (markers.length) {
        map.fitBounds(L.latLngBounds(markers.map(m => [m.lat, m.lng])).pad(0.2),
                      { maxZoom: 5 });
    } else {
        map.setView([20, 0], 2);
    }
}

// ═══════════════════════════════════════════════════════════════════════
// CHARTS
// ═══════════════════════════════════════════════════════════════════════
function chartCountry(filtered) {
    const top = counter(filtered, 'c').slice(0, 30);
    destroy('countryChart');
    charts['countryChart'] = new Chart(document.getElementById('countryChart'), {
        type: 'bar',
        data: {
            labels: top.map(x => x[0]),
            datasets: [{
                data: top.map(x => x[1]),
                backgroundColor: top.map((_, i) => PALETTE[i % PALETTE.length]),
                borderRadius: 5,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: { legend: { display: false } },
            onClick: (e, items) => {
                if (!items.length) return;
                state.country = (state.country === top[items[0].index][0]) ? '' : top[items[0].index][0];
                syncFilterUI();
                render();
            },
            onHover: (e, items) => { e.native.target.style.cursor = items.length ? 'pointer' : 'default'; },
            scales: {
                x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                y: { grid: { display: false }, ticks: { font: { size: 11 } } },
            },
        },
    });
}

function chartContinent(filtered) {
    const cont = new Map();
    for (const r of filtered) {
        if (!r.c || r.c === '—') continue;
        const k = CONTINENT_MAP[r.c] || 'Other';
        cont.set(k, (cont.get(k) || 0) + 1);
    }
    const entries = [...cont.entries()].sort((a,b) => b[1] - a[1]);
    destroy('continentChart');
    charts['continentChart'] = new Chart(document.getElementById('continentChart'), {
        type: 'doughnut',
        data: {
            labels: entries.map(x => x[0]),
            datasets: [{
                data: entries.map(x => x[1]),
                backgroundColor: entries.map(x => CONTINENT_COLORS[x[0]] || '#cbd5e1'),
                borderColor: '#fff', borderWidth: 3,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '58%',
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, padding: 10, font: { size: 11 } } },
                tooltip: { callbacks: {
                    label: c => {
                        const total = c.dataset.data.reduce((a,b) => a+b, 0);
                        return c.label + ': ' + c.parsed.toLocaleString() + ' (' + ((c.parsed/total)*100).toFixed(1) + '%)';
                    },
                }},
            },
        },
    });
}

function chartSuperGroup(filtered) {
    const sup = new Map();
    for (const r of filtered) {
        const k = r.g || 'Other';
        sup.set(k, (sup.get(k) || 0) + 1);
    }
    const entries = [...sup.entries()].sort((a,b) => b[1] - a[1]);
    destroy('superChart');
    charts['superChart'] = new Chart(document.getElementById('superChart'), {
        type: 'doughnut',
        data: {
            labels: entries.map(x => x[0]),
            datasets: [{
                data: entries.map(x => x[1]),
                backgroundColor: entries.map(x => SUPER_COLORS[x[0]] || '#cbd5e1'),
                borderColor: '#fff', borderWidth: 3,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '58%',
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, padding: 10, font: { size: 11 } } },
                tooltip: { callbacks: {
                    label: c => {
                        const total = c.dataset.data.reduce((a,b) => a+b, 0);
                        return c.label + ': ' + c.parsed.toLocaleString() + ' (' + ((c.parsed/total)*100).toFixed(1) + '%)';
                    },
                }},
                onClick: (e, items) => {
                    if (!items.length) return;
                    const lbl = charts['superChart'].data.labels[items[0].index];
                    state.category = (state.category === lbl) ? '' : lbl;
                    syncFilterUI();
                    render();
                },
                onHover: (e, items) => { e.native.target.style.cursor = items.length ? 'pointer' : 'default'; },
            },
        },
    });
}

function chartSource(filtered) {
    const top = counter(filtered, 's').slice(0, 15);
    destroy('sourceChart');
    charts['sourceChart'] = new Chart(document.getElementById('sourceChart'), {
        type: 'bar',
        data: {
            labels: top.map(x => x[0]),
            datasets: [{
                data: top.map(x => x[1]),
                backgroundColor: top.map((_, i) => PALETTE[(i+2) % PALETTE.length]),
                borderRadius: 5,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: { legend: { display: false } },
            onClick: (e, items) => {
                if (!items.length) return;
                state.source = top[items[0].index][0];
                syncFilterUI();
                render();
            },
            onHover: (e, items) => { e.native.target.style.cursor = items.length ? 'pointer' : 'default'; },
            scales: {
                x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                y: { grid: { display: false }, ticks: { font: { size: 11 } } },
            },
        },
    });
}

function chartHost(filtered) {
    const top = counter(filtered, 'h').slice(0, 12);
    destroy('hostChart');
    charts['hostChart'] = new Chart(document.getElementById('hostChart'), {
        type: 'bar',
        data: {
            labels: top.map(x => x[0]),
            datasets: [{
                data: top.map(x => x[1]),
                backgroundColor: top.map((_, i) => PALETTE[(i+5) % PALETTE.length]),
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

function chartTimeline(filtered) {
    const yrs = new Map();
    for (const r of filtered) {
        const y = parseInt(r.y);
        if (!isNaN(y) && y >= 1900 && y <= 2030) yrs.set(y, (yrs.get(y) || 0) + 1);
    }
    const sorted = [...yrs.entries()].sort((a,b) => a[0] - b[0]);

    destroy('yearChart');
    charts['yearChart'] = new Chart(document.getElementById('yearChart'), {
        type: 'line',
        data: {
            labels: sorted.map(x => String(x[0])),
            datasets: [{
                data: sorted.map(x => x[1]),
                borderColor: ACCENT,
                backgroundColor: ACCENT + '22',
                borderWidth: 2.5, pointRadius: 2.5,
                pointHoverRadius: 5, tension: 0.25, fill: true,
            }],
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

function chartHeatmap(filtered) {
    const countryC = new Map();
    const sourceC  = new Map();
    const grid     = new Map();
    for (const r of filtered) {
        if (!r.c || r.c === '—' || !r.s || r.s === '—') continue;
        countryC.set(r.c, (countryC.get(r.c) || 0) + 1);
        sourceC.set(r.s,  (sourceC.get(r.s)  || 0) + 1);
        const key = r.c + '||' + r.s;
        grid.set(key, (grid.get(key) || 0) + 1);
    }
    const rows = [...countryC.entries()].sort((a,b) => b[1] - a[1]).slice(0, 15).map(x => x[0]);
    const cols = [...sourceC.entries()].sort((a,b) => b[1] - a[1]).slice(0, 10).map(x => x[0]);

    let max = 1;
    for (const r of rows) for (const c of cols) {
        const v = grid.get(r + '||' + c) || 0;
        if (v > max) max = v;
    }
    const stops = [[240,253,250],[153,246,228],[94,234,212],[45,212,191],[13,148,136],[19,78,74]];
    const colorFor = v => {
        if (!v) return '#f8fafc';
        const t = Math.pow(v / max, 0.55);
        const [r, g, b] = stops[Math.min(stops.length - 1, Math.floor(t * stops.length))];
        return 'rgb(' + r + ',' + g + ',' + b + ')';
    };
    const textFor = v => Math.pow(v / max, 0.55) > 0.4 ? '#fff' : '#134e4a';

    let html = '<thead><tr><th></th>';
    for (const c of cols) html += '<th>' + esc(c) + '</th>';
    html += '</tr></thead><tbody>';
    for (const r of rows) {
        html += '<tr><th class="row-header">' + esc(r) + '</th>';
        for (const c of cols) {
            const v = grid.get(r + '||' + c) || 0;
            html += '<td style="background:' + colorFor(v) + ';color:' + textFor(v) +
                    ';" title="' + esc(r) + ' × ' + esc(c) + ': ' + v + '">' +
                    (v > 0 ? v : '') + '</td>';
        }
        html += '</tr>';
    }
    html += '</tbody>';
    document.getElementById('heatmap').innerHTML = html;
}

function chartPlatform(filtered) {
    const plat = new Map();
    for (const r of filtered) {
        const p = r.plat || '—';
        if (!p || p === '—') continue;
        plat.set(p, (plat.get(p) || 0) + 1);
    }
    const all = [...plat.entries()].sort((a,b) => b[1] - a[1]).map(([label, count]) => ({ label, count }));
    const top = all.slice(0, 11);
    const rest = all.slice(11).reduce((s, x) => s + x.count, 0);
    if (rest > 0) top.push({ label: 'Other', count: rest });
    destroy('platformChart');
    charts['platformChart'] = new Chart(document.getElementById('platformChart'), {
        type: 'doughnut',
        data: {
            labels: top.map(x => x.label),
            datasets: [{
                data: top.map(x => x.count),
                backgroundColor: top.map((x, i) => x.label === 'Other' ? '#cbd5e1' : PALETTE[i % PALETTE.length]),
                borderColor: '#fff', borderWidth: 3,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '58%',
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, padding: 10, font: { size: 11 } } },
                tooltip: { callbacks: {
                    label: c => {
                        const total = c.dataset.data.reduce((a,b) => a+b, 0);
                        return c.label + ': ' + c.parsed.toLocaleString() + ' (' + ((c.parsed/total)*100).toFixed(1) + '%)';
                    },
                }},
            },
            onClick: (e, items) => {
                if (!items.length) return;
                const lbl = charts['platformChart'].data.labels[items[0].index];
                state.platform = (state.platform === lbl) ? '' : lbl;
                syncFilterUI();
                render();
            },
            onHover: (e, items) => { e.native.target.style.cursor = items.length ? 'pointer' : 'default'; },
        },
    });
}

function chartSize(filtered) {
    const sizeC = new Map();
    for (const r of filtered) {
        const gl = parseFloat(r.gl);
        if (!isNaN(gl) && gl > 0) {
            const k = (gl / 1e6).toFixed(1);
            sizeC.set(k, (sizeC.get(k) || 0) + 1);
        }
    }
    const sorted = [...sizeC.entries()].sort((a,b) => parseFloat(a[0]) - parseFloat(b[0]));
    destroy('sizeChart');
    charts['sizeChart'] = new Chart(document.getElementById('sizeChart'), {
        type: 'bar',
        data: {
            labels: sorted.map(x => x[0] + ' Mb'),
            datasets: [{
                data: sorted.map(x => x[1]),
                backgroundColor: ACCENT, borderRadius: 3,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { display: false },
                       tooltip: { callbacks: { label: c => c.parsed.y.toLocaleString() + ' genomes' } } },
            scales: {
                y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                x: { grid: { display: false }, ticks: { maxRotation: 60, autoSkip: true, maxTicksLimit: 20, font: { size: 10 } } },
            },
        },
    });
}

function chartGC(filtered) {
    const gcC = new Map();
    for (const r of filtered) {
        const g = parseFloat(r.gc);
        if (!isNaN(g) && g > 0) {
            const k = g.toFixed(0);
            gcC.set(k, (gcC.get(k) || 0) + 1);
        }
    }
    const sorted = [...gcC.entries()].sort((a,b) => parseFloat(a[0]) - parseFloat(b[0]));
    destroy('gcChart');
    charts['gcChart'] = new Chart(document.getElementById('gcChart'), {
        type: 'bar',
        data: {
            labels: sorted.map(x => x[0] + '%'),
            datasets: [{
                data: sorted.map(x => x[1]),
                backgroundColor: '#14b8a6', borderRadius: 3,
            }],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { display: false },
                       tooltip: { callbacks: { label: c => c.parsed.y.toLocaleString() + ' genomes' } } },
            scales: {
                y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                x: { grid: { display: false }, ticks: { maxRotation: 60, autoSkip: true, font: { size: 10 } } },
            },
        },
    });
}

function chartHeatCP(filtered) {
    const countryC = new Map();
    const platC  = new Map();
    const grid     = new Map();
    for (const r of filtered) {
        if (!r.c || r.c === '—' || !r.plat || r.plat === '—') continue;
        countryC.set(r.c, (countryC.get(r.c) || 0) + 1);
        platC.set(r.plat,  (platC.get(r.plat)  || 0) + 1);
        const key = r.c + '||' + r.plat;
        grid.set(key, (grid.get(key) || 0) + 1);
    }
    const rows = [...countryC.entries()].sort((a,b) => b[1] - a[1]).slice(0, 12).map(x => x[0]);
    const cols = [...platC.entries()].sort((a,b) => b[1] - a[1]).slice(0, 8).map(x => x[0]);
    if (!rows.length || !cols.length) {
        document.getElementById('heatmap-cp').innerHTML =
            '<div style="color:#94a3b8;padding:16px;text-align:center;">No platform data in the current view</div>';
        return;
    }

    let max = 1;
    for (const r of rows) for (const c of cols) {
        const v = grid.get(r + '||' + c) || 0;
        if (v > max) max = v;
    }
    const stops = [[240,253,250],[153,246,228],[94,234,212],[45,212,191],[13,148,136],[19,78,74]];
    const colorFor = v => {
        if (!v) return '#f8fafc';
        const t = Math.pow(v / max, 0.55);
        const [r, g, b] = stops[Math.min(stops.length - 1, Math.floor(t * stops.length))];
        return 'rgb(' + r + ',' + g + ',' + b + ')';
    };
    const textFor = v => Math.pow(v / max, 0.55) > 0.4 ? '#fff' : '#134e4a';

    let html = '<thead><tr><th></th>';
    for (const c of cols) html += '<th>' + esc(c) + '</th>';
    html += '</tr></thead><tbody>';
    for (const r of rows) {
        html += '<tr><th class="row-header">' + esc(r) + '</th>';
        for (const c of cols) {
            const v = grid.get(r + '||' + c) || 0;
            html += '<td style="background:' + colorFor(v) + ';color:' + textFor(v) +
                    ';" title="' + esc(r) + ' × ' + esc(c) + ': ' + v + '">' +
                    (v > 0 ? v : '') + '</td>';
        }
        html += '</tr>';
    }
    html += '</tbody>';
    document.getElementById('heatmap-cp').innerHTML = html;
}

function chartCountryTable(filtered) {
    const c = new Map();
    for (const r of filtered) {
        if (!r.c || r.c === '—') continue;
        c.set(r.c, (c.get(r.c) || 0) + 1);
    }
    const rows = [...c.entries()].sort((a,b) => b[1] - a[1]).map(([k, n]) => ({
        country: k, continent: CONTINENT_MAP[k] || 'Other', count: n,
        pct: ((n / filtered.length) * 100).toFixed(2),
    }));
    window._CT_ROWS = rows;
    window._CT_render();
}

// ═══════════════════════════════════════════════════════════════════════
// RETRIEVAL TABLE
// ═══════════════════════════════════════════════════════════════════════
// v3: raw metadata columns (sr / cr / rg) are HIDDEN by default —
// they stay in RT_COL_DEFS so the Columns menu can switch them back on.
// v4: assembly-quality columns (gl / ct / n50 / gc / plat / cm / cc) are
// hidden by default too — same ▦ Columns toggle, always in the exports.
// numeric: true → thousands separators + right-align for these cells.
const RT_COL_DEFS = [
    { key: 'bs',  label: 'BioSample' },
    { key: 'bp',  label: 'BioProject' },
    { key: 'y',   label: 'Year' },
    { key: 'sr',  label: 'Source (raw)',      raw: true },
    { key: 'c',   label: 'Country' },
    { key: 's',   label: 'Source (norm.)' },
    { key: 'g',   label: 'Syndrome' },
    { key: 'h',   label: 'Host' },
    { key: 't',   label: 'Strain' },
    { key: 'cr',  label: 'Country (raw)',     raw: true },
    { key: 'rg',  label: 'Region',            raw: true },
    { key: 'al',  label: 'Assembly' },
    { key: 'sd',  label: 'Released' },
    { key: 'su',  label: 'Submitter' },
    { key: 'rc',  label: 'RefSeq' },
    { key: 'gl',  label: 'Genome length',     numeric: true },
    { key: 'ct',  label: 'Contigs',           numeric: true },
    { key: 'n50', label: 'Contig N50',        numeric: true },
    { key: 'gc',  label: 'GC %',              numeric: true },
    { key: 'plat', label: 'Platform' },
    { key: 'cm',  label: 'CheckM compl. %',   numeric: true },
    { key: 'cc',  label: 'CheckM contam. %',  numeric: true },
];

const RT = {
    filtered: [],       // search-filtered rows (export scope = filtered)
    base:    [],        // filter-only rows
    page: 1,
    pageSize: 100,
    search: '',
    scope: 'filtered',  // 'filtered' | 'selected'
    selected: new Set(),
    cols: new Set(['bs','bp','y','c','s','g','h','t','al']),
    sortKey: null,      // v4b: sortable retrieval-table columns
    sortAsc: true,
};

function getRTExportRows() {
    if (RT.scope === 'selected') {
        return RT.filtered.filter(r => RT.selected.has(r.a));
    }
    return RT.filtered;
}

function rtMatches(row, term) {
    // v4: SAURUS-style token search — every whitespace-separated token must
    // match somewhere in the key metadata fields.
    const tokens = term.toLowerCase().trim().split(/\s+/).filter(Boolean);
    if (!tokens.length) return true;
    const hay = [
        row.a, row.t, row.c, row.cr, row.rg, row.s, row.sr,
        row.h, row.y, row.al, row.plat, row.bs, row.su,
    ].join(' ').toLowerCase();
    return tokens.every(tok => hay.includes(tok));
}


function rtRender() {
    const term = RT.search.toLowerCase();
    RT.base = getFiltered();
    RT.filtered = term
        ? RT.base.filter(r => rtMatches(r, term))
        : RT.base;
    let rows = RT.filtered;
    if (RT.sortKey) {
        const sk = RT.sortKey, asc = RT.sortAsc;
        const skDef = RT_COL_DEFS.find(x => x.key === sk);
        const numeric = !!(skDef && skDef.numeric) || sk === 'y';
        const isBlank = v => v == null || v === '' || v === '—';
        rows = rows.slice().sort((a, b) => {
            const av = a[sk], bv = b[sk];
            if (isBlank(av) && isBlank(bv)) return 0;
            if (isBlank(av)) return 1;   // blanks / em-dashes always sink
            if (isBlank(bv)) return -1;
            if (numeric) {
                const an = parseFloat(String(av).replace(/[^0-9.\-]/g, ''));
                const bn = parseFloat(String(bv).replace(/[^0-9.\-]/g, ''));
                if (!isNaN(an) && !isNaN(bn)) return asc ? an - bn : bn - an;
            }
            return asc ? String(av).localeCompare(String(bv), undefined, { numeric: true })
                       : String(bv).localeCompare(String(av), undefined, { numeric: true });
        });
    }
    const total = rows.length;
    const totalPages = Math.max(1, Math.ceil(total / RT.pageSize));
    if (RT.page > totalPages) RT.page = totalPages;
    const start = (RT.page - 1) * RT.pageSize;
    const slice = rows.slice(start, start + RT.pageSize);

    const visibleCols = RT_COL_DEFS.filter(x => RT.cols.has(x.key));
    const nCols = 2 + visibleCols.length;

    const counterEl = document.getElementById('rt-counter');
    const nSel = RT.selected.size;
    counterEl.textContent = nSel ? (nSel.toLocaleString() + ' selected') : '0 selected';
    counterEl.classList.toggle('has-selection', nSel > 0);

    const scopeEl = document.getElementById('rt-scope');
    if (scopeEl) scopeEl.value = RT.scope;

    const badge = document.getElementById('rt-match');
    if (badge) {
        badge.innerHTML = '<strong>' + total.toLocaleString() + '</strong> genome' +
                         (total === 1 ? '' : 's') +
                         (term ? ' matching "~' + esc(RT.search) + '"' : '');
    }

    document.querySelectorAll('.rt-btn[data-fmt]').forEach(b => {
        b.disabled = (RT.scope === 'selected' && nSel === 0) || total === 0;
    });

    const selectAllBtn = document.getElementById('rt-select-page');
    const clearSelBtn  = document.getElementById('rt-clear-sel');
    if (selectAllBtn) selectAllBtn.disabled = slice.length === 0;
    if (clearSelBtn)  clearSelBtn.disabled  = nSel === 0;

    const thead = document.querySelector('.rt-table thead');
    const arrow = k => RT.sortKey === k ? (RT.sortAsc ? ' \u25b2' : ' \u25bc') : '';
    thead.innerHTML = '<tr>' +
        '<th class="rt-col-check" title="Select/deselect all rows on this page">' +
            '<input type="checkbox" class="rt-row-check" id="rt-check-all"' +
            (slice.length && slice.every(r => RT.selected.has(r.a)) ? ' checked' : '') + '>' +
        '</th>' +
        '<th class="rt-sort" data-key="a" title="Click to sort">Accession' + arrow('a') + '</th>' +
        visibleCols.map(x => '<th class="rt-sort" data-key="' + x.key +
            '" title="Click to sort">' + esc(x.label) + arrow(x.key) + '</th>').join('') +
        '<th>Copy</th></tr>';
    thead.querySelectorAll('th.rt-sort').forEach(th => {
        th.addEventListener('click', () => {
            const k = th.dataset.key;
            if (RT.sortKey === k) RT.sortAsc = !RT.sortAsc;
            else {
                RT.sortKey = k;
                const def = RT_COL_DEFS.find(x => x.key === k);
                RT.sortAsc = !(def && def.numeric);   // numeric → biggest first
            }
            RT.page = 1;
            rtRender();
        });
    });

    const tbody = document.getElementById('rt-body');
    if (!slice.length) {
        tbody.innerHTML = '<tr><td colspan="' + nCols + '" style="text-align:center;padding:40px;color:#94a3b8;">' +
            (term ? 'Nothing matches "' + esc(RT.search) + '" within the current filters'
                  : 'No genomes match') + '</td></tr>';
        document.getElementById('rt-pagination').innerHTML = '';
        return;
    }

    tbody.innerHTML = slice.map(r => {
        const g = r.g || 'Other';
        const sc = SUPER_COLORS[g] || '#cbd5e1';
        const rawDiffers = r.sr && r.sr !== r.s && r.sr !== '—';
        const isSelected = RT.selected.has(r.a);
        const cells = {};
        cells.sr = '<td class="meta' + (rawDiffers ? ' raw-source' : '') + '"' +
                   (rawDiffers ? ' title="Raw BioSample: ' + esc(r.sr) + '"' : '') + '>' +
                   esc(r.sr) + '</td>';
        cells.c  = '<td class="meta">' + esc(r.c) + '</td>';
        cells.s  = '<td class="meta">' + esc(r.s) + '</td>';
        cells.g  = '<td><span class="rt-super" style="background:' + sc + '22;color:' + sc + ';">' +
                   esc(g) + '</span></td>';
        cells.h  = '<td class="meta">' + esc(r.h) + '</td>';
        cells.y  = '<td class="meta">' + esc(r.y) + '</td>';
        cells.t  = '<td class="strain">' + esc(r.t) + '</td>';
        cells.cr = '<td class="meta">' + esc(r.cr) + '</td>';
        cells.rg = '<td class="meta">' + esc(r.rg) + '</td>';
        cells.al = '<td class="meta">' + esc(r.al) + '</td>';
        cells.sd = '<td class="meta">' + esc(r.sd) + '</td>';
        cells.bs = '<td class="meta">' + ncbiLink(r.bs, NCBI_URLS.biosample) + '</td>';
        cells.bp = '<td class="meta">' + ncbiLink(r.bp, NCBI_URLS.bioproject) + '</td>';
        cells.su = '<td class="meta">' + esc(r.su) + '</td>';
        cells.rc = '<td class="meta">' + esc(r.rc) + '</td>';
        // v4: assembly-quality cells (mostly hidden behind ▦ Columns)
        const numCell = v => {
            if (v == null || v === '' || v === '—') return '<td class="meta dim">—</td>';
            const n = parseFloat(String(v).replace(/[^0-9.\-]/g, ''));
            return '<td class="meta mono">' + (isNaN(n) ? esc(String(v)) : n.toLocaleString(undefined,
                { maximumFractionDigits: 2 })) + '</td>';
        };
        cells.gl   = numCell(r.gl);
        cells.ct   = numCell(r.ct);
        cells.n50  = numCell(r.n50);
        cells.gc   = numCell(r.gc);
        cells.plat = '<td class="meta">' + esc(r.plat || '—') + '</td>';
        cells.cm   = numCell(r.cm);
        cells.cc   = numCell(r.cc);
        return '<tr' + (isSelected ? ' class="row-selected"' : '') + '>' +
            '<td class="rt-col-check"><input type="checkbox" class="rt-row-check rt-row-sel" data-acc="' +
            esc(r.a) + '"' + (isSelected ? ' checked' : '') + '></td>' +
            '<td class="acc">' + ncbiLink(r.a, NCBI_URLS.accession, 'acc-link') + '</td>' +
            visibleCols.map(x => cells[x.key]).join('') +
            '<td><button class="rt-copy" data-acc="' + esc(r.a) + '">📋</button></td>' +
            '</tr>';
    }).join('');

    tbody.querySelectorAll('.rt-copy').forEach(b => {
        b.addEventListener('click', () => {
            navigator.clipboard.writeText(b.dataset.acc);
            const o = b.textContent; b.textContent = '✓';
            setTimeout(() => b.textContent = o, 1200);
        });
    });

    tbody.querySelectorAll('.rt-row-sel').forEach(cb => {
        cb.addEventListener('change', () => {
            if (cb.checked) RT.selected.add(cb.dataset.acc);
            else RT.selected.delete(cb.dataset.acc);
            rtRender();
        });
    });

    const checkAll = document.getElementById('rt-check-all');
    if (checkAll) checkAll.addEventListener('change', () => {
        slice.forEach(r => {
            if (checkAll.checked) RT.selected.add(r.a);
            else RT.selected.delete(r.a);
        });
        rtRender();
    });

    document.getElementById('rt-pagination').innerHTML =
        '<button id="rt-prev"' + (RT.page === 1 ? ' disabled' : '') + '>← Prev</button>' +
        '<span class="info">Page ' + RT.page + ' / ' + totalPages + ' · ' +
        total.toLocaleString() + ' rows</span>' +
        '<button id="rt-next"' + (RT.page === totalPages ? ' disabled' : '') + '>Next →</button>' +
        '<label class="psize">Show <select id="rt-psize">' +
        '<option value="50"'  + (RT.pageSize === 50  ? ' selected' : '') + '>50</option>' +
        '<option value="100"' + (RT.pageSize === 100 ? ' selected' : '') + '>100</option>' +
        '<option value="500"' + (RT.pageSize === 500 ? ' selected' : '') + '>500</option>' +
        '</select> per page</label>';

    const prev = document.getElementById('rt-prev');
    const next = document.getElementById('rt-next');
    const psz  = document.getElementById('rt-psize');
    if (prev) prev.addEventListener('click', () => { if (RT.page > 1) { RT.page--; rtRender(); }});
    if (next) next.addEventListener('click', () => { if (RT.page < totalPages) { RT.page++; rtRender(); }});
    if (psz)  psz.addEventListener('change', e => { RT.pageSize = parseInt(e.target.value); RT.page = 1; rtRender(); });
}

function rtExport(fmt) {
    const rows = getRTExportRows();
    if (!rows.length) return;
    const stamp = new Date().toISOString().slice(0,10);
    const suffix = (RT.scope === 'selected' && RT.selected.size) ? '_selected' : '';
    const base = 'abyss_metadata_' + stamp + suffix;
    if (fmt === 'accessions') {
        const txt = [...new Set(rows.map(r => r.a).filter(a => a && a !== '—'))].join('\n');
        download(base + '_accessions.txt', txt, 'text/plain');
        return;
    }
    // Exports always carry ALL columns — raw fields AND the v4
    // assembly-quality columns, visible or not.
    const RT_EXPORT_FIELDS = [
        ['accession','a'], ['country','c'], ['source','s'], ['source_raw','sr'],
        ['super_group','g'], ['host','h'], ['year','y'], ['strain','t'],
        ['country_raw','cr'], ['region','rg'], ['assembly_level','al'],
        ['seq_rel_date','sd'], ['biosample','bs'], ['bioproject','bp'],
        ['submitter','su'], ['refseq_category','rc'],
        ['genome_length','gl'], ['contigs','ct'], ['contig_n50','n50'],
        ['gc_percent','gc'], ['sequencing_tech','plat'],
        ['checkm_completeness','cm'], ['checkm_contamination','cc'],
    ];
    const headers = RT_EXPORT_FIELDS.map(f => f[0]);
    if (fmt === 'tsv' || fmt === 'csv') {
        const sep = fmt === 'tsv' ? '\t' : ',';
        const q = fmt === 'csv';
        const lines = [headers.map(h => q ? '"'+h+'"' : h).join(sep)];
        for (const r of rows) {
            const vals = RT_EXPORT_FIELDS.map(f => r[f[1]]);
            lines.push(vals.map(v => {
                const s = String(v == null ? '' : v);
                if (q) return '"' + s.replace(/"/g,'""').replace(/\r?\n/g, ' ') + '"';
                return s.replace(/[\t\r\n]+/g, ' ');
            }).join(sep));
        }
        download(base + '.' + fmt, lines.join('\n'), fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
    } else if (fmt === 'json') {
        const out = rows.map(r => Object.fromEntries(RT_EXPORT_FIELDS.map(f => [f[0], r[f[1]]])));
        download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
    }
}

function buildColumnsToggle() {
    const menu = document.getElementById('rt-cols-menu');
    if (!menu) return;
    menu.innerHTML = RT_COL_DEFS.map(x =>
        '<label><input type="checkbox" data-col="' + x.key + '"' +
        (RT.cols.has(x.key) ? ' checked' : '') + '> ' + esc(x.label) + '</label>'
    ).join('') +
    '<div class="rt-cols-note">Raw + assembly-quality columns (Source raw · Country raw · Region · ' +
    'Genome length · Contigs · N50 · GC % · Platform · CheckM) are off by ' +
    'default. Hidden columns still appear in every export.</div>';

    const btn = document.getElementById('rt-cols-btn');
    btn.addEventListener('click', e => {
        e.stopPropagation();
        menu.classList.toggle('open');
    });
    document.addEventListener('click', e => {
        if (!menu.contains(e.target)) menu.classList.remove('open');
    });
    document.addEventListener('keydown', e => {
        if (e.key === 'Escape') menu.classList.remove('open');
    });

    menu.querySelectorAll('input[type=checkbox]').forEach(cb => {
        cb.addEventListener('change', () => {
            const k = cb.dataset.col;
            const visible = RT_COL_DEFS.filter(x => RT.cols.has(x.key));
            if (!cb.checked && visible.length === 1) { cb.checked = true; return; }
            if (cb.checked) RT.cols.add(k); else RT.cols.delete(k);
            cb.checked = RT.cols.has(k);
            rtRender();
        });
    });
}

// ═══════════════════════════════════════════════════════════════════════
// COUNTRY TABLE (search + sort)
// ═══════════════════════════════════════════════════════════════════════
window._CT_render = function() {
    const rows = (window._CT_ROWS || []).slice();
    const term = (document.getElementById('ct-search').value || '').toLowerCase();
    const cont = document.getElementById('ct-filter').value;
    let filtered = rows.filter(r => {
        if (cont && r.continent !== cont) return false;
        if (term && !r.country.toLowerCase().includes(term)) return false;
        return true;
    });
    const sortKey = window._CT_sortKey || 'count';
    const sortAsc = window._CT_sortAsc || false;
    filtered.sort((a,b) => {
        const av = a[sortKey], bv = b[sortKey];
        if (typeof av === 'number') return sortAsc ? av - bv : bv - av;
        return sortAsc ? String(av).localeCompare(String(bv)) : String(bv).localeCompare(String(av));
    });
    const max = Math.max(1, ...filtered.map(r => r.count));
    document.getElementById('ct-body').innerHTML = filtered.map(r => {
        const w = (r.count / max) * 100;
        const cc = CONTINENT_COLORS[r.continent] || '#94a3b8';
        return '<tr>' +
            '<td><strong>' + esc(r.country) + '</strong></td>' +
            '<td><span class="ct-pill" style="background:' + cc + '22;color:' + cc + ';">' + esc(r.continent) + '</span></td>' +
            '<td class="num">' + r.count.toLocaleString() + '</td>' +
            '<td class="pct">' + r.pct + '%</td>' +
            '<td><div class="ct-bar-wrap"><div class="ct-bar"><span style="width:' + w + '%;"></span></div></div></td>' +
            '</tr>';
    }).join('');
    document.getElementById('ct-count').textContent = filtered.length.toLocaleString() + ' countries';
};

function buildCountryTableControls() {
    const continents = [...new Set(DATA.country_table.map(r => r.continent))].sort();
    const sel = document.getElementById('ct-filter');
    sel.innerHTML = '<option value="">All continents</option>' +
        continents.map(c => '<option value="' + esc(c) + '">' + esc(c) + '</option>').join('');
    sel.addEventListener('change', () => window._CT_render());
    document.getElementById('ct-search').addEventListener('input', () => {
        clearTimeout(window._ctT);
        window._ctT = setTimeout(() => window._CT_render(), 150);
    });
    document.querySelectorAll('.ct-table th.sortable').forEach(th => {
        th.addEventListener('click', () => {
            const k = th.dataset.key;
            if ((window._CT_sortKey || 'count') === k) window._CT_sortAsc = !(window._CT_sortAsc || false);
            else { window._CT_sortKey = k; window._CT_sortAsc = (k === 'country' || k === 'continent'); }
            window._CT_render();
        });
    });
}

// ═══════════════════════════════════════════════════════════════════════
// RENDER
// ═══════════════════════════════════════════════════════════════════════
function render() {
    const filtered = getFiltered();
    syncFilterUI();
    renderChips();
    renderSnapshot(filtered);
    chartCountry(filtered);
    chartContinent(filtered);
    chartSuperGroup(filtered);
    chartSource(filtered);
    chartHost(filtered);
    chartTimeline(filtered);
    chartPlatform(filtered);
    chartSize(filtered);
    chartGC(filtered);
    chartHeatmap(filtered);
    chartHeatCP(filtered);
    chartCountryTable(filtered);
    RT.page = 1;
    rtRender();
}

// ═══════════════════════════════════════════════════════════════════════
// INIT
// ═══════════════════════════════════════════════════════════════════════
Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';

const CONTINENT_MAP = __CONTINENT_MAP__;

(function() {
    for (const row of DATA.country_table) {
        CONTINENT_MAP[row.country] = row.continent;
    }
})();

renderStats();
buildFilters();
buildCountryTableControls();
buildColumnsToggle();

renderWorldMap(DATA.country_markers);

document.getElementById('flt-clear').addEventListener('click', clearAllFilters);
const rtClearBtn = document.getElementById('rt-clear');
if (rtClearBtn) rtClearBtn.addEventListener('click', clearAllFilters);

const rtSearchEl = document.getElementById('rt-search');
if (rtSearchEl) rtSearchEl.addEventListener('input', () => {
    RT.search = rtSearchEl.value.trim();
    clearTimeout(window._rtT);
    window._rtT = setTimeout(() => { RT.page = 1; rtRender(); }, 200);
});

const rtScopeEl = document.getElementById('rt-scope');
if (rtScopeEl) rtScopeEl.addEventListener('change', () => {
    RT.scope = rtScopeEl.value;
    rtRender();
});

const selPageBtn = document.getElementById('rt-select-page');
if (selPageBtn) selPageBtn.addEventListener('click', () => {
    const start = (RT.page - 1) * RT.pageSize;
    RT.filtered.slice(start, start + RT.pageSize).forEach(r => RT.selected.add(r.a));
    rtRender();
});
const clearSelBtn = document.getElementById('rt-clear-sel');
if (clearSelBtn) clearSelBtn.addEventListener('click', () => {
    RT.selected.clear();
    rtRender();
});

document.querySelectorAll('.rt-btn[data-fmt]').forEach(b => {
    b.addEventListener('click', () => rtExport(b.dataset.fmt));
});
render();
"""

# ═══════════════════════════════════════════════════════════════════════
# HTML
# ═══════════════════════════════════════════════════════════════════════
HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Geography &amp; Epidemiology — ABYSS</title>
<meta name="description" content="Where carbapenem-resistant A. baumannii genomes come from — country, source, host, and collection year for the ABYSS collection.">
<link rel="stylesheet" href="__LEAFLET_CSS__">
<style>
__CSS__
</style>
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
        <div class="eyebrow">🌊 EPIDEMIOLOGY MODULE</div>
        <h1>Geography &amp; Epidemiology</h1>
        <div class="subtitle">Where carbapenem-resistant Acinetobacter baumannii comes from</div>
        <div class="stat-row" id="stat-row"></div>
    </div>
</header>

<main>

    <!-- ═══════ FILTER BAR ═══════ -->
    <div class="filter-shell">
        <div class="filter-top">
            <span class="title">🎛️ Filter</span>
            <label class="filter-label">
                <span>Continent</span>
                <select id="flt-continent"><option value="">All continents</option></select>
            </label>
            <label class="filter-label">
                <span>Country</span>
                <select id="flt-country"><option value="">All countries</option></select>
            </label>
            <label class="filter-label">
                <span>Source</span>
                <select id="flt-source"><option value="">All sources</option></select>
            </label>
            <label class="filter-label">
                <span>Category</span>
                <select id="flt-category"><option value="">All categories</option></select>
            </label>
            <label class="filter-label">
                <span>Host</span>
                <select id="flt-host"><option value="">All hosts</option></select>
            </label>
            <label class="filter-label">
                <span>Platform</span>
                <select id="flt-platform"><option value="">All platforms</option></select>
            </label>
            <label class="filter-label year-range">
                <span>Collection year</span>
                <div class="range-inputs">
                    <input type="number" id="flt-y1" placeholder="from">
                    <span class="range-dash">–</span>
                    <input type="number" id="flt-y2" placeholder="to">
                </div>
            </label>
            <button class="filter-clear" id="flt-clear">✕ Clear filters</button>
        </div>
    </div>
    <div class="filter-chips" id="filter-chips"></div>

    <!-- ═══════ SNAPSHOT ═══════ -->
    <div class="snapshot" id="snapshot"></div>

    <!-- ═══════ WORLD MAP ═══════ -->
    <h2 class="section-title">🗺️ World distribution</h2>
    <p class="section-desc">
        Genome count by country of origin. Bubble size is proportional to genome
        count, colored by continent.
        <strong>Click any bubble to filter the whole page by that country.</strong>
    </p>
    <div class="chart-card map-card">
        <div id="worldmap"></div>
        <div class="map-legend" id="map-legend"></div>
    </div>

    <!-- ═══════ COUNTRY + CONTINENT ═══════ -->
    <h2 class="section-title">🌍 Country of origin</h2>
    <p class="section-desc">
        Top 30 countries by genome count, plus the continental rollup.
        Country comes from BioSample <code>geo_loc_name</code>.
        Click any bar to filter the page.
    </p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top countries</h3>
            <div class="chart-sub">Horizontal bar · genome count per country · click to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="countryChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Continent distribution</h3>
            <div class="chart-sub">Country → continent rollup</div>
            <div class="chart-canvas-wrap tall"><canvas id="continentChart"></canvas></div>
        </div>
    </div>

    <!-- ═══════ SOURCES — ABYSS CLINICAL LENS ═══════ -->
    <h2 class="section-title">🏥 Isolation source — the clinical lens</h2>
    <p class="section-desc">
        Raw BioSample <code>isolation_source</code> values collapse into
        epidemiological super-groups. The <strong>Clinical · ICU</strong> category
        captures A. baumannii's hospital-adapted niche — respiratory (VAP),
        bloodstream, catheter-associated, and healthcare-environment samples.
    </p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Source super-groups</h3>
            <div class="chart-sub">7 epidemiological categories · click slice to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="superChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Detailed source categories</h3>
            <div class="chart-sub">Top 15 raw BioSample values · click to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="sourceChart"></canvas></div>
        </div>
    </div>

    <!-- ═══════ HOST + TIMELINE ═══════ -->
    <h2 class="section-title">👤 Host &amp; collection timeline</h2>
    <p class="section-desc">
        Host species as submitted to BioSample, and year-by-year submission volume.
    </p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top hosts</h3>
            <div class="chart-sub">Host species</div>
            <div class="chart-canvas-wrap"><canvas id="hostChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Collection timeline</h3>
            <div class="chart-sub">Genomes per year of isolation</div>
            <div class="chart-canvas-wrap"><canvas id="yearChart"></canvas></div>
        </div>
    </div>

    <!-- ═══════ SEQUENCING & QUALITY (v4) ═══════ -->
    <h2 class="section-title">🔬 Sequencing &amp; assembly quality</h2>
    <p class="section-desc">
        Sequencing platforms, assembled genome sizes, and GC content across the
        current view. Click a platform slice to filter the page.
        Full assembly-QC numbers (N50, CheckM, …) live in the genome retrieval
        table — toggle them on via <strong>▦ Columns</strong>.
    </p>
    <div class="chart-grid two" style="margin-bottom:8px;">
        <div class="chart-card">
            <h3>Sequencing platforms</h3>
            <div class="chart-sub">Normalized instrument names · top 11 + Other · click slice to filter</div>
            <div class="chart-canvas-wrap"><canvas id="platformChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Genome size distribution</h3>
            <div class="chart-sub">Assembly length, megabases</div>
            <div class="chart-canvas-wrap"><canvas id="sizeChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>GC content distribution</h3>
            <div class="chart-sub">Percent GC per assembly</div>
            <div class="chart-canvas-wrap"><canvas id="gcChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Country × platform</h3>
            <div class="chart-sub">Which sequencing instruments were used where (top 12 countries)</div>
            <div class="heatmap-wrap"><table class="heatmap-table" id="heatmap-cp"></table></div>
        </div>
    </div>

    <!-- ═══════ HEATMAP ═══════ -->
    <h2 class="section-title">🌡️ Country × source heatmap</h2>
    <p class="section-desc">
        Which source categories dominate each country. Darker = more genomes.
        Recomputes live as you filter.
    </p>
    <div class="chart-card">
        <div class="heatmap-wrap"><table class="heatmap-table" id="heatmap"></table></div>
        <div class="heatmap-legend">
            <span>Low</span>
            <div class="scale">
                <span style="background:#f0fdfa;"></span>
                <span style="background:#99f6e4;"></span>
                <span style="background:#5eead4;"></span>
                <span style="background:#2dd4bf;"></span>
                <span style="background:#0d9488;"></span>
                <span style="background:#134e4a;"></span>
            </div>
            <span>High</span>
        </div>
    </div>

    <!-- ═══════ COUNTRY TABLE ═══════ -->
    <h2 class="section-title" style="margin-top:36px;">📋 Country table</h2>
    <p class="section-desc">Full country breakdown with continent. Search, filter, sort.</p>
    <div class="ct-controls">
        <input type="text" id="ct-search" placeholder="Search country...">
        <select id="ct-filter"><option value="">All continents</option></select>
        <span id="ct-count" style="margin-left:auto;font-size:0.85em;color:var(--muted);font-weight:700;"></span>
    </div>
    <table class="ct-table">
        <thead>
            <tr>
                <th class="sortable" data-key="country">Country</th>
                <th class="sortable" data-key="continent">Continent</th>
                <th class="sortable" data-key="count" style="text-align:right;">Genomes</th>
                <th class="sortable" data-key="pct" style="text-align:right;">% of total</th>
                <th style="text-align:right;">Distribution</th>
            </tr>
        </thead>
        <tbody id="ct-body"></tbody>
    </table>

    <!-- ═══════ RETRIEVAL ═══════ -->
    <h2 class="section-title" style="margin-top:36px;">🧬 Genome retrieval</h2>
    <p class="section-desc">
        Filter by country, source, host, or collection year — then export a clean
        accession list ready for
        <code>datasets download genome accession --inputfile list.txt</code>.
        Tick rows to hand-pick accessions, and switch the export scope to
        <strong>Selected only</strong> to export just those.
        The search box matches <em>every</em> field — try
        <code>Illumina Mexico</code>, <code>blood 2019</code>, or an accession.
        <strong>Accession</strong>, <strong>BioSample</strong> and <strong>BioProject</strong>
        cells are clickable links to their NCBI records (open in a new tab).
        Raw metadata columns (<em>Source (raw)</em>, <em>Country (raw)</em>,
        <em>Region</em>) and assembly-quality columns (<em>Genome length</em>,
        <em>Contigs</em>, <em>N50</em>, <em>GC %</em>, <em>Platform</em>,
        <em>CheckM</em>) are <strong>hidden by default</strong>: switch them on
        from the <strong>▦ Columns</strong> menu.
    </p>
    <div class="rt-filter-shell">
        <div class="filter-top">
            <span class="title">🎛️ Filter genomes</span>
            <label class="filter-label">
                <span>Continent</span>
                <select id="rt-continent"><option value="">All continents</option></select>
            </label>
            <label class="filter-label">
                <span>Country</span>
                <select id="rt-country"><option value="">All countries</option></select>
            </label>
            <label class="filter-label">
                <span>Source</span>
                <select id="rt-source"><option value="">All sources</option></select>
            </label>
            <label class="filter-label">
                <span>Category</span>
                <select id="rt-category"><option value="">All categories</option></select>
            </label>
            <label class="filter-label">
                <span>Host</span>
                <select id="rt-host"><option value="">All hosts</option></select>
            </label>
            <label class="filter-label">
                <span>Platform</span>
                <select id="rt-platform"><option value="">All platforms</option></select>
            </label>
            <label class="filter-label year-range">
                <span>Collection year</span>
                <div class="range-inputs">
                    <input type="number" id="rt-y1" placeholder="from">
                    <span class="range-dash">–</span>
                    <input type="number" id="rt-y2" placeholder="to">
                </div>
            </label>
            <button class="filter-clear" id="rt-clear">✕ Clear filters</button>
            <span class="rt-match-badge" id="rt-match"><strong>—</strong> genomes</span>
        </div>
        <div class="rt-filter-chips" id="rt-chips"></div>
    </div>

    <div class="rt-controls">
        <input type="text" class="rt-search" id="rt-search" placeholder="🔍 Search everything — accession, strain, country, source, host, platform...">
        <select class="rt-scope" id="rt-scope" title="Which rows to export">
            <option value="filtered">Export: filtered</option>
            <option value="selected">Export: selected only</option>
        </select>
        <div class="rt-bar">
            <span class="rt-counter" id="rt-counter">0 selected</span>
            <button class="rt-btn ghost" id="rt-select-page" title="Tick every row on the current page">✓ Select page</button>
            <button class="rt-btn ghost" id="rt-clear-sel" title="Untick all selected rows">✕ Unselect</button>
            <div class="rt-cols-wrap">
                <button class="rt-btn ghost" id="rt-cols-btn">▦ Columns</button>
                <div class="rt-cols-menu" id="rt-cols-menu"></div>
            </div>
            <button class="rt-btn" data-fmt="tsv">⬇ TSV</button>
            <button class="rt-btn" data-fmt="csv">⬇ CSV</button>
            <button class="rt-btn" data-fmt="json">⬇ JSON</button>
            <button class="rt-btn secondary" data-fmt="accessions">🧬 Accessions</button>
        </div>
    </div>
    <div class="rt-table-wrap">
        <table class="rt-table">
            <thead></thead>
            <tbody id="rt-body"></tbody>
        </table>
        <div class="rt-pagination" id="rt-pagination"></div>
    </div>

    <!-- ═══════ NOTE ═══════ -->
    <div class="note-block">
        <h3>📊 Reading this page</h3>
        <p>
            All counts come from NCBI BioSample records attached to ABYSS genomes.
            Coverage: <strong>__COUNTRY_PCT__%</strong> have country,
            <strong>__SOURCE_PCT__%</strong> have isolation source,
            <strong>__HOST_PCT__%</strong> have host,
            <strong>__YEAR_PCT__%</strong> have collection year.
        </p>
        <p style="margin-top:10px;">
            Source categories are <em>normalised</em> — a submission saying
            <code>human respiratory sample</code> and one saying <code>sputum</code>
            both land in <strong>respiratory</strong>. The
            <strong>raw BioSample strings</strong> are kept, but tucked away: the
            <em>Source (raw)</em>, <em>Country (raw)</em>, and <em>Region</em>
            columns are hidden by default and can be switched on from the
            <strong>▦ Columns</strong> menu, so every result can still be
            verified against the original submitter entry. Exports always
            include them.
        </p>
        <p style="margin-top:10px;">
            The assembly-QC update added eight more columns — genome length,
            contigs, contig N50, GC %, sequencing platform (normalised), and
            CheckM completeness/contamination. They are hidden by default in
            the retrieval table; open <strong>▦ Columns</strong> to show any of
            them, and they are all included in the TSV/CSV/JSON exports.
            CheckM values cover only the genomes in NCBI's quality reports;
            blank cells (<code>—</code>) are genuinely missing, not filtered.
        </p>
        <p style="margin-top:10px;">
            The <strong>Clinical · ICU</strong> super-group is a deliberate design
            choice for ABYSS: it captures the hospital-adapted niche that defines
            <em>Acinetobacter baumannii</em>. It is not a clinical diagnosis —
            it is an epidemiological summary.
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

<script src="__LEAFLET_JS__"></script>
<script src="__ASSETS_JS__"></script>
<script>
__JS__
</script>
</body>
</html>
"""

# ═══════════════════════════════════════════════════════════════════════
# BUILD
# ═══════════════════════════════════════════════════════════════════════
def build_html(stats, data, out_path):
    data_json  = json.dumps(data,  ensure_ascii=False).replace("</", "<\\/")
    stats_json = json.dumps(stats, ensure_ascii=False)
    continent_colors_json = json.dumps(CONTINENT_COLORS)
    super_colors_json     = json.dumps(SUPER_GROUP_COLORS)

    js = (JS
        .replace("__STATS__", stats_json)
        .replace("__DATA__", data_json)
        .replace("__CONTINENT_COLORS__", continent_colors_json)
        .replace("__SUPER_COLORS__", super_colors_json)
        .replace("__CONTINENT_MAP__", "{}")
    )

    nav_html = "".join(
        '<a href="' + href + '"' + (' class="active"' if active else '') + '>' + label + '</a>'
        for href, label, active in NAV
    )

    generated = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    html = (HTML
        .replace("__LEAFLET_CSS__", LEAFLET_CSS)
        .replace("__LEAFLET_JS__",  LEAFLET_JS)
        .replace("__CSS__", CSS)
        .replace("__BRAND_NAME__", BRAND_NAME_HTML)
        .replace("__NAV__", nav_html)
        .replace("__ASSETS_JS__", ASSETS_JS)
        .replace("__JS__", js)
        .replace("__GENERATED__", generated)
        .replace("__COUNTRY_PCT__", str(stats["country_pct"]))
        .replace("__SOURCE_PCT__",  str(stats["source_pct"]))
        .replace("__HOST_PCT__",    str(stats["host_pct"]))
        .replace("__YEAR_PCT__",    str(stats["year_pct"]))
    )
    out_path.write_text(html, encoding="utf-8")
    return out_path


# ═══════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════
def main():
    ap = argparse.ArgumentParser(description="Generate the ABYSS geography page")
    ap.add_argument("--metadata", default=METADATA_FILE)
    ap.add_argument("-o", "--output", default="../docs/geography.html")
    args = ap.parse_args()

    meta_path = Path(args.metadata)
    if not meta_path.exists():
        raise SystemExit(f"❌ Metadata file not found: {meta_path}")

    print("=" * 64)
    print("ABYSS GEOGRAPHY & EPIDEMIOLOGY GENERATOR (v4)")
    print("=" * 64)

    print(f"📖 Reading {meta_path}")
    rows, qcols, missing = load_metadata(meta_path)
    print(f"   {len(rows):,} rows")
    if qcols:
        print("   Quality columns:  " +
              ", ".join(f"{k}←{v}" for k, v in qcols.items()))
    if missing:
        print(f"   ⚠️  Missing quality columns: {', '.join(missing)}")

    print("📊 Aggregating…")
    stats, data = build_data(rows)

    print(f"   Genomes:           {stats['total']:,}")
    print(f"   Countries:         {stats['countries']}  ({stats['country_pct']}% coverage)")
    print(f"   Source categories: {stats['sources']}  ({stats['source_pct']}% coverage)")
    print(f"   Hosts:             {stats['hosts']}  ({stats['host_pct']}% coverage)")
    if stats["year_min"]:
        print(f"   Year range:        {stats['year_min']}–{stats['year_max']}  ({stats['year_pct']}% coverage)")
    print(f"   ICU-associated:    {stats['icu_count']:,}  ({stats['icu_pct']}%)")
    print(f"   Platforms:         {stats['platforms']}  "
          f"({stats['platform_pct']}% coverage)  ·  "
          f"Total sequenced: {stats['total_bases'] / 1e9:,.1f} Gbp")
    print(f"   CheckM QC genomes: {stats['checkm_count']:,}  ({stats['checkm_pct']}%)")
    print(f"   Map:               {len(data['country_markers'])} plotted, "
          f"{stats['map_skipped']} skipped (no centroid)")

    print("🎨 Building HTML…")
    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    build_html(stats, data, out_path)
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024 / 1024:.1f} MB)")


if __name__ == "__main__":
    main()