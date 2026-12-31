#!/usr/bin/env python3
"""
generate_geography.py -- ECLIPSE geography & epidemiological analytics (v5.1).

Full rebuild of the ECLIPSE geography page, following the house KLEOS v3
pattern (self-contained, no retrieval_blocks.py / eclipse_nav.py needed):

  v5 additions over v4:
  . Violet accent (#7c3aed family) -- teal re-themed (ABYSS owns green).
  . Searchable filter dropdowns: every filter is a type-to-filter combobox
    (type "blood" -> only blood sources, with live counts). Critical for
    the 2,351-source and 1,173-host lists.
  . Text columns wrap instead of clipping (no more truncated cells).
  . BioSample / BioProject ID-list exports alongside TSV/CSV/JSON/accessions.
  . Comprehensive argus-footer (SAURUS/PSEUDA style, gold ARGUS only).
  . Full ARGUS nav incl. Trends / Compare / CLI Manual (pages to follow).
  . Chunked genomes JSON: manifest + ~25k-row chunk files loaded
    sequentially with a live "Loaded X / Y" progress indicator.

  v5.1 fixes over v5 (user-reported):
  . Freeze fix: no per-chunk table re-render; filter events during loading
    defer ONE trailing render instead of racing the fetch loop.
  . Dropdown fix: combo lists escape the filter shell (overflow:visible,
    wider lists, higher z-index, ellipsized labels).
  . Full sf-* footer (PSEUDA-canonical, violet) with Acknowledgements,
    Funding and license bands; #generated-at stamped client-side.
  . Quality-coverage card rebuilt as violet progress bars (the old
    heatmap-table inside a canvas-sized wrapper did not show).

  v5.2 fixes over v5.1 (filter-selection freeze):
  . Single pass per render: filter ONCE, sort ONCE, reuse in the
    snapshot + table (was 4 full scans + 4 sorts of the 431k-row array
    on every filter selection).
  . Renders coalesce into one animation frame: the UI paints first,
    rapid filter touches collapse into a single render.
  . Pagination / page-size / row-select / sort reuse RT.filtered.
  . SAURUS-style 12,800-row chunks (~4 MB) for smoother loading.

  v5.3 fix over v5.2 (filters stuck / cannot clear):
  . renderNow() never reset the v0.5.2 renderQueued flag, so the rAF
    coalescer fired exactly once per page load and every later render()
    call (filter selection, Clear buttons, pagination, sort) hit the
    `if (renderQueued) return;` guard and was a silent no-op.  The URL
    hash froze at first-render state (e.g. #y1=2012) and the table
    showed only the first chunk.  renderNow() now re-arms the flag
    before doing its work.

  Carried from v4:
  . Continent filter -- dropdown in both filter shells, clickable continent
    donut, clickable map legend. One click on "Africa" filters every widget
    and the retrieval table. Continents come from the geonorm-normalised
    `region` column of eclipse_metadata.tsv (CONTINENT lookup as fallback).
  . Relevant epidemiological columns by default; everything else (strain,
    submitter, BioSample, BioProject, assembly quality, CheckM, seq tech)
    hidden as toggle columns with Show all / Reset (localStorage persisted).
  . Full-text search across every column (token AND matching).
  . Sortable retrieval-table headers (numeric-aware), checkbox row
    selection + export scope (filtered/selected), URL-hash shareable views.
  . Leaflet world map with continent-colored bubbles, 9 charts, country x
    source heatmap, enriched country table.
  . Deterministic output: no build timestamp is baked into the page -- the
    footer date is stamped client-side at view time.

Reads:   eclipse_metadata.tsv (33 columns, post-merge + geonorm)
Writes:  ../docs/geography.html
         ../docs/data/geography_genomes.json        (chunk manifest)
         ../docs/data/geography_genomes_NNN.json    (row chunks, lazy-loaded)
"""

import csv
import json
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# ===========================================================================
# CONFIG
# ===========================================================================
MODULE_TITLE     = "Geography &amp; Epidemiology"
MODULE_SUBTITLE  = "Where Escherichia coli comes from"
MODULE_ACCENT    = "#7c3aed"
MODULE_ACCENT_D  = "#5b21b6"
METADATA_FILE    = "eclipse_metadata.tsv"
ASSETS_JS        = "assets/chart.min.js"
LEAFLET_CSS      = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.css"
LEAFLET_JS       = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"
OUT_HTML         = "../docs/geography.html"
OUT_JSON         = "../docs/data/geography_genomes.json"
NA               = "--"
COLUMN_STORE_KEY = "eclipse_geo_cols_v1"
CHUNK_SIZE       = 12800          # genomes per JSON chunk (SAURUS-style ~4 MB)

# Retrieval-table columns: (row key, header label, hidden by default)
RT_COLUMNS = [
    ("a",    "Accession",      False),
    ("con",  "Continent",      True),
    ("c",    "Country",        False),
    ("s",    "Source",         False),
    ("sr",   "Source (raw)",   False),
    ("g",    "Category",       False),
    ("h",    "Host",           False),
    ("y",    "Year",           False),
    ("t",    "Strain",         True),
    ("sub",  "Submitter",      True),
    ("bs",   "BioSample",      True),
    ("bp",   "BioProject",     True),
    ("q",    "Assembly",       True),
    ("gl",   "Size (bp)",      True),
    ("ct",   "Contigs",        True),
    ("n50",  "Contig N50",     True),
    ("gc",   "GC %",           True),
    ("cm",   "CheckM %",       True),
    ("cx",   "Contamination",  True),
    ("tech", "Seq tech",       True),
]
RT_NUMERIC = {"y", "gl", "ct", "n50", "gc", "cm", "cx"}

# ===========================================================================
# COUNTRY -> CONTINENT
# ===========================================================================
CONTINENT = {
    "Algeria":"Africa","Angola":"Africa","Benin":"Africa","Botswana":"Africa","Burkina Faso":"Africa","Burundi":"Africa","Cameroon":"Africa","Cape Verde":"Africa","Central African Republic":"Africa","Chad":"Africa","Comoros":"Africa","Congo":"Africa","DR Congo":"Africa","Democratic Republic of the Congo":"Africa","Djibouti":"Africa","Egypt":"Africa","Equatorial Guinea":"Africa","Eritrea":"Africa","Eswatini":"Africa","Ethiopia":"Africa","Gabon":"Africa","Gambia":"Africa","Ghana":"Africa","Guinea":"Africa","Guinea-Bissau":"Africa","Ivory Coast":"Africa","C\u00f4te d'Ivoire":"Africa","Kenya":"Africa","Lesotho":"Africa","Liberia":"Africa","Libya":"Africa","Madagascar":"Africa","Malawi":"Africa","Mali":"Africa","Mauritania":"Africa","Mauritius":"Africa","Morocco":"Africa","Mozambique":"Africa","Namibia":"Africa","Niger":"Africa","Nigeria":"Africa","Rwanda":"Africa","Senegal":"Africa","Seychelles":"Africa","Sierra Leone":"Africa","Somalia":"Africa","South Africa":"Africa","South Sudan":"Africa","Sudan":"Africa","Tanzania":"Africa","Togo":"Africa","Tunisia":"Africa","Uganda":"Africa","Zambia":"Africa","Zimbabwe":"Africa",
    "Afghanistan":"Asia","Armenia":"Asia","Azerbaijan":"Asia","Bahrain":"Asia","Bangladesh":"Asia","Bhutan":"Asia","Brunei":"Asia","Cambodia":"Asia","China":"Asia","Cyprus":"Asia","Georgia":"Asia","Hong Kong":"Asia","India":"Asia","Indonesia":"Asia","Iran":"Asia","Iraq":"Asia","Israel":"Asia","Japan":"Asia","Jordan":"Asia","Kazakhstan":"Asia","Kuwait":"Asia","Kyrgyzstan":"Asia","Laos":"Asia","Lebanon":"Asia","Macau":"Asia","Malaysia":"Asia","Maldives":"Asia","Mongolia":"Asia","Myanmar":"Asia","Nepal":"Asia","North Korea":"Asia","Oman":"Asia","Pakistan":"Asia","Palestine":"Asia","Philippines":"Asia","Qatar":"Asia","Saudi Arabia":"Asia","Singapore":"Asia","South Korea":"Asia","Sri Lanka":"Asia","Syria":"Asia","Taiwan":"Asia","Tajikistan":"Asia","Thailand":"Asia","Timor-Leste":"Asia","Turkey":"Asia","Turkmenistan":"Asia","United Arab Emirates":"Asia","Uzbekistan":"Asia","Vietnam":"Asia","Yemen":"Asia",
    "Albania":"Europe","Andorra":"Europe","Austria":"Europe","Belarus":"Europe","Belgium":"Europe","Bosnia and Herzegovina":"Europe","Bulgaria":"Europe","Croatia":"Europe","Czechia":"Europe","Denmark":"Europe","Estonia":"Europe","Finland":"Europe","France":"Europe","Germany":"Europe","Greece":"Europe","Hungary":"Europe","Iceland":"Europe","Ireland":"Europe","Italy":"Europe","Kosovo":"Europe","Latvia":"Europe","Liechtenstein":"Europe","Lithuania":"Europe","Luxembourg":"Europe","Malta":"Europe","Moldova":"Europe","Monaco":"Europe","Montenegro":"Europe","Netherlands":"Europe","North Macedonia":"Europe","Norway":"Europe","Poland":"Europe","Portugal":"Europe","Romania":"Europe","Russia":"Europe","San Marino":"Europe","Serbia":"Europe","Slovakia":"Europe","Slovenia":"Europe","Spain":"Europe","Sweden":"Europe","Switzerland":"Europe","Ukraine":"Europe","United Kingdom":"Europe","Vatican City":"Europe",
    "Antigua and Barbuda":"North America","Bahamas":"North America","Barbados":"North America","Belize":"North America","Canada":"North America","Costa Rica":"North America","Cuba":"North America","Dominica":"North America","Dominican Republic":"North America","El Salvador":"North America","Grenada":"North America","Guatemala":"North America","Haiti":"North America","Honduras":"North America","Jamaica":"North America","Mexico":"North America","Nicaragua":"North America","Panama":"North America","Puerto Rico":"North America","Saint Kitts and Nevis":"North America","Saint Lucia":"North America","Trinidad and Tobago":"North America","United States":"North America",
    "Argentina":"South America","Bolivia":"South America","Brazil":"South America","Chile":"South America","Colombia":"South America","Ecuador":"South America","Guyana":"South America","Paraguay":"South America","Peru":"South America","Suriname":"South America","Uruguay":"South America","Venezuela":"South America",
    "Australia":"Oceania","Fiji":"Oceania","Kiribati":"Oceania","Marshall Islands":"Oceania","Micronesia":"Oceania","Nauru":"Oceania","New Zealand":"Oceania","Palau":"Oceania","Papua New Guinea":"Oceania","Samoa":"Oceania","Solomon Islands":"Oceania","Tonga":"Oceania","Tuvalu":"Oceania","Vanuatu":"Oceania",
    "Guadeloupe":"North America","Greenland":"North America","Mayotte":"Africa","French Guiana":"South America","Svalbard":"Europe","New Caledonia":"Oceania","Gaza Strip":"Asia","West Bank":"Asia","Antarctica":"Antarctica","R\u00e9union":"Africa",
}

# region values recognised in eclipse_metadata.tsv (post-geonorm)
REGION_SET = set(CONTINENT.values())

CONTINENT_COLORS = {
    "Africa": "#f59e0b", "Asia": "#dc2626", "Europe": "#3b82f6",
    "North America": "#10b981", "South America": "#8b5cf6",
    "Oceania": "#06b6d4", "Antarctica": "#78716c", "Other": "#94a3b8",
}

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
    "Ivory Coast": (7.54, -5.55), "C\u00f4te d'Ivoire": (7.54, -5.55), "Liberia": (6.43, -9.43),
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
    "Guadeloupe": (16.24, -61.53), "Mayotte": (-12.83, 45.17),
    "French Guiana": (3.93, -53.13), "Greenland": (71.71, -42.60),
    "Svalbard": (77.87, 20.97), "New Caledonia": (-20.90, 165.62),
    "Gaza Strip": (31.38, 34.34), "West Bank": (31.95, 35.30),
    "Antarctica": (-75.25, -0.07), "R\u00e9union": (-21.11, 55.53),
}


# ===========================================================================
# SOURCE CATEGORY SUPER-GROUPS (8 epidemiological classes)
# ===========================================================================
SUPER_GROUP_COLORS = {
    "Invasive":          "#dc2626",
    "Respiratory":       "#ea580c",
    "Urinary":           "#f59e0b",
    "Wound/Soft tissue": "#f97316",
    "GI/Hepatic":        "#8b5cf6",
    "Surveillance":      "#3b82f6",
    "Environmental":     "#10b981",
    "Food/Animal":       "#06b6d4",
    "Lab":               "#94a3b8",
    "Other":             "#cbd5e1",
}

SEVERE_CLINICAL = {"Invasive", "Respiratory"}


def classify_source(s):
    s = (s or "").lower().strip()
    if not s or s in ("--", "-", "na", "nd", "none", "not applicable"):
        return "Other"
    if any(k in s for k in ["rectal", "perianal", "stool screen"]):
        return "Surveillance"
    if any(k in s for k in ["blood", "bacterem", "septic", "septicaem",
                             "csf", "mening", "cerebro", "spinal", "sterile site"]):
        return "Invasive"
    if any(k in s for k in ["urine", "urin", "bladder", "uro", "catheter", "device", "foley"]):
        return "Urinary"
    if any(k in s for k in ["sputum", "respirat", "bronch", "tracheal", "lung", "pneumon",
                             "bal", "aspirat", "throat", "nasal", "nose", "oral", "mouth"]):
        return "Respiratory"
    if any(k in s for k in ["wound", "skin", "abscess", "soft tissue", "ulcer", "burn", "surgical"]):
        return "Wound/Soft tissue"
    if any(k in s for k in ["liver", "hepat", "bile", "biliary", "gallbladder",
                             "intra-abdominal", "intraabdominal", "peritoneal", "ascites",
                             "stool", "faeces", "feces", "gastro", "gut", "intestin",
                             "colon", "ileum", "spleen", "cholang"]):
        return "GI/Hepatic"
    if any(k in s for k in ["surveillance", "screen", "carriage", "coloniz", "colonis", "swab"]):
        return "Surveillance"
    if any(k in s for k in ["environment", "hospital", "surface", "water", "soil", "air",
                             "waste", "contaminat"]):
        return "Environmental"
    if any(k in s for k in ["food", "meat", "poultry", "milk", "produce", "vegetable",
                             "dairy", "animal", "livestock", "cattle", "pig", "swine",
                             "chicken", "dog", "cat", "fish"]):
        return "Food/Animal"
    if any(k in s for k in ["culture", "lab", "isolate", "reference", "strain collect"]):
        return "Lab"
    return "Other"


# ===========================================================================
# VALUE REPAIR -- defensive parsing of enriched columns
#
# The enrichment manifest pass still leaves occasional glued cells
# (e.g. sequencing_tech = "Illumina MiSeqGCF_000738875.1-RS_2025_06_02").
# Trim glue at known boundaries and range-validate every numeric so a bad
# cell degrades to NA instead of poisoning a whole chart.
# ===========================================================================
import re

GLUE_ACC_RE = re.compile(r"GC[AF]_\d+\.\d+.*$")

GLUE_NAME_RE = re.compile(r"Escherichia coli\s*\d+\s*$")


def trim_tech(s):
    s = (s or "").strip()
    if not s or s == NA:
        return ""
    s = GLUE_ACC_RE.sub("", s).strip(" ;,")
    return s


def _num(s, lo=None, hi=None, integer=False):
    s = ("" if s is None else str(s)).strip().replace(",", "")
    if not s or s == NA:
        return None
    try:
        v = float(s)
    except ValueError:
        m = re.search(r"\d+(?:\.\d+)?", s)
        if not m:
            return None
        v = float(m.group())
    if (lo is not None and v < lo) or (hi is not None and v > hi):
        return None
    return int(v) if integer else v


def _txt(r, key):
    v = (r.get(key) or "").strip()
    if not v or v == NA:
        return ""
    return GLUE_NAME_RE.sub("", v).strip()


# ===========================================================================
# LOAD
# ===========================================================================
def load_metadata(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            src     = (r.get("source")     or "").strip()
            src_raw = (r.get("source_raw") or "").strip() or src
            lvl     = (r.get("assembly_level") or "").strip()
            cty     = (r.get("country") or "").strip()
            reg     = (r.get("region")  or "").strip()
            # continent: geonorm-normalised region column first, gazetteer
            # lookup as fallback for the rare unnormalised country
            if reg in REGION_SET:
                con = reg
            elif cty:
                con = CONTINENT.get(cty, "Unknown")
            else:
                con = "Unknown"
            rows.append({
                "a":    (r.get("accession") or "").strip(),
                "con":  con,
                "c":    cty,
                "s":    src,
                "sr":   src_raw,
                "g":    classify_source(src or src_raw),
                "h":    _txt(r, "host"),
                "y":    (r.get("year")      or "").strip(),
                "t":    _txt(r, "strain"),
                "sub":  (r.get("submitter") or "").strip(),
                "bs":   (r.get("biosample")  or "").strip(),
                "bp":   (r.get("bioproject") or "").strip(),
                "q":    lvl,
                "gl":   _num(r.get("total_length"), 1e5, 3e7, integer=True),
                "ct":   _num(r.get("n_contigs"), 1, 1e5, integer=True),
                "n50":  _num(r.get("contig_n50"), 1, 2e8, integer=True),
                "gc":   _num(r.get("gc_percent"), 40, 75),
                "cm":   _num(r.get("checkm_completeness"), 0, 100),
                "cx":   _num(r.get("checkm_contamination"), 0, 100),
                "tech": trim_tech(r.get("sequencing_tech")),
            })
    return rows


def clean_year(y, y_min=1900, y_max=None):
    if y_max is None:
        y_max = datetime.now().year
    if not y or not str(y).isdigit():
        return None
    yi = int(y)
    return yi if y_min <= yi <= y_max else None


# ===========================================================================
# AGGREGATE
# ===========================================================================
def build_data(rows):
    total = len(rows)

    country_c = Counter(r["c"] for r in rows if r["c"] and r["c"] != NA)
    source_c  = Counter(r["s"] for r in rows if r["s"] and r["s"] != NA)
    super_c   = Counter(r["g"] for r in rows if r["g"])
    host_c    = Counter(r["h"] for r in rows if r["h"] and r["h"] != NA)
    assembly_c = Counter(r["q"] for r in rows if r["q"] and r["q"] != NA)
    tech_c     = Counter(r["tech"] for r in rows if r["tech"])
    continents_with_row = Counter(r["con"] for r in rows
                                  if r["con"] not in ("Unknown", ""))

    year_c   = Counter()
    decade_c = Counter()
    n_year = 0
    for r in rows:
        yi = clean_year(r["y"])
        if yi is not None:
            year_c[str(yi)] += 1
            decade_c[str((yi // 10) * 10) + "s"] += 1
            n_year += 1

    # continent per country: region value observed across its rows
    country_cont = {}
    for r in rows:
        if r["c"] and r["con"] not in ("Unknown", "") \
                and r["c"] not in country_cont:
            country_cont[r["c"]] = r["con"]
    continent_c = Counter()
    for c, n in country_c.items():
        continent_c[country_cont.get(c, "Other")] += n

    severe_count = sum(n for s, n in super_c.items() if s in SEVERE_CLINICAL)
    severe_pct   = round(severe_count / total * 100, 1) if total else 0.0

    n_country = sum(country_c.values())
    n_source  = sum(source_c.values())
    n_host    = sum(host_c.values())
    n_assembly = sum(assembly_c.values())
    n_checkm   = sum(1 for r in rows if r["cm"] is not None)
    n_contam   = sum(1 for r in rows if r["cx"] is not None)
    n_complete = sum(n for a, n in assembly_c.items() if "complete" in a.lower())

    heat_cs = defaultdict(Counter)
    for r in rows:
        if r["c"] and r["s"] and r["c"] != NA and r["s"] != NA:
            heat_cs[r["c"]][r["s"]] += 1
    top_countries_heat = [k for k, _ in country_c.most_common(15)]
    top_sources_heat   = [k for k, _ in source_c.most_common(10)]
    heatmap = {
        "rows": top_countries_heat,
        "cols": top_sources_heat,
        "data": [[heat_cs.get(c, {}).get(s, 0) for s in top_sources_heat]
                 for c in top_countries_heat],
    }

    # SAURUS-style enriched country table
    country_src  = defaultdict(Counter)
    country_host = defaultdict(Counter)
    country_year = defaultdict(list)
    for r in rows:
        c = r["c"]
        if not c or c == NA:
            continue
        if r["s"] and r["s"] != NA:
            country_src[c][r["s"]] += 1
        if r["h"] and r["h"] != NA:
            country_host[c][r["h"]] += 1
        yi = clean_year(r["y"])
        if yi is not None:
            country_year[c].append(yi)

    country_table = []
    for c, n in country_c.most_common():
        ys = country_year.get(c, [])
        _top_host = country_host[c].most_common(1)
        country_table.append({
            "country":    c,
            "continent":  country_cont.get(c, "Other"),
            "count":      n,
            "pct":        round(n / total * 100, 2) if total else 0,
            "top_source": country_src[c].most_common(1)[0][0] if country_src[c] else NA,
            "top_host":   _top_host[0][0] if _top_host else NA,
            "top_host_count": _top_host[0][1] if _top_host else 0,
            "year_min":   min(ys) if ys else None,
            "year_max":   max(ys) if ys else None,
        })

    # Country markers for map
    markers, skipped = [], []
    for c, n in country_c.most_common():
        if c in COUNTRY_CENTROIDS:
            lat, lng = COUNTRY_CENTROIDS[c]
            markers.append({
                "country": c, "count": n, "lat": lat, "lng": lng,
                "continent": country_cont.get(c, "Other"),
            })
        else:
            skipped.append(c)

    years_sorted = sorted(int(y) for y in year_c)
    year_min = years_sorted[0]  if years_sorted else None
    year_max = years_sorted[-1] if years_sorted else None

    stats = {
        "total":          total,
        "countries":      len(country_c),
        "sources":        len(source_c),
        "super_groups":   len(super_c),
        "hosts":          len(host_c),
        "continents":     len([k for k in continents_with_row if k != "Other"]),
        "year_min":       year_min,
        "year_max":       year_max,
        "severe_count":   severe_count,
        "severe_pct":     severe_pct,
        "invasive_count": super_c.get("Invasive", 0),
        "invasive_pct":   round(super_c.get("Invasive", 0) / total * 100, 1) if total else 0,
        "urinary_count":  super_c.get("Urinary", 0),
        "urinary_pct":    round(super_c.get("Urinary", 0) / total * 100, 1) if total else 0,
        "hepatic_count":  super_c.get("GI/Hepatic", 0),
        "hepatic_pct":    round(super_c.get("GI/Hepatic", 0) / total * 100, 1) if total else 0,
        "country_pct":    round(n_country / total * 100, 1) if total else 0,
        "source_pct":     round(n_source / total * 100, 1) if total else 0,
        "host_pct":       round(n_host / total * 100, 1) if total else 0,
        "year_pct":       round(n_year / total * 100, 1) if total else 0,
        "assembly_pct":   round(n_assembly / total * 100, 1) if total else 0,
        "complete_count": n_complete,
        "complete_pct":   round(n_complete / total * 100, 1) if total else 0,
        "checkm_pct":     round(n_checkm / total * 100, 1) if total else 0,
        "contam_pct":     round(n_contam / total * 100, 1) if total else 0,
        "map_skipped":    len(skipped),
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
        "assembly_dist":  [{"label": k, "count": v} for k, v in assembly_c.most_common()],
        "tech_top":       [{"label": k, "count": v} for k, v in tech_c.most_common(12)],
        "country_markers": markers,
        "heatmap":        heatmap,
        "country_table":  country_table,
        "country_all":    [{"label": k, "count": v} for k, v in
                           sorted(country_c.items(), key=lambda x: x[0].lower())],
        "source_all":     [{"label": k, "count": v} for k, v in
                           sorted(source_c.items(), key=lambda x: x[0].lower())],
        "host_all":       [{"label": k, "count": v} for k, v in
                           sorted(host_c.items(), key=lambda x: x[0].lower())],
        "super_all":      [{"label": k, "count": v} for k, v in
                           sorted(super_c.items(), key=lambda x: x[0].lower())],
    }
    return stats, data


def build_genomes_json(rows):
    out = []
    for r in rows:
        out.append({
            "a":  r["a"] or NA,
            "con": r["con"] or "Unknown",
            "c":  r["c"] or NA,
            "s":  r["s"] or NA,
            "sr": r["sr"] or NA,
            "g":  r["g"],
            "h":  r["h"] or NA,
            "y":  r["y"] or NA,
            "t":  r["t"] or NA,
            "sub": r["sub"] or NA,
            "bs": r["bs"] or NA,
            "bp": r["bp"] or NA,
            "q":  r["q"] or NA,
            "gl": r["gl"] if r["gl"] is not None else NA,
            "ct": r["ct"] if r["ct"] is not None else NA,
            "n50": r["n50"] if r["n50"] is not None else NA,
            "gc": r["gc"] if r["gc"] is not None else NA,
            "cm": r["cm"] if r["cm"] is not None else NA,
            "cx": r["cx"] if r["cx"] is not None else NA,
            "tech": r["tech"] or NA,
        })
    return out


# ===========================================================================
# JS
# ===========================================================================
JS = r"""
"use strict";

const STATS = __STATS__;
const DATA = __DATA__;
const CONTINENT_COLORS = __CONTINENT_COLORS__;
const SUPER_COLORS = __SUPER_COLORS__;
const ACCENT = '__ACCENT__';
const GENOMES_URL = '__GENOMES_URL__';

const RT_COLUMNS = [
    ['a','Accession',false],
    ['con','Continent',true],
    ['c','Country',false],
    ['s','Source',false],
    ['sr','Source (raw)',false],
    ['g','Category',false],
    ['h','Host',false],
    ['y','Year',false],
    ['t','Strain',true],
    ['sub','Submitter',true],
    ['bs','BioSample',true],
    ['bp','BioProject',true],
    ['q','Assembly',true],
    ['gl','Size (bp)',true],
    ['ct','Contigs',true],
    ['n50','Contig N50',true],
    ['gc','GC %',true],
    ['cm','CheckM %',true],
    ['cx','Contamination',true],
    ['tech','Seq tech',true],
];
const RT_NUMERIC = new Set(['y','gl','ct','n50','gc','cm','cx']);
const OPTIONAL_DEFAULT_HIDDEN = new Set(['t','sub','bs','bp','q','gl','ct','n50','gc','cm','cx','tech']);
const EXPORT_NAMES = {
    a:'accession', con:'continent', c:'country', s:'source', sr:'source_raw',
    g:'category', h:'host', y:'year', t:'strain', sub:'submitter',
    bs:'biosample', bp:'bioproject', q:'assembly_level',
    gl:'total_length', ct:'n_contigs', n50:'contig_n50', gc:'gc_percent',
    cm:'checkm_completeness', cx:'checkm_contamination', tech:'sequencing_tech',
};
const COL_STORE_KEY = 'eclipse_geo_cols_v1';
const NA = '\u2014';

const FIELD_KEY = { continent:'con', country:'c', source:'s', category:'g',
                    host:'h', assembly:'q' };
const FILTER_LABEL = { continent:'Continent', country:'Country', source:'Source',
                       category:'Category', host:'Host', assembly:'Assembly' };
const CTLS = ['continent','country','source','category','host','assembly'];

let GENOMES = [];
let genomesLoaded = false;
let genomesLoading = false;   // v0.5.1: true while chunks are streaming in
let renderPending = false;    // v0.5.1: a render was asked for during loading
let charts = {};
let mapObj = null;
let mapBubbles = [];

let state = { continent:'', country:'', source:'', category:'', host:'',
              assembly:'', yearMin:null, yearMax:null };

const RT = { page:1, pageSize:100, filtered:[], selected:new Set(),
             sort:{ key:'a', asc:true }, scope:'filtered', q:'' };

function loadHiddenCols() {
    try {
        const raw = JSON.parse(localStorage.getItem(COL_STORE_KEY));
        if (Array.isArray(raw)) return new Set(raw);
    } catch (e) {}
    return new Set(OPTIONAL_DEFAULT_HIDDEN);
}
let hiddenCols = loadHiddenCols();

function saveHiddenCols() {
    try { localStorage.setItem(COL_STORE_KEY, JSON.stringify([...hiddenCols])); } catch (e) {}
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// HELPERS
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;')
        .replace(/"/g,'&quot;').replace(/'/g,'&#39;');
}

function download(filename, content, mime) {
    const blob = new Blob([content], { type: mime });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 400);
}

function destroy(id) { if (charts[id]) { charts[id].destroy(); delete charts[id]; } }

function statCard(value, label, highlight) {
    return '<div class="stat-card' + (highlight ? ' highlight' : '') + '">' +
        '<div class="value">' + value + '</div>' +
        '<div class="label">' + esc(label) + '</div></div>';
}

function renderStats() {
    const yr = (STATS.year_min ? STATS.year_min + '\u2013' + STATS.year_max : NA);
    document.getElementById('stat-row').innerHTML =
        statCard(STATS.total.toLocaleString(), 'Genomes', true) +
        statCard(STATS.countries, 'Countries') +
        statCard(STATS.continents, 'Continents') +
        statCard(STATS.severe_pct + '%', 'Severe clinical') +
        statCard(STATS.complete_count.toLocaleString(), 'Complete genomes') +
        statCard(STATS.checkm_pct + '%', 'CheckM coverage') +
        statCard(yr, 'Year range') +
        statCard(STATS.map_skipped, 'Map unpinned');
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// URL HASH \u2014 shareable filter views (#continent=Africa&country=Kenya)
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
const HASH_KEYS = { continent:'continent', country:'country', source:'source',
                    category:'category', host:'host', assembly:'assembly',
                    y1:'yearMin', y2:'yearMax', q:'_search' };

function applyHash() {
    const params = new URLSearchParams(location.hash.slice(1));
    for (const [hk, st] of Object.entries(HASH_KEYS)) {
        const v = params.get(hk);
        if (v == null) continue;
        if (st === '_search') { RT.q = v; continue; }
        if (st === 'yearMin' || st === 'yearMax') {
            const n = parseInt(v, 10);
            if (!isNaN(n)) state[st] = n;
        } else state[st] = v;
    }
}

function updateHash() {
    const params = new URLSearchParams();
    if (state.continent) params.set('continent', state.continent);
    if (state.country)   params.set('country', state.country);
    if (state.source)    params.set('source', state.source);
    if (state.category)  params.set('category', state.category);
    if (state.host)      params.set('host', state.host);
    if (state.assembly)  params.set('assembly', state.assembly);
    if (state.yearMin != null) params.set('y1', state.yearMin);
    if (state.yearMax != null) params.set('y2', state.yearMax);
    if (RT.q)            params.set('q', RT.q);
    const h = params.toString();
    history.replaceState(null, '', location.pathname + location.search + (h ? '#' + h : ''));
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// FILTERS
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// ---- SEARCHABLE FILTER COMBOS (type-to-filter for long dropdowns) ----
const COMBO_PLACEHOLDER = { continent:'All continents', country:'All countries',
    source:'All sources', category:'All categories', host:'All hosts',
    assembly:'All assemblies' };
const COMBO_CACHE = {};

function comboItems(field) {
    if (COMBO_CACHE[field]) return COMBO_CACHE[field];
    let items = [];
    if (field === 'continent')      items = DATA.continent_dist.filter(x => x.label !== 'Unknown');
    else if (field === 'country')   items = DATA.country_all;
    else if (field === 'source')    items = DATA.source_all;
    else if (field === 'category')  items = DATA.super_all;
    else if (field === 'host')      items = DATA.host_all;
    else if (field === 'assembly')  items = DATA.assembly_dist;
    COMBO_CACHE[field] = items;
    return items;
}

function closeCombos(except) {
    document.querySelectorAll('.combo.open').forEach(c => {
        if (c !== except) c.classList.remove('open');
    });
}

function comboSet(field, value) {
    state[field] = value;
    RT.page = 1;
    render();
}

function setupCombo(select, field) {
    if (!select) return;
    const items = comboItems(field);
    const wrap = document.createElement('div');
    wrap.className = 'combo';
    wrap.dataset.field = field;
    const input = document.createElement('input');
    input.type = 'text';
    input.className = 'combo-input';
    input.placeholder = COMBO_PLACEHOLDER[field] || 'All';
    input.autocomplete = 'off';
    input.spellcheck = false;
    const list = document.createElement('div');
    list.className = 'combo-list';
    wrap.appendChild(input);
    wrap.appendChild(list);
    select.parentNode.replaceChild(wrap, select);

    let active = -1;
    const visible = q => {
        const s = (q || '').trim().toLowerCase();
        const base = s ? items.filter(x => x.label.toLowerCase().includes(s)) : items;
        return base.slice(0, 60);
    };

    const drawList = q => {
        const vis = visible(q);
        if (!vis.length) {
            list.innerHTML = '<div class="combo-empty">No match -- clear the text to see all</div>';
            return;
        }
        list.innerHTML = vis.map((x, i) =>
            '<div class="combo-item' + (i === active ? ' active' : '') +
            '" data-v="' + esc(x.label) + '"><span>' + esc(x.label) +
            '</span><span class="n">' + x.count.toLocaleString() + '</span></div>').join('');
        list.querySelectorAll('.combo-item').forEach(el => {
            el.addEventListener('mousedown', ev => {
                ev.preventDefault();
                input.value = el.dataset.v;
                wrap.classList.remove('open');
                comboSet(field, el.dataset.v);
            });
        });
    };

    input.addEventListener('focus', () => {
        active = -1; drawList(input.value); wrap.classList.add('open');
    });
    input.addEventListener('input', () => {
        active = -1; drawList(input.value); wrap.classList.add('open');
    });
    input.addEventListener('keydown', e => {
        if (e.key === 'Escape') { wrap.classList.remove('open'); input.blur(); return; }
        if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
            e.preventDefault();
            const vis = visible(input.value);
            if (!vis.length) return;
            active = e.key === 'ArrowDown'
                ? Math.min(vis.length - 1, active + 1)
                : Math.max(0, active - 1);
            drawList(input.value);
            return;
        }
        if (e.key === 'Enter') {
            e.preventDefault();
            const vis = visible(input.value);
            if (!vis.length) return;
            const pick = (active >= 0 && vis[active]) ? vis[active] : vis[0];
            input.value = pick.label;
            wrap.classList.remove('open');
            comboSet(field, pick.label);
        }
    });
    input.addEventListener('blur', () => {
        setTimeout(() => {
            wrap.classList.remove('open');
            const v = input.value.trim();
            if (!v) {
                if (state[field]) comboSet(field, '');
            } else if (!items.some(x => x.label === v)) {
                input.value = state[field] || '';
            }
        }, 120);
    });
}

function syncCombos() {
    document.querySelectorAll('.combo').forEach(w => {
        const input = w.querySelector('.combo-input');
        if (input) input.value = state[w.dataset.field] || '';
    });
}

function buildFilters() {
    ['flt','rt'].forEach(p => {
        CTLS.forEach(f => {
            setupCombo(document.getElementById(p + '-' + f), f);
        });
    });
    ['flt','rt'].forEach(p => {
        ['y1','y2'].forEach(k => {
            const el = document.getElementById(p + '-' + k);
            if (el) el.addEventListener('input', () => {
                const v = parseInt(el.value, 10);
                state[k === 'y1' ? 'yearMin' : 'yearMax'] = isNaN(v) ? null : v;
                RT.page = 1;
                render();
            });
        });
    });
}

function syncFilterUI() {
    syncCombos();
    ['flt','rt'].forEach(p => {
        const y1 = document.getElementById(p + '-y1');
        const y2 = document.getElementById(p + '-y2');
        if (y1) y1.value = state.yearMin == null ? '' : state.yearMin;
        if (y2) y2.value = state.yearMax == null ? '' : state.yearMax;
    });
}

function matchFilters(r) {
    for (const f of CTLS) {
        const want = state[f];
        if (!want) continue;
        const have = r[FIELD_KEY[f]] == null ? '' : String(r[FIELD_KEY[f]]);
        if (have !== want) return false;
    }
    if (state.yearMin != null || state.yearMax != null) {
        const y = parseInt(r.y, 10);
        if (isNaN(y)) return false;
        if (state.yearMin != null && y < state.yearMin) return false;
        if (state.yearMax != null && y > state.yearMax) return false;
    }
    return true;
}

function getFiltered() {
    const tokens = RT.q.trim().toLowerCase().split(/\s+/).filter(Boolean);
    let rows = GENOMES.filter(matchFilters);
    if (tokens.length) {
        rows = rows.filter(r => {
            const hay = (r._txt || (r._txt = RT_COLUMNS.map(c => String(r[c[0]] == null ? '' : r[c[0]])).join(' ').toLowerCase()));
            return tokens.every(t => hay.includes(t));
        });
    }
    return rows;
}

function anyFilterActive() {
    return CTLS.some(f => state[f]) ||
        state.yearMin != null || state.yearMax != null || !!RT.q.trim();
}

function clearAllFilters() {
    state.continent = ''; state.country = ''; state.source = '';
    state.category = ''; state.host = ''; state.assembly = '';
    state.yearMin = null; state.yearMax = null;
    RT.q = ''; RT.page = 1;
    const s = document.getElementById('rt-search');
    if (s) s.value = '';
    render();
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// CHIPS
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
function chipList() {
    const chips = [];
    CTLS.forEach(f => { if (state[f]) chips.push([f, FILTER_LABEL[f] + ': ' + state[f]]); });
    if (state.yearMin != null) chips.push(['yearMin', 'From ' + state.yearMin]);
    if (state.yearMax != null) chips.push(['yearMax', 'To ' + state.yearMax]);
    if (RT.q.trim()) chips.push(['_search', 'Search: "' + RT.q.trim() + '"']);
    return chips;
}

function renderChips() {
    const chips = chipList();
    const html = chips.map(([key, label]) =>
        '<span class="chip">' + esc(label) +
        '<button data-key="' + key + '" title="Remove">&times;</button></span>').join('');
    ['filter-chips','rt-chips'].forEach(id => {
        const el = document.getElementById(id);
        if (el) el.innerHTML = html;
    });
    document.querySelectorAll('.chip button').forEach(b => b.addEventListener('click', () => {
        const k = b.dataset.key;
        if (k === '_search') { RT.q = ''; const s = document.getElementById('rt-search'); if (s) s.value = ''; }
        else if (k === 'yearMin') state.yearMin = null;
        else if (k === 'yearMax') state.yearMax = null;
        else state[k] = '';
        RT.page = 1;
        render();
    }));
    ['flt-clear','rt-clear'].forEach(id => {
        const el = document.getElementById(id);
        if (el) el.disabled = !anyFilterActive();
    });
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// SNAPSHOT NARRATION
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
function renderSnapshot(pre) {
    const parts = [];
    const n = DATA.continent_dist.reduce((a, x) => a + (x.label === 'Unknown' ? 0 : x.count), 0);
    parts.push('This collection holds <strong>' + STATS.total.toLocaleString() +
        '</strong> <em>Escherichia coli</em> genomes from <strong>' + STATS.countries +
        '</strong> countries across <strong>' + STATS.continents + '</strong> continents' +
        (STATS.year_min ? ' (' + STATS.year_min + '\u2013' + STATS.year_max + ')' : '') +
        '. <strong>' + n.toLocaleString() + '</strong> carry a mappable country of origin.');
    if (anyFilterActive()) {
        // v0.5.2 perf: reuse the caller's filtered array -- one pass for
        // the count + country set instead of three extra full-array scans.
        const list = pre || getFiltered();
        const m = list.length;
        const seenC = new Set();
        for (let i = 0; i < list.length; i++) {
            const c = list[i].c;
            if (c && c !== NA) seenC.add(c);
        }
        const countries = seenC.size;
        parts.push('With the current filters: <strong>' + m.toLocaleString() +
            '</strong> genomes (' + (STATS.total ? (m / STATS.total * 100).toFixed(1) : 0) +
            '%) from <strong>' + countries + '</strong> countries \u2014 export them below.');
        if (state.continent) {
            const cont = DATA.continent_dist.find(x => x.label === state.continent);
            if (cont) parts.push('The <strong>' + esc(state.continent) +
                '</strong> share of the dataset is ' + cont.count.toLocaleString() + ' genomes in total.');
        }
    }
    parts.push('<strong>' + STATS.severe_count.toLocaleString() + '</strong> genomes (' +
        STATS.severe_pct + '%) come from severe clinical sites (invasive or respiratory),' +
        ' including <strong>' + STATS.invasive_count.toLocaleString() +
        '</strong> invasive (' + STATS.invasive_pct + '%) \u2014 bacteraemia and ' +
        'meningitis isolates \u2014 and <strong>' + STATS.urinary_count.toLocaleString() +
        '</strong> urinary (' + STATS.urinary_pct + '%), the ExPEC signature.');
    document.getElementById('snapshot').innerHTML =
        '<div class="snap-title">\uD83D\uDD2C Dataset snapshot</div>' +
        '<div class="snap-body">' + parts.join(' ') + '</div>';
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// WORLD MAP
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
function styleBubbles() {
    mapBubbles.forEach(({ bubble, continent }) => {
        const active = !state.continent || state.continent === continent;
        bubble.setStyle({ fillOpacity: active ? 0.65 : 0.10, opacity: active ? 0.9 : 0.25 });
    });
}

function renderWorldMap(markers) {
    const el = document.getElementById('worldmap');
    if (!el) return;
    if (typeof L === 'undefined') {
        el.innerHTML = '<div style="padding:40px;text-align:center;color:#64748b;">'
            + '\u26A0\uFE0F Map requires Leaflet (CDN). Check internet connection and reload.</div>';
        return;
    }
    mapObj = L.map(el, { worldCopyJump: true, scrollWheelZoom: false })
        .setView([20, 0], 2);
    L.tileLayer('https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png', {
        attribution: '&copy; OpenStreetMap', maxZoom: 8, minZoom: 2,
    }).addTo(mapObj);

    const maxCount = Math.max(1, ...markers.map(m => m.count));
    const scale = Math.sqrt(maxCount);
    markers.forEach(m => {
        const color = CONTINENT_COLORS[m.continent] || '#94a3b8';
        const rad = Math.max(3, (Math.sqrt(m.count) / scale) * 34);
        const bubble = L.circleMarker([m.lat, m.lng], {
            radius: rad, fillColor: color, color: '#ffffff',
            weight: 1.5, fillOpacity: 0.65, opacity: 0.9,
        })
        .bindPopup(
            '<b>' + esc(m.country) + '</b><br>' +
            '<span style="color:#64748b;font-size:0.9em;">' + esc(m.continent) + '</span><br>' +
            '<strong style="color:' + ACCENT + ';font-size:1.1em;">' + m.count.toLocaleString() + '</strong> genomes'
        )
        .addTo(mapObj);
        bubble.on('click', () => {
            state.country = m.country;
            RT.page = 1;
            render();
        });
        mapBubbles.push({ bubble, continent: m.continent });
    });

    const legendEl = document.getElementById('map-legend');
    if (legendEl) {
        const seen = {};
        markers.forEach(m => { seen[m.continent] = (seen[m.continent] || 0) + m.count; });
        legendEl.innerHTML = Object.entries(seen).sort((a, b) => b[1] - a[1]).map(([cont, cnt]) =>
            '<span class="item clickable" data-cont="' + esc(cont) + '" title="Filter by ' + esc(cont) + '">' +
            '<span class="dot" style="background:' + (CONTINENT_COLORS[cont] || '#94a3b8') + ';"></span>' +
            esc(cont) + ' (' + cnt.toLocaleString() + ')</span>'
        ).join('');
        legendEl.querySelectorAll('.item').forEach(it => {
            it.addEventListener('click', () => {
                state.continent = (state.continent === it.dataset.cont) ? '' : it.dataset.cont;
                RT.page = 1;
                render();
            });
        });
    }
}


// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// COLUMN PANEL (\u2699 Columns toggle)
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
function visibleCols() {
    return RT_COLUMNS.filter(c => !c[2] || !hiddenCols.has(c[0]));
}

function buildColPanel() {
    const panel = document.getElementById('col-panel');
    if (!panel) return;
    panel.innerHTML = '<div class="col-panel-head">Optional columns</div>' +
        RT_COLUMNS.filter(c => c[2]).map(c =>
            '<label class="col-check"><input type="checkbox" data-key="' + c[0] + '"' +
            (hiddenCols.has(c[0]) ? '' : ' checked') + '> ' + esc(c[1]) + '</label>'
        ).join('') +
        '<div class="col-panel-foot">' +
        '<button id="col-show-all">Show all</button>' +
        '<button id="col-reset">Reset</button></div>';
    panel.querySelectorAll('input[type=checkbox]').forEach(cb => {
        cb.addEventListener('change', () => {
            if (cb.checked) hiddenCols.delete(cb.dataset.key);
            else hiddenCols.add(cb.dataset.key);
            saveHiddenCols();
            rtRender();
        });
    });
    const showAll = document.getElementById('col-show-all');
    const reset = document.getElementById('col-reset');
    if (showAll) showAll.addEventListener('click', () => {
        hiddenCols.clear(); saveHiddenCols(); buildColPanel(); rtRender();
    });
    if (reset) reset.addEventListener('click', () => {
        hiddenCols = new Set(OPTIONAL_DEFAULT_HIDDEN);
        saveHiddenCols(); buildColPanel(); rtRender();
    });
}

function toggleColPanel(force) {
    const panel = document.getElementById('col-panel');
    if (!panel) return;
    const show = force != null ? force : !panel.classList.contains('open');
    panel.classList.toggle('open', show);
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// RETRIEVAL TABLE
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
function sortFiltered(rows) {
    const k = RT.sort.key, asc = RT.sort.asc;
    const numeric = RT_NUMERIC.has(k);
    const val = r => {
        const v = r[k];
        if (numeric) { const n = parseFloat(v); return isNaN(n) ? -Infinity : n; }
        return String(v == null ? '' : v).toLowerCase();
    };
    return rows.sort((x, y) => {
        const a = val(x), b = val(y);
        if (typeof a === 'number') return asc ? a - b : b - a;
        return asc ? a.localeCompare(b) : b.localeCompare(a);
    });
}

function cellHTML(c, r) {
    const k = c[0], v = r[k];
    const shown = (v == null || v === '' || v === NA) ? NA : v;
    if (k === 'a')
        return '<td class="acc"><a class="acc-link" target="_blank" rel="noopener" href="https://www.ncbi.nlm.nih.gov/datasets/genome/' + esc(r.a) + '">' + esc(r.a) + '</a></td>';
    if (k === 'g') {
        const sc = SUPER_COLORS[r.g] || '#cbd5e1';
        return '<td><span class="rt-super" style="background:' + sc + '22;color:' + sc + ';">' + esc(shown) + '</span></td>';
    }
    if (k === 'con') {
        const cc = CONTINENT_COLORS[r.con] || '#94a3b8';
        return '<td><span class="ct-pill" style="background:' + cc + '22;color:' + cc + ';">' + esc(shown) + '</span></td>';
    }
    if (k === 'sr') {
        const differs = r.sr && r.sr !== r.s && r.sr !== NA;
        return '<td class="meta' + (differs ? ' raw-source' : '') + '"' +
               (differs ? ' title="Raw BioSample: ' + esc(r.sr) + '"' : '') + '>' + esc(shown) + '</td>';
    }
    if (k === 'y')
        return '<td class="meta num">' + esc(shown) + '</td>';
    if (RT_NUMERIC.has(k))
        return '<td class="num">' + (typeof v === 'number' ? v.toLocaleString() : esc(shown)) + '</td>';
    return '<td class="meta" title="' + esc(shown) + '">' + esc(shown) + '</td>';
}

function rtHead() {
    const cols = visibleCols();
    const head = document.getElementById('rt-head');
    head.innerHTML = '<th class="checkbox-col"><input type="checkbox" id="rt-selall" title="Select all filtered"></th>' +
        cols.map(c =>
            '<th data-key="' + c[0] + '" class="sortable' +
            (RT.sort.key === c[0] ? ' sorted-' + (RT.sort.asc ? 'asc' : 'desc') : '') +
            (RT_NUMERIC.has(c[0]) ? '" style="text-align:right;">' : '">') +
            esc(c[1]) + '</th>').join('') +
        '<th>Copy</th>';
    head.querySelectorAll('th.sortable').forEach(th => th.addEventListener('click', () => {
        const k = th.dataset.key;
        if (RT.sort.key === k) RT.sort.asc = !RT.sort.asc;
        else { RT.sort.key = k; RT.sort.asc = RT_NUMERIC.has(k); }
        sortFiltered(RT.filtered); rtRender(RT.filtered);
    }));
    const selall = document.getElementById('rt-selall');
    if (selall) selall.addEventListener('change', () => {
        const pageRows = RT.filtered.slice((RT.page - 1) * RT.pageSize, RT.page * RT.pageSize);
        let changed = false;
        pageRows.forEach(r => {
            if (selall.checked) { if (!RT.selected.has(r.a)) { RT.selected.add(r.a); changed = true; } }
            else { if (RT.selected.delete(r.a)) changed = true; }
        });
        if (changed) { updateScope(); rtRender(RT.filtered); }
    });
}

function updateScope() {
    const sel = document.getElementById('rt-scope');
    if (!sel) return;
    if (RT.selected.size > 0) {
        sel.disabled = false;
        if (RT.scope === 'selected') return;
    } else {
        RT.scope = 'filtered';
        sel.value = 'filtered';
        sel.disabled = true;
    }
}

function rtRender(pre) {
    if (!genomesLoaded) {
        const span = RT_COLUMNS.length + 2;
        document.getElementById('rt-body').innerHTML =
            '<tr><td colspan="' + span + '" style="text-align:center;padding:40px;color:#94a3b8;">\u23F3 Loading genomes\u2026</td></tr>';
        return;
    }
    // v0.5.2 perf: a pre-filtered array from render() costs ONE scan +
    // ONE sort per filter selection, not one of each per call site.
    const filtered = pre || getFiltered();
    if (!pre) sortFiltered(filtered);
    RT.filtered = filtered;
    const total = filtered.length;
    const colCount = visibleCols().length + 2;
    const start = (RT.page - 1) * RT.pageSize;
    const slice = filtered.slice(start, start + RT.pageSize);
    const totalPages = Math.max(1, Math.ceil(total / RT.pageSize));
    if (RT.page > totalPages) { RT.page = totalPages; }

    const badge = document.getElementById('rt-match');
    if (badge) badge.innerHTML = '<strong>' + total.toLocaleString() + '</strong> genome' +
        (total === 1 ? '' : 's');

    rtHead();

    const tbody = document.getElementById('rt-body');
    if (!slice.length) {
        tbody.innerHTML = '<tr><td colspan="' + colCount + '" style="text-align:center;padding:40px;color:#94a3b8;">No genomes match</td></tr>';
        document.getElementById('rt-pagination').innerHTML = '';
        updateScope();
        document.getElementById('rt-counter').textContent = RT.selected.size + ' selected';
        return;
    }
    const allPageSelected = slice.every(r => RT.selected.has(r.a));
    const selall = document.getElementById('rt-selall');
    if (selall) selall.checked = allPageSelected;

    tbody.innerHTML = slice.map(r => {
        const checked = RT.selected.has(r.a) ? ' checked' : '';
        const selBg = RT.selected.has(r.a) ? ' class="selected"' : '';
        return '<tr' + selBg + '>' +
            '<td class="checkbox-col"><input type="checkbox" class="row-select" data-acc="' + esc(r.a) + '"' + checked + '></td>' +
            visibleCols().map(c => cellHTML(c, r)).join('') +
            '<td><button class="rt-copy" data-acc="' + esc(r.a) + '">\uD83D\uDCCB</button></td>' +
            '</tr>';
    }).join('');

    tbody.querySelectorAll('.row-select').forEach(cb => cb.addEventListener('change', () => {
        if (cb.checked) RT.selected.add(cb.dataset.acc);
        else RT.selected.delete(cb.dataset.acc);
        cb.closest('tr').classList.toggle('selected', cb.checked);
        updateScope();
        rtRender(RT.filtered);
    }));
    tbody.querySelectorAll('.rt-copy').forEach(b => b.addEventListener('click', () => {
        navigator.clipboard.writeText(b.dataset.acc);
        const o = b.textContent; b.textContent = '\u2713';
        setTimeout(() => b.textContent = o, 1200);
    }));

    document.getElementById('rt-counter').textContent = RT.selected.size + ' selected';
    document.getElementById('rt-pagination').innerHTML =
        '<button id="rt-prev"' + (RT.page === 1 ? ' disabled' : '') + '>\u2190 Prev</button>' +
        '<span class="info">Page ' + RT.page + ' / ' + totalPages + ' \u00B7 ' +
        total.toLocaleString() + ' rows</span>' +
        '<button id="rt-next"' + (RT.page < totalPages ? '' : ' disabled') + '>Next \u2192</button>' +
        '<label class="psize">Show <select id="rt-psize">' +
        ['50','100','500'].map(v => '<option value="' + v + '"' +
            (RT.pageSize === parseInt(v) ? ' selected' : '') + '>' + v + '</option>').join('') +
        '</select> per page</label>';

    const prev = document.getElementById('rt-prev');
    const next = document.getElementById('rt-next');
    const psz  = document.getElementById('rt-psize');
    if (prev) prev.addEventListener('click', () => { if (RT.page > 1) { RT.page--; rtRender(RT.filtered); }});
    if (next) next.addEventListener('click', () => { if (RT.page < totalPages) { RT.page++; rtRender(RT.filtered); }});
    if (psz)  psz.addEventListener('change', e => { RT.pageSize = parseInt(e.target.value); RT.page = 1; rtRender(RT.filtered); });

    document.querySelectorAll('.rt-btn').forEach(b => b.disabled = total === 0);
}


// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// EXPORT (scope- and column-aware)
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
function exportRows() {
    const rows = RT.filtered;
    if (RT.scope === 'selected' && RT.selected.size)
        return rows.filter(r => RT.selected.has(r.a));
    return rows;
}

function rtExport(fmt) {
    const rows = exportRows();
    if (!rows.length) return;
    const stamp = new Date().toISOString().slice(0,10);
    const scope = (RT.scope === 'selected' && RT.selected.size) ? '_selected' : '';
    const base = 'eclipse_metadata_' + stamp + scope;

    if (fmt === 'accessions') {
        download(base + '_accessions.txt', rows.map(r => r.a).join('\n'), 'text/plain');
        return;
    }
    if (fmt === 'biosamples' || fmt === 'bioprojects') {
        const key = fmt === 'biosamples' ? 'bs' : 'bp';
        const ids = [...new Set(rows.map(r => r[key]).filter(v => v && v !== NA))].sort();
        download(base + '_' + fmt + '.txt', ids.join('\n'), 'text/plain');
        return;
    }
    const cols = visibleCols().map(c => c[0]);
    const headers = cols.map(k => EXPORT_NAMES[k] || k);
    if (fmt === 'tsv' || fmt === 'csv') {
        const sep = fmt === 'tsv' ? '\t' : ',';
        const q = fmt === 'csv';
        const lines = [headers.map(h => q ? '"'+h+'"' : h).join(sep)];
        for (const r of rows) {
            const vals = cols.map(k => r[k]);
            lines.push(vals.map(v => {
                const s = String(v == null ? '' : v);
                if (q) return '"' + s.replace(/"/g,'""') + '"';
                return s.replace(/[\t\n]/g,' ');
            }).join(sep));
        }
        download(base + '.' + fmt, lines.join('\n'),
                 fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
    } else if (fmt === 'json') {
        const out = rows.map(r => {
            const o = {};
            cols.forEach(k => { o[EXPORT_NAMES[k] || k] = r[k]; });
            return o;
        });
        download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
    }
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// RENDER ORCHESTRATOR
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
let renderQueued = false;
function render() {
    if (genomesLoading) {
        // v0.5.1 freeze fix: never run getFiltered()/snapshot passes over a
        // PARTIAL genome array. Remember that a render is wanted; one
        // trailing render fires when the last chunk lands.
        renderPending = true;
        return;
    }
    // v0.5.2: coalesce renders into the next animation frame so the UI
    // (combo dropdown closing, checkbox tick, etc.) paints BEFORE the
    // heavy pass runs, and rapid filter touches collapse into ONE render.
    if (renderQueued) return;
    renderQueued = true;
    requestAnimationFrame(renderNow);
}
function renderNow() {
    renderQueued = false;   // v0.5.3: re-arm the coalescer (was stuck true,
                            // so only ONE render ever ran per page load)
    syncFilterUI();
    renderChips();
    // v0.5.2 perf: single pass -- filter ONCE, sort ONCE, reuse
    // everywhere (was: 4 full scans + 4 sorts per filter selection).
    let fl = null;
    if (genomesLoaded) {
        fl = getFiltered();
        sortFiltered(fl);
        RT.filtered = fl;
    }
    renderSnapshot(fl);
    styleBubbles();
    updateHash();
    if (fl) rtRender(fl);
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// CHARTS
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
const PALETTE = ['#dc2626','#ef4444','#f87171','#f97316','#f59e0b','#ea580c',
                 '#8b5cf6','#6366f1','#3b82f6','#06b6d4','#10b981','#64748b'];
const ASSEMBLY_COLORS = { 'Complete Genome': '#10b981', 'Chromosome': '#0ea5e9',
                          'Scaffold': '#f59e0b', 'Contig': '#f97316' };

function chartCountry() {
    const top = DATA.country_top.slice(0, 25);
    destroy('countryChart');
    charts['countryChart'] = new Chart(document.getElementById('countryChart'), {
        type: 'bar',
        data: { labels: top.map(x => x.label),
                datasets: [{ data: top.map(x => x.count),
                             backgroundColor: top.map((_, i) => PALETTE[i % PALETTE.length]),
                             borderRadius: 5 }] },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: { legend: { display: false },
                       tooltip: { callbacks: { label: c => c.parsed.x.toLocaleString() + ' genomes' } } },
            onClick: (e, items) => {
                if (!items.length) return;
                state.country = top[items[0].index].label;
                RT.page = 1; render();
            },
            onHover: (e, items) => { e.native.target.style.cursor = items.length ? 'pointer' : 'default'; },
            scales: { x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                      y: { grid: { display: false }, ticks: { font: { size: 11 } } } },
        },
    });
}

function chartContinent() {
    const top = DATA.continent_dist;
    destroy('continentChart');
    charts['continentChart'] = new Chart(document.getElementById('continentChart'), {
        type: 'doughnut',
        data: { labels: top.map(x => x.label),
                datasets: [{ data: top.map(x => x.count),
                             backgroundColor: top.map(x => CONTINENT_COLORS[x.label] || '#94a3b8'),
                             borderColor: '#fff', borderWidth: 3 }] },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '58%',
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, padding: 10, font: { size: 11 } } },
                tooltip: { callbacks: {
                    label: c => { const t = c.dataset.data.reduce((a,b)=>a+b,0);
                        return c.label + ': ' + c.parsed.toLocaleString() +
                               ' (' + ((c.parsed/t)*100).toFixed(1) + '%)'; } } },
            },
            onClick: (e, item, legend) => {
                if (!item) return;
                const lbl = legend.chart.data.labels[item.index];
                state.continent = (state.continent === lbl) ? '' : lbl;
                RT.page = 1; render();
            },
            onHover: (e, item) => {
                e.native.target.style.cursor = item.length ? 'pointer' : 'default'; },
        },
    });
}

function chartSuper() {
    const order = ['Invasive','Respiratory','Urinary','Wound/Soft tissue','GI/Hepatic',
                   'Surveillance','Environmental','Food/Animal','Lab','Other'];
    const dict = Object.fromEntries(DATA.super_dist.map(x => [x.label, x.count]));
    const entries = order.filter(k => dict[k]).map(k => [k, dict[k]]);
    destroy('superChart');
    charts['superChart'] = new Chart(document.getElementById('superChart'), {
        type: 'doughnut',
        data: { labels: entries.map(x => x[0]),
                datasets: [{ data: entries.map(x => x[1]),
                             backgroundColor: entries.map(x => SUPER_COLORS[x[0]] || '#cbd5e1'),
                             borderColor: '#fff', borderWidth: 3 }] },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '58%',
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, padding: 10, font: { size: 11 } } },
                tooltip: { callbacks: {
                    label: c => { const t = c.dataset.data.reduce((a,b)=>a+b,0);
                        return c.label + ': ' + c.parsed.toLocaleString() +
                               ' (' + ((c.parsed/t)*100).toFixed(1) + '%)'; } } },
            },
            onClick: (e, item, legend) => {
                if (!item) return;
                const lbl = legend.chart.data.labels[item.index];
                state.category = (state.category === lbl) ? '' : lbl;
                RT.page = 1; render();
            },
            onHover: (e, item) => {
                e.native.target.style.cursor = item.length ? 'pointer' : 'default'; },
        },
    });
}

function chartAssembly() {
    const top = DATA.assembly_dist;
    if (!top.length) return;
    destroy('assemblyChart');
    charts['assemblyChart'] = new Chart(document.getElementById('assemblyChart'), {
        type: 'doughnut',
        data: { labels: top.map(x => x.label),
                datasets: [{ data: top.map(x => x.count),
                             backgroundColor: top.map(x => ASSEMBLY_COLORS[x.label] || '#94a3b8'),
                             borderColor: '#fff', borderWidth: 3 }] },
        options: {
            responsive: true, maintainAspectRatio: false, cutout: '58%',
            plugins: {
                legend: { position: 'right', labels: { boxWidth: 12, padding: 10, font: { size: 11 } } },
                tooltip: { callbacks: {
                    label: c => { const t = c.dataset.data.reduce((a,b)=>a+b,0);
                        return c.label + ': ' + c.parsed.toLocaleString() +
                               ' (' + ((c.parsed/t)*100).toFixed(1) + '%)'; } } },
            },
            onClick: (e, item, legend) => {
                if (!item) return;
                const lbl = legend.chart.data.labels[item.index];
                state.assembly = (state.assembly === lbl) ? '' : lbl;
                RT.page = 1; render();
            },
            onHover: (e, item) => {
                e.native.target.style.cursor = item.length ? 'pointer' : 'default'; },
        },
    });
}

function chartSource() {
    const top = DATA.source_top.slice(0, 15);
    destroy('sourceChart');
    charts['sourceChart'] = new Chart(document.getElementById('sourceChart'), {
        type: 'bar',
        data: { labels: top.map(x => x.label),
                datasets: [{ data: top.map(x => x.count),
                             backgroundColor: top.map((_, i) => PALETTE[(i+2) % PALETTE.length]),
                             borderRadius: 5 }] },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: { legend: { display: false } },
            onClick: (e, items) => {
                if (!items.length) return;
                state.source = top[items[0].index].label;
                RT.page = 1; render();
            },
            onHover: (e, items) => { e.native.target.style.cursor = items.length ? 'pointer' : 'default'; },
            scales: { x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                      y: { grid: { display: false }, ticks: { font: { size: 11 } } } },
        },
    });
}

function chartHost() {
    const top = DATA.host_top.slice(0, 12);
    if (!top.length) return;
    destroy('hostChart');
    charts['hostChart'] = new Chart(document.getElementById('hostChart'), {
        type: 'bar',
        data: { labels: top.map(x => x.label),
                datasets: [{ data: top.map(x => x.count),
                             backgroundColor: top.map((_, i) => PALETTE[(i+5) % PALETTE.length]),
                             borderRadius: 5 }] },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: { legend: { display: false } },
            scales: { x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                      y: { grid: { display: false }, ticks: { font: { size: 11 } } } },
        },
    });
}

function chartTimeline() {
    const sorted = DATA.year_series;
    destroy('yearChart');
    charts['yearChart'] = new Chart(document.getElementById('yearChart'), {
        type: 'line',
        data: { labels: sorted.map(x => x.label),
                datasets: [{ data: sorted.map(x => x.count),
                             borderColor: ACCENT,
                             backgroundColor: ACCENT + '22',
                             borderWidth: 2.5, pointRadius: 2.5,
                             pointHoverRadius: 5, tension: 0.25, fill: true }] },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { display: false } },
            scales: { y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                      x: { grid: { display: false }, ticks: { maxRotation: 60, autoSkip: true, maxTicksLimit: 25 } } },
        },
    });
}

function chartDecades() {
    if (!DATA.decade_series.length) return;
    destroy('decadeChart');
    charts['decadeChart'] = new Chart(document.getElementById('decadeChart'), {
        type: 'bar',
        data: { labels: DATA.decade_series.map(x => x.label),
                datasets: [{ data: DATA.decade_series.map(x => x.count),
                             backgroundColor: ACCENT + 'cc', borderRadius: 5 }] },
        options: {
            responsive: true, maintainAspectRatio: false,
            plugins: { legend: { display: false } },
            scales: { y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                      x: { grid: { display: false } } },
        },
    });
}

function chartTech() {
    const top = DATA.tech_top.slice(0, 10);
    if (!top.length) return;
    destroy('techChart');
    charts['techChart'] = new Chart(document.getElementById('techChart'), {
        type: 'bar',
        data: { labels: top.map(x => x.label),
                datasets: [{ data: top.map(x => x.count),
                             backgroundColor: top.map((_, i) => PALETTE[(i+8) % PALETTE.length]),
                             borderRadius: 5 }] },
        options: {
            responsive: true, maintainAspectRatio: false, indexAxis: 'y',
            plugins: { legend: { display: false } },
            scales: { x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                      y: { grid: { display: false }, ticks: { font: { size: 11 } } } },
        },
    });
}

function chartHeatmap() {
    const hm = DATA.heatmap;
    const rows = hm.rows, cols = hm.cols, grid = hm.data;
    let max = 1;
    for (const row of grid) for (const v of row) if (v > max) max = v;
    const stops = [[250,245,255],[221,214,254],[196,181,253],[167,139,250],[139,92,246],[124,58,237]];
    const colorFor = v => {
        if (!v) return '#f8fafc';
        const t = Math.pow(v / max, 0.55);
        const c = stops[Math.min(stops.length - 1, Math.floor(t * stops.length))];
        return 'rgb(' + c[0] + ',' + c[1] + ',' + c[2] + ')';
    };
    const textFor = v => Math.pow(v / max, 0.55) > 0.4 ? '#fff' : '#4c1d95';
    let html = '<thead><tr><th></th>';
    for (const c of cols) html += '<th>' + esc(c) + '</th>';
    html += '</tr></thead><tbody>';
    for (let i = 0; i < rows.length; i++) {
        html += '<tr><th class="row-header">' + esc(rows[i]) + '</th>';
        for (let j = 0; j < cols.length; j++) {
            const v = grid[i][j];
            html += '<td style="background:' + colorFor(v) + ';color:' + textFor(v) +
                    ';" title="' + esc(rows[i]) + ' \u00D7 ' + esc(cols[j]) + ': ' + v + '">' +
                    (v > 0 ? v : '') + '</td>';
        }
        html += '</tr>';
    }
    html += '</tbody>';
    document.getElementById('heatmap').innerHTML = html;
}


// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// COUNTRY TABLE
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
let CT_sortKey = 'count', CT_sortAsc = false;

function ctRender() {
    const rows = DATA.country_table.slice();
    const term = (document.getElementById('ct-search').value || '').toLowerCase();
    const cont = document.getElementById('ct-filter').value;
    let filtered = rows.filter(r => {
        if (cont && r.continent !== cont) return false;
        if (term && !r.country.toLowerCase().includes(term)) return false;
        return true;
    });
    filtered.sort((a, b) => {
        const av = a[CT_sortKey], bv = b[CT_sortKey];
        if (typeof av === 'number' || typeof bv === 'number') {
            if (av == null) return 1;
            if (bv == null) return -1;
            return CT_sortAsc ? av - bv : bv - av;
        }
        const as = av == null ? '' : String(av);
        const bs = bv == null ? '' : String(bv);
        return CT_sortAsc ? as.localeCompare(bs) : bs.localeCompare(as);
    });
    const max = Math.max(1, ...filtered.map(r => r.count));
    document.getElementById('ct-body').innerHTML = filtered.map(r => {
        const w = (r.count / max) * 100;
        const cc = CONTINENT_COLORS[r.continent] || '#94a3b8';
        const yrs = (r.year_min ? r.year_min + '\u2013' + r.year_max : NA);
        return '<tr>' +
            '<td><strong>' + esc(r.country) + '</strong></td>' +
            '<td><span class="ct-pill" style="background:' + cc + '22;color:' + cc + ';">' +
            esc(r.continent) + '</span></td>' +
            '<td class="num">' + r.count.toLocaleString() + '</td>' +
            '<td class="pct">' + r.pct + '%</td>' +
            '<td class="meta">' + esc(r.top_source || NA) + '</td>' +
            '<td class="meta">' + esc((r.top_host || NA) +
                (r.top_host && r.top_host !== NA ? ' (' + r.top_host_count.toLocaleString() + ')' : '')) + '</td>' +
            '<td class="num">' + yrs + '</td>' +
            '<td><button class="rt-copy" data-ct="' + esc(r.country) + '">\uD83C\uDF9B\uFE0F</button></td>' +
            '<td><div class="ct-bar-wrap"><div class="ct-bar"><span style="width:' +
            w + '%;"></span></div></div></td>' +
            '</tr>';
    }).join('');
    document.getElementById('ct-count').textContent =
        filtered.length.toLocaleString() + ' countries';

    document.querySelectorAll('#ct-body .rt-copy').forEach(b => {
        b.addEventListener('click', () => {
            state.country = b.dataset.ct;
            RT.page = 1;
            render();
        });
    });
}

function buildCountryTableControls() {
    const continents = [...new Set(DATA.country_table.map(r => r.continent))].sort();
    const sel = document.getElementById('ct-filter');
    sel.innerHTML = '<option value="">All continents</option>' +
        continents.map(c => '<option value="' + esc(c) + '">' + esc(c) + '</option>').join('');
    sel.addEventListener('change', ctRender);
    document.getElementById('ct-search').addEventListener('input', () => {
        clearTimeout(window._ctT);
        window._ctT = setTimeout(ctRender, 150);
    });
    document.querySelectorAll('.ct-table th.sortable').forEach(th => {
        th.addEventListener('click', () => {
            const k = th.dataset.key;
            if (CT_sortKey === k) CT_sortAsc = !CT_sortAsc;
            else { CT_sortKey = k; CT_sortAsc = (k === 'country' || k === 'continent' ||
                     k === 'top_source' || k === 'top_host'); }
            ctRender();
        });
    });
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// LAZY GENOME LOAD
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
function failGenomes() {
    const tbody = document.getElementById('rt-body');
    const span = RT_COLUMNS.length + 2;
    if (tbody) tbody.innerHTML = '<tr><td colspan="' + span +
        '" style="text-align:center;padding:40px;color:#ef4444;">\u26A0 Failed to load genomes JSON</td></tr>';
}

function progressGenomes(total) {
    const el = document.getElementById('rt-progress');
    if (!el) return;
    el.innerHTML = 'Loaded <strong>' + GENOMES.length.toLocaleString() +
        '</strong> / ' + (total != null ? total.toLocaleString() : '?') + ' genomes';
}

// v0.6 freeze fix: build every row's lowercase search blob ONCE, in idle
// slices, instead of lazily inside the first filtered search (which built
// blobs for all 431k rows in one blocking pass and froze the tab).
function precomputeSearchBlobs(done) {
    const SLICE = 25000;
    let i = 0;
    function step() {
        const end = Math.min(GENOMES.length, i + SLICE);
        for (; i < end; i++) {
            const r = GENOMES[i];
            if (!r._txt) {
                r._txt = RT_COLUMNS.map(c => String(r[c[0]] == null ? '' : r[c[0]])).join(' ').toLowerCase();
            }
        }
        if (i < GENOMES.length) {
            progressGenomes(GENOMES.length);
            setTimeout(step, 0);
        } else if (done) {
            done();
        }
    }
    if (!GENOMES.length) { if (done) done(); return; }
    progressGenomes(GENOMES.length);
    setTimeout(step, 0);
}

async function loadGenomes() {
    // manifest mode (v5): {"count":N,"chunk_size":S,"chunks":[...]} --
    // chunks are fetched sequentially; the table renders once after the
    // first chunk and once after the last (v0.5.1 freeze fix: per-chunk
    // re-renders starved the UI thread). Legacy fallback: a plain array
    // (old single-file JSON) is accepted as-is.
    let manifest;
    try {
        const resp = await fetch(GENOMES_URL);
        manifest = await resp.json();
    } catch (err) { failGenomes(); return; }
    if (Array.isArray(manifest)) {
        GENOMES = manifest;
        genomesLoaded = true;
        progressGenomes(GENOMES.length);
        precomputeSearchBlobs(render);
        return;
    }
    const chunks = manifest.chunks || [];
    const base = GENOMES_URL.replace(/[^/]*$/, '');
    genomesLoading = true;
    for (let i = 0; i < chunks.length; i++) {
        try {
            const r = await fetch(base + chunks[i]);
            const arr = await r.json();
            GENOMES = GENOMES.concat(arr);
        } catch (err) { genomesLoading = false; failGenomes(); return; }
        genomesLoaded = true;
        progressGenomes(manifest.count);
        // v0.6 freeze fix (SAURUS/MLST loading style): NO re-render per
        // chunk and no mid-load render at all -- the table stays on its
        // "Loading genomes..." banner with the live "Loaded X / Y" counter
        // while chunks stream in. Search blobs are precomputed in idle
        // slices AFTER the last chunk lands, then the page renders exactly
        // ONCE. Filter touches during loading only set renderPending, so
        // the UI thread stays free for fetch + parse.
    }
    genomesLoading = false;
    renderPending = false;
    precomputeSearchBlobs(render);
}

// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
// INIT
// \u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';

applyHash();
renderStats();
buildFilters();
buildCountryTableControls();
buildColPanel();

renderWorldMap(DATA.country_markers);
chartCountry();
chartContinent();
chartSuper();
chartAssembly();
chartSource();
chartHost();
chartTimeline();
chartDecades();
chartTech();
chartHeatmap();
ctRender();
render();

const colToggle = document.getElementById('col-toggle-btn');
if (colToggle) colToggle.addEventListener('click', e => {
    e.stopPropagation();
    toggleColPanel();
});
document.addEventListener('click', e => {
    if (!e.target.closest('.combo')) closeCombos();
    const panel = document.getElementById('col-panel');
    if (panel && panel.classList.contains('open') && !panel.contains(e.target)) {
        const btn = document.getElementById('col-toggle-btn');
        if (btn && !btn.contains(e.target)) toggleColPanel(false);
    }
});

const scopeSel = document.getElementById('rt-scope');
if (scopeSel) scopeSel.addEventListener('change', e => { RT.scope = e.target.value; });
const rtSearch = document.getElementById('rt-search');
if (rtSearch) {
    rtSearch.value = RT.q;
    rtSearch.addEventListener('input', () => {
        clearTimeout(window._rtT);
        window._rtT = setTimeout(() => {
            RT.q = rtSearch.value;
            RT.page = 1;
            render();
        }, 180);
    });
}

document.getElementById('flt-clear').addEventListener('click', clearAllFilters);
const rtClearBtn = document.getElementById('rt-clear');
if (rtClearBtn) rtClearBtn.addEventListener('click', clearAllFilters);

document.querySelectorAll('.rt-btn').forEach(b => b.addEventListener('click', () => rtExport(b.dataset.fmt)));

setTimeout(loadGenomes, 100);

// footer date is stamped at VIEW time (deterministic builds: no baked clock)
const stampEl = document.getElementById('generated-at') ||
                document.getElementById('footer-stamp');
if (stampEl) stampEl.textContent = new Date().toISOString().slice(0, 10);
"""


# ===========================================================================
# CSS
# ===========================================================================
CSS = r"""
:root {
    --gold: #d4af37; --navy: #0a1628;
    --accent: __ACCENT__; --accent-dark: __ACCENT_D__; --accent-light: #ede9fe;
    --bg: #f8fafc; --card: #ffffff; --text: #1e293b;
    --muted: #64748b; --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
html { scroll-behavior: smooth; }
body { font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
       background: var(--bg); color: var(--text); line-height: 1.55;
       -webkit-font-smoothing: antialiased; }
:focus-visible { outline: 3px solid __ACCENT__66; outline-offset: 2px; }
@media (prefers-reduced-motion: reduce) {
    *, *::before, *::after { transition: none !important; animation: none !important; }
}

.argus-nav { background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 1000;
    border-bottom: 2px solid __ACCENT__44; }
.argus-nav .brand { display: flex; align-items: center; gap: 20px;
    text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji { font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px __ACCENT__aa); flex-shrink: 0; }
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name { font-weight: 900; font-size: 3.45em;
    letter-spacing: 2px; color: #c4b5fd; line-height: 1; }
.argus-nav .brand-tagline { font-size: 1.0em; font-weight: 400;
    color: #94a3b8; line-height: 1.15; max-width: 520px; }
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a { color: #cbd5e1; text-decoration: none;
    padding: 7px 12px; border-radius: 6px; font-size: 0.84em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap; }
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active { background: __ACCENT__; color: white;
    font-weight: 700; box-shadow: 0 3px 10px __ACCENT__66; }

.page-header {
    background:
        radial-gradient(circle at 15% 30%, __ACCENT__26 0%, transparent 55%),
        radial-gradient(circle at 85% 70%, #8b5cf61a 0%, transparent 45%),
        linear-gradient(135deg, #0a1628 0%, #2e1065 55%, #1e1b4b 100%);
    color: white; padding: 44px 32px 36px;
    position: relative; overflow: hidden; }
.page-header::before { content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 36px 36px; opacity: 0.6; pointer-events: none; }
.page-header .inner { position: relative; z-index: 1; max-width: 1500px; }
.page-header .eyebrow { display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.78em; font-weight: 800; letter-spacing: 1.5px;
    text-transform: uppercase; color: #c4b5fd;
    padding: 5px 14px; border-radius: 20px;
    background: __ACCENT__22; border: 1px solid __ACCENT__44;
    margin-bottom: 12px; }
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
.stat-card.highlight { background: __ACCENT__22; border-color: __ACCENT__66; }
.stat-card .value { font-size: 1.65em; font-weight: 900;
    color: #c4b5fd; line-height: 1.1; letter-spacing: -0.5px; }
.stat-card.highlight .value { color: #f5f3ff; }
.stat-card .label { font-size: 0.74em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.6px;
    margin-top: 4px; font-weight: 600; }

main { max-width: 1500px; margin: 0 auto; padding: 24px 32px 60px; }

.filter-shell { background: var(--card); border-radius: 14px;
    border: 2px solid __ACCENT__33;
    box-shadow: 0 4px 12px rgba(124,58,237,0.08);
    padding: 18px 20px; margin-bottom: 14px; }
.filter-top { display: flex; gap: 12px; flex-wrap: wrap; align-items: flex-end; }
.filter-top .title { font-size: 0.82em; font-weight: 800;
    color: var(--accent-dark); letter-spacing: 1px;
    text-transform: uppercase; margin-right: 8px; padding-bottom: 10px; }
.filter-label { display: flex; flex-direction: column; gap: 4px;
    font-size: 0.72em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.4px; }
.filter-label select, .filter-label input[type=number] {
    padding: 8px 12px; border: 2px solid var(--border);
    border-radius: 8px; background: white;
    font-size: 1.15em; font-family: inherit; color: var(--text);
    min-width: 150px; cursor: pointer; outline: none;
    text-transform: none; letter-spacing: 0; font-weight: 600; }
.filter-label select:focus, .filter-label input:focus {
    border-color: var(--accent); box-shadow: 0 0 0 3px __ACCENT__22; }
.filter-label.year-range input { min-width: 90px; text-align: center; }
.filter-label.year-range .range-inputs { display: flex; align-items: center; gap: 6px; }
.filter-label.year-range .range-dash { color: var(--muted); font-weight: 700; }
.filter-clear { padding: 9px 16px; border: 2px solid var(--border);
    border-radius: 8px; background: white;
    font-family: inherit; font-size: 0.85em;
    font-weight: 700; color: var(--muted);
    cursor: pointer; transition: all 0.15s;
    text-transform: uppercase; letter-spacing: 0.4px; }
.filter-clear:hover:not(:disabled) { border-color: #7c3aed; color: #5b21b6; }
.filter-clear:disabled { opacity: 0.4; cursor: not-allowed; }

.filter-chips { display: flex; flex-wrap: wrap; gap: 8px;
    margin-bottom: 20px; min-height: 0; }
.chip { display: inline-flex; align-items: center; gap: 8px;
    padding: 6px 12px; border-radius: 20px;
    background: __ACCENT__22; color: var(--accent-dark);
    font-size: 0.82em; font-weight: 700;
    border: 1px solid __ACCENT__44; }
.chip button { background: none; border: none; cursor: pointer;
    color: var(--accent-dark); font-size: 1.15em;
    line-height: 1; padding: 0; font-weight: 900; }
.chip button:hover { color: #4c1d95; }

.snapshot { background: linear-gradient(135deg, #f5f3ff 0%, #ede9fe 100%);
    border-left: 5px solid var(--accent);
    border-radius: 12px; padding: 16px 22px;
    margin-bottom: 24px; font-size: 0.94em; color: #4c1d95; }
.snapshot .snap-title { font-size: 0.78em; font-weight: 800;
    text-transform: uppercase; letter-spacing: 1px;
    color: var(--accent-dark); margin-bottom: 6px; }
.snapshot .snap-body { line-height: 1.7; }
.snapshot .snap-body strong { color: #0f172a; }

.section-title { font-size: 1.25em; color: var(--navy); margin: 30px 0 8px;
    font-weight: 800; padding-bottom: 8px;
    border-bottom: 3px solid var(--accent); display: inline-block; }
.section-desc { color: var(--muted); font-size: 0.92em;
    margin-bottom: 20px; max-width: 900px; }
.section-desc code { background: #f1f5f9; padding: 1px 6px; border-radius: 4px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; }

.chart-grid { display: grid; gap: 20px; margin-bottom: 24px; }
.chart-grid.two  { grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); }
.chart-grid.full { grid-template-columns: 1fr; }
.chart-card { background: var(--card); border-radius: 14px;
    border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    padding: 18px 20px; transition: all 0.2s; }
.chart-card:hover { box-shadow: 0 8px 24px rgba(0,0,0,0.08); }
.chart-card h3 { font-size: 1.0em; color: var(--navy);
    font-weight: 800; margin-bottom: 4px; }
.chart-card .chart-sub { font-size: 0.78em; color: var(--muted); margin-bottom: 14px; }
.chart-canvas-wrap { position: relative; height: 300px; }
.chart-canvas-wrap.tall { height: 420px; }
.chart-canvas-wrap.short { height: 240px; }

/* v0.5.1: quality-coverage bars (replaces the heatmap-table that was
   stuffed into a canvas-sized 240px wrapper, where it got crushed) */
.quality-wrap { height: auto; position: static; overflow: visible;
    display: grid; gap: 13px; align-content: center; padding: 6px 2px 2px; }
.quality-row { display: grid;
    grid-template-columns: minmax(150px, 190px) 1fr minmax(96px, auto);
    gap: 12px; align-items: center; font-size: 0.88em; }
.quality-row .ql { color: #334155; font-weight: 700; text-align: right; }
.quality-row .qbar { height: 12px; background: #ede9fe;
    border-radius: 6px; overflow: hidden; }
.quality-row .qfill { display: block; height: 100%; border-radius: 6px; }
.quality-row .qv { font-family: 'SF Mono', Monaco, monospace;
    font-weight: 800; color: #4c1d95; white-space: nowrap; }
@media (max-width: 700px) {
    .quality-row { grid-template-columns: 1fr; gap: 4px; }
    .quality-row .ql { text-align: left; } }

/* World map */
.map-card { padding: 12px; }
#worldmap { width: 100%; height: 560px; border-radius: 10px; z-index: 0; }
.map-legend { display: flex; gap: 16px; flex-wrap: wrap;
    padding: 12px 8px 4px; font-size: 0.82em;
    color: var(--muted); font-weight: 600; }
.map-legend .item { display: inline-flex; align-items: center; gap: 6px; }
.map-legend .item.clickable { cursor: pointer; padding: 3px 8px;
    border-radius: 12px; transition: all 0.15s;
    border: 1px solid transparent; }
.map-legend .item.clickable:hover { background: #f1f5f9;
    border-color: var(--border); }
.map-legend .item.active { background: var(--accent-light);
    border-color: __ACCENT__44; color: var(--accent-dark); }
.map-legend .dot { width: 12px; height: 12px; border-radius: 50%;
    border: 2px solid #fff; box-shadow: 0 1px 3px rgba(0,0,0,0.2); }

.heatmap-wrap { overflow-x: auto; margin-top: 10px; }
.heatmap-table { border-collapse: separate; border-spacing: 3px; font-size: 0.82em; }
.heatmap-table th { font-weight: 700; color: #475569; padding: 6px 8px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.78em;
    text-align: center; white-space: nowrap; }
.heatmap-table th.row-header { text-align: right; padding-right: 10px;
    font-family: inherit; font-size: 0.9em; color: #1e293b; }
.heatmap-table td { width: 52px; height: 34px;
    text-align: center; vertical-align: middle;
    font-weight: 700; border-radius: 5px;
    color: white; font-size: 0.78em;
    font-family: 'SF Mono', Monaco, monospace;
    transition: transform 0.12s; cursor: default; }
.heatmap-table td:hover { transform: scale(1.12); z-index: 2;
    box-shadow: 0 2px 8px rgba(0,0,0,0.2); }
.heatmap-legend { display: flex; align-items: center; gap: 8px;
    margin-top: 12px; font-size: 0.82em;
    color: var(--muted); font-weight: 600; }
.heatmap-legend .scale { display: flex; height: 12px;
    border-radius: 6px; overflow: hidden; width: 180px; }
.heatmap-legend .scale span { flex: 1; }

.ct-controls { display: flex; gap: 12px; margin-bottom: 14px;
    flex-wrap: wrap; align-items: center;
    background: var(--card); padding: 14px 18px;
    border-radius: 12px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.ct-controls input, .ct-controls select {
    padding: 9px 12px; border: 2px solid var(--border);
    border-radius: 8px; font-size: 0.9em; font-family: inherit;
    color: var(--text); outline: none; }
.ct-controls input { flex: 1; min-width: 220px; }
.ct-controls input:focus, .ct-controls select:focus { border-color: var(--accent); }
.ct-table { width: 100%; border-collapse: collapse;
    background: var(--card); border-radius: 12px;
    overflow: hidden; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border); font-size: 0.9em; }
.ct-table thead th { background: #f1f5f9; padding: 11px 14px;
    text-align: left; font-weight: 800; color: #334155;
    font-size: 0.78em; text-transform: uppercase;
    letter-spacing: 0.5px; border-bottom: 2px solid var(--border);
    cursor: pointer; user-select: none; white-space: nowrap; }
.ct-table thead th:hover { background: #e2e8f0; }
.ct-table thead th.sortable::after { content: ' \21C5'; opacity: 0.35; font-size: 0.85em; }
.ct-table thead th.sorted-asc::after { content: ' \25B2'; opacity: 1; color: var(--accent); }
.ct-table thead th.sorted-desc::after { content: ' \25BC'; opacity: 1; color: var(--accent); }
.ct-table tbody td { padding: 10px 14px; border-bottom: 1px solid #f1f5f9; }
.ct-table tbody tr:hover td { background: #fafbfc; }
.ct-table tbody tr:last-child td { border-bottom: none; }
.ct-table .num { font-family: 'SF Mono', Monaco, monospace;
    text-align: right; font-weight: 700; color: #0f172a; }
.ct-table .pct { font-family: 'SF Mono', Monaco, monospace;
    text-align: right; color: var(--muted); }
.ct-table .meta { color: #475569; font-size: 0.88em; }
.ct-pill { display: inline-block; padding: 2px 9px; border-radius: 10px;
    font-weight: 800; font-size: 0.78em;
    font-family: 'SF Mono', Monaco, monospace; }
.ct-bar-wrap { display: flex; align-items: center; gap: 8px; justify-content: flex-end; }
.ct-bar { flex: 1; max-width: 140px; height: 8px;
    background: #e2e8f0; border-radius: 4px; overflow: hidden; }
.ct-bar > span { display: block; height: 100%;
    background: var(--accent); border-radius: 4px; }

.rt-filter-shell {
    background: linear-gradient(135deg, #f5f3ff 0%, #ffffff 60%, #ede9fe 100%);
    border-radius: 14px; border: 2px solid __ACCENT__33;
    box-shadow: 0 6px 20px rgba(124,58,237,0.08);
    padding: 18px 22px 14px; margin-bottom: 16px;
    position: relative; overflow: visible; }
.rt-filter-shell::before { content: ''; position: absolute;
    top: 0; left: 0; right: 0; height: 3px;
    background: linear-gradient(90deg, #5b21b6 0%, #7c3aed 50%, #8b5cf6 100%); }
.rt-filter-shell .filter-top { display: flex; gap: 12px; flex-wrap: wrap;
    align-items: flex-end; position: relative; z-index: 1; }
.rt-filter-shell .title { font-size: 0.82em; font-weight: 800;
    color: var(--accent-dark); letter-spacing: 1px;
    text-transform: uppercase; margin-right: 6px; padding-bottom: 10px; }
.rt-filter-shell .filter-label { font-size: 0.72em; }
.rt-filter-shell .filter-label select,
.rt-filter-shell .filter-label input[type=number] {
    padding: 9px 12px; font-size: 0.98em; min-width: 155px;
    border: 2px solid var(--border); border-radius: 8px;
    background: white; font-family: inherit; color: var(--text);
    outline: none; font-weight: 600; cursor: pointer; transition: all 0.15s; }
.rt-filter-shell .filter-label select:hover { border-color: #c4b5fd; }
.rt-filter-shell .filter-label select:focus,
.rt-filter-shell .filter-label input:focus {
    border-color: var(--accent); box-shadow: 0 0 0 3px __ACCENT__22; }
.rt-filter-shell .filter-label.year-range input { min-width: 90px; text-align: center; }
.rt-filter-shell .filter-label.year-range .range-inputs {
    display: flex; align-items: center; gap: 6px; }
.rt-filter-shell .filter-label.year-range .range-dash {
    color: var(--muted); font-weight: 700; }
.rt-match-badge { margin-left: auto; padding: 9px 18px;
    border-radius: 22px;
    background: linear-gradient(135deg, #7c3aed 0%, #5b21b6 100%);
    color: white; font-size: 0.88em; font-weight: 800;
    white-space: nowrap; letter-spacing: 0.3px;
    box-shadow: 0 4px 14px __ACCENT__55;
    display: inline-flex; align-items: baseline; gap: 6px; }
.rt-match-badge strong { color: #f5f3ff; font-size: 1.2em;
    font-family: 'SF Mono', Monaco, monospace; letter-spacing: -0.5px; }
.rt-filter-chips { display: flex; flex-wrap: wrap; gap: 6px;
    margin-top: 14px; padding-top: 14px;
    border-top: 1px dashed #c4b5fd;
    min-height: 0; position: relative; z-index: 1; }
.rt-filter-chips:empty { display: none; margin: 0; padding: 0; border: none; }

/* Searchable filter combos */
.combo { position: relative; min-width: 150px; }
.combo-input { width: 100%; padding: 8px 12px;
    border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 1.15em; font-family: inherit;
    color: var(--text); font-weight: 600; outline: none; }
.combo-input:focus { border-color: var(--accent);
    box-shadow: 0 0 0 3px __ACCENT__22; }
.combo-input::placeholder { color: #94a3b8; font-weight: 600; }
.combo-list { display: none; position: absolute; top: calc(100% + 4px);
    left: 0; z-index: 900; min-width: 300px; max-width: min(92vw, 460px);
    max-height: 320px; overflow: auto; background: var(--card);
    border: 1px solid var(--border); border-radius: 10px;
    box-shadow: 0 12px 32px rgba(0,0,0,0.16); padding: 4px; }
.combo.open .combo-list { display: block; }
.combo-item { padding: 7px 74px 7px 10px; border-radius: 6px;
    cursor: pointer; font-size: 0.88em; display: block; position: relative;
    white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
.combo-item:hover, .combo-item.active { background: __ACCENT_PALE__;
    color: var(--accent-dark); }
.combo-item .n { font-family: 'SF Mono', Monaco, monospace;
    color: var(--muted); font-size: 0.85em; white-space: nowrap;
    position: absolute; right: 10px; top: 7px; }
.combo-empty { padding: 10px; color: var(--muted);
    font-size: 0.85em; text-align: center; }
.rt-filter-shell .combo-input { padding: 9px 12px; font-size: 0.98em;
    min-width: 155px; border: 2px solid var(--border); }
.rt-filter-shell .combo-input:hover { border-color: __ACCENT_GLOW__; }
.rt-progress { font-size: 0.78em; color: var(--muted);
    font-weight: 700; white-space: nowrap; }
.rt-progress strong { color: var(--accent-dark); }

.rt-controls { background: var(--card); border-radius: 12px;
    padding: 14px 18px; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border); margin-bottom: 18px;
    display: flex; flex-wrap: wrap; gap: 10px; align-items: center; }
.rt-search { flex: 1; min-width: 240px;
    padding: 10px 14px; border: 2px solid var(--border);
    border-radius: 8px; font-size: 0.95em; font-family: inherit; outline: none; }
.rt-search:focus { border-color: var(--accent); box-shadow: 0 0 0 3px __ACCENT__22; }
.rt-bar { display: flex; gap: 6px; align-items: center;
    margin-left: auto; flex-wrap: wrap; }
.rt-btn { padding: 9px 14px; border: none; border-radius: 8px;
    font-size: 0.85em; font-weight: 700; cursor: pointer;
    transition: all 0.15s; color: white; background: var(--accent);
    font-family: inherit; }
.rt-btn:hover:not(:disabled) { transform: translateY(-1px);
    box-shadow: 0 4px 12px __ACCENT__66; }
.rt-btn:disabled { opacity: 0.45; cursor: not-allowed; }
.rt-btn.secondary { background: #64748b; }
.rt-counter { padding: 6px 12px; background: var(--accent-light);
    color: var(--accent-dark); border-radius: 20px;
    font-size: 0.78em; font-weight: 800; white-space: nowrap; }
.rt-scope { padding: 8px 12px; border: 2px solid var(--border);
    border-radius: 8px; font-size: 0.82em; font-family: inherit;
    font-weight: 700; color: var(--text); background: white;
    cursor: pointer; outline: none; }
.rt-scope:disabled { opacity: 0.45; cursor: not-allowed; }

.col-wrap { position: relative; }
.col-toggle-btn { padding: 9px 14px; border: 2px solid var(--border);
    border-radius: 8px; background: white; cursor: pointer;
    font-family: inherit; font-size: 0.85em; font-weight: 700;
    color: #334155; transition: all 0.15s; white-space: nowrap; }
.col-toggle-btn:hover { border-color: var(--accent); color: var(--accent); }
.col-panel { display: none; position: absolute; top: calc(100% + 8px);
    right: 0; z-index: 500; min-width: 230px;
    background: var(--card); border: 2px solid var(--border);
    border-radius: 12px; box-shadow: 0 10px 32px rgba(0,0,0,0.14);
    padding: 14px 16px; }
.col-panel.open { display: block; }
.col-panel-head { font-size: 0.72em; font-weight: 800;
    text-transform: uppercase; letter-spacing: 0.6px;
    color: var(--muted); margin-bottom: 8px; }
.col-check { display: flex; align-items: center; gap: 8px;
    font-size: 0.88em; padding: 4px 0;
    color: var(--text); cursor: pointer; user-select: none; }
.col-check input { accent-color: var(--accent); width: 15px; height: 15px; }
.col-panel-foot { display: flex; gap: 8px; margin-top: 10px;
    padding-top: 10px; border-top: 1px solid var(--border); }
.col-panel-foot button { flex: 1; padding: 6px 10px;
    border: 1px solid var(--border); border-radius: 6px;
    background: white; cursor: pointer; font-family: inherit;
    font-size: 0.8em; font-weight: 700; color: var(--muted);
    transition: all 0.15s; }
.col-panel-foot button:hover { border-color: var(--accent); color: var(--accent); }

.rt-table { width: 100%; border-collapse: collapse;
    background: var(--card); border-radius: 12px;
    overflow: hidden; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border); font-size: 0.86em; }
.rt-table thead th { background: #f1f5f9; padding: 11px 12px;
    text-align: left; font-weight: 800;
    color: #334155; font-size: 0.76em;
    text-transform: uppercase; letter-spacing: 0.5px;
    border-bottom: 2px solid var(--border);
    cursor: pointer; user-select: none; white-space: nowrap; }
.rt-table thead th:hover { background: #e2e8f0; }
.rt-table thead th.sortable::after { content: ' \21C5'; opacity: 0.35; font-size: 0.85em; }
.rt-table thead th.sorted-asc::after { content: ' \25B2'; opacity: 1; color: var(--accent); }
.rt-table thead th.sorted-desc::after { content: ' \25BC'; opacity: 1; color: var(--accent); }
.rt-table thead th.checkbox-col, .rt-table td.checkbox-col {
    cursor: default; text-align: center; width: 38px; padding: 8px; }
.rt-table thead th.checkbox-col:hover { background: #f1f5f9; }
.rt-table thead th.checkbox-col input, .rt-table td.checkbox-col input {
    accent-color: var(--accent); width: 15px; height: 15px; cursor: pointer; }
.rt-table tbody td { padding: 9px 12px;
    border-bottom: 1px solid #f1f5f9; vertical-align: middle; }
.rt-table tbody tr:hover td { background: #fafbfc; }
.rt-table tbody tr.selected td { background: #f5f3ff; }
.rt-table tbody tr.selected td.checkbox-col { background: #ede9fe; }
.rt-table .num { font-family: 'SF Mono', Monaco, monospace;
    text-align: right; font-weight: 700; color: #0f172a; }
.rt-table .acc { font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; color: var(--navy); font-size: 0.86em; }
.rt-table .acc-link { color: var(--navy); text-decoration: none;
    border-bottom: 1px dotted #94a3b8; }
.rt-table .acc-link:hover { color: var(--accent);
    border-bottom-color: var(--accent); }
.rt-table .meta { color: #475569; font-size: 0.85em;
    max-width: 360px; white-space: normal; word-break: break-word; }
.rt-super { display: inline-block; padding: 2px 9px; border-radius: 10px;
    font-size: 0.72em; font-weight: 800;
    font-family: 'SF Mono', Monaco, monospace; }
.rt-table .raw-source { font-style: italic; color: #64748b;
    font-size: 0.82em; background: #f8fafc;
    border-left: 2px solid #cbd5e1; }
.rt-copy { padding: 3px 9px; font-size: 0.75em; font-weight: 700;
    border-radius: 6px; border: 1px solid var(--border);
    background: white; cursor: pointer; font-family: inherit;
    color: var(--muted); transition: all 0.15s; }
.rt-copy:hover { border-color: var(--accent); color: var(--accent); }
.rt-pagination { display: flex; gap: 12px; align-items: center;
    justify-content: center; padding: 14px 18px;
    background: #f8fafc; border-top: 1px solid var(--border);
    font-size: 0.88em; flex-wrap: wrap; }
.rt-pagination button { padding: 7px 14px; border: 1px solid var(--border);
    border-radius: 8px; background: white; cursor: pointer;
    font-family: inherit; font-size: 0.88em; font-weight: 700;
    color: #334155; transition: all 0.15s; }
.rt-pagination button:hover:not(:disabled) { border-color: var(--accent);
    color: var(--accent); }
.rt-pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.rt-pagination .info { color: var(--muted); font-weight: 600; }
.rt-pagination .psize { color: var(--muted); font-size: 0.9em; }
.rt-pagination .psize select { padding: 5px 8px; border: 1px solid var(--border);
    border-radius: 6px; font-family: inherit; font-size: 0.9em; }

.note-block { background: var(--card); border: 1px solid var(--border);
    border-left: 5px solid var(--gold); border-radius: 12px;
    padding: 18px 22px; margin: 36px 0 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.note-block h3 { font-size: 1.0em; color: var(--navy);
    font-weight: 800; margin-bottom: 8px; }
.note-block p { font-size: 0.92em; color: #475569; }
.note-block code { background: #f1f5f9; padding: 1px 6px; border-radius: 4px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; }

/* ---- comprehensive sf-* footer (violet reskin; gold ONLY via var(--gold)
   on the ARGUS line -- the gold literal stays unique in :root) ---- */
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
@media (max-width: 900px) { .sf-grid { grid-template-columns: 1fr 1fr; } }
@media (max-width: 600px) { .sf-grid { grid-template-columns: 1fr; }
    .sf-bottom { flex-direction: column; text-align: center; } }

@media (max-width: 900px) {
    .argus-nav { flex-direction: column; text-align: center; }
    .argus-nav .brand { flex-direction: column; }
    .argus-nav .brand-emoji { font-size: 3.2em; }
    .argus-nav .brand-name { font-size: 2.2em; text-align: center; }
    .argus-nav .links { justify-content: center; }
    main { padding: 16px 14px 40px; }
    .rt-filter-shell .filter-label select,
    .rt-filter-shell .filter-label input[type=number],
    .filter-label select { font-size: 1em; min-width: 130px; }
    .rt-match-badge { margin-left: 0; }
    .col-panel { right: auto; left: 0; }
}
"""


# ===========================================================================
# HTML
# ===========================================================================
HTML = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Geography &amp; Epidemiology &#x2014; ECLIPSE</title>
<meta name="description" content="World map, epidemiology, and source-category distribution for the ECLIPSE Escherichia coli collection.">
<link rel="stylesheet" href="__LEAFLET_CSS__">
<style>
__CSS__
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">&#x1F311;</span>
        <span class="brand-text">
            <span class="brand-name"><span style="color:#6d28d9">E</span><span style="color:#7c3aed">C</span><span style="color:#8b5cf6">L</span><span style="color:#a78bfa">I</span><span style="color:#c4b5fd">P</span><span style="color:#ddd6fe">S</span><span style="color:#ede9fe">E</span></span>
            <span class="brand-tagline">E. coli Library for Integrated Pathogen Surveillance and Epidemiology</span>
        </span>
    </a>
    <div class="links">__NAV__</div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="eyebrow">&#x1F9EA; EPIDEMIOLOGY MODULE</div>
        <h1>Geography &amp; Epidemiology</h1>
        <div class="subtitle">Where Escherichia coli comes from &#x2014; the sources, the countries, the story</div>
        <div class="stat-row" id="stat-row"></div>
    </div>
</header>

<main>

    <!-- TOP FILTER BAR -->
    <div class="filter-shell">
        <div class="filter-top">
            <span class="title">&#x1F39B;&#xFE0F; Filter</span>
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
                <select id="flt-category"><option value="">All syndromes</option></select>
            </label>
            <label class="filter-label">
                <span>Host</span>
                <select id="flt-host"><option value="">All hosts</option></select>
            </label>
            <label class="filter-label">
                <span>Assembly</span>
                <select id="flt-assembly"><option value="">All assemblies</option></select>
            </label>
            <label class="filter-label year-range">
                <span>Collection year</span>
                <div class="range-inputs">
                    <input type="number" id="flt-y1" placeholder="from">
                    <span class="range-dash">&#x2013;</span>
                    <input type="number" id="flt-y2" placeholder="to">
                </div>
            </label>
            <button class="filter-clear" id="flt-clear">&#x2715; Clear filters</button>
        </div>
    </div>
    <div class="filter-chips" id="filter-chips"></div>

    <!-- SNAPSHOT -->
    <div class="snapshot" id="snapshot"></div>

    <!-- WORLD MAP -->
    <h2 class="section-title">&#x1F5FA;&#xFE0F; World distribution</h2>
    <p class="section-desc">Genome count by country of origin. Bubble size is proportional to genome count, colored by continent. <strong>Click any bubble to filter the whole page by that country &#x2014; or click a legend item to filter by continent.</strong></p>
    <div class="chart-card map-card">
        <div id="worldmap"></div>
        <div class="map-legend" id="map-legend"></div>
    </div>

    <!-- COUNTRY + CONTINENT -->
    <h2 class="section-title">&#x1F30D; Country of origin</h2>
    <p class="section-desc">
        Top 30 countries by genome count, plus the continental rollup.
        Country values are geonormalised from NCBI <code>geo_loc_name</code>.
        Click any bar &#x2014; or a continent slice &#x2014; to filter the page.
    </p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top countries</h3>
            <div class="chart-sub">Horizontal bar &#xB7; genome count per country &#xB7; click to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="countryChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Continent distribution</h3>
            <div class="chart-sub">Country &#x2192; continent rollup &#xB7; click a slice to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="continentChart"></canvas></div>
        </div>
    </div>

    <!-- SOURCE CATEGORY LENS -->
    <h2 class="section-title">&#x1F3E5; Isolation source &#x2014; the E. coli clinical lens</h2>
    <p class="section-desc">
        Raw BioSample <code>isolation_source</code> values collapse into
        <strong>8 epidemiological categories</strong> reflecting
        <em>E. coli</em>'s clinical burden: invasive (bacteraemia, neonatal
        meningitis), urinary (UTI, ExPEC), respiratory (pneumonia, VAP),
        wound/soft tissue, and <strong>GI/hepatic</strong> &#x2014; the faecal/stool
        signature of diarrhoeagenic lineages (STEC, ETEC, EPEC). Plus
        surveillance, environmental, and food/animal sources.
    </p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Category super-groups</h3>
            <div class="chart-sub">8 epidemiological categories &#xB7; click to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="superChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Detailed source categories</h3>
            <div class="chart-sub">Top 15 raw BioSample values &#xB7; click to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="sourceChart"></canvas></div>
        </div>
    </div>

    <!-- HOST + TIMELINE -->
    <h2 class="section-title">&#x1F464; Host &amp; collection timeline</h2>
    <p class="section-desc">Host species as submitted to BioSample, and genome volume per year and per decade.</p>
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
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Genomes per decade</h3>
            <div class="chart-sub">Coarse grain of the collection timeline (SAURUS view)</div>
            <div class="chart-canvas-wrap short"><canvas id="decadeChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Top sequencing platforms</h3>
            <div class="chart-sub">From enriched manifest <code>sequencing_tech</code></div>
            <div class="chart-canvas-wrap short"><canvas id="techChart"></canvas></div>
        </div>
    </div>

    <!-- ASSEMBLY QUALITY -->
    <h2 class="section-title">&#x1F9EA; Assembly quality</h2>
    <p class="section-desc">
        Enrichments from the NCBI dataset export: assembly level, CheckM
        completeness/contamination, GC and sequencing platform. Quality columns can
        be revealed in the genome table below via the <strong>&#x2699; Columns</strong> toggle.
    </p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Assembly level</h3>
            <div class="chart-sub">Complete genome / chromosome / scaffold / contig &#xB7; click to filter</div>
            <div class="chart-canvas-wrap"><canvas id="assemblyChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Quality coverage</h3>
            <div class="chart-sub">How much of the collection has quality metadata</div>
            <div class="quality-wrap">
                <div class="quality-row"><span class="ql">CheckM completeness</span><span class="qbar"><span class="qfill" style="width:__CHECKM_PCT__%;background:#7c3aed;"></span></span><span class="qv">__CHECKM_PCT__%</span></div>
                <div class="quality-row"><span class="ql">CheckM contamination</span><span class="qbar"><span class="qfill" style="width:__CONTAM_PCT__%;background:#ef4444;"></span></span><span class="qv">__CONTAM_PCT__%</span></div>
                <div class="quality-row"><span class="ql">Assembly metadata</span><span class="qbar"><span class="qfill" style="width:__ASSEMBLY_PCT__%;background:#8b5cf6;"></span></span><span class="qv">__ASSEMBLY_PCT__%</span></div>
                <div class="quality-row"><span class="ql">Complete genomes</span><span class="qbar"><span class="qfill" style="width:__COMPLETE_PCT__%;background:#10b981;"></span></span><span class="qv">__COMPLETE_COUNT__ (__COMPLETE_PCT__%)</span></div>
            </div>
        </div>
    </div>

    <!-- HEATMAP -->
    <h2 class="section-title">&#x1F321;&#xFE0F; Country &#xD7; source heatmap</h2>
    <p class="section-desc">Which source categories dominate each country. Darker = more genomes.</p>
    <div class="chart-card">
        <div class="heatmap-wrap"><table class="heatmap-table" id="heatmap"></table></div>
        <div class="heatmap-legend">
            <span>Low</span>
            <div class="scale">
                <span style="background:#f5f3ff;"></span>
                <span style="background:#ddd6fe;"></span>
                <span style="background:#a78bfa;"></span>
                <span style="background:#7c3aed;"></span>
                <span style="background:#6d28d9;"></span>
                <span style="background:#4c1d95;"></span>
            </div>
            <span>High</span>
        </div>
    </div>

    <!-- COUNTRY TABLE -->
    <h2 class="section-title" style="margin-top:36px;">&#x1F4CB; Country table</h2>
    <p class="section-desc">Full country breakdown with continent, dominant source, host and year span (SAURUS view). Search, filter, sort &#x2014; click &#x1F39B;&#xFE0F; to filter the whole page by that country.</p>
    <div class="ct-controls">
        <input type="text" id="ct-search" placeholder="Search country...">
        <select id="ct-filter"><option value="">All continents</option></select>
        <span id="ct-count" style="margin-left:auto;font-size:0.85em;color:var(--muted);font-weight:700;"></span>
    </div>
    <div style="overflow-x:auto;border-radius:12px;box-shadow:0 2px 8px rgba(0,0,0,0.04);">
        <table class="ct-table">
            <thead>
                <tr>
                    <th class="sortable" data-key="country">Country</th>
                    <th class="sortable" data-key="continent">Continent</th>
                    <th class="sortable" data-key="count" style="text-align:right;">Genomes</th>
                    <th class="sortable" data-key="pct" style="text-align:right;">% of total</th>
                    <th class="sortable" data-key="top_source">Top source</th>
                    <th class="sortable" data-key="top_host">Top host</th>
                    <th class="sortable" data-key="year_min" style="text-align:right;">Year range</th>
                    <th style="text-align:center;">Filter</th>
                    <th style="text-align:right;">Distribution</th>
                </tr>
            </thead>
            <tbody id="ct-body"></tbody>
        </table>
    </div>

    <!-- RETRIEVAL -->
    <h2 class="section-title" style="margin-top:36px;">&#x1F9EC; Genome retrieval</h2>
    <p class="section-desc">
        Filter by continent, country, category, source, host, assembly or collection year &#x2014;
        or just <strong>type "Africa" in the search box</strong> and every African genome matches.
        Export a clean accession list ready for
        <code>datasets download genome accession --inputfile list.txt</code>.
        Filters are also written to the URL so any view can be shared.
    </p>
    <div class="rt-filter-shell">
        <div class="filter-top">
            <span class="title">&#x1F39B;&#xFE0F; Filter genomes</span>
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
                <select id="rt-category"><option value="">All syndromes</option></select>
            </label>
            <label class="filter-label">
                <span>Host</span>
                <select id="rt-host"><option value="">All hosts</option></select>
            </label>
            <label class="filter-label">
                <span>Assembly</span>
                <select id="rt-assembly"><option value="">All assemblies</option></select>
            </label>
            <label class="filter-label year-range">
                <span>Collection year</span>
                <div class="range-inputs">
                    <input type="number" id="rt-y1" placeholder="from">
                    <span class="range-dash">&#x2013;</span>
                    <input type="number" id="rt-y2" placeholder="to">
                </div>
            </label>
            <button class="filter-clear" id="rt-clear">&#x2715; Clear filters</button>
            <span class="rt-match-badge" id="rt-match"><strong>&#x2014;</strong> genomes</span>
        </div>
        <div class="rt-filter-chips" id="rt-chips"></div>
    </div>

    <div class="rt-controls">
        <input type="text" class="rt-search" id="rt-search" placeholder="&#x1F50D; Search anything &#x2014; e.g. &quot;africa blood 2020&quot;...">
        <div class="rt-bar">
            <span class="rt-progress" id="rt-progress"></span>
            <select id="rt-scope" class="rt-scope" disabled title="Choose export scope">
                <option value="filtered">Export: filtered</option>
                <option value="selected">Export: selected</option>
            </select>
            <span class="rt-counter" id="rt-counter">0 selected</span>
            <div class="col-wrap">
                <button class="col-toggle-btn" id="col-toggle-btn">&#x2699; Columns</button>
                <div class="col-panel" id="col-panel"></div>
            </div>
            <button class="rt-btn" data-fmt="tsv">&#x2B07; TSV</button>
            <button class="rt-btn" data-fmt="csv">&#x2B07; CSV</button>
            <button class="rt-btn" data-fmt="json">&#x2B07; JSON</button>
            <button class="rt-btn secondary" data-fmt="accessions">&#x1F9EC; Accessions</button>
            <button class="rt-btn secondary" data-fmt="biosamples">&#x1F9EA; BioSamples</button>
            <button class="rt-btn secondary" data-fmt="bioprojects">&#x1F9EB; BioProjects</button>
        </div>
    </div>
    <div style="overflow-x:auto;border-radius:12px;box-shadow:0 2px 8px rgba(0,0,0,0.04);max-height:640px;">
        <table class="rt-table">
            <thead id="rt-head"></thead>
            <tbody id="rt-body"></tbody>
        </table>
        <div class="rt-pagination" id="rt-pagination"></div>
    </div>

    <!-- NOTE -->
    <div class="note-block">
        <h3>&#x1F4CA; Reading this page</h3>
        <p>
            All counts come from NCBI BioSample records attached to ECLIPSE genomes.
            Coverage: <strong>__COUNTRY_PCT__%</strong> have country,
            <strong>__SOURCE_PCT__%</strong> have isolation source,
            <strong>__HOST_PCT__%</strong> have host,
            <strong>__YEAR_PCT__%</strong> have collection year,
            <strong>__CHECKM_PCT__%</strong> have CheckM completeness.
            Continents come from the geonormalised <code>region</code> column of
            <code>eclipse_metadata.tsv</code>, so "Unknown" means the record carries
            no country/region information at all.
        </p>
        <p style="margin-top:10px;">
            Sources are mapped to syndrome super-groups by keyword matching. The
            <strong>raw BioSample string</strong> is preserved alongside the
            normalised value in the genome table, so every result can be
            verified against the original submitter entry. Enriched quality columns
            (assembly level, size, contigs, contig N50, GC %, CheckM, platform)
            are hidden by default &#x2014; toggle them with <strong>&#x2699; Columns</strong>; your
            choice is remembered between visits. Click any column header to sort,
            tick rows to hand-pick a subset, and switch the export scope to
            <em>selected</em> to download just those.
        </p>
    </div>

</main>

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

<script src="__LEAFLET_JS__"></script>
<script src="__ASSETS_JS__"></script>
<script>
__JS__
</script>
<style>
.argus-nav .brand {
    display: flex; align-items: center; gap: 16px;
    text-decoration: none; flex-shrink: 0;
}
.argus-nav .brand-emoji {
    font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px #7c3aedaa); flex-shrink: 0;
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
@media (max-width: 900px){.argus-nav .brand-tagline { max-width: 100%; }
.argus-nav .brand-emoji { font-size: 2.4em; }
.argus-nav .brand-name { font-size: 1.3em; }}

/* ---- canonical sf-* footer (violet; gold ONLY via var(--gold)) ---- */
.argus-footer { background: var(--navy); color: #94a3b8;
    margin-top: 40px; padding: 0; text-align: left; font-size: 0.88em;
    line-height: 1.6; border-top: 2px solid #7c3aed33; }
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
@media (max-width: 900px){.sf-grid { grid-template-columns: 1fr 1fr; }}
@media (max-width: 600px){.sf-grid { grid-template-columns: 1fr; }
.sf-bottom { flex-direction: column; text-align: center; }}
</style>
</body>
</html>
"""


# ===========================================================================
# NAV + BRAND
# ===========================================================================
# ARGUS-family nav, full page set (SAURUS/PSEUDA/KLEOS style).
# NOTE: verify every href against  ls ../docs/*.html  after the first run.
#   trends.html / compare.html / cli.html are links-only for now -- the pages
#   do not exist yet and will 404 until built (user's explicit choice).
#   pages/* paths follow the KLEOS layout; fix any that differ on this site.
NAV = [
    ("index.html",            "Home",       False),
    ("statistics.html",       "Statistics", False),
    ("pages/mlst.html",       "MLST",       False),
    ("pages/serotype.html",   "Serotype",   False),
    ("pages/chtyper.html",    "CH Typer",   False),
    ("pages/phylogroup.html", "Phylogroup", False),
    ("pages/amr.html",        "AMR",        False),
    ("pages/vir.html",        "Virulence",  False),
    ("pages/plasmid.html",    "Plasmids",   False),
    ("trends.html",           "Trends",     False),
    ("compare.html",          "Compare",    False),
    ("geography.html",        "Geography",  True),
    ("lineages.html",         "Lineages",   False),
    ("master.html",           "Master",     False),
    ("cli.html",              "CLI Manual", False),
    ("downloads.html",        "Downloads",  False),
    ("about.html",            "About",      False),
]

# GEO-CANONNAV-v1: canonical nav imported from generate_mlst.py (house law:
# every page's nav comes from the MLST generator; active chip by basename).
def load_nav():
    """Borrow the canonical NAV list from generate_mlst.py when available."""
    try:
        import importlib.util
        ref = Path(__file__).resolve().parent / "generate_mlst.py"
        spec = importlib.util.spec_from_file_location("_mlst_nav_ref_geo", ref)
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
    return list(NAV), "local NAV fallback (generate_mlst.py import failed)"


def render_nav(nav):
    """geography.html is a docs-root page: hrefs as-is; active = basename match."""
    def is_geo(href):
        return href.rstrip("/").rsplit("/", 1)[-1] == "geography.html"

    if not any(is_geo(h) for h, _l, _a in nav):
        # canonical nav has no Geography entry yet -- append one so the page
        # always has its ACTIVE chip (nav list itself stays MLST's).
        nav = list(nav) + [("geography.html", "Geography", True)]
    parts = []
    for href, label, _a in nav:
        cls = ' class="active"' if is_geo(href) else ""
        parts.append('<a href="' + href + '"' + cls + '>' + label + '</a>')
    nav_html = "".join(parts)
    assert nav_html.count('class="active"') == 1, "exactly one active nav link expected"
    return nav_html


BRAND_NAME_HTML = (
    '<span style="color:#6d28d9">E</span>'
    '<span style="color:#7c3aed">C</span>'
    '<span style="color:#8b5cf6">L</span>'
    '<span style="color:#a78bfa">I</span>'
    '<span style="color:#c4b5fd">P</span>'
    '<span style="color:#ddd6fe">S</span>'
    '<span style="color:#ede9fe">E</span>'
)


# ===========================================================================
# BUILD
# ===========================================================================
def build_html(stats, data, out_path, genomes_url):
    data_json  = json.dumps(data,  ensure_ascii=False).replace("</", "<\\/")
    stats_json = json.dumps(stats, ensure_ascii=False)
    continent_colors_json = json.dumps(CONTINENT_COLORS)
    category_colors_json  = json.dumps(SUPER_GROUP_COLORS)

    js = (JS
        .replace("__STATS__", stats_json)
        .replace("__DATA__",  data_json)
        .replace("__GENOMES_URL__", genomes_url)
        .replace("__CONTINENT_COLORS__", continent_colors_json)
        .replace("__SUPER_COLORS__",     category_colors_json)
        .replace("__ACCENT__", MODULE_ACCENT)
    )

    geo_nav, nav_src = load_nav()
    print(f"   nav: {len(geo_nav)} links -- {nav_src}")
    nav_html = render_nav(geo_nav)

    css = (CSS
        .replace("__ACCENT__",      MODULE_ACCENT)
        .replace("__ACCENT_D__",    MODULE_ACCENT_D)
        .replace("__ACCENT_PALE__", "#f5f3ff")
        .replace("__ACCENT_GLOW__", "#a78bfa"))

    html = (HTML
        .replace("__LEAFLET_CSS__", LEAFLET_CSS)
        .replace("__LEAFLET_JS__",  LEAFLET_JS)
        .replace("__CSS__", css)
        .replace("__BRAND_NAME__", BRAND_NAME_HTML)
        .replace("__NAV__", nav_html)
        .replace("__ASSETS_JS__", ASSETS_JS)
        .replace("__JS__", js)
        .replace("__COUNTRY_PCT__", str(stats["country_pct"]))
        .replace("__SOURCE_PCT__",  str(stats["source_pct"]))
        .replace("__HOST_PCT__",    str(stats["host_pct"]))
        .replace("__YEAR_PCT__",    str(stats["year_pct"]))
        .replace("__CHECKM_PCT__",  str(stats["checkm_pct"]))
        .replace("__CONTAM_PCT__",  str(stats["contam_pct"]))
        .replace("__ASSEMBLY_PCT__", str(stats["assembly_pct"]))
        .replace("__COMPLETE_COUNT__", f"{stats['complete_count']:,}")
        .replace("__COMPLETE_PCT__",  str(stats["complete_pct"]))
        .replace("__TOTAL__", f"{stats['total']:,}")
        .replace("__COUNTRIES__", str(stats["countries"]))
    )
    out_path.write_text(html, encoding="utf-8")
    return out_path


# ===========================================================================
# CHUNKED GENOMES JSON (SAURUS/PSEUDA house style)
# ===========================================================================
def write_genomes_json(genomes, json_path, chunk_size=CHUNK_SIZE):
    """Write genomes as chunked JSON + manifest so no single file explodes.

    json_path (e.g. docs/data/geography_genomes.json) becomes the MANIFEST:
        {"count": N, "chunk_size": S, "chunks": ["geography_genomes_001.json", ...]}
    Each chunk is a plain JSON array; the page fetches chunks sequentially and
    re-renders the retrieval table progressively.  Stale chunks from previous
    runs are deleted first so re-runs never leave orphans behind.
    """
    d = json_path.parent
    d.mkdir(parents=True, exist_ok=True)
    for stale in d.glob("geography_genomes_*.json"):
        stale.unlink()
    chunks = []
    total = len(genomes)
    for i in range(0, total, chunk_size):
        name = "geography_genomes_{:03d}.json".format(i // chunk_size + 1)
        p = d / name
        p.write_text(
            json.dumps(genomes[i:i + chunk_size], ensure_ascii=False,
                       separators=(",", ":")),
            encoding="utf-8")
        chunks.append(name)
        print(f"   OK {name}  ({p.stat().st_size / 1024 / 1024:.1f} MB, "
              f"{min(i + chunk_size, total) - i} genomes)")
    manifest = {"count": total, "chunk_size": chunk_size, "chunks": chunks}
    json_path.write_text(
        json.dumps(manifest, ensure_ascii=False, separators=(",", ":")),
        encoding="utf-8")
    print(f"   OK {json_path.name}  (manifest: {total:,} genomes in "
          f"{len(chunks)} chunks of {chunk_size:,})")


# ===========================================================================
# MAIN
# ===========================================================================
def main():
    ap = argparse.ArgumentParser(description="Generate the ECLIPSE geography page")
    ap.add_argument("--metadata", default=METADATA_FILE,
                    help=f"Metadata TSV (default: {METADATA_FILE})")
    ap.add_argument("-o", "--output", default=OUT_HTML,
                    help=f"Output HTML (default: {OUT_HTML})")
    ap.add_argument("--json", default=OUT_JSON,
                    help=f"Output JSON (default: {OUT_JSON})")
    ap.add_argument("--chunk-size", type=int, default=CHUNK_SIZE,
                    help=f"Genomes per JSON chunk (default: {CHUNK_SIZE})")
    args = ap.parse_args()

    meta_path = Path(args.metadata)
    if not meta_path.exists():
        raise SystemExit(f"ABORT: Metadata file not found: {meta_path}")

    print("=" * 64)
    print("ECLIPSE GEOGRAPHY & EPIDEMIOLOGY GENERATOR (v5.3)")
    print("=" * 64)

    print(f"[read] {meta_path.name}")
    rows = load_metadata(meta_path)
    print(f"   {len(rows):,} rows")

    print("[aggregate]")
    stats, data = build_data(rows)

    print(f"   Genomes:           {stats['total']:,}")
    print(f"   Countries:         {stats['countries']}  ({stats['country_pct']}% coverage)")
    print(f"   Continents:        {stats['continents']}  (+Unknown)")
    print(f"   Source categories: {stats['sources']}  ({stats['source_pct']}% coverage)")
    print(f"   Category classes:  {stats['super_groups']}")
    print(f"   Hosts:             {stats['hosts']}  ({stats['host_pct']}% coverage)")
    if stats["year_min"]:
        print(f"   Year range:        {stats['year_min']}-{stats['year_max']}  ({stats['year_pct']}% coverage)")
    print(f"   Complete genomes:  {stats['complete_count']:,}  ({stats['complete_pct']}%)")
    print(f"   CheckM coverage:   {stats['checkm_pct']}%  -  contamination: {stats['contam_pct']}%")
    print(f"   Severe clinical:   {stats['severe_count']:,}  ({stats['severe_pct']}%)")
    print(f"     - Invasive:      {stats['invasive_count']:,}  ({stats['invasive_pct']}%)")
    print(f"     - Urinary:       {stats['urinary_count']:,}  ({stats['urinary_pct']}%)")
    print(f"     - GI/Hepatic:    {stats['hepatic_count']:,}  ({stats['hepatic_pct']}%)")
    print(f"   Map:               {len(data['country_markers'])} plotted, "
          f"{stats['map_skipped']} skipped (no centroid)")

    print("[write] genomes JSON (chunked, SAURUS/PSEUDA style)...")
    genomes = build_genomes_json(rows)
    json_path = Path(args.json).resolve()
    write_genomes_json(genomes, json_path, args.chunk_size)

    print("[build] HTML...")
    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    genomes_url = "data/" + json_path.name
    build_html(stats, data, out_path, genomes_url)
    print(f"   OK {out_path.name}  ({out_path.stat().st_size / 1024:.0f} KB)")
    print("[nav] 17 links set -- verify hrefs with: ls ../docs/*.html")
    print("      trends/compare/cli are links-only until those pages exist")
    print("Done.")


if __name__ == "__main__":
    main()

# GEO-HOUSESTYLE-v1: brand/footer from generate_mlst.py + loading-freeze fix
