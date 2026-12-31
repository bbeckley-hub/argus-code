#!/usr/bin/env python3
r"""
generate_geography.py — PSEUDA Geography & Assembly QC page (v3.1).

v3.1 (round 4 patches):
  * NCBI links: accession, RefSeq (GCF/GCA), BioSample, BioProject and WGS
    project cells open the matching NCBI Databases/Datasets page in a new tab
  * source_raw added as a toggleable "Source (raw)" column (⚙ Columns)
  * Filter dropdowns are searchable comboboxes with a scrollable panel;
    value caps removed (every country / source / host / platform is listed)
  * ⚙ Columns panel gains Show all / Reset buttons
  * Accessions export ends with a trailing newline

Merge of the SAURUS v3 geography engine and the PSEUDA v2 interactive layer:

  From SAURUS v3
    • chunked genome-table loading (12,800 rows/file + manifest) so the
      full 59k-row catalogue loads progressively
    • genome-size and GC-content histograms, sequencing-platform donut,
      Country × Platform crosstab
    • numeric-aware column typing + full-column exports

  From PSEUDA v2
    • Leaflet click-to-filter world map, filter chips, live snapshot
    • CheckM QC pass/fail/unassessed logic, RefSeq (GCF) filter
    • ⚙ Columns panel with localStorage persistence (key bumped to v3)

  New in PSEUDA v3
    • Continent filter (dropdown + donut click + map-legend click)
    • Platform + assembly-level + year dropdown filters on real values
    • 📋 Copy rows / 📋 Copy accessions to clipboard (clipboard API with
      execCommand fallback) alongside TSV / CSV / JSON / Accessions
      download buttons, with filtered-vs-selected scope
    • deterministic tie-breaks everywhere: sorted(counter.items(),
      key=lambda kv: (-kv[1], kv[0])) — never most_common()

THE BETTER WAY data hygiene: junk/NA tokens become "" (never counted),
countries normalized through COUNTRY_FIXES, continents derived per row.

Reads:   merged/metadata.tsv
Writes:  docs/geography.html
         docs/data/geography.json
         docs/data/geography_genomes.NNN.json (+ geography_manifest.json)

Run from ~/pseuda/merged:
    python3 generate_geography.py
Pages using fetch() need a local server:
    cd ~/pseuda/docs && python3 -m http.server 8000

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import re
import argparse
import sys
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# =========================================================================
# CONFIG
# =========================================================================
ROOT      = Path(__file__).resolve().parent.parent
MERGED    = ROOT / "merged"
DOCS      = ROOT / "docs"
METADATA  = MERGED / "metadata.tsv"

PAGE_ACCENT  = "#06b6d4"          # color law: cyan everywhere
ACCENT_DARK  = "#0e7490"

LEAFLET_CSS = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.css"
LEAFLET_JS  = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"

CHUNK_ROWS = 12800                # genome rows per chunk file

NA_TOKENS = {"", "na", "n/a", "none", "unknown", "missing", "not determined",
             "not collected", "not provided", "nan", "restricted access",
             "-", "—", "–", "not assigned"}   # incl. dashes + 'Not Assigned'


CONTINENT = {
    "Algeria":"Africa","Angola":"Africa","Benin":"Africa","Botswana":"Africa","Burkina Faso":"Africa","Burundi":"Africa","Cameroon":"Africa","Cape Verde":"Africa","Central African Republic":"Africa","Chad":"Africa","Comoros":"Africa","Congo":"Africa","DR Congo":"Africa","Democratic Republic of the Congo":"Africa","Djibouti":"Africa","Egypt":"Africa","Equatorial Guinea":"Africa","Eritrea":"Africa","Eswatini":"Africa","Ethiopia":"Africa","Gabon":"Africa","Gambia":"Africa","Ghana":"Africa","Guinea":"Africa","Guinea-Bissau":"Africa","Ivory Coast":"Africa","Côte d'Ivoire":"Africa","Kenya":"Africa","Lesotho":"Africa","Liberia":"Africa","Libya":"Africa","Madagascar":"Africa","Malawi":"Africa","Mali":"Africa","Mauritania":"Africa","Mauritius":"Africa","Morocco":"Africa","Mozambique":"Africa","Namibia":"Africa","Niger":"Africa","Nigeria":"Africa","Rwanda":"Africa","Senegal":"Africa","Seychelles":"Africa","Sierra Leone":"Africa","Somalia":"Africa","South Africa":"Africa","South Sudan":"Africa","Sudan":"Africa","Tanzania":"Africa","Togo":"Africa","Tunisia":"Africa","Uganda":"Africa","Zambia":"Africa","Zimbabwe":"Africa",
    "Afghanistan":"Asia","Armenia":"Asia","Azerbaijan":"Asia","Bahrain":"Asia","Bangladesh":"Asia","Bhutan":"Asia","Brunei":"Asia","Cambodia":"Asia","China":"Asia","Cyprus":"Asia","Georgia":"Asia","Hong Kong":"Asia","India":"Asia","Indonesia":"Asia","Iran":"Asia","Iraq":"Asia","Israel":"Asia","Japan":"Asia","Jordan":"Asia","Kazakhstan":"Asia","Kuwait":"Asia","Kyrgyzstan":"Asia","Laos":"Asia","Lebanon":"Asia","Macau":"Asia","Malaysia":"Asia","Maldives":"Asia","Mongolia":"Asia","Myanmar":"Asia","Nepal":"Asia","North Korea":"Asia","Oman":"Asia","Pakistan":"Asia","Palestine":"Asia","Philippines":"Asia","Qatar":"Asia","Saudi Arabia":"Asia","Singapore":"Asia","South Korea":"Asia","Sri Lanka":"Asia","Syria":"Asia","Taiwan":"Asia","Tajikistan":"Asia","Thailand":"Asia","Timor-Leste":"Asia","Turkey":"Asia","Turkmenistan":"Asia","United Arab Emirates":"Asia","Uzbekistan":"Asia","Vietnam":"Asia","Yemen":"Asia",
    "Albania":"Europe","Andorra":"Europe","Austria":"Europe","Belarus":"Europe","Belgium":"Europe","Bosnia and Herzegovina":"Europe","Bulgaria":"Europe","Croatia":"Europe","Czechia":"Europe","Denmark":"Europe","Estonia":"Europe","Finland":"Europe","France":"Europe","Germany":"Europe","Greece":"Europe","Hungary":"Europe","Iceland":"Europe","Ireland":"Europe","Italy":"Europe","Kosovo":"Europe","Latvia":"Europe","Liechtenstein":"Europe","Lithuania":"Europe","Luxembourg":"Europe","Malta":"Europe","Moldova":"Europe","Monaco":"Europe","Montenegro":"Europe","Netherlands":"Europe","North Macedonia":"Europe","Norway":"Europe","Poland":"Europe","Portugal":"Europe","Romania":"Europe","Russia":"Europe","San Marino":"Europe","Serbia":"Europe","Slovakia":"Europe","Slovenia":"Europe","Spain":"Europe","Sweden":"Europe","Switzerland":"Europe","Ukraine":"Europe","United Kingdom":"Europe","Vatican City":"Europe",
    "Antigua and Barbuda":"North America","Bahamas":"North America","Barbados":"North America","Belize":"North America","Canada":"North America","Costa Rica":"North America","Cuba":"North America","Dominica":"North America","Dominican Republic":"North America","El Salvador":"North America","Grenada":"North America","Guatemala":"North America","Haiti":"North America","Honduras":"North America","Jamaica":"North America","Mexico":"North America","Nicaragua":"North America","Panama":"North America","Puerto Rico":"North America","Saint Kitts and Nevis":"North America","Saint Lucia":"North America","Trinidad and Tobago":"North America","United States":"North America",
    "Argentina":"South America","Bolivia":"South America","Brazil":"South America","Chile":"South America","Colombia":"South America","Ecuador":"South America","Guyana":"South America","Paraguay":"South America","Peru":"South America","Suriname":"South America","Uruguay":"South America","Venezuela":"South America",
    "Australia":"Oceania","Fiji":"Oceania","Kiribati":"Oceania","Marshall Islands":"Oceania","Micronesia":"Oceania","Nauru":"Oceania","New Zealand":"Oceania","Palau":"Oceania","Papua New Guinea":"Oceania","Samoa":"Oceania","Solomon Islands":"Oceania","Tonga":"Oceania","Tuvalu":"Oceania","Vanuatu":"Oceania",
}


COUNTRY_FIXES = {
    "united kingdom of great britain and northern ireland": "United Kingdom",
    "united kingdom (great britain)": "United Kingdom",
    "uk": "United Kingdom",
    "russian federation": "Russia",
    "italia": "Italy",
    "czech republic": "Czechia",
    "perú": "Peru",
    "republic of the congo": "Congo",
    "congo (brazzaville)": "Congo",
    "congo (kinshasa)": "DR Congo",
    "democratic republic of the congo": "DR Congo",
    "united states of america": "United States",
    "usa": "United States",
    "viet nam": "Vietnam",
    "iran (islamic republic of)": "Iran",
    "the netherlands": "Netherlands",
    "côte d'ivoire": "Ivory Coast",
    "gaza strip": "Palestine",
    "west bank": "Palestine",
}


def _usable(v: str) -> bool:
    return bool(v) and v.lower() not in NA_TOKENS


def derive_continent(country: str) -> str:
    if not _usable(country):
        return "Unknown"
    c = COUNTRY_FIXES.get(country.lower(), country)
    return CONTINENT.get(c, "Other")


CONTINENT_COLORS = {
    "Africa": "#f59e0b", "Asia": "#dc2626", "Europe": "#3b82f6",
    "North America": "#10b981", "South America": "#8b5cf6",
    "Oceania": "#14b8a6", "Other": "#94a3b8", "Unknown": "#cbd5e1",
}

# Country centroids (lat, lng) for the Leaflet bubbles — SAURUS v3 block.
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
    "Fiji": (-17.71, 178.06), "Samoa": (-13.76, -172.10),
    "Tonga": (-21.18, -175.20), "Vanuatu": (-15.38, 166.96),
    "Solomon Islands": (-9.65, 160.16), "Papua New Guinea": (-6.31, 143.96),
    "Marshall Islands": (7.13, 171.18), "Micronesia": (6.92, 158.16),
    "Palau": (7.51, 134.58), "Nauru": (-0.52, 166.93),
    "Tuvalu": (-7.11, 177.65), "Kiribati": (1.87, -157.36),
    "Greenland": (71.71, -42.60), "Jersey": (49.19, -2.11),
    "Saint Kitts and Nevis": (17.33, -62.75), "Dominica": (15.41, -61.37),
    "Martinique": (14.64, -61.02), "Guadeloupe": (16.27, -61.55),
    "Reunion": (-21.12, 55.54), "Mayotte": (-12.83, 45.17),
    "French Guiana": (3.93, -53.13),
}

# =========================================================================
# PLATFORM NORMALIZATION  (NCBI seq_tech is raw instrument vocabulary)
# =========================================================================
PLATFORM_FAMILY = (
    ("OXFORD_NANOPORE", "Oxford Nanopore"),
    ("NANOPORE", "Oxford Nanopore"),
    ("PACBIO", "PacBio"),
    ("ION_TORRENT", "Ion Torrent"),
    ("COMPLETE_GENOMICS", "Complete Genomics"),
    ("ILLUMINA", "Illumina"),
    ("BGISEQ", "BGI"),
    ("MGI", "BGI"),
    ("LS454", "454 Pyrosequencing"),
    ("CAPILLARY", "Sanger (Capillary)"),
)

PLATFORM_INSTRUMENT = {
    "MISEQ": "MiSeq", "MINISEQ": "MiniSeq", "ISEQ": "iSeq",
    "NEXTSEQ_500": "NextSeq 500", "NEXTSEQ_550": "NextSeq 550",
    "NEXTSEQ_1000": "NextSeq 1000", "NEXTSEQ_2000": "NextSeq 2000",
    "NOVASEQ_6000": "NovaSeq 6000", "NOVASEQ_X": "NovaSeq X",
    "HISEQ_X_TEN": "HiSeq X Ten", "HISEQ_X_FIVE": "HiSeq X Five",
    "HISEQ_1000": "HiSeq 1000", "HISEQ_1500": "HiSeq 1500",
    "HISEQ_2000": "HiSeq 2000", "HISEQ_2500": "HiSeq 2500",
    "HISEQ_3000": "HiSeq 3000", "HISEQ_4000": "HiSeq 4000",
    "GENOME_ANALYZER": "Genome Analyzer",
    "MINION": "MinION", "GRIDION": "GridION", "PROMETHION": "PromethION",
    "RS_II": "RS II", "RS": "RS", "SEQUEL": "Sequel",
    "SEQUEL_II": "Sequel II", "SEQUEL_IIE": "Sequel IIe", "REVO": "Revio",
    "PGM": "PGM", "ION_SCHEMA_PGM": "PGM", "GENEMACHINE_GAS_PGM": "PGM",
    "S5": "S5", "S5_XL": "S5 XL", "PROTON": "Proton",
    "DNBSEQ_G400": "DNBSEQ-G400", "MGISEQ": "MGISEQ",
    "MGISEQ_2000": "MGISEQ-2000", "T7": "T7",
}
_GENERIC_INSTRUMENTS = {"", "UNKNOWN", "GENERIC", "UNSPECIFIED", "NA", "N/A"}


def normalize_seq_tech(raw):
    """NCBI seq_tech (e.g. 'ILLUMINA [MISEQ]') -> canonical platform label.

    Family + instrument model when both are present ('Illumina MiSeq'),
    family alone when the instrument is unknown/generic ('Illumina'), and
    the title-cased original when no known family token matches.
    """
    v = (raw or "").strip()
    if not v:
        return ""
    u = v.upper()
    family, token = "", ""
    for tok, name in PLATFORM_FAMILY:
        if tok in u:
            family, token = name, tok
            break
    if not family:
        return re.sub(r"\s+", " ", v).strip().title()
    m = re.search(r"\[([^\]]+)\]", u)
    if m:
        instr = m.group(1).replace("_", " ").strip()
    else:
        # human-readable input like 'Illumina MiSeq': keep the remainder
        instr = re.sub(r"[^A-Z0-9 +.\-]", " ", u.replace(token, " ", 1))
        instr = re.sub(r"\s+", " ", instr).strip()
    if instr.replace(" ", "_") in PLATFORM_INSTRUMENT:
        instr = PLATFORM_INSTRUMENT[instr.replace(" ", "_")]
    else:
        instr = instr.title()
    if instr in _GENERIC_INSTRUMENTS or instr.title() in _GENERIC_INSTRUMENTS:
        return family
    return f"{family} {instr}".strip()


# =========================================================================
# TABLE COLUMNS  (key, label, type) — type drives sorting + formatting
# =========================================================================
COLUMNS = [
    ("accession",            "Accession",         "string"),
    ("country",              "Country",           "string"),
    ("continent",            "Continent",         "string"),
    ("source",               "Source",            "string"),
    ("source_raw",           "Source (raw)",      "string"),
    ("host",                 "Host",              "string"),
    ("year",                 "Year",              "string"),
    ("assembly_level",       "Assembly",          "string"),
    ("seq_tech",             "Platform",          "string"),
    ("total_length",         "Length (bp)",       "number"),
    ("gc_percent",           "GC %",              "number"),
    ("checkm_completeness",  "CheckM compl. %",   "number"),
    ("checkm_contamination", "CheckM contam. %",  "number"),
    ("gcf_accession",        "RefSeq (GCF)",      "string"),
    ("biosample",            "BioSample",         "string"),
    ("region",               "Region",            "string"),
    ("strain",               "Strain",            "string"),
    ("gca_accession",        "GenBank (GCA)",     "string"),
    ("checkm_marker_set",    "CheckM marker set", "string"),
    ("n_contigs",            "Contigs",           "number"),
    ("n_scaffolds",          "Scaffolds",         "number"),
    ("n50_contig",           "Contig N50",        "number"),
    ("n50_scaffold",         "Scaffold N50",      "number"),
    ("submitter",            "Submitter",         "string"),
    ("seq_rel_date",         "Release date",      "string"),
    ("wgs_project",          "WGS project",       "string"),
    ("bioproject",           "BioProject",        "string"),
    ("sra_run",              "SRA run",            "string"),
    ("sra_experiment",       "SRA experiment",     "string"),
    ("sra_sample",           "SRA sample",         "string"),
]

# Visible in the table by default; the rest toggle on via ⚙ Columns.
DEFAULT_VISIBLE = [
    "accession", "country", "continent", "source", "host", "year",
    "assembly_level", "seq_tech", "total_length", "gc_percent",
    "checkm_completeness", "checkm_contamination", "gcf_accession",
    "biosample",
]

FILTER_COLUMNS = [
    ("continent",      "Continent"),
    ("country",        "Country"),
    ("source",         "Source"),
    ("host",           "Host"),
    ("year",           "Year"),
    ("assembly_level", "Assembly level"),
    ("seq_tech",       "Platform"),
]

QC_LABELS = {"pass": "CheckM pass", "fail": "CheckM fail", "unassessed": "No CheckM"}


# =========================================================================
# LOADING  (THE BETTER WAY: junk -> "", numbers -> int/float or None)
# =========================================================================
def _int_or_none(v):
    if v is None or v == "":
        return None
    try:
        return int(str(v).strip())
    except ValueError:
        return None


def _float_or_none(v):
    if v is None or v == "":
        return None
    try:
        return float(str(v).strip())
    except ValueError:
        return None


def load_metadata(path):
    """Read metadata.tsv into browser-ready row dicts.

    Every value is NA-cleaned to "" first; country is normalized through
    COUNTRY_FIXES; continent is derived per row; QC status is derived from
    CheckM (pass >= 95% completeness and <= 5% contamination, unassessed
    when no completeness value exists).
    """
    int_cols = ("total_length", "n_contigs", "n_scaffolds",
                "n50_contig", "n50_scaffold")
    float_cols = ("gc_percent", "checkm_completeness", "checkm_contamination")
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, [])
        if not header:
            return rows
        normalized_header = []
        for name in header:
            if re.fullmatch(r"sra_run.*?sra_experiment", name.strip()):
                normalized_header.extend(["sra_run", "sra_experiment"])
            else:
                normalized_header.append(name)
        for r in csv.DictReader(f, fieldnames=normalized_header, delimiter="\t"):
            acc = (r.get("accession") or "").strip()
            if not acc:
                continue
            row = {"accession": acc}
            for key, _label, _typ in COLUMNS:
                if key == "accession":
                    continue
                raw = (r.get(key) or "").strip()
                row[key] = "" if raw.lower() in NA_TOKENS else raw
            c = row["country"]
            if c:
                row["country"] = COUNTRY_FIXES.get(c.lower(), c)
            row["continent"] = derive_continent(row["country"])
            row["seq_tech"] = normalize_seq_tech(row["seq_tech"])
            for k in int_cols:
                row[k] = _int_or_none(row[k])
            for k in float_cols:
                row[k] = _float_or_none(row[k])
            comp = row["checkm_completeness"]
            cont = row["checkm_contamination"]
            if comp is None:
                row["qc"] = "unassessed"
            elif comp >= 95 and (cont is None or cont <= 5):
                row["qc"] = "pass"
            else:
                row["qc"] = "fail"
            row["gcf_status"] = "Yes" if row["gcf_accession"] else "No"
            rows.append(row)
    return rows


# =========================================================================
# STATS  (deterministic tie-breaks: (-count, key) — never most_common)
# =========================================================================
def _top(counter, n):
    return sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))[:n]


def _bin_hist(counter, max_bins, fmt):
    """SAURUS v3 histogram binning over a {value: count} counter."""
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


def _heatmap(pairs, top_rows, top_cols):
    """pairs: list of (row_key, col_key); deterministic top-N on both axes."""
    row_c = Counter(p[0] for p in pairs)
    col_c = Counter(p[1] for p in pairs)
    rows = [k for k, _ in _top(row_c, top_rows)]
    cols = [k for k, _ in _top(col_c, top_cols)]
    cell = Counter(pairs)
    return {
        "rows": rows,
        "cols": cols,
        "data": [[cell.get((r, c), 0) for c in cols] for r in rows],
    }


def compute_stats(rows):
    total = len(rows)
    now_year = datetime.now().year

    usable = lambda col: Counter(r[col] for r in rows if r[col] != "")  # noqa: E731
    countries  = usable("country")
    sources    = usable("source")
    hosts      = usable("host")
    platforms  = usable("seq_tech")
    assemblies = usable("assembly_level")

    qc_c = Counter(r["qc"] for r in rows)
    gcf_c = Counter(r["gcf_status"] for r in rows)
    qc_pass = qc_c.get("pass", 0)
    qc_fail = qc_c.get("fail", 0)
    qc_unassessed = qc_c.get("unassessed", 0)
    gcf_yes = gcf_c.get("Yes", 0)

    year_c = Counter()
    total_bases = 0
    size_c = Counter()
    gc_c = Counter()
    for r in rows:
        y = r["year"]
        if y.isdigit() and 1900 <= int(y) <= now_year + 1:
            year_c[int(y)] += 1
        if r["total_length"] and r["total_length"] > 0:
            total_bases += r["total_length"]
            size_c[round(r["total_length"] / 1e6, 2)] += 1
        gc = r["gc_percent"]
        if gc is not None and 0 < gc < 100:
            gc_c[round(gc, 1)] += 1

    years_sorted = sorted(year_c)
    year_min = years_sorted[0] if years_sorted else None
    year_max = years_sorted[-1] if years_sorted else None

    continent_c = Counter(r["continent"] for r in rows)

    # --- crosstab pairs ---------------------------------------------------
    cs_pairs, ch_pairs, sh_pairs, cp_pairs = [], [], [], []
    for r in rows:
        c, s, h, t = r["country"], r["source"], r["host"], r["seq_tech"]
        if c and s:
            cs_pairs.append((c, s))
        if c and h:
            ch_pairs.append((c, h))
        if s and h:
            sh_pairs.append((s, h))
        if c and t:
            cp_pairs.append((c, t))

    filter_values = {
        "continent": [k for k, _ in _top(continent_c, len(continent_c))],
        "country":   [k for k, _ in _top(countries, len(countries))],
        "source":    [k for k, _ in _top(sources, len(sources))],
        "host":      [k for k, _ in _top(hosts, len(hosts))],
        "assembly_level": [k for k, _ in _top(assemblies, len(assemblies))],
        "seq_tech":  [k for k, _ in _top(platforms, len(platforms))],
        "year":      [str(y) for y in sorted(year_c, reverse=True)],
    }

    markers, skipped = [], []
    for c, n in _top(countries, len(countries)):
        if c in COUNTRY_CENTROIDS:
            lat, lng = COUNTRY_CENTROIDS[c]
            markers.append({"country": c, "count": n, "lat": lat, "lng": lng,
                            "continent": CONTINENT.get(c, "Other")})
        else:
            skipped.append(c)

    size_dist = _bin_hist(size_c, 30,
                          lambda lo, hi: f"{lo:.1f}–{hi:.1f} Mb")
    gc_dist = _bin_hist(gc_c, 24,
                        lambda lo, hi: f"{lo:.1f}–{hi:.1f}%")

    # platform donut: top 15 + "Other" aggregate (270 raw platforms is unreadable)
    plat_top = _top(platforms, 15)
    if len(platforms) > 15:
        plat_rest = sum(platforms.values()) - sum(n for _, n in plat_top)
        plat_dist = plat_top + [(f"Other ({len(platforms) - 15} platforms)",
                                 plat_rest)]
    else:
        plat_dist = plat_top

    return {
        "total": total,
        "countries": len(countries),
        "sources": len(sources),
        "hosts": len(hosts),
        "platforms": len(platforms),
        "year_min": year_min,
        "year_max": year_max,
        "no_country": sum(1 for r in rows if r["country"] == ""),
        "no_source": sum(1 for r in rows if r["source"] == ""),
        "qc_pass": qc_pass,
        "qc_fail": qc_fail,
        "qc_unassessed": qc_unassessed,
        "qc_pass_pct": round(qc_pass / total * 100, 1) if total else 0,
        "gcf_yes": gcf_yes,
        "gcf_pct": round(gcf_yes / total * 100, 1) if total else 0,
        "total_bases": total_bases,
        "map_skipped": len(skipped),
        "top_countries": _top(countries, 20),
        "top_sources": _top(sources, 20),
        "top_hosts": _top(hosts, 15),
        "year_dist": [[y, year_c[y]] for y in years_sorted],
        "assembly_dist": _top(assemblies, len(assemblies)),
        "continent_dist": _top(continent_c, len(continent_c)),
        "platform_dist": plat_dist,
        "country_markers": markers,
        "heatmap_cs": _heatmap(cs_pairs, 15, 10),
        "heatmap_ch": _heatmap(ch_pairs, 15, 10),
        "heatmap_sh": _heatmap(sh_pairs, 12, 10),
        "heatmap_cp": _heatmap(cp_pairs, 15, 10),
        "size_dist": size_dist,
        "gc_dist": gc_dist,
        "filter_values": filter_values,
        "generated": datetime.now().strftime("%Y-%m-%d %H:%M"),
    }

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


# =========================================================================
# CSS — geography panels (on top of the canonical CSS_BASE chassis)
# =========================================================================
CSS_GEO = """
/* ── Chart cards ── */
.chart-grid{display:grid;gap:20px;margin-bottom:24px;}
.chart-grid.two{grid-template-columns:repeat(auto-fit,minmax(440px,1fr));}
.chart-card{background:var(--card);border-radius:14px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);padding:20px 22px;transition:all .2s;}
.chart-card:hover{box-shadow:0 8px 24px rgba(0,0,0,.08);}
.chart-card h3{font-size:1.05em;color:var(--navy);font-weight:800;margin-bottom:4px;}
.chart-card .chart-sub{font-size:.82em;color:var(--muted);margin-bottom:16px;}
.chart-canvas-wrap{position:relative;height:340px;}
.chart-canvas-wrap.tall{height:520px;}
.chart-canvas-wrap.short{height:280px;}
.chart-canvas-wrap.hist{height:300px;}
.chart-card.clickable-note{font-size:.78em;color:var(--muted);}

/* ── World map ── */
.map-card{padding:12px;}
#worldmap{width:100%;height:560px;border-radius:10px;z-index:0;}
.map-legend{display:flex;gap:16px;flex-wrap:wrap;padding:12px 8px 4px;font-size:.82em;color:var(--muted);font-weight:600;}
.map-legend .item{display:inline-flex;align-items:center;gap:6px;cursor:pointer;padding:3px 8px;border-radius:8px;border:1px solid transparent;transition:all .15s;}
.map-legend .item:hover{background:__ACCENT__14;border-color:__ACCENT__44;}
.map-legend .item.active{background:__ACCENT__22;border-color:__ACCENT__88;}
.map-legend .dot{width:12px;height:12px;border-radius:50%;border:2px solid #fff;box-shadow:0 1px 3px rgba(0,0,0,.2);}

/* ── Heatmaps ── */
.heatmap-wrap{overflow-x:auto;margin-top:10px;}
.heatmap-table{border-collapse:separate;border-spacing:3px;font-size:.82em;}
.heatmap-table th{font-weight:700;color:#475569;padding:6px 8px;font-family:'SF Mono',Monaco,monospace;font-size:.78em;text-align:center;white-space:nowrap;}
.heatmap-table th.row-header{text-align:right;padding-right:10px;font-family:inherit;font-size:.88em;color:#1e293b;}
.heatmap-table td{width:48px;height:32px;text-align:center;vertical-align:middle;font-weight:700;border-radius:5px;color:#fff;font-size:.78em;font-family:'SF Mono',Monaco,monospace;transition:transform .12s;}
.heatmap-table td:hover{transform:scale(1.12);z-index:2;box-shadow:0 2px 8px rgba(0,0,0,.2);}

/* ── Filter shell ── */
.filter-shell{background:var(--card);border:1px solid var(--border);border-radius:12px;padding:16px 20px;box-shadow:0 2px 8px rgba(0,0,0,.04);margin-bottom:12px;}
.filter-top{display:flex;gap:12px;flex-wrap:wrap;align-items:flex-end;}
.filter-top .title{font-size:.95em;font-weight:800;color:var(--navy);margin-right:6px;align-self:center;}
.filter-label{display:flex;flex-direction:column;gap:4px;font-size:.72em;color:var(--muted);font-weight:700;text-transform:uppercase;letter-spacing:.3px;}
.filter-select{padding:9px 12px;border:2px solid var(--border);border-radius:8px;background:#fff;font-size:.9em;font-family:inherit;color:var(--text);min-width:120px;max-width:220px;cursor:pointer;outline:none;transition:border .15s;}
.filter-select:focus{border-color:var(--accent);}
.clear-btn{padding:9px 16px;border:2px solid var(--border);border-radius:8px;background:#fff;color:var(--muted);font-weight:700;font-size:.82em;text-transform:uppercase;letter-spacing:.4px;cursor:pointer;font-family:inherit;transition:all .15s;}
.clear-btn:hover{border-color:var(--accent);color:var(--accent);}

/* ── Filter chips ── */
.filter-chips{display:flex;gap:8px;flex-wrap:wrap;margin-bottom:12px;min-height:4px;}
.chip{display:inline-flex;align-items:center;gap:6px;background:__ACCENT__14;border:1px solid __ACCENT__55;color:#0e7490;border-radius:16px;padding:4px 10px;font-size:.8em;font-weight:600;}
.chip button{background:none;border:none;color:inherit;font-size:1.05em;cursor:pointer;padding:0 2px;line-height:1;}
.chip button:hover{color:#dc2626;}

/* ── Live snapshot ── */
.snapshot{background:linear-gradient(135deg,__ACCENT__12,var(--card) 60%);border:1px solid __ACCENT__44;border-left:4px solid var(--accent);border-radius:12px;padding:14px 20px;margin-bottom:20px;}
.snap-title{font-size:.74em;font-weight:800;text-transform:uppercase;letter-spacing:1px;color:var(--accent-dark);margin-bottom:5px;}
.snap-body{font-size:.92em;color:#334155;}
.snap-body strong{color:var(--accent-dark);}

/* ── Search + export bar ── */
.controls{background:var(--card);border:1px solid var(--border);border-radius:12px;padding:14px 18px;box-shadow:0 2px 8px rgba(0,0,0,.04);margin-bottom:16px;display:flex;flex-wrap:wrap;gap:12px;align-items:center;}
.search-wrapper{position:relative;flex:1;min-width:260px;}
.search-wrapper input{width:100%;padding:10px 14px 10px 40px;border:2px solid var(--border);border-radius:8px;font-size:.95em;font-family:inherit;outline:none;transition:border .15s;}
.search-wrapper input:focus{border-color:var(--accent);box-shadow:0 0 0 3px __ACCENT__22;}
.search-wrapper::before{content:'🔍';position:absolute;left:14px;top:50%;transform:translateY(-50%);font-size:14px;opacity:.6;}
.search-hint{font-size:.72em;color:var(--muted);margin-top:4px;padding-left:4px;}
.export-bar{display:flex;gap:8px;flex-wrap:wrap;align-items:center;}
.sel-counter{font-size:.8em;font-weight:800;color:var(--accent-dark);background:__ACCENT__14;border:1px solid __ACCENT__44;border-radius:8px;padding:6px 10px;white-space:nowrap;}
.scope-select{padding:8px 10px;border:2px solid var(--border);border-radius:8px;background:#fff;font-family:inherit;font-size:.85em;color:var(--text);cursor:pointer;outline:none;}
.export-btn{padding:9px 14px;border:none;border-radius:8px;background:var(--accent);color:#fff;font-weight:700;font-size:.84em;cursor:pointer;font-family:inherit;transition:all .15s;box-shadow:0 2px 6px __ACCENT__55;}
.export-btn:hover{background:var(--accent-dark);transform:translateY(-1px);}
.export-btn.secondary{background:#fff;color:var(--accent-dark);border:2px solid __ACCENT__66;box-shadow:none;}
.export-btn.secondary:hover{background:__ACCENT__14;}
.export-btn.copy{background:var(--navy);}
.export-btn.copy:hover{background:#132c4a;}

/* ── Toast ── */
.toast{position:fixed;bottom:24px;left:50%;transform:translateX(-50%) translateY(80px);background:var(--navy);color:#fff;padding:12px 22px;border-radius:10px;font-weight:700;font-size:.9em;box-shadow:0 8px 24px rgba(0,0,0,.3);opacity:0;transition:all .25s;z-index:3000;pointer-events:none;max-width:80vw;}
.toast.show{opacity:1;transform:translateX(-50%) translateY(0);}

/* ── Loading banner ── */
.loading-banner{padding:28px;text-align:center;color:var(--muted);font-weight:600;}

/* ── Table ── */
.table-wrap{background:var(--card);border:1px solid var(--border);border-radius:12px;box-shadow:0 2px 8px rgba(0,0,0,.04);overflow:hidden;}
.table-scroll{overflow-x:auto;}
#data-table{width:100%;border-collapse:collapse;font-size:.88em;}
#data-table thead th{background:#f1f5f9;padding:11px 12px;text-align:left;font-weight:800;color:#334155;font-size:.76em;text-transform:uppercase;letter-spacing:.4px;border-bottom:2px solid var(--border);cursor:pointer;user-select:none;white-space:nowrap;position:sticky;top:0;}
#data-table thead th:hover{background:#e2e8f0;}
#data-table thead th.sorted-asc::after{content:' ▲';color:var(--accent);}
#data-table thead th.sorted-desc::after{content:' ▼';color:var(--accent);}
#data-table tbody td{padding:9px 12px;border-bottom:1px solid #f1f5f9;white-space:nowrap;}
#data-table tbody tr:hover td{background:__ACCENT__0a;}
#data-table tbody tr.selected td{background:__ACCENT__1a;}
.checkbox-col{width:34px;text-align:center;}
.checkbox-col input{cursor:pointer;accent-color:var(--accent);}
.mono-cell{font-family:'SF Mono',Monaco,monospace;font-size:.9em;}
.dim{color:#cbd5e1;}
.accession-cell{font-family:'SF Mono',Monaco,monospace;font-weight:700;color:var(--accent-dark);}
.country-pill{background:__ACCENT__14;color:#0e7490;padding:2px 8px;border-radius:10px;font-size:.86em;font-weight:600;}
.source-pill{background:#ecfeff;color:#155e75;padding:2px 8px;border-radius:10px;font-size:.86em;font-weight:600;}
.year-pill{font-family:'SF Mono',Monaco,monospace;font-weight:700;color:#334155;}
.qc-pass{color:#059669;font-weight:800;}
.qc-mid{color:#b45309;font-weight:700;}
.qc-fail{color:#dc2626;font-weight:800;}
.qc-unassessed{color:#94a3b8;font-style:italic;}
.gcf-yes{color:#059669;font-weight:700;}
.acc-link{color:var(--navy);text-decoration:none;border-bottom:1px dotted #94a3b8;font-weight:700;font-family:'SF Mono',Monaco,monospace;font-size:.9em;}
.acc-link:hover{color:var(--accent-dark);border-bottom-color:var(--accent);}
.ext-link{color:#0e7490;text-decoration:none;border-bottom:1px dotted #94a3b8;font-weight:600;}
.ext-link:hover{color:var(--accent-dark);border-bottom-color:var(--accent);}
.filter-combo{position:relative;min-width:150px;max-width:230px;}
.filter-input{width:100%;padding:9px 12px;border:2px solid var(--border);border-radius:8px;background:#fff;font-size:.88em;font-family:inherit;color:var(--text);outline:none;transition:border .15s;}
.filter-input:focus{border-color:var(--accent);box-shadow:0 0 0 3px __ACCENT__22;}
.filter-input::placeholder{color:#94a3b8;font-weight:500;}
.filter-drop{display:none;position:absolute;top:calc(100% + 4px);left:0;right:0;background:#fff;border:1px solid var(--border);border-radius:10px;box-shadow:0 12px 32px rgba(0,0,0,.15);max-height:280px;overflow-y:auto;z-index:600;}
.filter-drop.open{display:block;}
.filter-drop .opt{padding:7px 12px;font-size:.85em;cursor:pointer;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;}
.filter-drop .opt:hover{background:__ACCENT__14;color:#0e7490;}
.filter-drop .none{padding:10px 12px;font-size:.82em;color:#94a3b8;font-style:italic;cursor:default;}
.col-panel-actions{display:flex;gap:8px;margin-bottom:8px;padding-bottom:8px;border-bottom:1px solid var(--border);}
.col-panel-actions button{flex:1;padding:6px 10px;border:1px solid var(--border);border-radius:6px;background:#fff;font-family:inherit;font-size:.8em;font-weight:700;color:var(--text);cursor:pointer;transition:all .15s;}
.col-panel-actions button:hover{border-color:var(--accent);color:var(--accent);}
.empty-state{text-align:center;padding:48px 20px;color:var(--muted);}
.empty-state .icon{font-size:3em;opacity:.4;margin-bottom:12px;}

/* ── Column panel ── */
.col-toggle-wrap{position:relative;}
.col-toggle-btn{padding:9px 16px;border:2px solid var(--border);border-radius:8px;background:#fff;font-weight:700;font-size:.84em;cursor:pointer;font-family:inherit;color:var(--muted);transition:all .15s;}
.col-toggle-btn:hover{border-color:var(--accent);color:var(--accent);}
.col-panel{display:none;position:absolute;top:calc(100% + 8px);right:0;background:#fff;border:1px solid var(--border);border-radius:12px;box-shadow:0 12px 32px rgba(0,0,0,.15);padding:14px;z-index:500;max-height:420px;overflow-y:auto;width:240px;}
.col-panel.open{display:block;}
.col-panel label{display:flex;align-items:center;gap:8px;padding:5px 4px;font-size:.85em;font-weight:500;cursor:pointer;border-radius:6px;}
.col-panel label:hover{background:__ACCENT__0f;}
.col-panel input{accent-color:var(--accent);}
.col-group-header{font-size:.7em;font-weight:800;text-transform:uppercase;letter-spacing:1px;color:var(--muted);margin:10px 0 4px;padding-bottom:4px;border-bottom:1px solid var(--border);}
.col-group-header:first-child{margin-top:0;}

/* ── Pagination ── */
.pagination{display:flex;gap:10px;align-items:center;justify-content:center;padding:14px;border-top:1px solid var(--border);flex-wrap:wrap;}
.pagination button{padding:8px 16px;border:2px solid var(--border);border-radius:8px;background:#fff;font-family:inherit;font-weight:700;font-size:.85em;cursor:pointer;color:var(--muted);transition:all .15s;}
.pagination button:hover:not(:disabled){border-color:var(--accent);color:var(--accent);}
.pagination button:disabled{opacity:.4;cursor:default;}
.page-info{font-size:.85em;font-weight:700;color:var(--muted);}
.page-size-label{font-size:.8em;color:var(--muted);font-weight:600;display:flex;align-items:center;gap:6px;}
.page-size-label select{padding:6px 8px;border:2px solid var(--border);border-radius:8px;font-family:inherit;cursor:pointer;}

@media (max-width:760px){.chart-grid.two{grid-template-columns:1fr;}#worldmap{height:380px;}}
"""


# =========================================================================
# HTML
# =========================================================================
HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Geography &amp; Assembly QC — PSEUDA</title>
<meta name="description" content="Interactive world map, geography, epidemiology, and assembly QC for the PSEUDA Pseudomonas aeruginosa catalogue.">
<link rel="stylesheet" href="__LEAFLET_CSS__">
<style>
__CSS_BASE__
__CSS_GEO__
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
        <a href="geography.html" class="active">Geography</a>
        <a href="statistics.html">Statistics</a>
        <a href="lineages.html">Lineages</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="eyebrow">🌍 PSEUDA GEOGRAPHY VIEW</div>
        <h1>🌍 Geography &amp; Assembly QC</h1>
        <div class="subtitle">Country, source, host, and assembly quality for every PSEUDA genome — click the map, the charts, or the filters to explore</div>
        <div class="stat-row">
            <div class="stat-card highlight"><div class="value">__TOTAL__</div><div class="label">Total Genomes</div></div>
            <div class="stat-card"><div class="value">__NCOUNTRIES__</div><div class="label">Countries</div></div>
            <div class="stat-card"><div class="value">__NSOURCES__</div><div class="label">Source Categories</div></div>
            <div class="stat-card highlight"><div class="value">__QCPASS__</div><div class="label">CheckM-validated (__QCPASS_PCT__%)</div></div>
            <div class="stat-card warn"><div class="value">__QCUNASSESSED__</div><div class="label">No CheckM assessment</div></div>
            <div class="stat-card"><div class="value">__GCFYES__</div><div class="label">With RefSeq sibling (__GCF_PCT__%)</div></div>
            <div class="stat-card"><div class="value">__GBP__</div><div class="label">Total sequence</div></div>
            <div class="stat-card"><div class="value">__YEAR_RANGE__</div><div class="label">Collection years</div></div>
        </div>
    </div>
</header>

<main>

    <details class="howto">
        <summary>📖 How to use this page</summary>
        <div class="howto-body">
            <ul>
                <li><strong>Click a map bubble, a chart bar, or a donut slice</strong> — the
                    whole page filters to that country / source / continent instantly.
                    Click a map-legend continent to filter by continent.</li>
                <li><strong>Filter dropdowns</strong> combine: continent × country × source ×
                    host × year × assembly level × platform × CheckM QC × RefSeq.</li>
                <li><strong>Select rows</strong> with the checkboxes, then use the
                    <strong>📋 Copy</strong> buttons or download <strong>TSV / CSV / JSON /
                    Accessions</strong> — the scope selector picks filtered or selected rows.</li>
                <li><strong>⚙ Columns</strong> toggles QC and provenance columns (CheckM, N50,
                    contigs, submitter, release date, raw isolation source…); use
                    <strong>Show all</strong> / <strong>Reset</strong> at the top of the panel,
                    and your choice is remembered.</li>
                <li><strong>Filter dropdowns are searchable</strong> — click one and type to
                    narrow the list; every country, source, host and platform is included with
                    no cap. Pick a value to filter; editing the text lifts the pick.</li>
                <li><strong>Every identifier is a clickable NCBI link</strong> — accessions,
                    RefSeq (GCF/GCA), BioSample, BioProject, WGS projects and SRA
                    run/experiment/sample open the matching NCBI page in a new tab.</li>
                <li>The <strong>live snapshot</strong> under the filters always describes the
                    current selection in plain English.</li>
            </ul>
        </div>
    </details>

    <h2 class="section-title">🗺️ World distribution</h2>
    <p class="section-desc">Bubble size is proportional to genome count, colored by continent.
        <strong>Click any bubble to filter by that country</strong>, or click a continent in the
        legend to filter by continent.</p>
    <div class="chart-card map-card">
        <div id="worldmap"></div>
        <div class="map-legend" id="map-legend"></div>
    </div>

    <h2 class="section-title">🌍 Countries &amp; continents</h2>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🏆 Top 20 countries</h3>
            <div class="chart-sub">Samples with documented country · click a bar to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="countryChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🌐 Continent distribution</h3>
            <div class="chart-sub">Country → continent rollup · click a slice to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="continentChart"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">🧫 Sources, hosts &amp; assembly</h2>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🏥 Isolation source distribution</h3>
            <div class="chart-sub">Normalized source categories (top 20) · click a bar to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="sourceChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🦠 Top host species</h3>
            <div class="chart-sub">Host of isolation (human, livestock, environment…)</div>
            <div class="chart-canvas-wrap tall"><canvas id="hostChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🧱 Assembly level</h3>
            <div class="chart-sub">Complete genome, chromosome, scaffold, or contig</div>
            <div class="chart-canvas-wrap tall"><canvas id="assemblyChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🧬 Sequencing platform</h3>
            <div class="chart-sub">Top 15 normalized platforms · click a slice to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="platformChart"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">📅 Collection timeline &amp; sequence metrics</h2>
    <div class="chart-card" style="margin-bottom:20px;">
        <h3>📅 Collection year timeline</h3>
        <div class="chart-sub">Genomes by year of isolation</div>
        <div class="chart-canvas-wrap short"><canvas id="yearChart"></canvas></div>
    </div>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>📏 Genome size distribution</h3>
            <div class="chart-sub">Total assembly length (Mb)</div>
            <div class="chart-canvas-wrap hist"><canvas id="sizeChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🧮 GC content distribution</h3>
            <div class="chart-sub">GC % of each assembly</div>
            <div class="chart-canvas-wrap hist"><canvas id="gcChart"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">🌡️ Crosstabs</h2>
    <p class="section-desc">Darker = more genomes. Country-source, country-host, source-host, and
        country-platform associations across the collection.</p>
    <div class="chart-grid two" style="margin-bottom:12px;">
        <div class="chart-card">
            <h3>Country × Source</h3>
            <div class="chart-sub">Which source categories dominate each country</div>
            <div class="heatmap-wrap"><div id="hm-cs"></div></div>
        </div>
        <div class="chart-card">
            <h3>Country × Host</h3>
            <div class="chart-sub">Host species distribution across countries</div>
            <div class="heatmap-wrap"><div id="hm-ch"></div></div>
        </div>
        <div class="chart-card">
            <h3>Source × Host</h3>
            <div class="chart-sub">Where each host species is sampled from</div>
            <div class="heatmap-wrap"><div id="hm-sh"></div></div>
        </div>
        <div class="chart-card">
            <h3>Country × Platform</h3>
            <div class="chart-sub">Sequencing technology by country of origin</div>
            <div class="heatmap-wrap"><div id="hm-cp"></div></div>
        </div>
    </div>

    <h2 class="section-title">🎛️ Filter the genome table</h2>
    <div class="filter-shell">
        <div class="filter-top">
            <span class="title">🎛️ Filters</span>
__FILTER_HTML__
            <label class="filter-label">
                <span>Assembly QC</span>
                <select class="filter-select" data-filter-key="qc">
                    <option value="">All genomes</option>
                    <option value="pass">✓ CheckM pass (≥95/≤5)</option>
                    <option value="fail">Failed threshold</option>
                    <option value="unassessed">No CheckM</option>
                </select>
            </label>
            <label class="filter-label">
                <span>RefSeq</span>
                <select class="filter-select" data-filter-key="gcf">
                    <option value="">All</option>
                    <option value="Yes">Has GCF</option>
                    <option value="No">GCA only</option>
                </select>
            </label>
            <div class="col-toggle-wrap">
                <button class="col-toggle-btn" id="col-toggle-btn">⚙ Columns</button>
                <div class="col-panel" id="col-panel"></div>
            </div>
            <button class="clear-btn" id="flt-clear">✕ Clear all</button>
        </div>
    </div>
    <div class="filter-chips" id="filter-chips"></div>

    <div class="snapshot" id="snapshot"></div>

    <div class="controls">
        <div class="search-wrapper">
            <input type="text" id="search" placeholder="Search accession, country, source, host, strain, BioSample…">
            <div class="search-hint">Searches every visible column of the filtered rows</div>
        </div>
        <div class="export-bar">
            <span class="sel-counter" id="sel-counter">0 selected</span>
            <select class="scope-select" id="export-scope">
                <option value="filtered">Filtered rows</option>
                <option value="selected">Selected rows</option>
            </select>
            <button class="export-btn" data-fmt="tsv">⬇ TSV</button>
            <button class="export-btn" data-fmt="csv">⬇ CSV</button>
            <button class="export-btn" data-fmt="json">⬇ JSON</button>
            <button class="export-btn secondary" data-fmt="accessions">🧬 Accessions</button>
            <button class="export-btn copy" id="copy-rows">📋 Copy rows</button>
            <button class="export-btn copy" id="copy-accs">📋 Copy accessions</button>
        </div>
    </div>

    <div class="table-wrap">
        <div class="table-scroll">
            <table id="data-table">
                <thead id="table-head"></thead>
                <tbody id="table-body">
                    <tr><td colspan="10"><div class="loading-banner" id="loading-banner">⏳ Loading genomes…</div></td></tr>
                </tbody>
            </table>
        </div>
        <div class="pagination" id="pagination"></div>
    </div>

    <div class="note-block">
        <h3>📖 Reading this page</h3>
        <p>
            All metadata comes from NCBI BioSample records attached to PSEUDA genomes.
            The <strong>Assembly QC</strong> filter uses CheckM: genomes with ≥95% completeness
            and ≤5% contamination are labeled <em>pass</em>; genomes without any CheckM
            assessment are labeled <em>No CheckM</em>. The <strong>RefSeq</strong> filter shows
            whether a genome has a corresponding GCF assembly in RefSeq.
        </p>
        <p style="margin-top:10px;">
            Exports and clipboard copies honor the <strong>scope selector</strong>:
            <em>Filtered rows</em> exports everything matching the current filters (all
            __TOTAL__ rows if nothing is filtered); <em>Selected rows</em> exports only the
            rows you ticked. Copy buttons use the browser clipboard with a fallback for
            non-secure contexts. Column visibility is remembered between visits.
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

<script src="__LEAFLET_JS__"></script>
<script src="assets/chart.min.js"></script>
<script>
__JS__
</script>
</body>
</html>
"""


# =========================================================================
# JS
# =========================================================================
JS = r"""
// =========================================================================
// PSEUDA geography v3 — interactive browser
// =========================================================================
const STATS = __STATS__;
const CONTINENT_COLORS = __CONTINENT_COLORS__;
const COLUMNS = __COLUMNS__;
const DEFAULT_VISIBLE = __DEFAULT_VISIBLE__;
const DATA_URLS = __DATA_URLS__;
const TOTAL_EXPECTED = __TOTAL_EXPECTED__;

const ACCENT = '#06b6d4';
const PALETTE = ['#06b6d4','#3b82f6','#10b981','#f59e0b','#dc2626','#8b5cf6',
                 '#14b8a6','#ec4899','#6366f1','#f97316','#84cc16','#a855f7'];
const COL_STORE_KEY = 'pseuda-geog-cols-v5';

// NCBI Databases / Datasets links (same scheme as the other PSEUDA pages)
const NCBI_URLS = {
    accession:  'https://www.ncbi.nlm.nih.gov/datasets/genome/',
    biosample:  'https://www.ncbi.nlm.nih.gov/biosample/',
    bioproject: 'https://www.ncbi.nlm.nih.gov/bioproject/',
    nuccore:    'https://www.ncbi.nlm.nih.gov/nuccore/',
    sra_run:        'https://www.ncbi.nlm.nih.gov/sra/',
    sra_experiment: 'https://www.ncbi.nlm.nih.gov/sra/',
    sra_sample:     'https://www.ncbi.nlm.nih.gov/sra/'
};
function ncbiLink(v, base) {
    const raw = v == null ? '' : String(v).trim();
    if (!raw || raw === '—' || /^(na|n\/a|none|unknown|missing)$/i.test(raw))
        return '<span class="dim">—</span>';
    const values = raw.split(/[,;\s]+/)
        .map(x => x.trim())
        .filter(x => x && !/^(na|n\/a|none|unknown|missing)$/i.test(x));
    if (!values.length)
        return '<span class="dim">—</span>';
    return values.map(x =>
        '<a class="acc-link" target="_blank" rel="noopener" href="' +
        base + encodeURIComponent(x) + '">' + esc(x) + '</a>'
    ).join(', ');
}

let DATA = [];
let filtered = [];
const selected = new Set();
let filters = { continent:'', country:'', source:'', host:'', year:'',
                assembly_level:'', seq_tech:'', qc:'', gcf:'' };
let searchQ = '';
let sortKey = 'accession', sortAsc = true;
let currentPage = 1, pageSize = 50;
const charts = {};

const tbody = document.getElementById('table-body');
const thead = document.getElementById('table-head');
const paginationEl = document.getElementById('pagination');
const selCounter = document.getElementById('sel-counter');
const colPanel = document.getElementById('col-panel');
const colToggleBtn = document.getElementById('col-toggle-btn');
const searchInput = document.getElementById('search');

// ── helpers ──
function esc(s) {
    return String(s ?? '')
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}
function shortLabel(s, n) {
    n = n || 22; s = String(s);
    return s.length <= n ? s : s.slice(0, n - 1) + '…';
}
function fmtInt(v) { return (v === null || v === undefined || v === '') ? '' : Number(v).toLocaleString(); }
function fmtNum1(v) { return (v === null || v === undefined || v === '') ? '' : Number(v).toFixed(1); }

function isBlank(v) { return v === '' || v === null || v === undefined; }

// ── toast ──
let toastTimer = null;
function toast(msg) {
    let el = document.getElementById('toast');
    if (!el) {
        el = document.createElement('div');
        el.id = 'toast';
        el.className = 'toast';
        document.body.appendChild(el);
    }
    el.textContent = msg;
    el.classList.add('show');
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => el.classList.remove('show'), 2600);
}

// ── download + clipboard ──
function download(name, text, mime) {
    const blob = new Blob([text], { type: mime + ';charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = name;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 4000);
    toast('⬇ Downloaded ' + name);
}

function copyText(text, okMsg) {
    const done = () => toast(okMsg);
    const fallback = () => {
        const ta = document.createElement('textarea');
        ta.value = text;
        ta.style.position = 'fixed'; ta.style.opacity = '0';
        document.body.appendChild(ta);
        ta.focus(); ta.select();
        try {
            if (document.execCommand('copy')) done();
            else toast('⚠ Copy failed — select the rows manually');
        } catch (err) {
            toast('⚠ Copy failed — select the rows manually');
        }
        ta.remove();
    };
    if (navigator.clipboard && window.isSecureContext) {
        navigator.clipboard.writeText(text).then(done).catch(fallback);
    } else {
        fallback();
    }
}

// ── export set: all table columns + derived QC/RefSeq flags ──
const EXPORT_KEYS = COLUMNS.map(c => c[0]).concat(['qc', 'gcf_status']);
const EXPORT_LABELS = COLUMNS.map(c => c[1]).concat(['QC status', 'RefSeq']);
const EXPORT_LABEL_MAP = {};
COLUMNS.forEach(([k, l]) => EXPORT_LABEL_MAP[k] = l);
EXPORT_LABEL_MAP.qc = 'QC status';
EXPORT_LABEL_MAP.gcf_status = 'RefSeq';

function getScopeRows() {
    const scope = document.getElementById('export-scope').value;
    if (scope === 'selected') return DATA.filter(r => selected.has(r.accession));
    return filtered;
}
function exportCell(r, k) {
    const v = r[k];
    return isBlank(v) ? '' : String(v);
}

function bindExportButtons() {
    document.querySelectorAll('.export-btn[data-fmt]').forEach(btn => {
        btn.addEventListener('click', () => {
            const rows = getScopeRows();
            if (!rows.length) { toast('⚠ Nothing to export — no rows in scope'); return; }
            const stamp = new Date().toISOString().slice(0, 10);
            const base = 'pseuda_geography_' + stamp +
                (document.getElementById('export-scope').value === 'selected' ? '_selected' : '');
            const fmt = btn.dataset.fmt;
            if (fmt === 'tsv') {
                const lines = [EXPORT_LABELS.join('\t')];
                for (const r of rows) {
                    lines.push(EXPORT_KEYS.map(k => exportCell(r, k).replace(/\t/g, ' ')).join('\t'));
                }
                download(base + '.tsv', lines.join('\n'), 'text/tab-separated-values');
            } else if (fmt === 'csv') {
                const lines = [EXPORT_LABELS.map(x => '"' + x + '"').join(',')];
                for (const r of rows) {
                    lines.push(EXPORT_KEYS.map(k => '"' + exportCell(r, k).replace(/"/g, '""') + '"').join(','));
                }
                download(base + '.csv', lines.join('\n'), 'text/csv');
            } else if (fmt === 'json') {
                const out = rows.map(r => {
                    const o = {};
                    for (const k of EXPORT_KEYS) o[k] = isBlank(r[k]) ? '' : r[k];
                    return o;
                });
                download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
            } else if (fmt === 'accessions') {
                download(base + '_accessions.txt',
                         rows.map(r => r.accession).join('\n') + '\n', 'text/plain');
            }
        });
    });
    document.getElementById('copy-rows').addEventListener('click', () => {
        const rows = getScopeRows();
        if (!rows.length) { toast('⚠ Nothing to copy — no rows in scope'); return; }
        const lines = [EXPORT_LABELS.join('\t')];
        for (const r of rows) {
            lines.push(EXPORT_KEYS.map(k => exportCell(r, k).replace(/\t/g, ' ')).join('\t'));
        }
        copyText(lines.join('\n'), '📋 Copied ' + rows.length.toLocaleString() + ' rows to clipboard (TSV)');
    });
    document.getElementById('copy-accs').addEventListener('click', () => {
        const rows = getScopeRows();
        if (!rows.length) { toast('⚠ Nothing to copy — no rows in scope'); return; }
        copyText(rows.map(r => r.accession).join('\n'),
                 '📋 Copied ' + rows.length.toLocaleString() + ' accessions to clipboard');
    });
}

// ── column visibility (localStorage, v3 key) ──
function getColumnState() {
    try {
        const saved = JSON.parse(localStorage.getItem(COL_STORE_KEY));
        if (Array.isArray(saved) && saved.length === COLUMNS.length) return saved;
    } catch (err) { /* fresh start */ }
    return COLUMNS.map(([k]) => DEFAULT_VISIBLE.includes(k));
}
function saveColumnState(state) {
    try { localStorage.setItem(COL_STORE_KEY, JSON.stringify(state)); }
    catch (err) { /* private mode: session-only */ }
}
function getVisibleColumns() {
    const state = getColumnState();
    return COLUMNS.filter((_, i) => state[i]);
}

function setAllColumns(mode) {
    saveColumnState(mode === null
        ? COLUMNS.map(([k]) => DEFAULT_VISIBLE.includes(k))
        : COLUMNS.map(() => mode));
    renderColumnPanel();
    renderHead();
    renderBody();
    toast(mode === null ? '⚙ Columns reset to defaults' : '⚙ All columns shown');
}
function renderColumnPanel() {
    const state = getColumnState();
    const defaultSet = new Set(DEFAULT_VISIBLE);
    let html = '<div class="col-panel-actions">' +
        '<button id="col-show-all">Show all</button>' +
        '<button id="col-reset">Reset</button>' +
        '</div>';
    let lastGroup = null;
    COLUMNS.forEach((col, i) => {
        const group = defaultSet.has(col[0]) ? 'Default columns' : 'Additional QC / provenance';
        if (group !== lastGroup) {
            html += '<div class="col-group-header">' + group + '</div>';
            lastGroup = group;
        }
        html += '<label><input type="checkbox" data-idx="' + i + '"' +
            (state[i] ? ' checked' : '') + '><span>' + esc(col[1]) + '</span></label>';
    });
    colPanel.innerHTML = html;
    colPanel.querySelectorAll('input[type=checkbox]').forEach(cb => {
        cb.addEventListener('change', e => {
            const idx = parseInt(e.target.dataset.idx);
            const newState = getColumnState();
            newState[idx] = e.target.checked;
            saveColumnState(newState);
            renderHead();
            renderBody();
        });
    });
    const showAllBtn = document.getElementById('col-show-all');
    if (showAllBtn) showAllBtn.addEventListener('click', () => setAllColumns(true));
    const resetBtn = document.getElementById('col-reset');
    if (resetBtn) resetBtn.addEventListener('click', () => setAllColumns(null));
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

// ── filtering ──
function rowMatches(r) {
    for (const k of Object.keys(filters)) {
        const want = filters[k];
        if (!want) continue;
        if (k === 'qc') { if (r.qc !== want) return false; }
        else if (k === 'gcf') { if (r.gcf_status !== want) return false; }
        else if (String(r[k] ?? '') !== want) return false;
    }
    if (searchQ) {
        const hay = (String(r.accession) + '|' + COLUMNS.map(([k]) => String(r[k] ?? '')).join('|')).toLowerCase();
        if (!hay.includes(searchQ)) return false;
    }
    return true;
}

function applyFilters() {
    filtered = DATA.filter(rowMatches);
    currentPage = 1;
    renderChips();
    renderSnapshot();
    applySort();
    renderBody();
    renderPagination();
}

function setFilter(key, value, opts) {
    filters[key] = value;
    const sel = document.querySelector('.filter-select[data-filter-key="' + key + '"]');
    if (sel) sel.value = value;
    const inp = document.querySelector('.filter-input[data-filter-key="' + key + '"]');
    if (inp) inp.value = value;
    closeAllDrops();
    applyFilters();
    if (!(opts && opts.silent)) {
        const label = FILTER_LABELS[key] || key;
        if (value) toast('🎛️ Filtered: ' + label + ' = ' + value);
    }
}

const FILTER_LABELS = { continent: 'Continent', country: 'Country', source: 'Source',
                        host: 'Host', year: 'Year', assembly_level: 'Assembly level',
                        seq_tech: 'Platform', qc: 'Assembly QC', gcf: 'RefSeq' };

function renderChips() {
    const parts = [];
    for (const k of Object.keys(filters)) {
        if (!filters[k]) continue;
        let label = FILTER_LABELS[k] || k;
        let val = filters[k];
        if (k === 'qc') {
            val = val === 'pass' ? 'CheckM pass (≥95/≤5)'
                : val === 'fail' ? 'CheckM fail' : 'No CheckM';
        } else if (k === 'gcf') {
            val = val === 'Yes' ? 'Has GCF' : 'GCA only';
        }
        parts.push([k, label, val]);
    }
    if (searchQ) parts.push(['__search__', 'Search', '"' + searchQ + '"']);
    const el = document.getElementById('filter-chips');
    el.innerHTML = parts.map(([k, l, v]) =>
        '<span class="chip">' + esc(l) + ': <strong>' + esc(v) + '</strong>' +
        '<button data-clear="' + esc(k) + '" aria-label="Clear ' + esc(l) + ' filter">×</button></span>'
    ).join('');
    el.querySelectorAll('button[data-clear]').forEach(b => {
        b.addEventListener('click', () => {
            const k = b.dataset.clear;
            if (k === '__search__') { searchQ = ''; searchInput.value = ''; }
            else setFilter(k, '', { silent: true });
        });
    });
}

function renderSnapshot() {
    const n = filtered.length;
    if (!n) {
        document.getElementById('snapshot').innerHTML =
            '<div class="snap-title">Live snapshot</div>' +
            '<div class="snap-body">No genomes match the current filters — loosen a filter or hit ✕ Clear all.</div>';
        return;
    }
    let qcPass = 0, qcNo = 0, gcf = 0, countries = new Set();
    for (const r of filtered) {
        if (r.qc === 'pass') qcPass++;
        else if (r.qc === 'unassessed') qcNo++;
        if (r.gcf_status === 'Yes') gcf++;
        if (r.country) countries.add(r.country);
    }
    const parts = [];
    if (filters.continent) parts.push('from <strong>' + esc(filters.continent) + '</strong>');
    if (filters.country) parts.push('isolated in <strong>' + esc(filters.country) + '</strong>');
    if (filters.source) parts.push('from source <strong>' + esc(filters.source) + '</strong>');
    if (filters.host) parts.push('host <strong>' + esc(filters.host) + '</strong>');
    if (filters.year) parts.push('collected in <strong>' + esc(filters.year) + '</strong>');
    if (filters.assembly_level) parts.push('assembly <strong>' + esc(filters.assembly_level) + '</strong>');
    if (filters.seq_tech) parts.push('sequenced on <strong>' + esc(filters.seq_tech) + '</strong>');
    const desc = parts.length ? ' — ' + parts.join(', ') + '.' : ' across the full collection.';
    document.getElementById('snapshot').innerHTML =
        '<div class="snap-title">Live snapshot</div>' +
        '<div class="snap-body"><strong>' + n.toLocaleString() + '</strong> genomes' + desc + ' ' +
        'Spanning <strong>' + countries.size.toLocaleString() + '</strong> countries · ' +
        '<strong>' + qcPass.toLocaleString() + '</strong> (' + (qcPass / n * 100).toFixed(1) + '%) CheckM-validated · ' +
        '<strong>' + qcNo.toLocaleString() + '</strong> with no CheckM assessment · ' +
        '<strong>' + gcf.toLocaleString() + '</strong> (' + (gcf / n * 100).toFixed(1) + '%) with a RefSeq sibling.' +
        '</div>';
}

// ── sorting ──
function colType(key) {
    const c = COLUMNS.find(x => x[0] === key);
    return c ? c[2] : 'string';
}
function applySort() {
    const type = colType(sortKey);
    filtered.sort((a, b) => {
        let av = a[sortKey], bv = b[sortKey];
        if (type === 'number') {
            const an = (av === null || av === undefined) ? -Infinity : av;
            const bn = (bv === null || bv === undefined) ? -Infinity : bv;
            return sortAsc ? an - bn : bn - an;
        }
        const as = String(av ?? ''), bs = String(bv ?? '');
        const cmp = as.localeCompare(bs);
        return sortAsc ? cmp : -cmp;
    });
}

// ── table ──
function renderHead() {
    const cols = getVisibleColumns();
    let html = '<tr><th class="checkbox-col"><input type="checkbox" id="select-all" aria-label="Select all rows on this page"></th>';
    for (const [key, label] of cols) {
        const arrow = key === sortKey ? (sortAsc ? ' class="sorted-asc"' : ' class="sorted-desc"') : '';
        html += '<th data-key="' + key + '"' + arrow + '>' + esc(label) + '</th>';
    }
    thead.innerHTML = html;
    thead.querySelectorAll('th[data-key]').forEach(th => {
        th.addEventListener('click', () => {
            const key = th.dataset.key;
            if (sortKey === key) sortAsc = !sortAsc;
            else { sortKey = key; sortAsc = true; }
            applySort();
            renderHead();
            renderBody();
        });
    });
    const selectAll = document.getElementById('select-all');
    if (selectAll) {
        selectAll.addEventListener('change', e => {
            getVisibleRows().forEach(r => {
                if (e.target.checked) selected.add(r.accession);
                else selected.delete(r.accession);
            });
            renderBody();
        });
    }
}

function getVisibleRows() {
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}

function renderBody() {
    if (!DATA.length) return;   // pre-load: keep the loading banner
    const cols = getVisibleColumns();
    const rows = getVisibleRows();
    if (!rows.length) {
        tbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '">' +
            '<div class="empty-state"><div class="icon">🔍</div>' +
            '<div>No matching rows</div></div></td></tr>';
        updateSelCounter(); updateSelectAll(); return;
    }
    tbody.innerHTML = rows.map(row => {
        const isSel = selected.has(row.accession);
        let cells = '<td class="checkbox-col"><input type="checkbox" class="row-check" data-acc="' +
            esc(row.accession) + '" aria-label="Select ' + esc(row.accession) + '"' +
            (isSel ? ' checked' : '') + '></td>';
        for (const [key] of cols) cells += '<td>' + formatCell(key, row[key], row) + '</td>';
        return '<tr class="' + (isSel ? 'selected' : '') + '" data-acc="' + esc(row.accession) + '">' +
            cells + '</tr>';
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
    updateSelCounter(); updateSelectAll();
}

function updateSelectAll() {
    const cb = document.getElementById('select-all');
    if (!cb) return;
    const pageRows = getVisibleRows();
    const allSel = pageRows.length > 0 && pageRows.every(r => selected.has(r.accession));
    const anySel = pageRows.some(r => selected.has(r.accession));
    cb.checked = allSel;
    cb.indeterminate = anySel && !allSel;
}

function updateSelCounter() {
    selCounter.textContent = selected.size.toLocaleString() + ' selected';
}

function formatCell(key, val, row) {
    if (isBlank(val)) return '<span class="dim">—</span>';
    if (key === 'accession') return ncbiLink(val, NCBI_URLS.accession);
    if (key === 'country') return '<span class="country-pill">' + esc(val) + '</span>';
    if (key === 'continent') {
        const col = CONTINENT_COLORS[val] || '#94a3b8';
        return '<span style="color:' + col + ';font-weight:700;">' + esc(val) + '</span>';
    }
    if (key === 'source') return '<span class="source-pill">' + esc(val) + '</span>';
    if (key === 'year') return '<span class="year-pill">' + esc(val) + '</span>';
    if (key === 'total_length' || key === 'n50_contig' || key === 'n50_scaffold') {
        return '<span class="mono-cell">' + fmtInt(val) + '</span>';
    }
    if (key === 'n_contigs' || key === 'n_scaffolds') {
        return '<span class="mono-cell">' + esc(val) + '</span>';
    }
    if (key === 'gc_percent') {
        return '<span class="mono-cell">' + fmtNum1(val) + '</span>';
    }
    if (key === 'checkm_completeness') {
        const cls = val >= 95 ? 'qc-pass' : (val >= 80 ? 'qc-mid' : 'qc-fail');
        return '<span class="' + cls + '">' + fmtNum1(val) + '</span>';
    }
    if (key === 'checkm_contamination') {
        const cls = val <= 5 ? 'qc-pass' : (val <= 10 ? 'qc-mid' : 'qc-fail');
        return '<span class="' + cls + '">' + fmtNum1(val) + '</span>';
    }
    if (key === 'gcf_accession') return ncbiLink(val, NCBI_URLS.accession);
    if (key === 'gca_accession') return ncbiLink(val, NCBI_URLS.accession);
    if (key === 'biosample') return ncbiLink(val, NCBI_URLS.biosample);
    if (key === 'bioproject') return ncbiLink(val, NCBI_URLS.bioproject);
    if (key === 'wgs_project') return ncbiLink(val, NCBI_URLS.nuccore);
    if (['sra_run', 'sra_experiment', 'sra_sample'].includes(key))
        return ncbiLink(val, NCBI_URLS[key]);
    if (key === 'checkm_marker_set') return '<span class="mono-cell">' + esc(val) + '</span>';
    return esc(val);
}

// ── pagination ──
function renderPagination() {
    const totalPages = Math.max(1, Math.ceil(filtered.length / pageSize));
    paginationEl.innerHTML =
        '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>← Prev</button>' +
        '<span class="page-info">Page ' + currentPage + ' / ' + totalPages +
        ' · ' + filtered.length.toLocaleString() + ' rows</span>' +
        '<button id="next-page"' + (currentPage === totalPages ? ' disabled' : '') + '>Next →</button>' +
        '<label class="page-size-label">Show <select id="page-size">' +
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
    document.getElementById('page-size').addEventListener('change', e => {
        pageSize = parseInt(e.target.value, 10);
        currentPage = 1;
        renderBody(); renderPagination();
    });
}

// ── charts ──
Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';

function makeDonut(id, items, colorFor, onClick) {
    const ctx = document.getElementById(id);
    if (!ctx) return;
    if (charts[id]) charts[id].destroy();
    charts[id] = new Chart(ctx, {
        type: 'doughnut',
        data: { labels: items.map(x => x.label),
                 datasets: [{ data: items.map(x => x.count),
                              backgroundColor: items.map((x, i) => colorFor(x.label, i)),
                              borderColor: '#fff', borderWidth: 3 }] },
        options: { responsive: true, maintainAspectRatio: false, cutout: '58%',
                   onClick: onClick,
                   onHover: (e, els) => { e.native.target.style.cursor = (els.length && onClick) ? 'pointer' : 'default'; },
                   plugins: { legend: { position: 'right', labels: { font: { size: 11 } } } } },
    });
}

function makeHBar(id, items, palette, onClick) {
    const ctx = document.getElementById(id);
    if (!ctx) return;
    if (charts[id]) charts[id].destroy();
    charts[id] = new Chart(ctx, {
        type: 'bar',
        data: { labels: items.map(x => shortLabel(x.label, 26)),
                 datasets: [{ data: items.map(x => x.count),
                              backgroundColor: items.map((_, i) => palette[i % palette.length]),
                              borderRadius: 5 }] },
        options: { responsive: true, maintainAspectRatio: false, indexAxis: 'y',
                   onClick: onClick,
                   onHover: (e, els) => { e.native.target.style.cursor = (els.length && onClick) ? 'pointer' : 'default'; },
                   plugins: { legend: { display: false },
                              tooltip: { callbacks: { label: c => c.parsed.x.toLocaleString() + ' genomes' } } },
                   scales: { x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                             y: { grid: { display: false }, ticks: { font: { size: 11 } } } } },
    });
}

function makeLine(id, labels, data) {
    const ctx = document.getElementById(id);
    if (!ctx) return;
    if (charts[id]) charts[id].destroy();
    charts[id] = new Chart(ctx, {
        type: 'line',
        data: { labels: labels,
                 datasets: [{ label: 'Genomes', data: data,
                              borderColor: ACCENT,
                              backgroundColor: 'rgba(6,182,212,0.15)',
                              borderWidth: 2.5, pointRadius: 2.5,
                              pointHoverRadius: 6, tension: 0.25, fill: true }] },
        options: { responsive: true, maintainAspectRatio: false,
                   plugins: { legend: { display: false } },
                   scales: { y: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                             x: { grid: { display: false } } } },
    });
}

function makeHist(id, bins) {
    const ctx = document.getElementById(id);
    if (!ctx) return;
    if (charts[id]) charts[id].destroy();
    charts[id] = new Chart(ctx, {
        type: 'bar',
        data: { labels: bins.map(b => b[0]),
                 datasets: [{ data: bins.map(b => b[1]),
                              backgroundColor: ACCENT, borderRadius: 3 }] },
        options: { responsive: true, maintainAspectRatio: false,
                   plugins: { legend: { display: false },
                              tooltip: { callbacks: { label: c => c.parsed.y.toLocaleString() + ' genomes' } } },
                   scales: { x: { ticks: { maxRotation: 60, minRotation: 45, font: { size: 10 } }, grid: { display: false } },
                             y: { beginAtZero: true, grid: { color: '#f1f5f9' } } } },
    });
}

function makeHeatmap(elId, hm) {
    const el = document.getElementById(elId);
    if (!el) return;
    if (!hm.rows.length || !hm.cols.length) {
        el.innerHTML = '<div style="color:#94a3b8;padding:16px;text-align:center;">Not enough paired data</div>';
        return;
    }
    const max = Math.max(1, ...hm.data.flat());
    const stops = [[240,249,255],[186,230,253],[125,211,252],[56,189,248],[2,132,199],[12,74,110]];
    const colorFor = v => {
        if (v === 0) return '#f8fafc';
        const t = Math.pow(v / max, 0.55);
        const [r, g, b] = stops[Math.min(stops.length - 1, Math.floor(t * stops.length))];
        return 'rgb(' + r + ',' + g + ',' + b + ')';
    };
    const textColor = v => Math.pow(v / max, 0.55) > 0.4 ? '#fff' : '#0c4a6e';
    let html = '<table class="heatmap-table"><thead><tr><th></th>';
    for (const c of hm.cols) html += '<th>' + esc(shortLabel(c, 14)) + '</th>';
    html += '</tr></thead><tbody>';
    for (let i = 0; i < hm.rows.length; i++) {
        html += '<tr><th class="row-header">' + esc(shortLabel(hm.rows[i], 20)) + '</th>';
        for (let j = 0; j < hm.cols.length; j++) {
            const v = hm.data[i][j];
            html += '<td style="background:' + colorFor(v) + ';color:' + textColor(v) +
                ';" title="' + esc(hm.rows[i] + ' × ' + hm.cols[j]) + ': ' + v + '">' +
                (v > 0 ? v : '') + '</td>';
        }
        html += '</tr>';
    }
    el.innerHTML = html + '</tbody></table>';
}

function toggleContinent(cont) {
    setFilter('continent', filters.continent === cont ? '' : cont);
}

function renderCharts() {
    makeHBar('countryChart',
        STATS.top_countries.map(x => ({ label: x[0], count: x[1] })), PALETTE,
        (e, els) => {
            if (!els.length) return;
            setFilter('country', STATS.top_countries[els[0].index][0]);
        });

    makeDonut('continentChart',
        STATS.continent_dist.map(x => ({ label: x[0], count: x[1] })),
        (label) => CONTINENT_COLORS[label] || '#94a3b8',
        (e, els) => {
            if (!els.length) return;
            toggleContinent(STATS.continent_dist[els[0].index][0]);
        });

    makeHBar('sourceChart',
        STATS.top_sources.map(x => ({ label: x[0], count: x[1] })), PALETTE,
        (e, els) => {
            if (!els.length) return;
            setFilter('source', STATS.top_sources[els[0].index][0]);
        });

    makeHBar('hostChart',
        STATS.top_hosts.map(x => ({ label: x[0], count: x[1] })), PALETTE);

    const ASM_COLORS = { 'Complete Genome': '#10b981', 'Chromosome': ACCENT,
                         'Scaffold': '#f59e0b', 'Contig': '#dc2626' };
    makeDonut('assemblyChart',
        STATS.assembly_dist.map(x => ({ label: x[0], count: x[1] })),
        (label) => ASM_COLORS[label] || '#94a3b8');

    makeDonut('platformChart',
        STATS.platform_dist.map(x => ({ label: x[0], count: x[1] })),
        (_, i) => PALETTE[i % PALETTE.length],
        (e, els) => {
            if (!els.length) return;
            const label = STATS.platform_dist[els[0].index][0];
            if (label.indexOf('Other (') === 0) return;
            setFilter('seq_tech', label);
        });

    makeLine('yearChart',
        STATS.year_dist.map(x => x[0]), STATS.year_dist.map(x => x[1]));

    makeHist('sizeChart', STATS.size_dist);
    makeHist('gcChart', STATS.gc_dist);

    makeHeatmap('hm-cs', STATS.heatmap_cs);
    makeHeatmap('hm-ch', STATS.heatmap_ch);
    makeHeatmap('hm-sh', STATS.heatmap_sh);
    makeHeatmap('hm-cp', STATS.heatmap_cp);
}

// ── world map ──
function renderWorldMap(markers) {
    const mapEl = document.getElementById('worldmap');
    if (!mapEl) return;
    if (typeof L === 'undefined') {
        mapEl.innerHTML = '<div style="padding:40px;text-align:center;color:#64748b;">' +
            '⚠️ Map requires Leaflet (CDN). Check your internet connection and reload.</div>';
        return;
    }
    const map = L.map('worldmap', { worldCopyJump: true, scrollWheelZoom: false })
        .setView([20, 0], 2);
    L.tileLayer('https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png', {
        attribution: '&copy; OpenStreetMap', maxZoom: 8, minZoom: 2,
    }).addTo(map);

    const maxCount = Math.max(1, ...markers.map(m => m.count));
    const scale = Math.sqrt(maxCount);
    const legendCounts = {};
    markers.forEach(m => {
        const radius = Math.max(3, (Math.sqrt(m.count) / scale) * 34);
        const color = CONTINENT_COLORS[m.continent] || '#94a3b8';
        legendCounts[m.continent] = (legendCounts[m.continent] || 0) + m.count;
        L.circleMarker([m.lat, m.lng], {
            radius: radius, fillColor: color, color: '#ffffff',
            weight: 1.5, fillOpacity: 0.65, opacity: 0.9,
        })
        .bindPopup(
            '<b>' + esc(m.country) + '</b><br>' +
            '<span style="color:#64748b;font-size:0.9em;">' + esc(m.continent) + '</span><br>' +
            '<strong style="color:' + ACCENT + ';font-size:1.1em;">' +
            m.count.toLocaleString() + '</strong> genomes<br>' +
            '<span style="color:#0e7490;font-size:0.85em;">Click to filter</span>'
        )
        .addTo(map)
        .on('click', () => setFilter('country', m.country));
    });

    const legendEl = document.getElementById('map-legend');
    if (legendEl) {
        legendEl.innerHTML = Object.entries(legendCounts)
            .sort((a, b) => b[1] - a[1])
            .map(([cont, cnt]) =>
                '<span class="item" data-cont="' + esc(cont) + '" role="button" tabindex="0">' +
                '<span class="dot" style="background:' + (CONTINENT_COLORS[cont] || '#94a3b8') + ';"></span>' +
                esc(cont) + ' (' + cnt.toLocaleString() + ')</span>')
            .join('');
        legendEl.querySelectorAll('.item').forEach(item => {
            item.addEventListener('click', () => toggleContinent(item.dataset.cont));
        });
    }
}

// ── searchable filter combos (custom panel, no option caps) ──
const FILTER_OPTIONS = STATS.filter_values || {};
function closeAllDrops(except) {
    document.querySelectorAll('.filter-drop.open').forEach(d => {
        if (d !== except) d.classList.remove('open');
    });
}
function renderDrop(key, dropEl, term) {
    const opts = FILTER_OPTIONS[key] || [];
    const t = (term || '').trim().toLowerCase();
    const matches = t ? opts.filter(v => v.toLowerCase().includes(t)) : opts;
    if (!matches.length) {
        dropEl.innerHTML = '<div class="none">No matches' +
            (t ? ' for "' + esc(term) + '"' : '') + '</div>';
    } else {
        dropEl.innerHTML = matches.slice(0, 2000).map(v =>
            '<div class="opt" data-value="' + esc(v) + '">' + esc(v) + '</div>').join('');
    }
    dropEl.classList.add('open');
    dropEl.querySelectorAll('.opt').forEach(o => {
        o.addEventListener('mousedown', e => {
            e.preventDefault();
            const v = o.dataset.value;
            filters[key] = v;
            const inp = document.querySelector('.filter-input[data-filter-key="' + key + '"]');
            if (inp) inp.value = v;
            closeAllDrops();
            applyFilters();
            toast('🎛️ Filtered: ' + (FILTER_LABELS[key] || key) + ' = ' + v);
        });
    });
}
function wireCombos() {
    document.querySelectorAll('.filter-combo').forEach(combo => {
        const key = combo.dataset.filterKey;
        const inp = combo.querySelector('.filter-input');
        const drop = combo.querySelector('.filter-drop');
        if (!key || !inp || !drop) return;
        inp.addEventListener('focus', () => {
            closeAllDrops(drop);
            renderDrop(key, drop, inp.value);
        });
        inp.addEventListener('input', () => {
            if (filters[key]) { filters[key] = ''; applyFilters(); }
            renderDrop(key, drop, inp.value);
        });
        inp.addEventListener('keydown', e => {
            if (e.key === 'Escape') { closeAllDrops(); inp.blur(); }
        });
    });
    document.addEventListener('mousedown', e => {
        if (!e.target.closest('.filter-combo')) closeAllDrops();
    });
}

// ── filters wiring (attached once) ──
function wireControls() {
    document.querySelectorAll('.filter-select').forEach(sel => {
        sel.addEventListener('change', () => {
            filters[sel.dataset.filterKey] = sel.value;
            applyFilters();
        });
    });
    document.getElementById('flt-clear').addEventListener('click', () => {
        for (const k of Object.keys(filters)) filters[k] = '';
        searchQ = '';
        document.querySelectorAll('.filter-select').forEach(s => { s.value = ''; });
        document.querySelectorAll('.filter-input').forEach(s => { s.value = ''; });
        closeAllDrops();
        searchInput.value = '';
        applyFilters();
        toast('✅ Filters cleared');
    });
    searchInput.addEventListener('input', () => {
        clearTimeout(window._searchTimer);
        window._searchTimer = setTimeout(() => {
            searchQ = searchInput.value.trim().toLowerCase();
            applyFilters();
        }, 180);
    });
}

// ── genome data: chunked loading ──
async function loadGenomes() {
    const banner = document.getElementById('loading-banner');
    const manifest = await fetch('data/geography_manifest.json').then(r => {
        if (!r.ok) throw new Error('HTTP ' + r.status);
        return r.json();
    });
    for (let i = 0; i < manifest.chunks; i++) {
        const n = String(i + 1).padStart(3, '0');
        const part = await fetch('data/geography_genomes.' + n + '.json').then(r => {
            if (!r.ok) throw new Error('HTTP ' + r.status);
            return r.json();
        });
        DATA = DATA.concat(part);
        if (banner) banner.textContent = '⏳ Loading genomes… ' + DATA.length.toLocaleString() +
            ' / ' + manifest.total.toLocaleString();
    }
}

async function init() {
    renderCharts();
    renderWorldMap(STATS.country_markers);
    wireControls();
    wireCombos();
    bindExportButtons();
    renderColumnPanel();

    try {
        await loadGenomes();
    } catch (err) {
        tbody.innerHTML = '<tr><td colspan="10"><div class="empty-state">' +
            '<div class="icon">⚠️</div>' +
            '<div>Failed to load genomes: ' + esc(err.message) + '</div>' +
            '<div style="margin-top:8px;font-size:0.85em;">This page fetches its data files — ' +
            'serve it locally:<br><code>cd ~/pseuda/docs && python3 -m http.server 8000</code> ' +
            'then open <code>http://localhost:8000/geography.html</code></div></div></td></tr>';
        return;
    }
    if (DATA.length !== TOTAL_EXPECTED) {
        console.warn('PSEUDA geography: expected ' + TOTAL_EXPECTED + ' rows, got ' + DATA.length);
    }
    console.info('PSEUDA geography: ' + DATA.length.toLocaleString() + ' genome rows loaded');

    filtered = DATA.slice();
    applySort();
    renderHead();
    renderChips();
    renderSnapshot();
    renderBody();
    renderPagination();
}

init();
"""


# =========================================================================
# BUILD
# =========================================================================
def _gbp(total_bases):
    if total_bases >= 1e9:
        return f"{total_bases / 1e9:.1f} Gbp"
    if total_bases > 0:
        return f"{total_bases / 1e6:.0f} Mb"
    return "—"


def _opts_html(stats, key):
    return "".join(f'<option value="{esc_html(v)}">{esc_html(v)}</option>'
                   for v in stats["filter_values"].get(key, []))


def esc_html(v):
    return (str(v).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


def build_html(rows, stats, out_path):
    data_dir = out_path.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    # ---- aggregates (everything except filter_values, which is in the page) ----
    aggregates = {k: v for k, v in stats.items() if k != "filter_values"}
    agg_file = data_dir / "geography.json"
    agg_file.write_text(
        json.dumps(aggregates, ensure_ascii=False, separators=(",", ":")),
        encoding="utf-8",
    )

    # ---- genome rows in chunks + manifest (SAURUS v3 pattern) ----
    n_chunks = max(1, (len(rows) + CHUNK_ROWS - 1) // CHUNK_ROWS)
    chunk_files = []
    for i in range(n_chunks):
        part = rows[i * CHUNK_ROWS:(i + 1) * CHUNK_ROWS]
        cf = data_dir / f"geography_genomes.{i + 1:03d}.json"
        cf.write_text(
            json.dumps(part, ensure_ascii=False, separators=(",", ":")),
            encoding="utf-8",
        )
        chunk_files.append(cf)
    stale = data_dir / "geography_genomes.json"      # v2 single-file leftover
    if stale.exists():
        stale.unlink()
        print(f"   Removed stale v2 file: {stale.name}")
    manifest_file = data_dir / "geography_manifest.json"
    manifest_file.write_text(
        json.dumps({"chunks": n_chunks, "total": len(rows)}),
        encoding="utf-8",
    )
    total_mb = sum(f.stat().st_size for f in chunk_files) / (1024 * 1024)
    print(f"   Genomes:           {n_chunks} chunk file(s), {total_mb:.1f} MB total")
    print(f"   Aggregates:        {agg_file.name} ({agg_file.stat().st_size / 1024:.0f} KB)")

    # ---- JS payload ----
    js = (JS
          .replace("__STATS__", json.dumps(stats, ensure_ascii=False,
                                           separators=(",", ":")))
          .replace("__CONTINENT_COLORS__", json.dumps(CONTINENT_COLORS))
          .replace("__COLUMNS__", json.dumps(COLUMNS, ensure_ascii=False))
          .replace("__DEFAULT_VISIBLE__", json.dumps(DEFAULT_VISIBLE))
          .replace("__DATA_URLS__", json.dumps(
              [f"geography_genomes.{i + 1:03d}.json" for i in range(n_chunks)]))
          .replace("__TOTAL_EXPECTED__", str(len(rows))))
    for ph in ("__STATS__", "__CONTINENT_COLORS__", "__COLUMNS__",
               "__DEFAULT_VISIBLE__", "__DATA_URLS__", "__TOTAL_EXPECTED__"):
        assert ph not in js, f"unreplaced placeholder {ph} in JS"

    # ---- filter dropdowns ----
    filter_html_parts = []
    for key, label in FILTER_COLUMNS:
        filter_html_parts.append(f'''            <label class="filter-label">
                <span>{esc_html(label)}</span>
                <div class="filter-combo" data-filter-key="{key}">
                    <input type="text" class="filter-input" data-filter-key="{key}"
                           placeholder="All — type to search" autocomplete="off" spellcheck="false">
                    <div class="filter-drop" data-drop="{key}"></div>
                </div>
            </label>''')
    filter_html = "\n".join(filter_html_parts)

    year_range = (f"{stats['year_min']}–{stats['year_max']}"
                  if stats["year_min"] else "—")

    html = (HTML
            .replace("__LEAFLET_CSS__", LEAFLET_CSS)
            .replace("__LEAFLET_JS__", LEAFLET_JS)
            .replace("__CSS_BASE__", CSS_BASE)
            .replace("__CSS_GEO__", CSS_GEO)
            .replace("__FILTER_HTML__", filter_html)
            .replace("__JS__", js)
            .replace("__TOTAL__", f"{stats['total']:,}")
            .replace("__NCOUNTRIES__", str(stats["countries"]))
            .replace("__NSOURCES__", str(stats["sources"]))
            .replace("__QCPASS__", f"{stats['qc_pass']:,}")
            .replace("__QCPASS_PCT__", str(stats["qc_pass_pct"]))
            .replace("__QCUNASSESSED__", f"{stats['qc_unassessed']:,}")
            .replace("__GCFYES__", f"{stats['gcf_yes']:,}")
            .replace("__GCF_PCT__", str(stats["gcf_pct"]))
            .replace("__GBP__", _gbp(stats["total_bases"]))
            .replace("__YEAR_RANGE__", year_range))
    for ph in ("__CSS_BASE__", "__CSS_GEO__", "__JS__"):
        assert ph not in html, f"unreplaced placeholder {ph} in HTML"
    assert "__NAV__" not in html and "__FOOTER__" not in html
    html = html.replace("__ACCENT__", PAGE_ACCENT)
    assert "__ACCENT__" not in html, "accent placeholder leaked"

    out_path.write_text(html, encoding="utf-8")
    print(f"   Page:              {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    return out_path


# =========================================================================
# MAIN
# =========================================================================
def main():
    ap = argparse.ArgumentParser(
        description="Generate the PSEUDA Geography & Assembly QC page (v3)")
    ap.add_argument("-i", "--input", default=str(METADATA),
                    help="metadata.tsv (default: merged/metadata.tsv)")
    ap.add_argument("-o", "--output", default=str(DOCS / "geography.html"),
                    help="output HTML path (default: docs/geography.html)")
    args = ap.parse_args()

    in_path = Path(args.input)
    out_path = Path(args.output)
    if not in_path.exists():
        print(f"❌ Metadata not found: {in_path}", file=sys.stderr)
        sys.exit(1)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print("=" * 62)
    print("PSEUDA GEOGRAPHY GENERATOR (v3)")
    print("=" * 62)
    print(f"📖 Reading {in_path}")
    rows = load_metadata(in_path)
    print(f"   {len(rows):,} rows loaded")

    print("📊 Computing stats...")
    stats = compute_stats(rows)
    print(f"   Countries:  {stats['countries']}")
    print(f"   Sources:    {stats['sources']}")
    print(f"   Platforms:  {stats['platforms']}")
    print(f"   QC pass:    {stats['qc_pass']:,} ({stats['qc_pass_pct']}%)")
    print(f"   QC fail:    {stats['qc_fail']:,}")
    print(f"   Unassessed: {stats['qc_unassessed']:,}")
    print(f"   RefSeq:     {stats['gcf_yes']:,} ({stats['gcf_pct']}%)")
    print(f"   Years:      {stats['year_min']}–{stats['year_max']}")
    print(f"   Map:        {len(stats['country_markers'])} plotted, "
          f"{stats['map_skipped']} skipped (no centroid)")

    print("🎨 Building HTML + data files...")
    build_html(rows, stats, out_path)
    print("✅ Done. Serve with: cd docs && python3 -m http.server 8000")


if __name__ == "__main__":
    main()
