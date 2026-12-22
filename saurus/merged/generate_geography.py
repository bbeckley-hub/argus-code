#!/usr/bin/env python3
"""
generate_geography.py — SAURUS Geography & Metadata browser (v3.1).

v3.1 changes (NCBI links + download guide + footer tools):
  - Accession cells link to the NCBI Datasets genome record; BioSample,
    BioProject, SRA run/experiment and WGS accession columns link to their
    NCBI records (multiple SRA runs in one cell each get their own link).
  - New "SRA Runs" export (de-duplicated SRR ids).
  - Downloading guide (NCBI datasets CLI + SRA Explorer + fastq-dl)
    appended to the About-this-data note block.
  - Footer Tools & Pipelines extended with saurus-fsspec, Kleboscope
    and PseudoScope.

Builds on v2 (map, continent donut, crosstabs, country table, genome table):
  • 14 new assembly/QC columns from the metadata update (isolate, genome
    length, chromosome/contig/scaffold counts, N50s, GC %, WGS accession,
    normalized + raw sequencing platform, CheckM completeness/contamination,
    NCBI strain) — present in the table and exports, hidden by default,
    toggleable via the ⚙ Columns panel.
  • Continent + sequencing-platform filters alongside the existing ones.
  • New visuals: sequencing platform donut, genome-size and GC-content
    histograms, Country × Platform crosstab.
  • Numeric-aware sorting and formatting for the new columns.
  • Column-visibility storage key bumped to v3 (column set changed).

v1/v2 columns, exports, and filter behavior are preserved.

Reads:   metadata.tsv (the merged metadata_full columns are expected)
Writes:  ../docs/geography.html
         ../docs/data/geography.json
         ../docs/data/geography_genomes.json

Run from ~/saurus/merged:
    python ../generate_geography.py     (or its merged/ copy, as before)

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import argparse
import sys
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

import saurus_common

# =========================================================================
# CONFIG
# =========================================================================
MODULE_KEY      = "geography"
MODULE_TITLE    = "Geography &amp; Metadata"
MODULE_SUBTITLE = "Country, source, host, and collection year for every genome"
MODULE_ACCENT   = "#0ea5e9"
METADATA_FILE   = "metadata.tsv"

LEAFLET_CSS = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.css"
LEAFLET_JS  = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"

DISPLAY_COLUMNS = [
    ("accession",       "Accession",      "string"),
    ("country",         "Country",        "string"),
    ("continent",       "Continent",      "string"),
    ("region",          "Region",         "string"),
    ("source",          "Source",         "string"),
    ("host",            "Host",           "string"),
    ("year",            "Year",           "string"),
    ("strain",          "Strain",         "string"),
    ("assembly_level",  "Assembly",       "string"),
    ("biosample",       "BioSample",      "string"),
    ("bioproject",      "BioProject",     "string"),
    ("sra_run",         "SRA Run",        "string"),
    ("sra_experiment",  "SRA Experiment", "string"),
    ("strain_ncbi",         "NCBI strain",        "string"),
    ("isolate",             "Isolate",            "string"),
    ("genome_length",       "Genome length",      "number"),
    ("chromosomes",         "Chromosomes",        "number"),
    ("contigs",             "Contigs",            "number"),
    ("contig_n50",          "Contig N50",         "number"),
    ("scaffold_n50",        "Scaffold N50",       "number"),
    ("scaffolds",           "Scaffolds",          "number"),
    ("gc_percent",          "GC %",               "number"),
    ("sequencing_tech",     "Platform",           "string"),
    ("sequencing_tech_raw", "Platform (raw)",     "string"),
    ("wgs_accession",       "WGS accession",      "string"),
    ("checkm_completeness", "CheckM compl. %",    "number"),
    ("checkm_contamination","CheckM contam. %",   "number"),
]

# Columns hidden by default in the table (user can toggle via Columns panel)
HIDDEN_BY_DEFAULT = {
    "sra_run", "sra_experiment",
    "strain_ncbi", "isolate", "genome_length", "chromosomes", "contigs",
    "contig_n50", "scaffold_n50", "scaffolds", "gc_percent",
    "sequencing_tech", "sequencing_tech_raw", "wgs_accession",
    "checkm_completeness", "checkm_contamination",
}

FILTER_COLUMNS = [
    ("continent",       "Continent"),
    ("country",         "Country"),
    ("source",          "Source"),
    ("host",            "Host"),
    ("year",            "Year"),
    ("assembly_level",  "Assembly level"),
    ("sequencing_tech", "Platform"),
    ("sra_status",      "SRA raw reads"),
]

# Columns exported in TSV/CSV/JSON (full set — preserves raw values)
EXPORT_COLUMNS = [
    ("accession",       "Accession"),
    ("country",         "Country"),
    ("continent",       "Continent"),
    ("country_raw",     "Country (raw)"),
    ("region",          "Region"),
    ("source",          "Source"),
    ("source_raw",      "Source (raw)"),
    ("host",            "Host"),
    ("year",            "Year"),
    ("strain",          "Strain"),
    ("strain_ncbi",     "NCBI strain"),
    ("isolate",         "Isolate"),
    ("biosample",       "BioSample"),
    ("bioproject",      "BioProject"),
    ("assembly_level",  "Assembly level"),
    ("seq_rel_date",    "Release date"),
    ("submitter",       "Submitter"),
    ("refseq_category", "RefSeq category"),
    ("genome_length",       "Genome length"),
    ("chromosomes",         "Chromosomes"),
    ("contigs",             "Contigs"),
    ("contig_n50",          "Contig N50"),
    ("scaffold_n50",        "Scaffold N50"),
    ("scaffolds",           "Scaffolds"),
    ("gc_percent",          "GC %"),
    ("wgs_accession",       "WGS accession"),
    ("sequencing_tech",     "Platform"),
    ("sequencing_tech_raw", "Platform (raw)"),
    ("checkm_completeness", "CheckM completeness %"),
    ("checkm_contamination","CheckM contamination %"),
    ("sra_run",         "SRA Run"),
    ("sra_experiment",  "SRA Experiment"),
]

NA = "—"

# -------------------------------------------------------------------------
# Country → continent
# -------------------------------------------------------------------------
CONTINENT = {
    "Algeria":"Africa","Angola":"Africa","Benin":"Africa","Botswana":"Africa","Burkina Faso":"Africa","Burundi":"Africa","Cameroon":"Africa","Cape Verde":"Africa","Central African Republic":"Africa","Chad":"Africa","Comoros":"Africa","Congo":"Africa","DR Congo":"Africa","Democratic Republic of the Congo":"Africa","Djibouti":"Africa","Egypt":"Africa","Equatorial Guinea":"Africa","Eritrea":"Africa","Eswatini":"Africa","Ethiopia":"Africa","Gabon":"Africa","Gambia":"Africa","Ghana":"Africa","Guinea":"Africa","Guinea-Bissau":"Africa","Ivory Coast":"Africa","Côte d'Ivoire":"Africa","Kenya":"Africa","Lesotho":"Africa","Liberia":"Africa","Libya":"Africa","Madagascar":"Africa","Malawi":"Africa","Mali":"Africa","Mauritania":"Africa","Mauritius":"Africa","Morocco":"Africa","Mozambique":"Africa","Namibia":"Africa","Niger":"Africa","Nigeria":"Africa","Rwanda":"Africa","Senegal":"Africa","Seychelles":"Africa","Sierra Leone":"Africa","Somalia":"Africa","South Africa":"Africa","South Sudan":"Africa","Sudan":"Africa","Tanzania":"Africa","Togo":"Africa","Tunisia":"Africa","Uganda":"Africa","Zambia":"Africa","Zimbabwe":"Africa","Reunion":"Africa","Mayotte":"Africa",
    "Afghanistan":"Asia","Armenia":"Asia","Azerbaijan":"Asia","Bahrain":"Asia","Bangladesh":"Asia","Bhutan":"Asia","Brunei":"Asia","Cambodia":"Asia","China":"Asia","Cyprus":"Asia","Georgia":"Asia","Hong Kong":"Asia","India":"Asia","Indonesia":"Asia","Iran":"Asia","Iraq":"Asia","Israel":"Asia","Japan":"Asia","Jordan":"Asia","Kazakhstan":"Asia","Kuwait":"Asia","Kyrgyzstan":"Asia","Laos":"Asia","Lebanon":"Asia","Macau":"Asia","Malaysia":"Asia","Maldives":"Asia","Mongolia":"Asia","Myanmar":"Asia","Nepal":"Asia","North Korea":"Asia","Oman":"Asia","Pakistan":"Asia","Palestine":"Asia","Philippines":"Asia","Qatar":"Asia","Saudi Arabia":"Asia","Singapore":"Asia","South Korea":"Asia","Sri Lanka":"Asia","Syria":"Asia","Taiwan":"Asia","Tajikistan":"Asia","Thailand":"Asia","Timor-Leste":"Asia","Turkey":"Asia","Turkmenistan":"Asia","United Arab Emirates":"Asia","Uzbekistan":"Asia","Vietnam":"Asia","Yemen":"Asia","Gaza Strip":"Asia","West Bank":"Asia",
    "Albania":"Europe","Andorra":"Europe","Austria":"Europe","Belarus":"Europe","Belgium":"Europe","Bosnia and Herzegovina":"Europe","Bulgaria":"Europe","Croatia":"Europe","Czechia":"Europe","Denmark":"Europe","Estonia":"Europe","Finland":"Europe","France":"Europe","Germany":"Europe","Greece":"Europe","Hungary":"Europe","Iceland":"Europe","Ireland":"Europe","Italy":"Europe","Kosovo":"Europe","Latvia":"Europe","Liechtenstein":"Europe","Lithuania":"Europe","Luxembourg":"Europe","Malta":"Europe","Moldova":"Europe","Monaco":"Europe","Montenegro":"Europe","Netherlands":"Europe","North Macedonia":"Europe","Norway":"Europe","Poland":"Europe","Portugal":"Europe","Romania":"Europe","Russia":"Europe","San Marino":"Europe","Serbia":"Europe","Slovakia":"Europe","Slovenia":"Europe","Spain":"Europe","Sweden":"Europe","Switzerland":"Europe","Ukraine":"Europe","United Kingdom":"Europe","Vatican City":"Europe","Jersey":"Europe",
    "Antigua and Barbuda":"North America","Bahamas":"North America","Barbados":"North America","Belize":"North America","Canada":"North America","Costa Rica":"North America","Cuba":"North America","Dominica":"North America","Dominican Republic":"North America","El Salvador":"North America","Grenada":"North America","Guatemala":"North America","Haiti":"North America","Honduras":"North America","Jamaica":"North America","Mexico":"North America","Nicaragua":"North America","Panama":"North America","Puerto Rico":"North America","Saint Kitts and Nevis":"North America","Saint Lucia":"North America","Trinidad and Tobago":"North America","United States":"North America","Greenland":"North America","Martinique":"North America","Guadeloupe":"North America",
    "Argentina":"South America","Bolivia":"South America","Brazil":"South America","Chile":"South America","Colombia":"South America","Ecuador":"South America","Guyana":"South America","Paraguay":"South America","Peru":"South America","Suriname":"South America","Uruguay":"South America","Venezuela":"South America","French Guiana":"South America",
    "Australia":"Oceania","Fiji":"Oceania","Kiribati":"Oceania","Marshall Islands":"Oceania","Micronesia":"Oceania","Nauru":"Oceania","New Zealand":"Oceania","Palau":"Oceania","Papua New Guinea":"Oceania","Samoa":"Oceania","Solomon Islands":"Oceania","Tonga":"Oceania","Tuvalu":"Oceania","Vanuatu":"Oceania",
}

CONTINENT_COLORS = {
    "Africa": "#f59e0b", "Asia": "#dc2626", "Europe": "#3b82f6",
    "North America": "#10b981", "South America": "#8b5cf6",
    "Oceania": "#06b6d4", "Other": "#94a3b8", "Unknown": "#cbd5e1",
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
    "Gaza Strip": (31.38, 34.35), "West Bank": (31.95, 35.23),
}

COUNTRY_FIXES = {
    "United Kingdom of Great Britain and Northern Ireland": "United Kingdom",
    "Russian Federation": "Russia",
    "Italia": "Italy",
    "Czech republic": "Czechia",
    "Perú": "Peru",
    "Republic of the Congo": "Congo",
}

NA_TOKENS = {"", NA, "missing", "not collected", "not provided",
             "unknown", "na", "n/a", "none", "nan",
             "restricted access", "not determined"}


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------
def _is_na(v):
    return not v or str(v).strip().lower() in NA_TOKENS


def _sra_status(sra_run):
    return "No" if _is_na(sra_run) else "Yes"


def _continent(country):
    if _is_na(country):
        return "Unknown"
    return CONTINENT.get(country, "Other")


def _int_or_none(v):
    v = (v or "").strip()
    return int(v) if v.lstrip("-").isdigit() else None


def _float_or_none(v):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return None


def load_metadata(path):
    """Read metadata.tsv. Every field stays a string; blanks -> NA."""
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            acc = (r.get("accession") or "").strip()
            if not acc:
                continue
            out = {"accession": acc}
            for col, _, _ in DISPLAY_COLUMNS:
                if col == "accession":
                    continue
                v = (r.get(col) or "").strip()
                out[col] = "" if _is_na(v) else v
            if out.get("country") in COUNTRY_FIXES:
                out["country"] = COUNTRY_FIXES[out["country"]]
            out["continent"] = _continent(out.get("country", ""))
            out["sra_status"] = _sra_status(out.get("sra_run", ""))
            for k in out:
                if out[k] == "":
                    out[k] = NA
            rows.append(out)
    return rows


# ---------------------------------------------------------------------------
# Stats
# ---------------------------------------------------------------------------
def compute_stats(rows):
    total = len(rows)

    def clean_vals(col):
        return [r[col] for r in rows if r[col] not in ("", NA)]

    countries  = Counter(clean_vals("country"))
    sources    = Counter(clean_vals("source"))
    hosts      = Counter(clean_vals("host"))
    years      = Counter(clean_vals("year"))
    assemblies = Counter(clean_vals("assembly_level"))
    strains    = Counter(clean_vals("strain"))
    sra_status = Counter(r["sra_status"] for r in rows)

    year_ints = sorted(int(y) for y in years if y.isdigit())
    year_min = year_ints[0] if year_ints else None
    year_max = year_ints[-1] if year_ints else None

    # Continent rollup (derived per row at load time)
    continent_c = Counter(r.get("continent") or "Unknown" for r in rows)

    # Year, decade, per-country detail
    year_dist, decade_dist = [], []
    year_counter = Counter()
    decade_counter = Counter()
    for r in rows:
        y = r["year"]
        if y.isdigit():
            yi = int(y)
            if 1900 <= yi <= datetime.now().year:
                year_counter[yi] += 1
                decade_counter[str((yi // 10) * 10) + "s"] += 1
    year_dist = sorted(year_counter.items())
    decade_dist = sorted(
        [(d, c) for d, c in decade_counter.items()],
        key=lambda x: int(x[0].rstrip("s")),
    )

    # Country × Source, Country × Host, Source × Host
    cs = defaultdict(Counter)
    ch = defaultdict(Counter)
    sh = defaultdict(Counter)
    country_info = defaultdict(lambda: {"src": Counter(), "host": Counter(), "years": []})
    for r in rows:
        c, s, h = r["country"], r["source"], r["host"]
        if c not in ("", NA) and s not in ("", NA):
            cs[c][s] += 1
        if c not in ("", NA) and h not in ("", NA):
            ch[c][h] += 1
        if s not in ("", NA) and h not in ("", NA):
            sh[s][h] += 1
        if c not in ("", NA):
            if s not in ("", NA): country_info[c]["src"][s] += 1
            if h not in ("", NA): country_info[c]["host"][h] += 1
            if r["year"].isdigit(): country_info[c]["years"].append(int(r["year"]))

    top_c = [k for k, _ in countries.most_common(15)]
    top_s = [k for k, _ in sources.most_common(10)]
    top_h = [k for k, _ in hosts.most_common(10)]

    heatmap_cs = {
        "rows": top_c, "cols": top_s,
        "data": [[cs.get(c, {}).get(s, 0) for s in top_s] for c in top_c],
    }
    heatmap_ch = {
        "rows": top_c, "cols": top_h,
        "data": [[ch.get(c, {}).get(h, 0) for h in top_h] for c in top_c],
    }
    heatmap_sh = {
        "rows": top_s, "cols": top_h,
        "data": [[sh.get(s, {}).get(h, 0) for h in top_h] for s in top_s],
    }

    # Country × Platform (sequencing tech)
    platforms = Counter(clean_vals("sequencing_tech"))
    heatmap_cp = {"rows": [], "cols": [], "data": []}
    if platforms:
        cp = defaultdict(Counter)
        for r in rows:
            c, t = r["country"], r["sequencing_tech"]
            if c not in ("", NA) and t not in ("", NA):
                cp[c][t] += 1
        top_plat_c = [k for k, _ in countries.most_common(12)]
        top_plat_t = [k for k, _ in platforms.most_common(10)]
        heatmap_cp = {
            "rows": top_plat_c, "cols": top_plat_t,
            "data": [[cp.get(c, {}).get(t, 0) for t in top_plat_t] for c in top_plat_c],
        }

    # Country table with per-country detail
    country_table = []
    for c, n in countries.most_common():
        info = country_info[c]
        ts = info["src"].most_common(1)
        th = info["host"].most_common(1)
        ys = info["years"]
        country_table.append({
            "country":    c,
            "continent":  CONTINENT.get(c, "Other"),
            "count":      n,
            "pct":        round(n / total * 100, 2) if total else 0,
            "top_source": ts[0][0] if ts else NA,
            "top_host":   th[0][0] if th else NA,
            "year_min":   min(ys) if ys else None,
            "year_max":   max(ys) if ys else None,
        })

    # Country markers for map
    markers, skipped = [], []
    for c, n in countries.most_common():
        if c in COUNTRY_CENTROIDS:
            lat, lng = COUNTRY_CENTROIDS[c]
            markers.append({
                "country": c, "count": n, "lat": lat, "lng": lng,
                "continent": CONTINENT.get(c, "Other"),
            })
        else:
            skipped.append(c)

    filter_values = {}
    for key, _ in FILTER_COLUMNS:
        c = Counter(r.get(key, "") for r in rows)
        if key == "year":
            ordered = sorted(
                [v for v in c.keys() if v and v != NA and v.isdigit()],
                key=lambda v: -int(v),
            )
        elif key == "country":
            ordered = sorted([v for v in c.keys() if v and v != NA])
        else:
            ordered = sorted(
                [v for v in c.keys() if v and v != NA],
                key=lambda v: (-c[v], v),
            )
        filter_values[key] = ordered

    sra_yes = sra_status.get("Yes", 0)
    sra_pct = round(sra_yes / total * 100, 1) if total else 0

    # Sequence data: platforms, genome sizes, GC content, CheckM
    unique_platforms = len(platforms)
    total_bases = 0
    size_counter = Counter()
    gc_counter = Counter()
    checkm_count = 0
    for r in rows:
        gl = _int_or_none(r.get("genome_length"))
        if gl and gl > 0:
            total_bases += gl
            size_counter[round(gl / 1e6, 1)] += 1
        gc = _float_or_none(r.get("gc_percent"))
        if gc is not None and gc > 0:
            gc_counter[round(gc, 1)] += 1
        cm = _float_or_none(r.get("checkm_completeness"))
        if cm is not None and cm > 0:
            checkm_count += 1

    def bin_hist(counter, max_bins, fmt):
        if not counter:
            return []
        vals = sorted(counter)
        lo, hi = vals[0], vals[-1]
        if hi == lo:
            return [[fmt(lo), counter[lo]]]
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

    size_dist = bin_hist(size_counter, 30,
                         lambda lo, hi: f"{lo:.1f}–{hi:.1f} Mb")
    gc_dist = bin_hist(gc_counter, 24,
                       lambda lo, hi: f"{lo:.1f}–{hi:.1f}%")

    platform_dist = platforms.most_common()

    return {
        "total": total,
        "unique_countries": len(countries),
        "unique_sources": len(sources),
        "unique_hosts": len(hosts),
        "unique_years": len(years),
        "unique_strains": len(strains),
        "year_min": year_min,
        "year_max": year_max,
        "no_country": sum(1 for r in rows if r["country"] == NA),
        "no_source":  sum(1 for r in rows if r["source"]  == NA),
        "sra_yes": sra_yes,
        "sra_pct": sra_pct,
        "map_skipped": len(skipped),
        "top_countries":  countries.most_common(20),
        "top_sources":    sources.most_common(20),
        "top_hosts":      hosts.most_common(15),
        "top_strains":    strains.most_common(20),
        "year_dist":      year_dist,
        "decade_dist":    decade_dist,
        "assembly_dist":  assemblies.most_common(),
        "continent_dist": continent_c.most_common(),
        "sra_dist": [
            {"label": "Has SRA", "count": sra_status.get("Yes", 0)},
            {"label": "No SRA",  "count": sra_status.get("No", 0)},
        ],
        "country_markers": markers,
        "heatmap_cs": heatmap_cs,
        "heatmap_ch": heatmap_ch,
        "heatmap_sh": heatmap_sh,
        "heatmap_cp": heatmap_cp,
        "country_table": country_table,
        "filter_values": filter_values,
        "platform_dist": platform_dist,
        "unique_platforms": unique_platforms,
        "total_bases": total_bases,
        "checkm_count": checkm_count,
        "size_dist": size_dist,
        "gc_dist": gc_dist,
        "generated": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }

# ---------------------------------------------------------------------------
# HTML
# ---------------------------------------------------------------------------
def build_html(rows, stats, out_path):
    # ---- Split data to JSON files ----
    data_dir = out_path.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    # Aggregates (everything except the heavy genomes array)
    aggregates = {k: v for k, v in stats.items() if k != "filter_values"}
    agg_file = data_dir / "geography.json"
    agg_file.write_text(
        json.dumps(aggregates, ensure_ascii=False, separators=(",", ":")),
        encoding="utf-8",
    )

    # Full genome rows for the table + export
    export_keys  = [k for k, _ in EXPORT_COLUMNS]
    full_rows = [{k: r.get(k, "") for k in export_keys} for r in rows]
    genomes_chunk = 12800
    n_chunks = max(1, (len(full_rows) + genomes_chunk - 1) // genomes_chunk)
    genomes_files = []
    for i in range(n_chunks):
        cf = data_dir / f"geography_genomes.{i + 1:03d}.json"
        part = full_rows[i * genomes_chunk:(i + 1) * genomes_chunk]
        cf.write_text(
            json.dumps(part, ensure_ascii=False, separators=(",", ":")),
            encoding="utf-8",
        )
        genomes_files.append(cf)
    stale = data_dir / "geography_genomes.json"
    if stale.exists():
        stale.unlink()
    hdr = data_dir / "geography_manifest.json"
    hdr.write_text(json.dumps({"chunks": n_chunks, "total": len(full_rows)}),
                   encoding="utf-8")
    print(f"   Genomes:           {n_chunks} chunk file(s), "
          f"{sum(f.stat().st_size for f in genomes_files) / (1024 * 1024):.1f} MB total")

    print(f"   Aggregates:        {agg_file} ({agg_file.stat().st_size / 1024:.0f} KB)")
    
    # Filter dropdowns
    filter_html = ""
    for key, label in FILTER_COLUMNS:
        vals = stats["filter_values"].get(key, [])
        opts = "".join(f'<option value="{v}">{v}</option>' for v in vals)
        filter_html += f'''
        <label class="filter-label">
            <span>{label}</span>
            <select class="filter-select" data-filter-key="{key}">
                <option value="">All</option>
                {opts}
            </select>
        </label>'''

    nav_html = saurus_common.nav_html(prefix="", active_key="geography")
    year_range = f"{stats['year_min']}–{stats['year_max']}" if stats["year_min"] else "—"
    tb = stats["total_bases"]
    if tb >= 10 * 1e9:
        gbp = f"{tb / 1e9:.0f} Gbp"
    elif tb >= 1e9:
        gbp = f"{tb / 1e9:.1f} Gbp"
    elif tb > 0:
        gbp = f"{tb / 1e6:.0f} Mb"
    else:
        gbp = NA
    continent_colors_json = json.dumps(CONTINENT_COLORS)
    display_columns_json  = json.dumps(DISPLAY_COLUMNS, ensure_ascii=False)
    hidden_columns_json   = json.dumps(list(HIDDEN_BY_DEFAULT))
    export_columns_json   = json.dumps(EXPORT_COLUMNS, ensure_ascii=False)

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Geography &amp; Metadata — SAURUS</title>
<meta name="description" content="Interactive world map, crosstab heatmaps, sequence-data and per-country metadata for the SAURUS S. aureus collection.">
<link rel="stylesheet" href="{LEAFLET_CSS}">
<style>
:root {{
    --gold: #d4af37; --navy: #0a1628; --accent: {MODULE_ACCENT};
    --accent-dark: #0369a1; --accent-light: #e0f2fe;
    --bg: #f8fafc; --card: #fff; --text: #1e293b;
    --muted: #64748b; --border: #e2e8f0;
}}
* {{ margin: 0; padding: 0; box-sizing: border-box; }}
html {{ scroll-behavior: smooth; }}
body {{ font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.5;
    -webkit-font-smoothing: antialiased; }}
:focus-visible {{ outline: 3px solid {MODULE_ACCENT}88; outline-offset: 2px; }}
@media (prefers-reduced-motion: reduce) {{
    *, *::before, *::after {{ transition: none !important; animation: none !important; }}
}}

.saurus-nav {{
    background: var(--navy); color: #fff; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.1);
    position: sticky; top: 0; z-index: 1000;
}}
.saurus-nav .brand {{ display: flex; align-items: center; gap: 20px; text-decoration: none; flex-shrink: 0; }}
.saurus-nav .brand-emoji {{ font-size: 5.6em; line-height: 1; flex-shrink: 0; }}
.saurus-nav .brand-text {{ display: flex; flex-direction: column; gap: 3px; }}
.saurus-nav .brand-name {{ font-weight: 800; font-size: 3.45em; letter-spacing: 1px; color: var(--gold); line-height: 1; }}
.saurus-nav .brand-tagline {{ font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }}
.saurus-nav .links {{ display: flex; gap: 2px; align-items: center; flex-wrap: wrap; }}
.saurus-nav .links a {{ color: #cbd5e1; text-decoration: none; padding: 6px 10px; border-radius: 6px; font-size: 0.85em; font-weight: 500; transition: all 0.15s; white-space: nowrap; }}
.saurus-nav .links a:hover {{ background: rgba(255,255,255,0.08); color: white; }}
.saurus-nav .links a.active {{ background: var(--gold); color: var(--navy); font-weight: 600; }}

.page-header {{ background: linear-gradient(135deg, #0369a1 0%, var(--navy) 100%); color: white; padding: 40px 32px 32px; }}
.page-header h1 {{ font-size: 2.2em; margin-bottom: 6px; font-weight: 700; }}
.page-header .subtitle {{ color: #bae6fd; font-size: 1.05em; margin-bottom: 24px; }}
.stat-row {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 14px; max-width: 1500px; }}
.stat-card {{ background: rgba(255,255,255,0.06); border: 1px solid rgba(255,255,255,0.1); border-radius: 10px; padding: 16px 18px; backdrop-filter: blur(8px); }}
.stat-card.accent {{ background: rgba(16,185,129,0.15); border-color: rgba(16,185,129,0.4); }}
.stat-card .value {{ font-size: 1.9em; font-weight: 800; color: var(--gold); line-height: 1.1; }}
.stat-card.accent .value {{ color: #6ee7b7; }}
.stat-card .label {{ font-size: 0.82em; color: #cbd5e1; text-transform: uppercase; letter-spacing: 0.5px; margin-top: 4px; }}

main {{ max-width: 1500px; margin: 0 auto; padding: 28px 32px 60px; }}
.section-title {{ font-size: 1.3em; color: var(--navy); margin: 28px 0 12px; font-weight: 800; padding-bottom: 8px; border-bottom: 3px solid var(--accent); display: inline-block; }}
.section-desc {{ color: var(--muted); font-size: 0.94em; margin-bottom: 18px; max-width: 900px; }}
.section-desc code {{ background: #f1f5f9; padding: 1px 6px; border-radius: 4px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; }}

.chart-grid {{ display: grid; gap: 20px; margin-bottom: 24px; }}
.chart-grid.two {{ grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); }}
.chart-grid.three {{ grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); }}
.chart-grid.full {{ grid-template-columns: 1fr; }}
.chart-card {{ background: var(--card); border-radius: 14px; border: 1px solid var(--border); box-shadow: 0 2px 8px rgba(0,0,0,0.04); padding: 20px 22px; transition: all 0.2s; }}
.chart-card:hover {{ box-shadow: 0 8px 24px rgba(0,0,0,0.08); }}
.chart-card h3 {{ font-size: 1.05em; color: var(--navy); font-weight: 800; margin-bottom: 4px; }}
.chart-card .chart-sub {{ font-size: 0.82em; color: var(--muted); margin-bottom: 16px; }}
.chart-canvas-wrap {{ position: relative; height: 340px; }}
.chart-canvas-wrap.tall {{ height: 540px; }}
.chart-canvas-wrap.short {{ height: 260px; }}

/* World map */
.map-card {{ padding: 12px; }}
#worldmap {{ width: 100%; height: 560px; border-radius: 10px; z-index: 0; }}
.map-legend {{ display: flex; gap: 16px; flex-wrap: wrap; padding: 12px 8px 4px; font-size: 0.82em; color: var(--muted); font-weight: 600; }}
.map-legend .item {{ display: inline-flex; align-items: center; gap: 6px; }}
.map-legend .dot {{ width: 12px; height: 12px; border-radius: 50%; border: 2px solid #fff; box-shadow: 0 1px 3px rgba(0,0,0,0.2); }}

/* Heatmap */
.heatmap-wrap {{ overflow-x: auto; margin-top: 10px; }}
.heatmap-table {{ border-collapse: separate; border-spacing: 3px; font-size: 0.82em; }}
.heatmap-table th {{ font-weight: 700; color: #475569; padding: 6px 8px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.78em; text-align: center; white-space: nowrap; }}
.heatmap-table th.row-header {{ text-align: right; padding-right: 10px; font-family: inherit; font-size: 0.88em; color: #1e293b; }}
.heatmap-table td {{ width: 48px; height: 32px; text-align: center; vertical-align: middle; font-weight: 700; border-radius: 5px; color: #fff; font-size: 0.78em; font-family: 'SF Mono', Monaco, monospace; transition: transform 0.12s; }}
.heatmap-table td:hover {{ transform: scale(1.12); z-index: 2; box-shadow: 0 2px 8px rgba(0,0,0,0.2); }}

/* Country table */
.ct-controls {{ display: flex; gap: 12px; margin-bottom: 14px; flex-wrap: wrap; align-items: center; }}
.ct-search {{ flex: 1; min-width: 240px; padding: 9px 14px; border: 2px solid var(--border); border-radius: 8px; font-size: 0.92em; font-family: inherit; outline: none; transition: border 0.15s; }}
.ct-search:focus {{ border-color: var(--accent); box-shadow: 0 0 0 3px {MODULE_ACCENT}22; }}
.ct-filter {{ padding: 9px 12px; border: 2px solid var(--border); border-radius: 8px; background: white; font-family: inherit; font-size: 0.9em; cursor: pointer; font-weight: 600; color: var(--muted); outline: none; }}
.ct-table {{ width: 100%; border-collapse: collapse; background: var(--card); border-radius: 12px; overflow: hidden; box-shadow: 0 2px 8px rgba(0,0,0,0.04); border: 1px solid var(--border); font-size: 0.9em; }}
.ct-table thead th {{ background: #f1f5f9; padding: 11px 14px; text-align: left; font-weight: 800; color: #334155; font-size: 0.78em; text-transform: uppercase; letter-spacing: 0.5px; border-bottom: 2px solid var(--border); cursor: pointer; user-select: none; white-space: nowrap; }}
.ct-table thead th:hover {{ background: #e2e8f0; }}
.ct-table thead th.sortable::after {{ content: ' ⇅'; opacity: 0.35; font-size: 0.85em; }}
.ct-table thead th.sorted-asc::after {{ content: ' ▲'; opacity: 1; color: var(--accent); }}
.ct-table thead th.sorted-desc::after {{ content: ' ▼'; opacity: 1; color: var(--accent); }}
.ct-table tbody td {{ padding: 10px 14px; border-bottom: 1px solid #f1f5f9; }}
.ct-table tbody tr:hover td {{ background: #f8fafc; }}
.ct-table tbody tr:last-child td {{ border-bottom: none; }}
.ct-table .num {{ font-family: 'SF Mono', Monaco, monospace; text-align: right; font-weight: 700; color: #0f172a; }}
.ct-table .pct {{ font-family: 'SF Mono', Monaco, monospace; text-align: right; color: var(--muted); }}
.ct-table .muted-cell {{ color: #94a3b8; font-style: italic; font-size: 0.88em; }}
.ct-pill {{ display: inline-block; padding: 2px 9px; border-radius: 10px; font-weight: 800; font-size: 0.78em; font-family: 'SF Mono', Monaco, monospace; }}
.ct-bar-wrap {{ display: flex; align-items: center; gap: 8px; justify-content: flex-end; }}
.ct-bar {{ flex: 1; max-width: 140px; height: 8px; background: #e2e8f0; border-radius: 4px; overflow: hidden; }}
.ct-bar > span {{ display: block; height: 100%; background: var(--accent); border-radius: 4px; }}

/* Existing controls */
.controls {{ background: var(--card); border-radius: 12px; padding: 16px 20px; box-shadow: 0 2px 8px rgba(0,0,0,0.04); border: 1px solid var(--border); margin-bottom: 20px; display: flex; flex-wrap: wrap; gap: 12px; align-items: center; }}
.search-wrapper {{ position: relative; flex: 1; min-width: 260px; }}
.search-wrapper input {{ width: 100%; padding: 10px 14px 10px 40px; border: 2px solid var(--border); border-radius: 8px; font-size: 0.95em; font-family: inherit; outline: none; transition: border 0.15s; }}
.search-wrapper input:focus {{ border-color: var(--accent); box-shadow: 0 0 0 3px {MODULE_ACCENT}22; }}
.search-wrapper::before {{ content: '🔍'; position: absolute; left: 14px; top: 50%; transform: translateY(-50%); font-size: 14px; opacity: 0.6; }}
.search-hint {{ font-size: 0.72em; color: var(--muted); margin-top: 4px; padding-left: 4px; }}
.search-hint code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 3px; }}
.filter-label {{ display: flex; flex-direction: column; gap: 4px; font-size: 0.78em; color: var(--muted); font-weight: 600; text-transform: uppercase; letter-spacing: 0.3px; }}
.filter-select {{ padding: 9px 12px; border: 2px solid var(--border); border-radius: 8px; background: white; font-size: 0.9em; font-family: inherit; color: var(--text); min-width: 130px; max-width: 220px; cursor: pointer; outline: none; transition: border 0.15s; }}
.filter-select:focus {{ border-color: var(--accent); }}
.year-range {{ display: flex; gap: 8px; align-items: flex-end; }}
.year-input {{ width: 84px; padding: 8px 10px; border: 2px solid var(--border); border-radius: 8px; font-size: 0.9em; font-family: inherit; outline: none; }}
.year-input:focus {{ border-color: var(--accent); }}
.col-panel-actions {{ display: flex; gap: 6px; padding: 4px 0 8px; border-bottom: 1px solid var(--border); margin-bottom: 6px; }}
.col-panel-actions button {{ flex: 1; padding: 6px 8px; border: 1px solid var(--border); border-radius: 6px; background: #f8fafc; font-family: inherit; font-size: 0.8em; font-weight: 700; color: #475569; cursor: pointer; }}
.col-panel-actions button:hover {{ border-color: var(--accent); color: var(--accent); }}
.map-link {{ cursor: pointer; }}
.map-link:hover {{ color: var(--gold); }}
.popup-btn {{ margin-top: 6px; padding: 4px 10px; border: none; border-radius: 6px; background: #0ea5e9; color: #fff; font-family: inherit; font-size: 0.8em; font-weight: 700; cursor: pointer; }}
.continent-pill {{ display: inline-block; padding: 3px 10px; border-radius: 12px; background: #e0f2fe; color: #0369a1; font-weight: 700; font-size: 0.85em; }}
.col-toggle-wrap {{ position: relative; }}
.col-toggle-btn {{ padding: 9px 14px; border: 2px solid var(--border); border-radius: 8px; background: white; font-family: inherit; font-size: 0.88em; font-weight: 700; color: var(--muted); cursor: pointer; transition: all 0.15s; }}
.col-toggle-btn:hover {{ border-color: var(--accent); color: var(--accent); }}
.col-panel {{ position: absolute; right: 0; top: calc(100% + 6px); background: white; border: 1px solid var(--border); border-radius: 10px; box-shadow: 0 10px 30px rgba(0,0,0,0.12); padding: 10px 14px; min-width: 220px; max-height: 340px; overflow-y: auto; z-index: 50; display: none; }}
.col-panel.open {{ display: block; }}
.col-panel label {{ display: flex; align-items: center; gap: 8px; padding: 6px 4px; font-size: 0.88em; cursor: pointer; border-radius: 4px; }}
.col-panel label:hover {{ background: #f8fafc; }}
.export-bar {{ display: flex; gap: 8px; align-items: center; flex-wrap: wrap; margin-left: auto; }}
.scope-select {{ padding: 8px 12px; border: 2px solid var(--border); border-radius: 8px; background: white; font-size: 0.88em; font-family: inherit; cursor: pointer; font-weight: 600; color: var(--muted); }}
.export-btn {{ padding: 9px 16px; border: none; border-radius: 8px; font-size: 0.88em; font-weight: 600; cursor: pointer; transition: all 0.15s; color: white; background: var(--accent); font-family: inherit; }}
.export-btn:hover {{ transform: translateY(-1px); box-shadow: 0 4px 12px {MODULE_ACCENT}55; }}
.export-btn.secondary {{ background: #64748b; }}
.sel-counter {{ padding: 6px 12px; background: #e0f2fe; color: #075985; border-radius: 20px; font-size: 0.82em; font-weight: 700; white-space: nowrap; }}

/* Table */
.table-wrap {{ background: var(--card); border-radius: 12px; border: 1px solid var(--border); overflow: hidden; box-shadow: 0 2px 8px rgba(0,0,0,0.04); }}
.table-scroll {{ max-height: 70vh; overflow: auto; }}
table.data-table {{ width: 100%; border-collapse: collapse; font-size: 0.88em; }}
table.data-table thead th {{ background: #f1f5f9; padding: 0; text-align: left; font-weight: 700; color: #334155; font-size: 0.85em; text-transform: uppercase; letter-spacing: 0.3px; position: sticky; top: 0; z-index: 5; user-select: none; border-bottom: 2px solid var(--border); white-space: nowrap; }}
table.data-table thead th:hover {{ background: #e2e8f0; }}
.th-sort-btn {{ all: unset; padding: 12px 14px; cursor: pointer; font: inherit; text-transform: inherit; letter-spacing: inherit; color: inherit; width: 100%; display: block; text-align: left; }}
.th-sort-btn::after {{ content: ' ⇅'; opacity: 0.35; font-size: 0.85em; }}
table.data-table thead th[aria-sort="ascending"] .th-sort-btn::after {{ content: ' ▲'; opacity: 1; color: var(--accent); }}
table.data-table thead th[aria-sort="descending"] .th-sort-btn::after {{ content: ' ▼'; opacity: 1; color: var(--accent); }}
table.data-table thead th.checkbox-col, table.data-table tbody td.checkbox-col {{ width: 40px; text-align: center; padding: 8px; }}
table.data-table tbody td {{ padding: 10px 14px; border-bottom: 1px solid #f1f5f9; vertical-align: top; }}
table.data-table tbody tr:hover td {{ background: #f8fafc; }}
table.data-table tbody tr.selected td {{ background: #e0f2fe !important; }}
.accession-cell {{ font-family: 'SF Mono', Monaco, monospace; font-weight: 700; font-size: 0.85em; color: var(--text); }}
.acc-link {{
    color: var(--navy); text-decoration: none;
    border-bottom: 1px dotted #94a3b8; font-weight: 700;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.9em;
}}
.acc-link:hover {{ color: var(--accent); border-bottom-color: var(--accent); }}
.ext-link {{
    color: #1e40af; text-decoration: none;
    border-bottom: 1px dotted #94a3b8;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.88em;
}}
.ext-link:hover {{ color: var(--accent); border-bottom-color: var(--accent); }}
.mono-cell {{ font-family: 'SF Mono', Monaco, monospace; font-size: 0.82em; color: #475569; }}
.dim {{ color: #94a3b8; font-style: italic; }}
.country-pill {{ display: inline-block; padding: 3px 10px; border-radius: 12px; background: #dbeafe; color: #1e40af; font-weight: 700; font-size: 0.85em; }}
.source-pill {{ display: inline-block; padding: 3px 10px; border-radius: 12px; background: #ede9fe; color: #6d28d9; font-weight: 700; font-size: 0.85em; }}
.year-pill {{ display: inline-block; padding: 3px 10px; border-radius: 12px; background: #d1fae5; color: #065f46; font-weight: 700; font-size: 0.85em; font-family: 'SF Mono', Monaco, monospace; }}
.sra-pill {{ display: inline-block; padding: 2px 9px; border-radius: 10px; background: #fef3c7; color: #92400e; font-weight: 800; font-size: 0.78em; font-family: 'SF Mono', Monaco, monospace; }}

/* Pagination */
.pagination {{ display: flex; gap: 12px; align-items: center; justify-content: center; padding: 14px 18px; background: #f8fafc; border-top: 1px solid var(--border); font-size: 0.88em; flex-wrap: wrap; }}
.pagination button {{ padding: 7px 14px; border: 1px solid var(--border); background: white; border-radius: 6px; cursor: pointer; font-weight: 600; color: var(--text); font-family: inherit; }}
.pagination button:hover:not(:disabled) {{ background: var(--accent); color: white; border-color: var(--accent); }}
.pagination button:disabled {{ opacity: 0.4; cursor: not-allowed; }}
.pagination .page-info {{ color: var(--muted); font-weight: 600; }}
.page-size-label {{ display: flex; align-items: center; gap: 6px; font-size: 0.85em; color: var(--muted); font-weight: 600; margin-left: auto; white-space: nowrap; }}
.page-size-label select {{ padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px; background: white; font-family: inherit; font-size: 1em; cursor: pointer; font-weight: 700; color: var(--text); }}
.empty-state {{ text-align: center; padding: 60px 20px; color: var(--muted); }}
.empty-state .icon {{ font-size: 3em; opacity: 0.4; margin-bottom: 12px; }}
.loading-banner {{ text-align: center; padding: 60px 20px; color: var(--muted); font-size: 1.05em; }}
.note-block {{ background: linear-gradient(135deg, #e0f2fe 0%, #f0f9ff 100%); border-left: 6px solid var(--accent); border-radius: 12px; padding: 18px 22px; margin: 24px 0; color: #0c4a6e; font-size: 0.92em; line-height: 1.6; }}
.note-block strong {{ color: #075985; }}
.note-block code {{ background: rgba(255,255,255,0.7); padding: 2px 7px; border-radius: 4px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.88em; }}
.saurus-footer {{ background: var(--navy); color: #94a3b8; padding: 32px; text-align: center; font-size: 0.88em; margin-top: 60px; }}
.saurus-footer a {{ color: var(--gold); text-decoration: none; }}
.saurus-footer a:hover {{ text-decoration: underline; }}
.saurus-footer .footer-line {{ margin: 6px 0; }}
.saurus-footer .full-name {{ color: #cbd5e1; font-size: 0.95em; letter-spacing: 0.2px; }}

.sr-only {{ position: absolute; width: 1px; height: 1px; padding: 0; margin: -1px; overflow: hidden; clip: rect(0,0,0,0); white-space: nowrap; border: 0; }}

@media (max-width: 900px) {{
    .saurus-nav {{ flex-direction: column; align-items: flex-start; gap: 12px; }}
    .saurus-nav .brand-tagline {{ max-width: 100%; }}
    .saurus-nav .brand-emoji {{ font-size: 3.6em; }}
    .saurus-nav .brand-name {{ font-size: 2.2em; }}
    .chart-grid.two, .chart-grid.three {{ grid-template-columns: 1fr; }}
    #worldmap {{ height: 400px; }}
}}
@media (max-width: 700px) {{
    .page-header {{ padding: 28px 20px 24px; }}
    main {{ padding: 20px 16px 40px; }}
    .stat-row {{ grid-template-columns: repeat(2, 1fr); }}
}}
</style>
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
        <a href="geography.html" class="active">Geography</a>
        <a href="lineages.html">Lineages</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <h1>🌍 Geography &amp; Metadata</h1>
    <div class="subtitle">{MODULE_SUBTITLE}</div>
    <div class="stat-row">
        <div class="stat-card"><div class="value">{stats['total']:,}</div><div class="label">Total Genomes</div></div>
        <div class="stat-card"><div class="value">{stats['unique_countries']}</div><div class="label">Countries</div></div>
        <div class="stat-card"><div class="value">{stats['unique_sources']:,}</div><div class="label">Source Categories</div></div>
        <div class="stat-card"><div class="value">{stats['unique_hosts']:,}</div><div class="label">Host Species</div></div>
        <div class="stat-card"><div class="value">{year_range}</div><div class="label">Collection Years</div></div>
        <div class="stat-card"><div class="value">{stats['no_country']:,}</div><div class="label">Missing Country</div></div>
        <div class="stat-card accent"><div class="value">{stats['sra_yes']:,}</div><div class="label">With Raw Reads ({stats['sra_pct']}%)</div></div>
        <div class="stat-card"><div class="value">{stats['unique_platforms']:,}</div><div class="label">Sequencing Platforms</div></div>
        <div class="stat-card"><div class="value">{gbp}</div><div class="label">Total Sequenced</div></div>
        <div class="stat-card"><div class="value">{stats['checkm_count']:,}</div><div class="label">CheckM QC Genomes</div></div>
    </div>
</header>

<main>

    <!-- World map -->
    <h2 class="section-title">🗺️ World distribution</h2>
    <p class="section-desc">Genome count by country of origin. Bubble size is proportional to genome count, colored by continent. Click any bubble for details.</p>
    <div class="chart-card map-card">
        <div id="worldmap"></div>
        <div class="map-legend" id="map-legend"></div>
    </div>

    <!-- Countries + continents -->
    <h2 class="section-title">🌍 Countries &amp; continents</h2>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top 20 countries</h3>
            <div class="chart-sub">Samples with a documented country of origin</div>
            <div class="chart-canvas-wrap tall"><canvas id="countryChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Continent distribution</h3>
            <div class="chart-sub">Country → continent rollup</div>
            <div class="chart-canvas-wrap tall"><canvas id="continentChart"></canvas></div>
        </div>
    </div>

    <!-- Sources, hosts, strains, assembly, SRA, platform -->
    <h2 class="section-title">🧫 Sources, hosts, strains &amp; data quality</h2>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Top 20 sources</h3>
            <div class="chart-sub">Normalised isolation source categories</div>
            <div class="chart-canvas-wrap tall"><canvas id="sourceChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Top 15 hosts</h3>
            <div class="chart-sub">Host species as submitted to BioSample</div>
            <div class="chart-canvas-wrap tall"><canvas id="hostChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid three">
        <div class="chart-card">
            <h3>Top 20 strains</h3>
            <div class="chart-sub">Most frequently submitted strain identifiers</div>
            <div class="chart-canvas-wrap tall"><canvas id="strainChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Assembly level</h3>
            <div class="chart-sub">Data quality signal</div>
            <div class="chart-canvas-wrap tall"><canvas id="assemblyChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>SRA raw-read coverage</h3>
            <div class="chart-sub">Genomes with downloadable raw reads</div>
            <div class="chart-canvas-wrap tall"><canvas id="sraChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>Sequencing platforms</h3>
            <div class="chart-sub">Normalized instrument names (top 11 + Other)</div>
            <div class="chart-canvas-wrap tall"><canvas id="platformChart"></canvas></div>
        </div>
    </div>

    <!-- Sequence data: sizes, GC -->
    <h2 class="section-title">🧬 Sequence data</h2>
    <p class="section-desc">Assembly-size and GC-content distributions across the collection. Blank cells in the table are assemblies where NCBI did not report the value.</p>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>Genome size distribution</h3>
            <div class="chart-sub">Assembly length, megabases</div>
            <div class="chart-canvas-wrap short"><canvas id="sizeChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>GC content distribution</h3>
            <div class="chart-sub">Percent GC per assembly</div>
            <div class="chart-canvas-wrap short"><canvas id="gcChart"></canvas></div>
        </div>
    </div>

    <!-- Timeline -->
    <h2 class="section-title">📅 Collection timeline</h2>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>By decade</h3>
            <div class="chart-sub">Grouped into 10-year bins</div>
            <div class="chart-canvas-wrap short"><canvas id="decadeChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>By year</h3>
            <div class="chart-sub">Full year-by-year timeline</div>
            <div class="chart-canvas-wrap short"><canvas id="yearChart"></canvas></div>
        </div>
    </div>

    <!-- Heatmaps -->
    <h2 class="section-title">🌡️ Crosstabs</h2>
    <p class="section-desc">Darker = more genomes. Country × Source, Country × Host, Source × Host, and Country × Platform.</p>
    <div class="chart-card" style="margin-bottom:22px;">
        <h3>Country × Source</h3>
        <div class="chart-sub">Which source categories dominate each country</div>
        <div class="heatmap-wrap"><div id="hm-cs"></div></div>
    </div>
    <div class="chart-card" style="margin-bottom:22px;">
        <h3>Country × Host</h3>
        <div class="chart-sub">Host species distribution across countries</div>
        <div class="heatmap-wrap"><div id="hm-ch"></div></div>
    </div>
    <div class="chart-card" style="margin-bottom:22px;">
        <h3>Source × Host</h3>
        <div class="chart-sub">Isolation source crossed with host species</div>
        <div class="heatmap-wrap"><div id="hm-sh"></div></div>
    </div>
    <div class="chart-card" style="margin-bottom:24px;">
        <h3>Country × Platform</h3>
        <div class="chart-sub">Which sequencing instruments were used where (top 12 countries × top 10 platforms)</div>
        <div class="heatmap-wrap"><div id="hm-cp"></div></div>
    </div>

    <!-- Country table -->
    <h2 class="section-title">📋 Country table</h2>
    <p class="section-desc">Full country breakdown with continent, top source, top host, and year range per country. Search, filter, sort.</p>
    <div class="ct-controls">
        <input type="text" class="ct-search" id="ct-search" placeholder="Search country...">
        <select class="ct-filter" id="ct-filter"><option value="">All continents</option></select>
        <span style="margin-left:auto;font-size:0.85em;color:var(--muted);font-weight:700;" id="ct-count"></span>
    </div>
    <table class="ct-table">
        <thead>
            <tr>
                <th class="sortable" data-key="country">Country</th>
                <th class="sortable" data-key="continent">Continent</th>
                <th class="sortable" data-key="count" style="text-align:right;">Genomes</th>
                <th class="sortable" data-key="pct" style="text-align:right;">% of total</th>
                <th class="sortable" data-key="top_source">Top source</th>
                <th class="sortable" data-key="top_host">Top host</th>
                <th>Years</th>
                <th style="text-align:right;">Distribution</th>
            </tr>
        </thead>
        <tbody id="ct-body"></tbody>
    </table>

    <!-- Genome table -->
    <h2 class="section-title" style="margin-top:40px;">📄 Full genome table</h2>
    <p class="section-desc">Every genome with all BioSample and assembly fields. Search, filter, sort, select, and export. Assembly/QC and SRA columns are hidden by default — toggle them on via ⚙ Columns.</p>

    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="search" placeholder="Search accession, country, source, host, strain, platform...">
            </div>
            <div class="search-hint">
                Tip: type <code>ST5</code>, <code>blood</code>, <code>Canada</code>, <code>Illumina</code>, or a strain name
            </div>
            <div class="year-range">
                <label class="filter-label"><span>Year from</span><input type="number" id="year-from" class="year-input" min="1900" max="2100" placeholder="1900"></label>
                <label class="filter-label"><span>Year to</span><input type="number" id="year-to" class="year-input" min="1900" max="2100" placeholder="2026"></label>
            </div>
        </div>
        {filter_html}
        <div class="col-toggle-wrap">
            <button class="col-toggle-btn" id="col-toggle-btn" aria-expanded="false" aria-controls="col-panel">⚙ Columns</button>
            <div class="col-panel" id="col-panel" role="region" aria-label="Column visibility"></div>
        </div>
        <div class="export-bar">
            <span class="sel-counter" id="sel-counter" aria-live="polite">0 selected</span>
            <select class="scope-select" id="export-scope" aria-label="Export scope">
                <option value="filtered">Filtered rows</option>
                <option value="selected">Selected rows</option>
            </select>
            <button class="export-btn" data-fmt="tsv">⬇ TSV</button>
            <button class="export-btn" data-fmt="csv">⬇ CSV</button>
            <button class="export-btn" data-fmt="json">⬇ JSON</button>
            <button class="export-btn secondary" data-fmt="accessions">🧬 Accessions</button>
            <button class="export-btn secondary" data-fmt="sra">📥 SRA Runs</button>
        </div>
    </div>

    <div class="table-wrap">
        <div class="table-scroll">
            <table id="data-table" class="data-table">
                <caption class="sr-only">Genome metadata table</caption>
                <thead id="table-head"></thead>
                <tbody id="table-body">
                    <tr><td colspan="28"><div class="loading-banner">⏳ Loading genomes…</div></td></tr>
                </tbody>
            </table>
        </div>
        <div class="pagination" id="pagination"></div>
    </div>

    <div class="note-block">
        <strong>📖 About this data</strong>
        <p>All metadata comes from NCBI BioSample records attached to the RefSeq and GenBank assemblies.
        Country, isolation source, host, and collection year are extracted from the standard BioSample
        attributes. Sources have been normalized into broad categories
        (<em>blood, nasal/screening, skin/wound, food, respiratory, …</em>); raw values are
        preserved in the TSV/CSV/JSON exports as <code>country_raw</code> and <code>source_raw</code>.
        Sequencing platforms are likewise normalized (<code>ILLUMINA</code> → <code>Illumina</code>),
        with the verbatim submission kept in the <code>sequencing_tech_raw</code> export column.</p>
        <p style="margin-top:12px;">The new update added 14 assembly/QC fields — genome length,
        chromosome/contig/scaffold counts, N50 values, GC %, WGS accession, normalized and raw
        sequencing platform, CheckM completeness/contamination, and the NCBI strain. They are hidden
        by default in the table; open <code>⚙ Columns</code> to show any of them, and they are all
        included in the exports. CheckM values cover only the genomes in NCBI's quality reports
        (about a fifth of the collection). Blank cells are shown as <code>{NA}</code> — the underlying
        data is genuinely missing, not filtered out. The <strong>SRA coverage</strong> figure reflects
        NCBI SRA deposition: <strong>{stats['sra_pct']}%</strong> of genomes have publicly available
        raw reads. Use the <code>SRA Run</code> column in the export to feed <code>fastq-dl</code>
        and the SRA Toolkit.</p>
        <p style="margin-top:12px;"><strong>Downloading genomes &amp; raw reads:</strong>
        every <em>Accession</em> cell in the table links to its NCBI record, and the
        BioSample / BioProject / SRA / WGS columns link out too (toggle them on via
        <code>⚙ Columns</code>). To batch-download assemblies, export with
        <code>🧬 Accessions</code> and run
        <code>datasets download genome accession --inputfile accessions.txt</code>
        from the NCBI Datasets command-line tools. For raw reads with nothing to
        install: (1) export <strong>📥 SRA Runs</strong> (or click any SRA run cell);
        (2) open <a href="https://sra-explorer.info/" target="_blank" rel="noopener">SRA Explorer</a>
        and paste the run accession(s) (SRR…) into the search box, then
        <em>Add to collection</em>; (3) click <em>Bash script for downloading FastQ</em>
        and copy it; (4) paste into your terminal — <code>curl</code>/<code>wget</code>
        saves each <code>.fastq.gz</code> directly. Prefer retries and logging? Use
        <code>fastq-dl</code>, one run per line:
        <code>while read acc; do fastq-dl --accession "$acc" --provider SRA --outdir fastqs; done &lt; saurus_geography_sra_runs.txt</code></p>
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
          <li><a href="https://github.com/bbeckley-hub/saurus-fsspec">saurus-fsspec</a> — stream the SAURUS database into pandas</li>
          <li><a href="https://github.com/bbeckley-hub/Kleboscope">Kleboscope</a> — <em>K. pneumoniae</em> · <a href="https://github.com/bbeckley-hub/pseudoscope">PseudoScope</a> — <em>P. aeruginosa</em></li>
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
      <span class="sf-legal">Data bundle v1.1.0 · Updated Updated <span id="generated-at"></span></span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script src="{LEAFLET_JS}"></script>
<script src="assets/chart.min.js"></script>
<script>
const STATS = {json.dumps(aggregates, ensure_ascii=False)};
const DISPLAY_COLUMNS = {display_columns_json};
const HIDDEN_DEFAULT = new Set({hidden_columns_json});
const EXPORT_COLUMNS = {export_columns_json};
const CONTINENT_COLORS = {continent_colors_json};
const ACCENT = "{MODULE_ACCENT}";
const DATA_URL_PREFIX = "data/geography_genomes.";
const DATA_CHUNKS = {n_chunks};
const NUMERIC_KEYS = new Set(DISPLAY_COLUMNS.filter(c => c[2] === 'number').map(c => c[0]));

const NCBI_URLS = {{
    accession:  'https://www.ncbi.nlm.nih.gov/datasets/genome/',
    biosample:  'https://www.ncbi.nlm.nih.gov/biosample/',
    bioproject: 'https://www.ncbi.nlm.nih.gov/bioproject/',
    sra:        'https://www.ncbi.nlm.nih.gov/sra/',
    wgs:        'https://www.ncbi.nlm.nih.gov/nuccore/'
}};
function ncbiLink(v, base) {{
    if (!v || v === 'NA' || v.toLowerCase() === 'na' || v === '—')
        return '<span class="dim">—</span>';
    return '<a class="ext-link" target="_blank" rel="noopener" href="'
        + (base || NCBI_URLS.sra) + encodeURIComponent(v) + '">' + esc(v) + '</a>';
}}

Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';
Chart.defaults.plugins.legend.labels.boxWidth = 12;
Chart.defaults.plugins.legend.labels.padding = 10;

const PALETTE = ['#0ea5e9','#06b6d4','#3b82f6','#6366f1','#8b5cf6','#a855f7',
                 '#ec4899','#f43f5e','#f59e0b','#f97316','#10b981','#14b8a6'];
const charts = {{}};

function esc(s) {{
    return String(s == null ? '' : s).replace(/&/g,'&amp;').replace(/</g,'&lt;')
        .replace(/>/g,'&gt;').replace(/"/g,'&quot;');
}}
function shortLabel(s, max) {{
    max = max || 24; s = String(s);
    return s.length <= max ? s : s.slice(0, max - 1) + '…';
}}
function download(filename, content, mime) {{
    const blob = new Blob([content], {{ type: mime + ';charset=utf-8' }});
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    URL.revokeObjectURL(url);
}}

function makeDonut(id, items, colors) {{
    const ctx = document.getElementById(id);
    if (!ctx) return;
    if (charts[id]) charts[id].destroy();
    charts[id] = new Chart(ctx, {{
        type: 'doughnut',
        data: {{ labels: items.map(x => x.label),
                 datasets: [{{ data: items.map(x => x.count),
                              backgroundColor: items.map((x, i) => colors(x.label, i)),
                              borderColor: '#fff', borderWidth: 3 }}] }},
        options: {{ responsive: true, maintainAspectRatio: false, cutout: '58%',
                   plugins: {{ legend: {{ position: 'right', labels: {{ font: {{ size: 11 }} }} }} }} }},
    }});
}}

function makeHBar(id, items, palette, labelFn) {{
    const ctx = document.getElementById(id);
    if (!ctx) return;
    if (charts[id]) charts[id].destroy();
    charts[id] = new Chart(ctx, {{
        type: 'bar',
        data: {{ labels: items.map(x => shortLabel(x.label || x[0], 26)),
                 datasets: [{{ data: items.map(x => x.count !== undefined ? x.count : x[1]),
                              backgroundColor: items.map((_, i) => palette[i % palette.length]),
                              borderRadius: 5 }}] }},
        options: {{ responsive: true, maintainAspectRatio: false, indexAxis: 'y',
                   plugins: {{ legend: {{ display: false }},
                              tooltip: {{ callbacks: {{ label: c => c.parsed.x.toLocaleString() + ' genomes' }} }} }},
                   scales: {{ x: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
                             y: {{ grid: {{ display: false }}, ticks: {{ font: {{ size: 11 }} }} }} }} }},
    }});
}}

function makeHeatmap(elId, hm) {{
    const el = document.getElementById(elId);
    if (!el) return;
    if (!hm.rows.length || !hm.cols.length) {{
        el.innerHTML = '<div style="color:#94a3b8;padding:16px;text-align:center;">Not enough paired data</div>';
        return;
    }}
    const max = Math.max(1, ...hm.data.flat());
    const stops = [[240,249,255],[186,230,253],[125,211,252],[56,189,248],[2,132,199],[12,74,110]];
    const colorFor = v => {{
        if (v === 0) return '#f8fafc';
        const t = Math.pow(v / max, 0.55);
        const [r, g, b] = stops[Math.min(stops.length - 1, Math.floor(t * stops.length))];
        return 'rgb(' + r + ',' + g + ',' + b + ')';
    }};
    const textColor = v => Math.pow(v / max, 0.55) > 0.4 ? '#fff' : '#0c4a6e';
    let html = '<table class="heatmap-table"><thead><tr><th></th>';
    for (const c of hm.cols) html += '<th>' + esc(c) + '</th>';
    html += '</tr></thead><tbody>';
    for (let i = 0; i < hm.rows.length; i++) {{
        html += '<tr><th class="row-header">' + esc(hm.rows[i]) + '</th>';
        for (let j = 0; j < hm.cols.length; j++) {{
            const v = hm.data[i][j];
            html += '<td style="background:' + colorFor(v) + ';color:' + textColor(v) + ';" title="' + esc(hm.rows[i] + ' × ' + hm.cols[j]) + ': ' + v + '">' + (v > 0 ? v : '') + '</td>';
        }}
        html += '</tr>';
    }}
    el.innerHTML = html + '</tbody></table>';
}}

function renderCharts() {{
    makeHBar('countryChart', STATS.top_countries.map(x => ({{ label: x[0], count: x[1] }})),
             ['#0ea5e9','#06b6d4','#3b82f6','#6366f1','#8b5cf6','#a855f7','#ec4899','#f59e0b','#10b981','#14b8a6']);

    makeDonut('continentChart',
        STATS.continent_dist.map(x => ({{ label: x[0], count: x[1] }})),
        (label) => CONTINENT_COLORS[label] || '#94a3b8');

    makeHBar('sourceChart', STATS.top_sources.map(x => ({{ label: x[0], count: x[1] }})), PALETTE);

    makeHBar('hostChart', STATS.top_hosts.map(x => ({{ label: x[0], count: x[1] }})),
             ['#f59e0b','#f97316','#ef4444','#dc2626','#ec4899','#a855f7','#8b5cf6','#6366f1','#3b82f6','#0ea5e9']);

    makeHBar('strainChart', STATS.top_strains.map(x => ({{ label: x[0], count: x[1] }})), PALETTE);

    makeDonut('assemblyChart',
        STATS.assembly_dist.map(x => ({{ label: x[0], count: x[1] }})),
        (label) => label === 'Complete Genome' ? '#10b981'
                : label === 'Chromosome' ? '#0ea5e9'
                : label === 'Scaffold' ? '#f59e0b'
                : label === 'Contig' ? '#f97316' : '#94a3b8');

    makeDonut('sraChart',
        STATS.sra_dist,
        (label) => label === 'Has SRA' ? '#10b981' : '#cbd5e1');

    const platItems = STATS.platform_dist.map(x => ({{ label: x[0], count: x[1] }}));
    const platTop = platItems.slice(0, 11);
    const platRest = platItems.slice(11).reduce((s, x) => s + x.count, 0);
    if (platRest > 0) platTop.push({{ label: 'Other', count: platRest }});
    makeDonut('platformChart', platTop,
        (label, i) => label === 'Other' ? '#cbd5e1' : PALETTE[i % PALETTE.length]);

    makeHBar('sizeChart', STATS.size_dist, PALETTE);
    makeHBar('gcChart', STATS.gc_dist, PALETTE);

    const dCtx = document.getElementById('decadeChart');
    if (dCtx) {{
        if (charts['decadeChart']) charts['decadeChart'].destroy();
        charts['decadeChart'] = new Chart(dCtx, {{
            type: 'bar',
            data: {{ labels: STATS.decade_dist.map(x => x[0]),
                     datasets: [{{ data: STATS.decade_dist.map(x => x[1]),
                                  backgroundColor: ACCENT, borderRadius: 5 }}] }},
            options: {{ responsive: true, maintainAspectRatio: false,
                       plugins: {{ legend: {{ display: false }} }},
                       scales: {{ y: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
                                 x: {{ grid: {{ display: false }} }} }} }},
        }});
    }}

    const yCtx = document.getElementById('yearChart');
    if (yCtx) {{
        if (charts['yearChart']) charts['yearChart'].destroy();
        charts['yearChart'] = new Chart(yCtx, {{
            type: 'line',
            data: {{ labels: STATS.year_dist.map(x => x[0]),
                     datasets: [{{ data: STATS.year_dist.map(x => x[1]),
                                  borderColor: '#10b981', backgroundColor: 'rgba(16,185,129,0.15)',
                                  borderWidth: 2.5, pointRadius: 3,
                                  tension: 0.25, fill: true }}] }},
            options: {{ responsive: true, maintainAspectRatio: false,
                       plugins: {{ legend: {{ display: false }} }},
                       scales: {{ y: {{ beginAtZero: true, grid: {{ color: '#f1f5f9' }} }},
                                 x: {{ grid: {{ display: false }}, ticks: {{ maxRotation: 60, autoSkip: true, maxTicksLimit: 25 }} }} }} }},
        }});
    }}

    makeHeatmap('hm-cs', STATS.heatmap_cs);
    makeHeatmap('hm-ch', STATS.heatmap_ch);
    makeHeatmap('hm-sh', STATS.heatmap_sh);
    makeHeatmap('hm-cp', STATS.heatmap_cp);
}}

function renderWorldMap(markers) {{
    const mapEl = document.getElementById('worldmap');
    if (!mapEl) return;
    if (typeof L === 'undefined') {{
        mapEl.innerHTML = '<div style="padding:40px;text-align:center;color:#64748b;">'
            + '⚠️ Map requires Leaflet (CDN). Check internet connection and reload.</div>';
        return;
    }}
    const map = L.map('worldmap', {{ worldCopyJump: true, scrollWheelZoom: false }})
        .setView([20, 0], 2);
    L.tileLayer('https://{{s}}.tile.openstreetmap.org/{{z}}/{{x}}/{{y}}.png', {{
        attribution: '&copy; OpenStreetMap', maxZoom: 8, minZoom: 2,
    }}).addTo(map);

    const maxCount = Math.max(1, ...markers.map(m => m.count));
    const scale = Math.sqrt(maxCount);

    markers.forEach(m => {{
        const radius = Math.max(3, (Math.sqrt(m.count) / scale) * 34);
        const color = CONTINENT_COLORS[m.continent] || '#94a3b8';
        L.circleMarker([m.lat, m.lng], {{
            radius: radius, fillColor: color, color: '#ffffff',
            weight: 1.5, fillOpacity: 0.65, opacity: 0.9,
        }})
        .bindPopup(
            '<b>' + esc(m.country) + '</b><br>' +
            '<span style="color:#64748b;font-size:0.9em;">' + esc(m.continent) + '</span><br>' +
            '<strong style="color:#0ea5e9;font-size:1.1em;">' + m.count.toLocaleString() + '</strong> genomes<br>' +
            '<button class="popup-btn" onclick="geoApplyFilter(&quot;country&quot;, &quot;' + esc(m.country) + '&quot;, true)">Filter table by this country</button> '
            + '<button class="popup-btn" style="background:#64748b;" onclick="geoClearFilter(&quot;country&quot;, false)">Clear</button>'
        )
        .on('click', () => geoApplyFilter('country', m.country, false))
        .addTo(map);
    }});

    const legendEl = document.getElementById('map-legend');
    if (legendEl) {{
        const seen = {{}};
        markers.forEach(m => {{ seen[m.continent] = (seen[m.continent] || 0) + m.count; }});
        const items = Object.entries(seen).sort((a, b) => b[1] - a[1]);
        legendEl.innerHTML = items.map(([cont, cnt]) =>
            '<span class="item map-link" onclick="geoApplyFilter(&quot;continent&quot;, &quot;' + esc(cont) + '&quot;, true)">'
            + '<span class="dot" style="background:' + (CONTINENT_COLORS[cont] || '#94a3b8') + ';"></span>'
            + esc(cont) + ' (' + cnt.toLocaleString() + ')</span>'
        ).join('');
    }}
}}

function initCountryTable(table) {{
    let sortKey = 'count', sortAsc = false, searchTerm = '', contFilter = '';
    const tbody = document.getElementById('ct-body');
    const searchEl = document.getElementById('ct-search');
    const filterEl = document.getElementById('ct-filter');
    const countEl = document.getElementById('ct-count');

    const continents = [...new Set(table.map(r => r.continent))].sort();
    for (const c of continents) {{
        const opt = document.createElement('option');
        opt.value = c;
        opt.textContent = c;
        filterEl.appendChild(opt);
    }}

    function render() {{
        let rows = table.filter(r => {{
            if (contFilter && r.continent !== contFilter) return false;
            if (searchTerm && !r.country.toLowerCase().includes(searchTerm)) return false;
            return true;
        }});
        rows.sort((a, b) => {{
            const av = a[sortKey], bv = b[sortKey];
            if (typeof av === 'number' && typeof bv === 'number') return sortAsc ? av - bv : bv - av;
            return sortAsc ? String(av).localeCompare(String(bv)) : String(bv).localeCompare(String(av));
        }});
        const maxCount = Math.max(1, ...rows.map(r => r.count));
        tbody.innerHTML = rows.map(r => {{
            const barW = (r.count / maxCount) * 100;
            const ctColor = CONTINENT_COLORS[r.continent] || '#94a3b8';
            const years = (r.year_min && r.year_max)
                ? (r.year_min === r.year_max ? r.year_min : r.year_min + '–' + r.year_max)
                : '—';
            const src  = r.top_source === '—' ? '<span class="muted-cell">—</span>' : esc(r.top_source);
            const host = r.top_host   === '—' ? '<span class="muted-cell">—</span>' : esc(r.top_host);
            return '<tr>' +
                '<td><strong>' + esc(r.country) + '</strong></td>' +
                '<td><span class="ct-pill" style="background:' + ctColor + '22;color:' + ctColor + ';">' + esc(r.continent) + '</span></td>' +
                '<td class="num">' + r.count.toLocaleString() + '</td>' +
                '<td class="pct">' + r.pct.toFixed(2) + '%</td>' +
                '<td>' + src + '</td>' +
                '<td>' + host + '</td>' +
                '<td class="muted-cell">' + years + '</td>' +
                '<td><div class="ct-bar-wrap"><div class="ct-bar"><span style="width:' + barW + '%;"></span></div></div></td>' +
                '</tr>';
        }}).join('');
        countEl.textContent = rows.length.toLocaleString() + ' countries shown';
        document.querySelectorAll('.ct-table th.sortable').forEach(th => {{
            th.classList.remove('sorted-asc', 'sorted-desc');
            if (th.dataset.key === sortKey) th.classList.add(sortAsc ? 'sorted-asc' : 'sorted-desc');
        }});
    }}

    document.querySelectorAll('.ct-table th.sortable').forEach(th => {{
        th.addEventListener('click', () => {{
            const k = th.dataset.key;
            if (sortKey === k) sortAsc = !sortAsc;
            else {{ sortKey = k; sortAsc = (k === 'country' || k === 'continent'); }}
            render();
        }});
    }});

    let timer;
    searchEl.addEventListener('input', () => {{
        clearTimeout(timer);
        timer = setTimeout(() => {{ searchTerm = searchEl.value.trim().toLowerCase(); render(); }}, 150);
    }});
    filterEl.addEventListener('change', () => {{ contFilter = filterEl.value; render(); }});
    render();
}}

let ALL_GENOMES = [];
let filtered = [];
let currentPage = 1;
let pageSize = 100;
let sortKey = null;
let sortAsc = true;
const selected = new Set();
let visibleCols = new Set();

function getColumnState() {{
    const saved = localStorage.getItem('saurus_geo_cols_v4');
    if (saved) {{
        try {{
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === DISPLAY_COLUMNS.length) return arr;
        }} catch (e) {{}}
    }}
    return DISPLAY_COLUMNS.map(([k]) => !HIDDEN_DEFAULT.has(k));
}}
function saveColumnState(state) {{
    localStorage.setItem('saurus_geo_cols_v4', JSON.stringify(state));
}}
function getVisibleColumns() {{
    const st = getColumnState();
    return DISPLAY_COLUMNS.filter((_, i) => st[i]);
}}
function getVisibleRows() {{
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}}

function renderHead() {{
    const cols = getVisibleColumns();
    const thead = document.getElementById('table-head');
    let html = '<tr><th class="checkbox-col">'
        + '<input type="checkbox" id="select-all" aria-label="Select all rows on this page">'
        + '</th>';
    for (const [key, label] of cols) {{
        html += '<th data-key="' + key + '" aria-sort="none">'
             +  '<button type="button" class="th-sort-btn">' + label + '</button></th>';
    }}
    html += '</tr>';
    thead.innerHTML = html;

    thead.querySelectorAll('th[data-key]').forEach(th => {{
        th.querySelector('.th-sort-btn').addEventListener('click', () => {{
            const k = th.dataset.key;
            if (sortKey === k) sortAsc = !sortAsc;
            else {{ sortKey = k; sortAsc = true; }}
            applySort(); renderBody(); updateAriaSort();
        }});
    }});

    document.getElementById('select-all').addEventListener('change', e => {{
        const pageRows = getVisibleRows();
        if (e.target.checked) pageRows.forEach(r => selected.add(r.accession));
        else pageRows.forEach(r => selected.delete(r.accession));
        renderBody(); updateSelectAll();
    }});
}}
function updateAriaSort() {{
    document.querySelectorAll('#table-head th[data-key]').forEach(th => {{
        if (th.dataset.key === sortKey) th.setAttribute('aria-sort', sortAsc ? 'ascending' : 'descending');
        else th.setAttribute('aria-sort', 'none');
    }});
}}

function rowMatches(row, term) {{
    if (!term) return true;
    const tokens = term.toLowerCase().trim().split(/\\s+/).filter(Boolean);
    for (const tok of tokens) {{
        let found = false;
        for (const [k] of DISPLAY_COLUMNS) {{
            if (String(row[k] || '').toLowerCase().includes(tok)) {{ found = true; break; }}
        }}
        if (!found) return false;
    }}
    return true;
}}

function applySort() {{
    if (!sortKey) return;
    const numeric = NUMERIC_KEYS.has(sortKey);
    filtered.sort((a, b) => {{
        const av = a[sortKey] == null ? '' : a[sortKey];
        const bv = b[sortKey] == null ? '' : b[sortKey];
        if (numeric || sortKey === 'year') {{
            const an = parseFloat(String(av).replace(/[^0-9.\\-]/g, ''));
            const bn = parseFloat(String(bv).replace(/[^0-9.\\-]/g, ''));
            if (!isNaN(an) && !isNaN(bn)) return sortAsc ? an - bn : bn - an;
        }}
        return sortAsc ? String(av).localeCompare(String(bv)) : String(bv).localeCompare(String(av));
    }});
}}

function applyFilters() {{
    const term = document.getElementById('search').value.trim();
    const active = {{}};
    document.querySelectorAll('.filter-select').forEach(sel => {{
        if (sel.value) active[sel.dataset.filterKey] = sel.value;
    }});
    const yFrom = parseInt(document.getElementById('year-from').value, 10);
    const yTo = parseInt(document.getElementById('year-to').value, 10);
    const hasRange = !isNaN(yFrom) || !isNaN(yTo);
    filtered = ALL_GENOMES.filter(row => {{
        if (!rowMatches(row, term)) return false;
        if (hasRange) {{
            const y = parseInt(String(row.year || ''), 10);
            if (isNaN(y)) return false;
            if (!isNaN(yFrom) && y < yFrom) return false;
            if (!isNaN(yTo) && y > yTo) return false;
        }}
        for (const [k, v] of Object.entries(active)) {{
            if (String(row[k] || '') !== v) return false;
        }}
        return true;
    }});
    applySort();
    currentPage = 1;
    renderBody(); renderPagination();
}}

window.geoApplyFilter = function (key, value, scrollToTable) {{
    const sel = document.querySelector('.filter-select[data-filter-key="' + key + '"]');
    if (sel) {{ sel.value = value; applyFilters(); }}
    if (scrollToTable) document.getElementById('data-table').scrollIntoView({{ behavior: 'smooth', block: 'start' }});
}};
window.geoClearFilter = function (key, scrollToTable) {{
    const sel = document.querySelector('.filter-select[data-filter-key="' + key + '"]');
    if (sel) {{ sel.value = ''; applyFilters(); }}
    if (scrollToTable) document.getElementById('data-table').scrollIntoView({{ behavior: 'smooth', block: 'start' }});
}};

function fmtNumber(v) {{
    const n = parseFloat(String(v).replace(/[^0-9.\\-]/g, ''));
    return isNaN(n) ? esc(v) : n.toLocaleString();
}}

function renderBody() {{
    const cols = getVisibleColumns();
    const rows = getVisibleRows();
    const tbody = document.getElementById('table-body');
    if (rows.length === 0) {{
        tbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '">'
            + '<div class="empty-state"><div class="icon">🔍</div><div>No matching rows</div></div></td></tr>';
        updateSelCounter(); updateSelectAll(); return;
    }}
    tbody.innerHTML = rows.map(row => {{
        const isSel = selected.has(row.accession);
        let cells = '<td class="checkbox-col"><input type="checkbox" class="row-check" data-acc="' + esc(row.accession) + '"'
            + ' aria-label="Select ' + esc(row.accession) + '"' + (isSel ? ' checked' : '') + '></td>';
        for (const [key] of cols) cells += '<td>' + formatCell(key, row[key]) + '</td>';
        return '<tr class="' + (isSel ? 'selected' : '') + '" data-acc="' + esc(row.accession) + '">' + cells + '</tr>';
    }}).join('');

    tbody.querySelectorAll('.row-check').forEach(cb => {{
        cb.addEventListener('change', e => {{
            const acc = e.target.dataset.acc;
            if (e.target.checked) selected.add(acc); else selected.delete(acc);
            e.target.closest('tr').classList.toggle('selected', e.target.checked);
            updateSelCounter(); updateSelectAll();
        }});
    }});
    updateSelCounter(); updateSelectAll();
}}

function updateSelectAll() {{
    const cb = document.getElementById('select-all');
    if (!cb) return;
    const pageRows = getVisibleRows();
    const allSel = pageRows.length > 0 && pageRows.every(r => selected.has(r.accession));
    const anySel = pageRows.some(r => selected.has(r.accession));
    cb.checked = allSel;
    cb.indeterminate = anySel && !allSel;
}}

function formatCell(key, val) {{
    const v = val == null ? '' : String(val);
    if (!v || v === '—') return '<span class="dim">—</span>';
    if (key === 'accession') return '<a class="acc-link" target="_blank" rel="noopener" href="' + NCBI_URLS.accession + encodeURIComponent(v) + '">' + esc(v) + '</a>';
    if (key === 'country') return '<span class="country-pill">' + esc(v) + '</span>';
    if (key === 'continent') return '<span class="continent-pill">' + esc(v) + '</span>';
    if (key === 'source') return '<span class="source-pill">' + esc(v) + '</span>';
    if (key === 'year') return '<span class="year-pill">' + esc(v) + '</span>';
    if (key === 'sra_experiment') return ncbiLink(v, NCBI_URLS.sra);
    if (key === 'sra_run') {{
        const runs = String(v).split(/[;,\\s]+/).map(s => s.trim())
            .filter(s => s && s !== 'NA' && s !== '—');
        if (!runs.length) return '<span class="dim">—</span>';
        return runs.map(r => ncbiLink(r, NCBI_URLS.sra)).join(' ');
    }}
    if (key === 'biosample')  return ncbiLink(v, NCBI_URLS.biosample);
    if (key === 'bioproject') return ncbiLink(v, NCBI_URLS.bioproject);
    if (key === 'wgs_accession') return ncbiLink(v, NCBI_URLS.wgs);
    if (NUMERIC_KEYS.has(key)) return '<span class="mono-cell">' + fmtNumber(v) + '</span>';
    return esc(v);
}}

function renderPagination() {{
    const totalPages = Math.max(1, Math.ceil(filtered.length / pageSize));
    const el = document.getElementById('pagination');
    el.innerHTML = '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>← Prev</button>'
        + '<span class="page-info" aria-live="polite">Page ' + currentPage + ' / ' + totalPages
        + ' · ' + filtered.length.toLocaleString() + ' rows</span>'
        + '<button id="next-page"' + (currentPage === totalPages ? ' disabled' : '') + '>Next →</button>'
        + '<label class="page-size-label">Show <select id="page-size" aria-label="Rows per page">'
        + '<option value="20"' + (pageSize === 20 ? ' selected' : '') + '>20</option>'
        + '<option value="50"' + (pageSize === 50 ? ' selected' : '') + '>50</option>'
        + '<option value="100"' + (pageSize === 100 ? ' selected' : '') + '>100</option>'
        + '<option value="500"' + (pageSize === 500 ? ' selected' : '') + '>500</option>'
        + '</select> per page</label>';
    document.getElementById('prev-page').addEventListener('click', () => {{
        if (currentPage > 1) {{ currentPage--; renderBody(); renderPagination(); }}
    }});
    document.getElementById('next-page').addEventListener('click', () => {{
        if (currentPage < totalPages) {{ currentPage++; renderBody(); renderPagination(); }}
    }});
    document.getElementById('page-size').addEventListener('change', e => {{
        pageSize = parseInt(e.target.value);
        currentPage = 1; renderBody(); renderPagination();
    }});
}}

function updateSelCounter() {{
    document.getElementById('sel-counter').textContent = selected.size.toLocaleString() + ' selected';
}}

function renderColumnPanel() {{
    const panel = document.getElementById('col-panel');
    const state = getColumnState();
    const defs = DISPLAY_COLUMNS.map(c => c[0]);
    panel.innerHTML = '<div class="col-panel-actions">'
        + '<button type="button" id="col-show-all">Show all</button>'
        + '<button type="button" id="col-reset">Reset</button>'
        + '</div>'
        + DISPLAY_COLUMNS.map((c, i) =>
            '<label><input type="checkbox" data-col-idx="' + i + '"' + (state[i] ? ' checked' : '') + '>'
            + '<span>' + c[1] + '</span></label>'
        ).join('');
    panel.querySelectorAll('input[type=checkbox]').forEach(cb => {{
        cb.addEventListener('change', e => {{
            const idx = parseInt(e.target.dataset.colIdx);
            const st = getColumnState();
            st[idx] = e.target.checked;
            saveColumnState(st);
            renderHead(); renderBody();
        }});
    }});
    document.getElementById('col-show-all').addEventListener('click', () => {{
        saveColumnState(defs.map(() => true));
        renderHead(); renderBody(); renderColumnPanel();
    }});
    document.getElementById('col-reset').addEventListener('click', () => {{
        saveColumnState(defs.map(k => !HIDDEN_DEFAULT.has(k)));
        renderHead(); renderBody(); renderColumnPanel();
    }});
}}

function getExportRows() {{
    const scope = document.getElementById('export-scope').value;
    if (scope === 'selected') return ALL_GENOMES.filter(r => selected.has(r.accession));
    return filtered;
}}

document.querySelectorAll('.export-btn').forEach(btn => {{
    btn.addEventListener('click', () => {{
        const fmt = btn.dataset.fmt;
        const rows = getExportRows();
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'saurus_geography_' + stamp;
        const keys = EXPORT_COLUMNS.map(c => c[0]);
        const headers = EXPORT_COLUMNS.map(c => c[1]);

        if (fmt === 'tsv') {{
            const lines = [headers.join('\\t')];
            for (const r of rows) lines.push(keys.map(k => String(r[k] || '').replace(/\\t/g, ' ')).join('\\t'));
            download(base + '.tsv', lines.join('\\n'), 'text/tab-separated-values');
        }} else if (fmt === 'csv') {{
            const h = headers.map(x => '"' + x + '"');
            const lines = [h.join(',')];
            for (const r of rows) lines.push(keys.map(k => '"' + String(r[k] || '').replace(/"/g, '""') + '"').join(','));
            download(base + '.csv', lines.join('\\n'), 'text/csv');
        }} else if (fmt === 'json') {{
            download(base + '.json', JSON.stringify(rows, null, 2), 'application/json');
        }} else if (fmt === 'accessions') {{
            download(base + '_accessions.txt', rows.map(r => r.accession).join('\\n'), 'text/plain');
        }} else if (fmt === 'sra') {{
            const runs = [...new Set(rows.flatMap(r => String(r.sra_run || '').split(/[;,\\s]+/).map(s => s.trim()).filter(s => s && s !== 'NA' && s !== '—')))].sort();
            download(base + '_sra_runs.txt', runs.join('\\n') + '\\n', 'text/plain');
        }}
    }});
}});

async function init() {{
    renderCharts();
    renderWorldMap(STATS.country_markers);
    initCountryTable(STATS.country_table);
    document.getElementById('generated-at').textContent = STATS.generated;

    try {{
        for (let ci = 1; ci <= DATA_CHUNKS; ci++) {{
            const cf = await fetch(DATA_URL_PREFIX + String(ci).padStart(3, '0') + '.json');
            if (!cf.ok) throw new Error('HTTP ' + cf.status);
            ALL_GENOMES = ALL_GENOMES.concat(await cf.json());
            filtered = ALL_GENOMES.slice();
            if (ci === 1) {{ renderHead(); }}
            applyFilters();
        }}
    }} catch (err) {{
        document.getElementById('table-body').innerHTML =
            '<tr><td colspan="27"><div class="empty-state">'
            + '<div class="icon">⚠️</div>'
            + '<div>Failed to load genomes: ' + esc(err.message) + '</div>'
            + '<div style="margin-top:8px;font-size:0.85em;">Refresh to retry.</div></div></td></tr>';
        return;
    }}
    console.info('SAURUS geography: ' + ALL_GENOMES.length.toLocaleString() + ' genome rows loaded');

    filtered = ALL_GENOMES.slice();
    renderHead();
    applyFilters();
    renderColumnPanel();

    document.getElementById('search').addEventListener('input', () => {{
        clearTimeout(window._searchTimer);
        window._searchTimer = setTimeout(applyFilters, 180);
    }});
    document.querySelectorAll('.filter-select').forEach(sel => {{
        sel.addEventListener('change', applyFilters);
    }});
    ['year-from', 'year-to'].forEach(id => {{
        document.getElementById(id).addEventListener('input', () => {{
            clearTimeout(window._yearTimer);
            window._yearTimer = setTimeout(applyFilters, 250);
        }});
    }});

    const colToggleBtn = document.getElementById('col-toggle-btn');
    const colPanel = document.getElementById('col-panel');
    colToggleBtn.addEventListener('click', e => {{
        e.stopPropagation();
        const open = colPanel.classList.toggle('open');
        colToggleBtn.setAttribute('aria-expanded', String(open));
    }});
    document.addEventListener('click', e => {{
        if (!colPanel.contains(e.target) && e.target !== colToggleBtn) {{
            colPanel.classList.remove('open');
            colToggleBtn.setAttribute('aria-expanded', 'false');
        }}
    }});
}}

init();
</script>
</body>
</html>'''

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    print(f"   Shell:             {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Generate the SAURUS Geography page")
    ap.add_argument("-i", "--input", default=METADATA_FILE,
                    help=f"metadata.tsv path (default: {METADATA_FILE})")
    ap.add_argument("-o", "--output", default="../docs/geography.html",
                    help="output HTML path (default: ../docs/geography.html)")
    args = ap.parse_args()

    in_path = Path(args.input)
    out_path = Path(args.output)
    if not in_path.exists():
        print(f"❌ Input not found: {in_path}", file=sys.stderr)
        sys.exit(1)

    print("=" * 60)
    print("SAURUS GEOGRAPHY PAGE GENERATOR (v3.1)")
    print("=" * 60)

    print(f"📖 Reading {in_path}")
    rows = load_metadata(in_path)
    print(f"   {len(rows):,} rows loaded")

    print("📊 Computing stats…")
    stats = compute_stats(rows)
    print(f"   {stats['unique_countries']} countries, "
          f"{stats['unique_sources']:,} sources, "
          f"{stats['unique_hosts']:,} hosts")
    print(f"   Year range: {stats['year_min']}–{stats['year_max']}")
    print(f"   Missing country: {stats['no_country']:,}  ·  "
          f"Missing source: {stats['no_source']:,}")
    print(f"   SRA coverage: {stats['sra_yes']:,} ({stats['sra_pct']}%)")
    print(f"   Platforms: {stats['unique_platforms']} unique  ·  "
          f"Total sequenced: {stats['total_bases'] / 1e9:,.0f} Gbp  ·  "
          f"CheckM QC genomes: {stats['checkm_count']:,}")
    print(f"   Map: {len(stats['country_markers'])} plotted, "
          f"{stats['map_skipped']} skipped (no centroid)")

    print("🎨 Building HTML + data…")
    build_html(rows, stats, out_path)
    print("✅ Done.")


if __name__ == "__main__":
    main()