#!/usr/bin/env python3
"""
generate_geography.py — PSEUDA Geography & QC browser (v2).

v2 additions (all additive — v1 functionality preserved):
  • World map (Leaflet + CircleMarkers) — bubbles sized by genome count,
    colored by continent, click to filter by country.
  • Continent distribution donut.
  • 3 crosstab heatmaps: Country × Source, Country × Host, Source × Host.
  • Top 20 strains bar chart.
  • Data split: geography.html shell + data/geography_genomes.json
    (fetched async, cached after first load).
  • Fixed: JS QC status logic now matches server-side Python
    (missing contamination → fail, not silently pass).

Reads:   merged/metadata.tsv
Writes:  docs/geography.html
         docs/data/geography_genomes.json
"""

import csv
import json
import argparse
import sys
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# ═══════════════════════════════════════════════════════════════════════════
# CONFIG
# ═══════════════════════════════════════════════════════════════════════════
MODULE_ACCENT = "#06b6d4"
DEFAULT_METADATA = Path(__file__).resolve().parent.parent / "merged" / "metadata.tsv"
DEFAULT_OUTPUT   = Path(__file__).resolve().parent.parent / "docs" / "geography.html"

LEAFLET_CSS = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.css"
LEAFLET_JS  = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"

NA = "—"

# ═══════════════════════════════════════════════════════════════════════════
# COLUMNS
# ═══════════════════════════════════════════════════════════════════════════
DEFAULT_COLUMNS = [
    ("accession",      "Accession",     "string"),
    ("gcf_status",     "RefSeq",        "string"),
    ("country",        "Country",       "string"),
    ("region",         "Region",        "string"),
    ("source",         "Source",        "string"),
    ("host",           "Host",          "string"),
    ("year",           "Year",          "string"),
    ("strain",         "Strain",        "string"),
    ("assembly_level", "Assembly",      "string"),
    ("biosample",      "BioSample",     "string"),
    ("bioproject",     "BioProject",    "string"),
]

HIDDEN_COLUMNS = [
    ("checkm_completeness",  "CheckM comp. (%)",  "number"),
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
    ("gca_accession",        "GCA accession",      "string"),
    ("gcf_accession",        "GCF accession",      "string"),
]

ALL_COLUMNS = DEFAULT_COLUMNS + HIDDEN_COLUMNS

FILTER_COLUMNS = [
    ("country",         "Country"),
    ("source",          "Source"),
    ("host",            "Host"),
    ("year",            "Year"),
    ("assembly_level",  "Assembly"),
]

SKIP_STRAIN_VALUES = {"not applicable", "n/a", "na", "unknown", "none", "missing",
                      "not collected", "not provided", "nan"}

# ═══════════════════════════════════════════════════════════════════════════
# CONTINENT + CENTROIDS (shared with SAURUS/ECLIPSE)
# ═══════════════════════════════════════════════════════════════════════════
CONTINENT = {
    "Algeria":"Africa","Angola":"Africa","Benin":"Africa","Botswana":"Africa","Burkina Faso":"Africa","Burundi":"Africa","Cameroon":"Africa","Cape Verde":"Africa","Central African Republic":"Africa","Chad":"Africa","Comoros":"Africa","Congo":"Africa","DR Congo":"Africa","Democratic Republic of the Congo":"Africa","Djibouti":"Africa","Egypt":"Africa","Equatorial Guinea":"Africa","Eritrea":"Africa","Eswatini":"Africa","Ethiopia":"Africa","Gabon":"Africa","Gambia":"Africa","Ghana":"Africa","Guinea":"Africa","Guinea-Bissau":"Africa","Ivory Coast":"Africa","Côte d'Ivoire":"Africa","Kenya":"Africa","Lesotho":"Africa","Liberia":"Africa","Libya":"Africa","Madagascar":"Africa","Malawi":"Africa","Mali":"Africa","Mauritania":"Africa","Mauritius":"Africa","Morocco":"Africa","Mozambique":"Africa","Namibia":"Africa","Niger":"Africa","Nigeria":"Africa","Rwanda":"Africa","Senegal":"Africa","Seychelles":"Africa","Sierra Leone":"Africa","Somalia":"Africa","South Africa":"Africa","South Sudan":"Africa","Sudan":"Africa","Tanzania":"Africa","Togo":"Africa","Tunisia":"Africa","Uganda":"Africa","Zambia":"Africa","Zimbabwe":"Africa",
    "Afghanistan":"Asia","Armenia":"Asia","Azerbaijan":"Asia","Bahrain":"Asia","Bangladesh":"Asia","Bhutan":"Asia","Brunei":"Asia","Cambodia":"Asia","China":"Asia","Cyprus":"Asia","Georgia":"Asia","Hong Kong":"Asia","India":"Asia","Indonesia":"Asia","Iran":"Asia","Iraq":"Asia","Israel":"Asia","Japan":"Asia","Jordan":"Asia","Kazakhstan":"Asia","Kuwait":"Asia","Kyrgyzstan":"Asia","Laos":"Asia","Lebanon":"Asia","Macau":"Asia","Malaysia":"Asia","Maldives":"Asia","Mongolia":"Asia","Myanmar":"Asia","Nepal":"Asia","North Korea":"Asia","Oman":"Asia","Pakistan":"Asia","Palestine":"Asia","Philippines":"Asia","Qatar":"Asia","Saudi Arabia":"Asia","Singapore":"Asia","South Korea":"Asia","Sri Lanka":"Asia","Syria":"Asia","Taiwan":"Asia","Tajikistan":"Asia","Thailand":"Asia","Timor-Leste":"Asia","Turkey":"Asia","Turkmenistan":"Asia","United Arab Emirates":"Asia","Uzbekistan":"Asia","Vietnam":"Asia","Yemen":"Asia",
    "Albania":"Europe","Andorra":"Europe","Austria":"Europe","Belarus":"Europe","Belgium":"Europe","Bosnia and Herzegovina":"Europe","Bulgaria":"Europe","Croatia":"Europe","Czechia":"Europe","Denmark":"Europe","Estonia":"Europe","Finland":"Europe","France":"Europe","Germany":"Europe","Greece":"Europe","Hungary":"Europe","Iceland":"Europe","Ireland":"Europe","Italy":"Europe","Kosovo":"Europe","Latvia":"Europe","Liechtenstein":"Europe","Lithuania":"Europe","Luxembourg":"Europe","Malta":"Europe","Moldova":"Europe","Monaco":"Europe","Montenegro":"Europe","Netherlands":"Europe","North Macedonia":"Europe","Norway":"Europe","Poland":"Europe","Portugal":"Europe","Romania":"Europe","Russia":"Europe","San Marino":"Europe","Serbia":"Europe","Slovakia":"Europe","Slovenia":"Europe","Spain":"Europe","Sweden":"Europe","Switzerland":"Europe","Ukraine":"Europe","United Kingdom":"Europe","Vatican City":"Europe",
    "Antigua and Barbuda":"North America","Bahamas":"North America","Barbados":"North America","Belize":"North America","Canada":"North America","Costa Rica":"North America","Cuba":"North America","Dominica":"North America","Dominican Republic":"North America","El Salvador":"North America","Grenada":"North America","Guatemala":"North America","Haiti":"North America","Honduras":"North America","Jamaica":"North America","Mexico":"North America","Nicaragua":"North America","Panama":"North America","Puerto Rico":"North America","Trinidad and Tobago":"North America","United States":"North America",
    "Argentina":"South America","Bolivia":"South America","Brazil":"South America","Chile":"South America","Colombia":"South America","Ecuador":"South America","Guyana":"South America","Paraguay":"South America","Peru":"South America","Suriname":"South America","Uruguay":"South America","Venezuela":"South America",
    "Australia":"Oceania","Fiji":"Oceania","Kiribati":"Oceania","Marshall Islands":"Oceania","Micronesia":"Oceania","Nauru":"Oceania","New Zealand":"Oceania","Palau":"Oceania","Papua New Guinea":"Oceania","Samoa":"Oceania","Solomon Islands":"Oceania","Tonga":"Oceania","Tuvalu":"Oceania","Vanuatu":"Oceania",
}

CONTINENT_COLORS = {
    "Africa": "#f59e0b", "Asia": "#dc2626", "Europe": "#3b82f6",
    "North America": "#10b981", "South America": "#8b5cf6",
    "Oceania": "#06b6d4", "Other": "#94a3b8",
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
    "Papua New Guinea": (-6.31, 143.96), "Fiji": (-17.71, 178.06), "Samoa": (-13.76, -172.10),
    "Tonga": (-21.18, -175.20), "Vanuatu": (-15.38, 166.96), "Solomon Islands": (-9.65, 160.16),
    "Micronesia": (7.43, 150.55), "Marshall Islands": (7.13, 171.18), "Palau": (7.51, 134.58),
    "Nauru": (-0.52, 166.93), "Kiribati": (-3.37, -168.73), "Tuvalu": (-7.11, 177.65),
}

# ═══════════════════════════════════════════════════════════════════════════
# LOAD
# ═══════════════════════════════════════════════════════════════════════════
def load_metadata(path):
    rows = []
    col_keys = [k for k, _, _ in ALL_COLUMNS if k != "gcf_status"]
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = (r.get("accession") or "").strip()
            if not acc:
                continue
            out = {}
            for k in col_keys:
                v = (r.get(k) or "").strip()
                out[k] = v if v else NA
            gcf = (r.get("gcf_accession") or "").strip()
            out["gcf_status"] = "Yes" if gcf and gcf != NA else NA
            rows.append(out)
    return rows

# ═══════════════════════════════════════════════════════════════════════════
# STATS
# ═══════════════════════════════════════════════════════════════════════════
def compute_stats(rows):
    total = len(rows)

    def count(field, exclude=(NA, "", None)):
        return Counter(r[field] for r in rows if r[field] not in exclude)

    countries = count("country")
    sources   = count("source")
    hosts     = count("host")
    years     = count("year")
    asm       = count("assembly_level")

    strains = Counter(
        r["strain"] for r in rows
        if r["strain"] not in ("", NA)
        and r["strain"].lower() not in SKIP_STRAIN_VALUES
    )

    def _f(v):
        try:
            return float(v)
        except (ValueError, TypeError):
            return None

    qc_pass = qc_fail = qc_unassessed = 0
    for r in rows:
        c = _f(r.get("checkm_completeness"))
        x = _f(r.get("checkm_contamination"))
        if c is None:
            qc_unassessed += 1
        elif c >= 95 and (x is not None and x <= 5):
            qc_pass += 1
        else:
            qc_fail += 1

    gcf_yes = sum(1 for r in rows if r["gcf_status"] == "Yes")

    year_nums = sorted(int(y) for y in years if y.isdigit())
    year_min = year_nums[0] if year_nums else None
    year_max = year_nums[-1] if year_nums else None

    continent_c = Counter()
    for c, n in countries.items():
        continent_c[CONTINENT.get(c, "Other")] += n

    cs, ch, sh = defaultdict(Counter), defaultdict(Counter), defaultdict(Counter)
    for r in rows:
        c, s, h = r["country"], r["source"], r["host"]
        if c not in ("", NA) and s not in ("", NA): cs[c][s] += 1
        if c not in ("", NA) and h not in ("", NA): ch[c][h] += 1
        if s not in ("", NA) and h not in ("", NA): sh[s][h] += 1

    top_c = [k for k, _ in countries.most_common(15)]
    top_s = [k for k, _ in sources.most_common(10)]
    top_h = [k for k, _ in hosts.most_common(10)]

    heatmap_cs = {"rows": top_c, "cols": top_s,
                  "data": [[cs.get(c, {}).get(s, 0) for s in top_s] for c in top_c]}
    heatmap_ch = {"rows": top_c, "cols": top_h,
                  "data": [[ch.get(c, {}).get(h, 0) for h in top_h] for c in top_c]}
    heatmap_sh = {"rows": top_s, "cols": top_h,
                  "data": [[sh.get(s, {}).get(h, 0) for h in top_h] for s in top_s]}

    markers, skipped = [], []
    for c, n in countries.most_common():
        if c in COUNTRY_CENTROIDS:
            lat, lng = COUNTRY_CENTROIDS[c]
            markers.append({"country": c, "count": n, "lat": lat, "lng": lng,
                           "continent": CONTINENT.get(c, "Other")})
        else:
            skipped.append(c)

    filter_values = {}
    for key, _ in FILTER_COLUMNS:
        c = Counter(r.get(key, "") for r in rows)
        if key == "year":
            filter_values[key] = sorted(
                [v for v in c if v and v != NA and v.isdigit()],
                key=lambda v: -int(v),
            )
        else:
            filter_values[key] = sorted(
                [v for v in c if v and v != NA],
                key=lambda v: (-c[v], v),
            )

    return {
        "total": total, "countries": len(countries), "sources": len(sources),
        "hosts": len(hosts), "year_min": year_min, "year_max": year_max,
        "no_country": sum(1 for r in rows if r["country"] == NA),
        "qc_pass": qc_pass, "qc_fail": qc_fail, "qc_unassessed": qc_unassessed,
        "qc_pass_pct": round(qc_pass / total * 100, 1) if total else 0,
        "gcf_yes": gcf_yes,
        "gcf_pct": round(gcf_yes / total * 100, 1) if total else 0,
        "top_countries": countries.most_common(20),
        "top_sources": sources.most_common(20),
        "top_hosts": hosts.most_common(15),
        "top_strains": strains.most_common(20),
        "assembly_dist": asm.most_common(),
        "year_dist": sorted([(int(y), n) for y, n in years.items() if y.isdigit()],
                            key=lambda x: x[0]),
        "continent_dist": continent_c.most_common(),
        "country_markers": markers,
        "map_skipped": len(skipped),
        "heatmap_cs": heatmap_cs, "heatmap_ch": heatmap_ch, "heatmap_sh": heatmap_sh,
        "filter_values": filter_values,
        "generated": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }

# ═══════════════════════════════════════════════════════════════════════════
# CSS
# ═══════════════════════════════════════════════════════════════════════════
CSS = """
:root {
    --gold: #d4af37; --navy: #0a1628;
    --cyan: #06b6d4; --cyan-dark: #0891b2; --cyan-deep: #155e75;
    --cyan-light: #cffafe; --cyan-bg: #ecfeff;
    --emerald: #10b981; --amber: #f59e0b; --red: #dc2626;
    --blue: #3b82f6; --violet: #8b5cf6; --pink: #ec4899;
    --bg: #f8fafc; --card: #ffffff; --text: #1e293b;
    --muted: #64748b; --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
html { scroll-behavior: smooth; }
body { font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.55;
    -webkit-font-smoothing: antialiased; }
:focus-visible { outline: 3px solid rgba(6,182,212,0.5); outline-offset: 2px; }
@media (prefers-reduced-motion: reduce) {
    *, *::before, *::after { transition: none !important; animation: none !important; }
}

.argus-nav { background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 1000;
    border-bottom: 2px solid rgba(6,182,212,0.3); }
.argus-nav .brand { display: flex; align-items: center; gap: 20px;
    text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji { font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px #06b6d4aa); flex-shrink: 0; }
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name { font-weight: 900; font-size: 3.45em; letter-spacing: 2px;
    color: var(--gold); line-height: 1; }
.argus-nav .brand-tagline { font-size: 1.0em; font-weight: 400;
    color: #94a3b8; line-height: 1.15; max-width: 520px; }
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a { color: #cbd5e1; text-decoration: none;
    padding: 7px 12px; border-radius: 6px; font-size: 0.84em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap; }
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active { background:#dc2626; color:#0a1628; font-weight:700;
    box-shadow: 0 3px 10px rgba(220,38,38,0.5); }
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


.page-header { background:
    radial-gradient(circle at 20% 25%, rgba(6,182,212,0.15) 0%, transparent 55%),
    radial-gradient(circle at 80% 75%, rgba(8,145,178,0.10) 0%, transparent 50%),
    linear-gradient(135deg, var(--navy) 0%, #0c4a6e 55%, #155e75 100%);
    color: white; padding: 40px 32px 32px; position: relative; overflow: hidden; }
.page-header::before { content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 36px 36px; opacity: 0.4; pointer-events: none; }
.page-header .inner { position: relative; z-index: 1; max-width: 1600px; }
.page-header h1 { font-size: 2.2em; margin-bottom: 6px; font-weight: 900;
    letter-spacing: -0.3px; }
.page-header .subtitle { color: #a5f3fc; font-size: 1.05em; margin-bottom: 24px; }

.stat-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr));
    gap: 14px; max-width: 1600px; }
.stat-card { background: rgba(255,255,255,0.06); border: 1px solid rgba(255,255,255,0.12);
    border-radius: 10px; padding: 16px 18px; backdrop-filter: blur(8px);
    transition: all 0.2s; }
.stat-card:hover { background: rgba(255,255,255,0.10);
    border-color: rgba(6,182,212,0.5); transform: translateY(-2px); }
.stat-card.highlight { background: rgba(6,182,212,0.20);
    border-color: rgba(6,182,212,0.55); }
.stat-card .value { font-size: 1.9em; font-weight: 900;
    color: #67e8f9; line-height: 1.1; }
.stat-card.highlight .value { color: #f0fdff; }
.stat-card.qc-pass-card { background: rgba(16,185,129,0.16);
    border-color: rgba(16,185,129,0.45); }
.stat-card.qc-pass-card:hover { background: rgba(16,185,129,0.24);
    border-color: rgba(16,185,129,0.65); }
.stat-card.qc-pass-card .value { color: #6ee7b7; }
.stat-card .label { font-size: 0.82em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.5px; margin-top: 4px; font-weight: 600; }

main { max-width: 1600px; margin: 0 auto; padding: 28px 32px 60px; }

.section-title { font-size: 1.3em; color: var(--navy); margin: 28px 0 12px;
    font-weight: 800; padding-bottom: 8px;
    border-bottom: 3px solid var(--cyan); display: inline-block; }
.section-desc { color: var(--muted); font-size: 0.94em;
    margin-bottom: 18px; max-width: 900px; }

.chart-grid { display: grid; gap: 20px; margin-bottom: 24px; }
.chart-grid.two { grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); }
.chart-grid.three { grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); }
.chart-card { background: var(--card); border-radius: 14px;
    border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    padding: 20px 22px; transition: all 0.2s; }
.chart-card:hover { box-shadow: 0 8px 24px rgba(0,0,0,0.08); }
.chart-card h3 { font-size: 1.05em; color: var(--navy); font-weight: 800;
    margin-bottom: 4px; }
.chart-card .chart-sub { font-size: 0.82em; color: var(--muted);
    margin-bottom: 16px; }
.chart-canvas-wrap { position: relative; height: 320px; }
.chart-canvas-wrap.tall { height: 440px; }
.chart-canvas-wrap.short { height: 260px; }

/* Map */
.map-card { padding: 12px; }
#worldmap { width: 100%; height: 560px; border-radius: 10px; z-index: 0; }
.map-legend { display: flex; gap: 16px; flex-wrap: wrap;
    padding: 12px 8px 4px; font-size: 0.82em;
    color: var(--muted); font-weight: 600; }
.map-legend .item { display: inline-flex; align-items: center; gap: 6px; }
.map-legend .dot { width: 12px; height: 12px; border-radius: 50%;
    border: 2px solid #fff; box-shadow: 0 1px 3px rgba(0,0,0,0.2); }

/* Heatmap */
.heatmap-wrap { overflow-x: auto; margin-top: 10px; }
.heatmap-table { border-collapse: separate; border-spacing: 3px; font-size: 0.82em; }
.heatmap-table th { font-weight: 700; color: #475569; padding: 6px 8px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.78em;
    text-align: center; white-space: nowrap; }
.heatmap-table th.row-header { text-align: right; padding-right: 10px;
    font-family: inherit; font-size: 0.88em; color: #1e293b; }
.heatmap-table td { width: 48px; height: 32px; text-align: center;
    vertical-align: middle; font-weight: 700; border-radius: 5px;
    color: #fff; font-size: 0.78em;
    font-family: 'SF Mono', Monaco, monospace; transition: transform 0.12s; }
.heatmap-table td:hover { transform: scale(1.12); z-index: 2;
    box-shadow: 0 2px 8px rgba(0,0,0,0.2); }

/* Filters */
.filter-shell { background: var(--card); border-radius: 14px;
    border: 2px solid rgba(6,182,212,0.2);
    box-shadow: 0 4px 12px rgba(6,182,212,0.08);
    padding: 18px 20px; margin-bottom: 14px; }
.filter-top { display: flex; gap: 12px; flex-wrap: wrap; align-items: flex-end; }
.filter-top .title { font-size: 0.82em; font-weight: 800;
    color: var(--cyan-deep); letter-spacing: 1px;
    text-transform: uppercase; margin-right: 6px; padding-bottom: 10px; }
.filter-label { display: flex; flex-direction: column; gap: 4px;
    font-size: 0.72em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.4px; }
.filter-label select { padding: 9px 12px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-size: 0.95em; font-family: inherit;
    color: var(--text); min-width: 140px; max-width: 220px;
    cursor: pointer; outline: none; font-weight: 600;
    transition: all 0.15s; text-transform: none; letter-spacing: 0; }
.filter-label select:hover { border-color: #99f6e4; }
.filter-label select:focus { border-color: var(--cyan);
    box-shadow: 0 0 0 3px rgba(6,182,212,0.15); }

.col-toggle-wrap { position: relative; }
.col-toggle-btn { padding: 9px 14px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-family: inherit;
    font-size: 0.88em; font-weight: 700; color: var(--muted);
    cursor: pointer; transition: all 0.15s; display: flex;
    align-items: center; gap: 6px;
    text-transform: uppercase; letter-spacing: 0.4px; }
.col-toggle-btn:hover { border-color: var(--cyan); color: var(--cyan); }
.col-panel { position: absolute; right: 0; top: calc(100% + 6px);
    background: white; border: 1px solid var(--border); border-radius: 10px;
    box-shadow: 0 10px 30px rgba(0,0,0,0.15); padding: 10px 14px;
    min-width: 240px; max-height: 400px; overflow-y: auto;
    z-index: 50; display: none; }
.col-panel.open { display: block; }
.col-panel label { display: flex; align-items: center; gap: 8px;
    padding: 6px 4px; font-size: 0.88em; color: var(--text);
    cursor: pointer; border-radius: 4px; }
.col-panel label:hover { background: var(--cyan-bg); }
.col-panel input[type=checkbox] { cursor: pointer; accent-color: var(--cyan); }
.col-panel .col-group-header { font-size: 0.72em; font-weight: 800;
    color: var(--muted); text-transform: uppercase; letter-spacing: 0.6px;
    padding: 10px 4px 4px; margin-top: 6px;
    border-top: 1px solid var(--border); }
.col-panel .col-group-header:first-child { border-top: none; margin-top: 0; }

.filter-chips { display: flex; flex-wrap: wrap; gap: 8px;
    margin-bottom: 20px; min-height: 0; }
.filter-chips:empty { display: none; }
.chip { display: inline-flex; align-items: center; gap: 8px;
    padding: 6px 12px; border-radius: 20px;
    background: var(--cyan-light); color: var(--cyan-deep);
    font-size: 0.82em; font-weight: 700;
    border: 1px solid rgba(6,182,212,0.3); }
.chip button { background: none; border: none; cursor: pointer;
    color: var(--cyan-deep); font-size: 1.15em;
    line-height: 1; padding: 0; font-weight: 900; }
.chip button:hover { color: #dc2626; }

.snapshot { background: linear-gradient(135deg, var(--cyan-bg) 0%, #f0fdff 100%);
    border-left: 5px solid var(--cyan); border-radius: 12px;
    padding: 16px 22px; margin-bottom: 24px; font-size: 0.94em;
    color: var(--cyan-deep); }
.snapshot .snap-title { font-size: 0.78em; font-weight: 800;
    text-transform: uppercase; letter-spacing: 1px;
    color: var(--cyan-dark); margin-bottom: 6px; }
.snapshot .snap-body { line-height: 1.7; }
.snapshot .snap-body strong { color: #0f172a; }

.controls { background: var(--card); border-radius: 12px; padding: 16px 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); border: 1px solid var(--border);
    margin-bottom: 18px; display: flex; flex-wrap: wrap;
    gap: 12px; align-items: center; }
.search-wrapper { position: relative; flex: 1; min-width: 260px; }
.search-wrapper input { width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none;
    transition: border 0.15s; }
.search-wrapper input:focus { border-color: var(--cyan);
    box-shadow: 0 0 0 3px rgba(6,182,212,0.15); }
.search-wrapper::before { content: '🔍'; position: absolute; left: 14px;
    top: 50%; transform: translateY(-50%); font-size: 14px; opacity: 0.6; }
.export-bar { display: flex; gap: 8px; align-items: center;
    flex-wrap: wrap; margin-left: auto; }
.scope-select { padding: 8px 12px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-size: 0.88em;
    font-family: inherit; cursor: pointer; font-weight: 600; color: var(--muted); }
.export-btn { padding: 9px 16px; border: none; border-radius: 8px;
    font-size: 0.88em; font-weight: 700; cursor: pointer;
    transition: all 0.15s; color: white; background: var(--cyan);
    font-family: inherit; }
.export-btn:hover { transform: translateY(-1px);
    box-shadow: 0 4px 12px rgba(6,182,212,0.4); background: var(--cyan-dark); }
.export-btn.secondary { background: #64748b; }
.sel-counter { padding: 6px 12px; background: var(--cyan-light);
    color: var(--cyan-deep); border-radius: 20px;
    font-size: 0.82em; font-weight: 700; white-space: nowrap; }

.table-wrap { background: var(--card); border-radius: 12px;
    border: 1px solid var(--border); overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.table-scroll { max-height: 72vh; overflow: auto; }
table { width: 100%; border-collapse: collapse; font-size: 0.88em; }
thead th { background: #f1f5f9; padding: 12px 14px; text-align: left;
    font-weight: 800; color: #334155; font-size: 0.82em;
    text-transform: uppercase; letter-spacing: 0.4px;
    position: sticky; top: 0; z-index: 5; cursor: pointer; user-select: none;
    border-bottom: 2px solid var(--border); white-space: nowrap; }
thead th:hover { background: #e2e8f0; }
thead th.sortable::after { content: ' ⇅'; opacity: 0.35; font-size: 0.85em; }
thead th.sorted-asc::after { content: ' ▲'; opacity: 1; color: var(--cyan); }
thead th.sorted-desc::after { content: ' ▼'; opacity: 1; color: var(--cyan); }
thead th.checkbox-col, tbody td.checkbox-col { width: 40px; text-align: center; padding: 8px; }
tbody td { padding: 10px 14px; border-bottom: 1px solid #f1f5f9; vertical-align: top; }
tbody tr:hover td { background: #fafbfc; }
tbody tr.selected td { background: var(--cyan-bg) !important; }
.accession-cell { font-family: 'SF Mono', Monaco, monospace; font-weight: 700;
    font-size: 0.85em; color: var(--navy); }
.mono-cell { font-family: 'SF Mono', Monaco, monospace;
    font-size: 0.82em; color: #475569; }
.dim { color: #94a3b8; font-style: italic; }
.country-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #dbeafe; color: #1e40af; font-weight: 700; font-size: 0.85em; }
.source-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: var(--cyan-light); color: var(--cyan-deep);
    font-weight: 700; font-size: 0.85em; }
.year-pill { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #d1fae5; color: #065f46; font-weight: 700;
    font-size: 0.85em; font-family: 'SF Mono', Monaco, monospace; }
.gcf-yes { display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #d1fae5; color: #065f46; font-weight: 800; font-size: 0.82em; }
.gcf-no { color: #94a3b8; font-style: italic; font-size: 0.9em; }
.qc-pass { color: #059669; font-weight: 700; }
.qc-fail { color: #dc2626; font-weight: 700; }
.qc-mid  { color: #d97706; font-weight: 700; }

.pagination { display: flex; gap: 12px; align-items: center; justify-content: center;
    padding: 14px 18px; background: #f8fafc;
    border-top: 1px solid var(--border); font-size: 0.88em; flex-wrap: wrap; }
.pagination button { padding: 7px 14px; border: 1px solid var(--border);
    background: white; border-radius: 6px; cursor: pointer; font-weight: 600;
    color: var(--text); font-family: inherit; }
.pagination button:hover:not(:disabled) { background: var(--cyan);
    color: white; border-color: var(--cyan); }
.pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.pagination .page-info { color: var(--muted); font-weight: 600; }
.page-size-label { display: flex; align-items: center; gap: 6px;
    font-size: 0.85em; color: var(--muted); font-weight: 600;
    margin-left: auto; white-space: nowrap; }
.page-size-label select { padding: 5px 8px; border: 1px solid var(--border);
    border-radius: 6px; background: white; font-family: inherit;
    font-size: 1em; cursor: pointer; font-weight: 700; color: var(--text); }

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted); }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }
.loading-banner { text-align: center; padding: 60px 20px;
    color: var(--muted); font-size: 1.05em; }

.note-block { background: linear-gradient(135deg, var(--cyan-bg) 0%, #f0fdff 100%);
    border-left: 6px solid var(--cyan); border-radius: 12px;
    padding: 20px 24px; margin: 24px 0; color: var(--cyan-deep);
    font-size: 0.92em; line-height: 1.65; }
.note-block h3 { color: var(--cyan-dark); margin-bottom: 10px; font-size: 1.05em; }
.note-block code { background: rgba(255,255,255,0.7); padding: 2px 7px;
    border-radius: 4px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.88em; }

.argus-footer { background: var(--navy); color: #94a3b8; padding: 32px;
    text-align: center; font-size: 0.88em; margin-top: 60px;
    border-top: 2px solid rgba(6,182,212,0.2); }
.argus-footer a { color: var(--gold); text-decoration: none; }
.argus-footer a:hover { text-decoration: underline; }
.argus-footer .footer-line { margin: 6px 0; }
.argus-footer .full-name { color: #cbd5e1; font-size: 0.95em; letter-spacing: 0.2px; }
.argus-footer .full-name strong { color: var(--gold); }

@media (max-width: 900px) {
    .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .argus-nav .brand-tagline { max-width: 100%; }
    .argus-nav .brand-emoji { font-size: 3.6em; }
    .argus-nav .brand-name { font-size: 2.2em; }
    .chart-grid.two, .chart-grid.three { grid-template-columns: 1fr; }
    #worldmap { height: 400px; }
}
@media (max-width: 700px) {
    .page-header { padding: 28px 20px 24px; }
    main { padding: 20px 16px 40px; }
    .argus-nav { padding: 14px 16px; }
    .filter-shell { padding: 14px; }
    .export-bar { margin-left: 0; }
    .page-size-label { margin-left: 0; }
    #worldmap { height: 340px; }
}
"""

# ═══════════════════════════════════════════════════════════════════════════
# JS
# ═══════════════════════════════════════════════════════════════════════════
JS = r"""
const STATS = __STATS__;
const COLUMNS = __COLUMNS__;
const DEFAULT_VISIBLE = __DEFAULT_VISIBLE__;
const CONTINENT_COLORS = __CONTINENT_COLORS__;
const ACCENT = "#06b6d4";
const COL_KEY = 'pseuda_geography_cols_v2';
const DATA_URL = "data/geography_genomes.json";

// ── state ──
let DATA = [];
let filtered = [];
let currentPage = 1;
let pageSize = 100;
let sortKey = null;
let sortAsc = true;
const selected = new Set();
const filters = {
    country: "", source: "", host: "", year: "", assembly_level: "",
    qc_status: "", gcf: "",
};

// ── DOM ──
const tbody = document.getElementById('table-body');
const thead = document.getElementById('table-head');
const paginationEl = document.getElementById('pagination');
const selCounter = document.getElementById('sel-counter');
const colPanel = document.getElementById('col-panel');
const colToggleBtn = document.getElementById('col-toggle-btn');
const searchInput = document.getElementById('search');

// ── helpers ──
function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}
function download(filename, content, mime) {
    const blob = new Blob([content], { type: mime + ';charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    URL.revokeObjectURL(url);
}
function shortLabel(s, max) {
    max = max || 26;
    s = String(s);
    return s.length <= max ? s : s.slice(0, max - 1) + '…';
}
// Matches Python: missing completeness -> unassessed; missing contamination -> fail
function getQCStatus(row) {
    const c = parseFloat(row.checkm_completeness);
    const x = parseFloat(row.checkm_contamination);
    if (isNaN(c)) return 'unassessed';
    if (c >= 95 && !isNaN(x) && x <= 5) return 'pass';
    return 'fail';
}

// ── column state ──
function getColumnState() {
    const saved = localStorage.getItem(COL_KEY);
    if (saved) {
        try {
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === COLUMNS.length) return arr;
        } catch (e) {}
    }
    const defaults = new Set(DEFAULT_VISIBLE);
    return COLUMNS.map(c => defaults.has(c[0]));
}
function saveColumnState(state) {
    localStorage.setItem(COL_KEY, JSON.stringify(state));
}
function getVisibleColumns() {
    const state = getColumnState();
    return COLUMNS.filter((c, i) => state[i]);
}

// ── filters ──
function applyFilters() {
    const term = searchInput.value.trim().toLowerCase();
    filtered = DATA.filter(row => {
        if (term) {
            let found = false;
            for (const [k] of COLUMNS) {
                if (String(row[k] || '').toLowerCase().includes(term)) { found = true; break; }
            }
            if (!found) return false;
        }
        if (filters.country && row.country !== filters.country) return false;
        if (filters.source && row.source !== filters.source) return false;
        if (filters.host && row.host !== filters.host) return false;
        if (filters.year && row.year !== filters.year) return false;
        if (filters.assembly_level && row.assembly_level !== filters.assembly_level) return false;
        if (filters.qc_status) {
            if (getQCStatus(row) !== filters.qc_status) return false;
        }
        if (filters.gcf === 'yes' && row.gcf_status !== 'Yes') return false;
        if (filters.gcf === 'no' && row.gcf_status === 'Yes') return false;
        return true;
    });
    applySort();
    currentPage = 1;
    renderBody();
    renderPagination();
    renderChips();
    renderSnapshot();
}

function applySort() {
    if (!sortKey) return;
    const numericCols = new Set([
        'checkm_completeness', 'checkm_contamination',
        'gc_percent', 'total_length', 'n_contigs', 'n_scaffolds',
        'n50_contig', 'n50_scaffold', 'year',
    ]);
    filtered.sort((a, b) => {
        const av = a[sortKey] == null ? '' : a[sortKey];
        const bv = b[sortKey] == null ? '' : b[sortKey];
        if (numericCols.has(sortKey)) {
            const an = parseFloat(av), bn = parseFloat(bv);
            if (!isNaN(an) && !isNaN(bn)) return sortAsc ? an - bn : bn - an;
        }
        return sortAsc
            ? String(av).localeCompare(String(bv))
            : String(bv).localeCompare(String(av));
    });
}

// ── chips ──
function renderChips() {
    const parts = [];
    if (filters.country)        parts.push(['country', 'Country', filters.country]);
    if (filters.source)         parts.push(['source', 'Source', filters.source]);
    if (filters.host)           parts.push(['host', 'Host', filters.host]);
    if (filters.year)           parts.push(['year', 'Year', filters.year]);
    if (filters.assembly_level) parts.push(['assembly_level', 'Assembly', filters.assembly_level]);
    if (filters.qc_status)      parts.push(['qc_status', 'QC',
        filters.qc_status === 'pass' ? 'CheckM pass (≥95/≤5)'
        : filters.qc_status === 'fail' ? 'CheckM fail'
        : 'Unassessed']);
    if (filters.gcf === 'yes')  parts.push(['gcf', 'RefSeq', 'Has GCF']);
    if (filters.gcf === 'no')   parts.push(['gcf', 'RefSeq', 'No GCF']);

    document.getElementById('filter-chips').innerHTML = parts.map(([k, l, v]) =>
        '<span class="chip">' + l + ': <strong>' + esc(v) + '</strong>' +
        '<button data-clear="' + k + '">×</button></span>'
    ).join('');
    document.querySelectorAll('#filter-chips button').forEach(b => {
        b.addEventListener('click', () => {
            const k = b.dataset.clear;
            filters[k] = "";
            const sel = document.querySelector('.filter-select[data-filter-key="' + k + '"]');
            if (sel) sel.value = '';
            if (k === 'qc_status') document.getElementById('qc-filter').value = '';
            if (k === 'gcf') document.getElementById('gcf-filter').value = '';
            applyFilters();
        });
    });
}

// ── snapshot ──
function renderSnapshot() {
    const n = filtered.length;
    if (n === 0) {
        document.getElementById('snapshot').innerHTML =
            '<div class="snap-title">Live snapshot</div>' +
            '<div class="snap-body">No genomes match the current filters.</div>';
        return;
    }
    let qcPass = 0, qcUnassessed = 0, gcf = 0;
    for (const r of filtered) {
        const s = getQCStatus(r);
        if (s === 'pass') qcPass++;
        else if (s === 'unassessed') qcUnassessed++;
        if (r.gcf_status === 'Yes') gcf++;
    }
    const parts = [];
    if (filters.country)        parts.push('from <strong>' + esc(filters.country) + '</strong>');
    if (filters.source)         parts.push('isolated from <strong>' + esc(filters.source) + '</strong>');
    if (filters.host)           parts.push('host <strong>' + esc(filters.host) + '</strong>');
    if (filters.year)           parts.push('collected in <strong>' + esc(filters.year) + '</strong>');
    if (filters.assembly_level) parts.push('assembly level <strong>' + esc(filters.assembly_level) + '</strong>');
    const desc = parts.length ? ' filtered to genomes ' + parts.join(', ') + '.' : ' across the full collection.';
    document.getElementById('snapshot').innerHTML =
        '<div class="snap-title">Live snapshot</div>' +
        '<div class="snap-body"><strong>' + n.toLocaleString() + '</strong> genomes' + desc + ' ' +
        '<strong>' + qcPass.toLocaleString() + '</strong> (' + (qcPass/n*100).toFixed(1) + '%) are CheckM-validated; ' +
        '<strong>' + qcUnassessed.toLocaleString() + '</strong> have no CheckM assessment. ' +
        '<strong>' + gcf.toLocaleString() + '</strong> (' + (gcf/n*100).toFixed(1) + '%) have a RefSeq sibling.' +
        '</div>';
}

// ── table ──
function renderHead() {
    const cols = getVisibleColumns();
    let html = '<tr>';
    html += '<th class="checkbox-col"><input type="checkbox" id="select-all"></th>';
    for (const [key, label] of cols) {
        html += '<th class="sortable" data-key="' + key + '">' + label + '</th>';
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
    const selectAll = document.getElementById('select-all');
    if (selectAll) {
        selectAll.addEventListener('change', e => {
            const pageRows = getVisibleRows();
            if (e.target.checked) pageRows.forEach(r => selected.add(r.accession));
            else pageRows.forEach(r => selected.delete(r.accession));
            renderBody();
            updateSelectAll();
        });
    }
}

function getVisibleRows() {
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}

function renderBody() {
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
        let cells = '<td class="checkbox-col">' +
            '<input type="checkbox" class="row-check" data-acc="' + esc(row.accession) + '"' +
            ' aria-label="Select ' + esc(row.accession) + '"' +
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

function formatCell(key, val, row) {
    const v = val == null ? '' : String(val);
    if (v === '—' || v === '') return '<span class="dim">—</span>';
    if (key === 'accession') return '<span class="accession-cell">' + esc(v) + '</span>';
    if (key === 'country') return '<span class="country-pill">' + esc(v) + '</span>';
    if (key === 'source') return '<span class="source-pill">' + esc(v) + '</span>';
    if (key === 'year') return '<span class="year-pill">' + esc(v) + '</span>';
    if (key === 'gcf_status') {
        if (v === 'Yes') return '<span class="gcf-yes">✓ Yes</span>';
        return '<span class="gcf-no">—</span>';
    }
    if (key === 'biosample' || key === 'bioproject' ||
        key === 'gca_accession' || key === 'gcf_accession' ||
        key === 'wgs_project') {
        return '<span class="mono-cell">' + esc(v) + '</span>';
    }
    if (key === 'checkm_completeness' || key === 'checkm_contamination') {
        const f = parseFloat(v);
        if (key === 'checkm_completeness') {
            let cls = 'qc-mid';
            if (f >= 95) cls = 'qc-pass';
            else if (f < 80) cls = 'qc-fail';
            return '<span class="' + cls + '">' + esc(v) + '</span>';
        } else {
            let cls = 'qc-pass';
            if (f > 10) cls = 'qc-fail';
            else if (f > 5) cls = 'qc-mid';
            return '<span class="' + cls + '">' + esc(v) + '</span>';
        }
    }
    if (key === 'gc_percent' || key === 'total_length' ||
        key === 'n_contigs' || key === 'n_scaffolds' ||
        key === 'n50_contig' || key === 'n50_scaffold') {
        return '<span class="mono-cell">' + esc(v) + '</span>';
    }
    return esc(v);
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
        pageSize = parseInt(e.target.value);
        currentPage = 1; renderBody(); renderPagination();
    });
}

function updateSelCounter() {
    selCounter.textContent = selected.size.toLocaleString() + ' selected';
}

// ── export ──
function getExportRows() {
    const scope = document.getElementById('export-scope').value;
    if (scope === 'selected') return DATA.filter(r => selected.has(r.accession));
    return filtered;
}

document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        const fmt = btn.dataset.fmt;
        const rows = getExportRows();
        if (!rows.length) return;
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'pseuda_geography_' + stamp;
        const keys = COLUMNS.map(([k]) => k);
        const headers = COLUMNS.map(([, l]) => l);

        if (fmt === 'tsv') {
            const lines = [headers.join('\t')];
            for (const r of rows) lines.push(
                keys.map(k => String(r[k] || '').replace(/\t/g, ' ')).join('\t')
            );
            download(base + '.tsv', lines.join('\n'), 'text/tab-separated-values');
        } else if (fmt === 'csv') {
            const h = headers.map(x => '"' + x + '"');
            const lines = [h.join(',')];
            for (const r of rows) lines.push(
                keys.map(k => '"' + String(r[k] || '').replace(/"/g, '""') + '"').join(',')
            );
            download(base + '.csv', lines.join('\n'), 'text/csv');
        } else if (fmt === 'json') {
            const out = rows.map(r => {
                const o = {};
                for (const k of keys) o[k] = r[k];
                return o;
            });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        } else if (fmt === 'accessions') {
            const accs = rows.map(r => r.accession).join('\n');
            download(base + '_accessions.txt', accs, 'text/plain');
        }
    });
});

// ── column panel ──
function renderColumnPanel() {
    const state = getColumnState();
    const defaultSet = new Set(DEFAULT_VISIBLE);
    let html = '';
    let lastGroup = null;
    COLUMNS.forEach((col, i) => {
        const group = defaultSet.has(col[0]) ? 'Default' : 'Additional';
        if (group !== lastGroup) {
            html += '<div class="col-group-header">' + group + '</div>';
            lastGroup = group;
        }
        html += '<label><input type="checkbox" data-idx="' + i + '"' +
            (state[i] ? ' checked' : '') +
            '><span>' + col[1] + '</span></label>';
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

// ── filters wiring ──
document.querySelectorAll('.filter-select').forEach(sel => {
    sel.addEventListener('change', () => {
        filters[sel.dataset.filterKey] = sel.value;
        applyFilters();
    });
});
document.getElementById('qc-filter').addEventListener('change', e => {
    filters.qc_status = e.target.value;
    applyFilters();
});
document.getElementById('gcf-filter').addEventListener('change', e => {
    filters.gcf = e.target.value;
    applyFilters();
});
document.getElementById('flt-clear').addEventListener('click', () => {
    for (const k of Object.keys(filters)) filters[k] = '';
    document.querySelectorAll('.filter-select').forEach(s => s.value = '');
    document.getElementById('qc-filter').value = '';
    document.getElementById('gcf-filter').value = '';
    applyFilters();
});
searchInput.addEventListener('input', () => {
    clearTimeout(window._searchTimer);
    window._searchTimer = setTimeout(applyFilters, 180);
});

// ── charts + map ──
Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
Chart.defaults.color = '#475569';
const charts = {};

function colorsByPosition(n) {
    const palette = ['#06b6d4','#3b82f6','#8b5cf6','#a855f7','#ec4899','#ef4444',
                     '#f97316','#f59e0b','#10b981','#14b8a6','#6366f1','#84cc16'];
    return Array.from({length: n}, (_, i) => palette[i % palette.length]);
}

function makeDonut(id, items, colors) {
    const ctx = document.getElementById(id);
    if (!ctx) return;
    if (charts[id]) charts[id].destroy();
    charts[id] = new Chart(ctx, {
        type: 'doughnut',
        data: { labels: items.map(x => x.label),
                 datasets: [{ data: items.map(x => x.count),
                              backgroundColor: items.map((x, i) => colors(x.label, i)),
                              borderColor: '#fff', borderWidth: 3 }] },
        options: { responsive: true, maintainAspectRatio: false, cutout: '58%',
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
                   plugins: { legend: { display: false },
                              tooltip: { callbacks: { label: c => c.parsed.x.toLocaleString() + ' genomes' } } },
                   onClick: onClick,
                   onHover: (e, items) => { e.native.target.style.cursor = items.length && onClick ? 'pointer' : 'default'; },
                   scales: { x: { beginAtZero: true, grid: { color: '#f1f5f9' } },
                             y: { grid: { display: false }, ticks: { font: { size: 11 } } } } },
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
    for (const c of hm.cols) html += '<th>' + esc(c) + '</th>';
    html += '</tr></thead><tbody>';
    for (let i = 0; i < hm.rows.length; i++) {
        html += '<tr><th class="row-header">' + esc(hm.rows[i]) + '</th>';
        for (let j = 0; j < hm.cols.length; j++) {
            const v = hm.data[i][j];
            html += '<td style="background:' + colorFor(v) + ';color:' + textColor(v) + ';" title="' + esc(hm.rows[i] + ' × ' + hm.cols[j]) + ': ' + v + '">' + (v > 0 ? v : '') + '</td>';
        }
        html += '</tr>';
    }
    el.innerHTML = html + '</tbody></table>';
}

function renderWorldMap(markers) {
    const mapEl = document.getElementById('worldmap');
    if (!mapEl) return;
    if (typeof L === 'undefined') {
        mapEl.innerHTML = '<div style="padding:40px;text-align:center;color:#64748b;">' +
            '⚠️ Map requires Leaflet (CDN). Check internet connection and reload.</div>';
        return;
    }
    const map = L.map('worldmap', { worldCopyJump: true, scrollWheelZoom: false })
        .setView([20, 0], 2);
    L.tileLayer('https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png', {
        attribution: '&copy; OpenStreetMap', maxZoom: 8, minZoom: 2,
    }).addTo(map);

    const maxCount = Math.max(1, ...markers.map(m => m.count));
    const scale = Math.sqrt(maxCount);

    markers.forEach(m => {
        const radius = Math.max(3, (Math.sqrt(m.count) / scale) * 34);
        const color = CONTINENT_COLORS[m.continent] || '#94a3b8';
        const bubble = L.circleMarker([m.lat, m.lng], {
            radius: radius, fillColor: color, color: '#ffffff',
            weight: 1.5, fillOpacity: 0.65, opacity: 0.9,
        })
        .bindPopup(
            '<b>' + esc(m.country) + '</b><br>' +
            '<span style="color:#64748b;font-size:0.9em;">' + esc(m.continent) + '</span><br>' +
            '<strong style="color:#06b6d4;font-size:1.1em;">' + m.count.toLocaleString() + '</strong> genomes'
        )
        .addTo(map);
        bubble.on('click', () => {
            filters.country = m.country;
            const sel = document.querySelector('.filter-select[data-filter-key="country"]');
            if (sel) sel.value = m.country;
            applyFilters();
        });
    });

    const legendEl = document.getElementById('map-legend');
    if (legendEl) {
        const seen = {};
        markers.forEach(m => { seen[m.continent] = (seen[m.continent] || 0) + m.count; });
        legendEl.innerHTML = Object.entries(seen).sort((a, b) => b[1] - a[1]).map(([cont, cnt]) =>
            '<span class="item"><span class="dot" style="background:' +
            (CONTINENT_COLORS[cont] || '#94a3b8') + ';"></span>' +
            esc(cont) + ' (' + cnt.toLocaleString() + ')</span>'
        ).join('');
    }
}

function renderCharts() {
    // Top countries
    makeHBar('countryChart',
        STATS.top_countries.map(x => ({ label: x[0], count: x[1] })),
        colorsByPosition(STATS.top_countries.length),
        (e, items) => {
            if (!items.length) return;
            const label = STATS.top_countries[items[0].index][0];
            filters.country = label;
            const sel = document.querySelector('.filter-select[data-filter-key="country"]');
            if (sel) sel.value = label;
            applyFilters();
        });

    // Continent donut
    makeDonut('continentChart',
        STATS.continent_dist.map(x => ({ label: x[0], count: x[1] })),
        (label) => CONTINENT_COLORS[label] || '#94a3b8');

    // Sources
    makeHBar('sourceChart',
        STATS.top_sources.map(x => ({ label: x[0], count: x[1] })),
        colorsByPosition(STATS.top_sources.length),
        (e, items) => {
            if (!items.length) return;
            const label = STATS.top_sources[items[0].index][0];
            filters.source = label;
            const sel = document.querySelector('.filter-select[data-filter-key="source"]');
            if (sel) sel.value = label;
            applyFilters();
        });

    // Hosts
    makeHBar('hostChart',
        STATS.top_hosts.map(x => ({ label: x[0], count: x[1] })),
        ['#f59e0b','#f97316','#ef4444','#dc2626','#ec4899','#a855f7',
         '#8b5cf6','#6366f1','#3b82f6','#0ea5e9','#06b6d4','#10b981']);

    // Strains
    makeHBar('strainChart',
        STATS.top_strains.map(x => ({ label: x[0], count: x[1] })),
        colorsByPosition(STATS.top_strains.length));

    // Year line
    const yCtx = document.getElementById('yearChart');
    if (yCtx) {
        if (charts['yearChart']) charts['yearChart'].destroy();
        charts['yearChart'] = new Chart(yCtx, {
            type: 'line',
            data: { labels: STATS.year_dist.map(x => x[0]),
                     datasets: [{ label: 'Genomes',
                                  data: STATS.year_dist.map(x => x[1]),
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

    // Assembly donut (semantic quality colors)
    const ASSEMBLY_COLORS = {
        'Complete Genome': '#10b981',
        'Chromosome':      '#06b6d4',
        'Scaffold':        '#f59e0b',
        'Contig':          '#dc2626',
    };
    makeDonut('assemblyChart',
        STATS.assembly_dist.map(x => ({ label: x[0], count: x[1] })),
        (label) => ASSEMBLY_COLORS[label] || '#94a3b8');

    // Heatmaps
    makeHeatmap('hm-cs', STATS.heatmap_cs);
    makeHeatmap('hm-ch', STATS.heatmap_ch);
    makeHeatmap('hm-sh', STATS.heatmap_sh);
}

// ── init ──
async function init() {
    // 1. Charts + map render synchronously from STATS
    renderCharts();
    renderWorldMap(STATS.country_markers);

    // 2. Fetch genome rows
    try {
        const r = await fetch(DATA_URL);
        if (!r.ok) throw new Error('HTTP ' + r.status);
        DATA = await r.json();
    } catch (err) {
        tbody.innerHTML = '<tr><td colspan="12"><div class="empty-state">' +
            '<div class="icon">⚠️</div>' +
            '<div>Failed to load genomes: ' + esc(err.message) + '</div>' +
            '<div style="margin-top:8px;font-size:0.85em;">Refresh to retry.</div></div></td></tr>';
        return;
    }
    console.info('PSEUDA geography: ' + DATA.length.toLocaleString() + ' genome rows loaded');

    // 3. Init table
    filtered = DATA.slice();
    renderHead();
    applyFilters();
    renderColumnPanel();
}

init();
"""

# ═══════════════════════════════════════════════════════════════════════════
# HTML
# ═══════════════════════════════════════════════════════════════════════════
HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Geography &amp; QC — PSEUDA</title>
<meta name="description" content="World map, geography, epidemiology, and assembly QC for the PSEUDA Pseudomonas aeruginosa catalogue.">
<link rel="stylesheet" href="__LEAFLET_CSS__">
<style>
__CSS__
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">💧</span>
        <span class="brand-text">
            <span class="brand-name">PSEUDA</span>
            <span class="brand-tagline">Pseudomonas Unified Database for Analysis</span>
        </span>
    </a>
    <div class="links">
        <a href="index.html">Home</a>
        <a href="pages/mlst.html">MLST</a>
        <a href="pages/past.html">PAST</a>
        <a href="pages/master.html">MASTER</a>
        <a href="pages/amr.html">AMR</a>
        <a href="pages/vir.html">Virulence</a>
        <a href="geography.html" class="active">Geography</a>
        <a href="statistics.html">Statistics</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <div class="inner">
        <h1>🌍 Geography &amp; Assembly QC</h1>
        <div class="subtitle">Country, source, host, and assembly quality for every PSEUDA genome</div>
        <div class="stat-row">
            <div class="stat-card"><div class="value">__TOTAL__</div><div class="label">Total Genomes</div></div>
            <div class="stat-card"><div class="value">__NCOUNTRIES__</div><div class="label">Countries</div></div>
            <div class="stat-card"><div class="value">__NSOURCES__</div><div class="label">Source Categories</div></div>
            <div class="stat-card qc-pass-card"><div class="value">__QCPASS__</div><div class="label">CheckM-validated (__QCPASS_PCT__%)</div></div>
            <div class="stat-card"><div class="value">__GCFYES__</div><div class="label">With RefSeq sibling (__GCF_PCT__%)</div></div>
            <div class="stat-card"><div class="value">__YEAR_RANGE__</div><div class="label">Collection Years</div></div>
        </div>
    </div>
</header>

<main>

    <h2 class="section-title">🗺️ World distribution</h2>
    <p class="section-desc">Genome count by country of origin. Bubble size is proportional to genome count, colored by continent. <strong>Click any bubble to filter the whole page by that country.</strong></p>
    <div class="chart-card map-card">
        <div id="worldmap"></div>
        <div class="map-legend" id="map-legend"></div>
    </div>

    <h2 class="section-title">🌍 Countries &amp; continents</h2>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🌍 Top 20 countries</h3>
            <div class="chart-sub">Samples with documented country · click a bar to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="countryChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🌐 Continent distribution</h3>
            <div class="chart-sub">Country → continent rollup</div>
            <div class="chart-canvas-wrap tall"><canvas id="continentChart"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">🧫 Sources, hosts &amp; strains</h2>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🏥 Isolation source distribution</h3>
            <div class="chart-sub">Normalized source categories (top 20) · click to filter</div>
            <div class="chart-canvas-wrap tall"><canvas id="sourceChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🦠 Top host species</h3>
            <div class="chart-sub">Host of isolation (human, livestock, etc.)</div>
            <div class="chart-canvas-wrap tall"><canvas id="hostChart"></canvas></div>
        </div>
    </div>
    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🧬 Top 20 strains</h3>
            <div class="chart-sub">Most frequently submitted strain identifiers</div>
            <div class="chart-canvas-wrap tall"><canvas id="strainChart"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🧱 Assembly level</h3>
            <div class="chart-sub">Complete, chromosome, scaffold, or contig</div>
            <div class="chart-canvas-wrap tall"><canvas id="assemblyChart"></canvas></div>
        </div>
    </div>

    <h2 class="section-title">📅 Collection timeline</h2>
    <div class="chart-card">
        <h3>📅 Collection year timeline</h3>
        <div class="chart-sub">Genomes by year of isolation</div>
        <div class="chart-canvas-wrap short"><canvas id="yearChart"></canvas></div>
    </div>

    <h2 class="section-title">🌡️ Crosstabs</h2>
    <p class="section-desc">Darker = more genomes. Reveals country-source, country-host, and source-host associations.</p>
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
    <div class="chart-card" style="margin-bottom:24px;">
        <h3>Source × Host</h3>
        <div class="heatmap-wrap"><div id="hm-sh"></div></div>
    </div>

    <h2 class="section-title">🎛️ Filter the table</h2>
    <div class="filter-shell">
        <div class="filter-top">
            <span class="title">🎛️ Filter</span>
            <label class="filter-label">
                <span>Country</span>
                <select class="filter-select" data-filter-key="country">
                    <option value="">All</option>__COUNTRY_OPTS__
                </select>
            </label>
            <label class="filter-label">
                <span>Source</span>
                <select class="filter-select" data-filter-key="source">
                    <option value="">All</option>__SOURCE_OPTS__
                </select>
            </label>
            <label class="filter-label">
                <span>Host</span>
                <select class="filter-select" data-filter-key="host">
                    <option value="">All</option>__HOST_OPTS__
                </select>
            </label>
            <label class="filter-label">
                <span>Year</span>
                <select class="filter-select" data-filter-key="year">
                    <option value="">All</option>__YEAR_OPTS__
                </select>
            </label>
            <label class="filter-label">
                <span>Assembly</span>
                <select class="filter-select" data-filter-key="assembly_level">
                    <option value="">All</option>__ASM_OPTS__
                </select>
            </label>
            <label class="filter-label">
                <span>Assembly QC</span>
                <select id="qc-filter">
                    <option value="">All genomes</option>
                    <option value="pass">✓ CheckM pass (≥95/≤5)</option>
                    <option value="unassessed">No CheckM</option>
                    <option value="fail">Failed threshold</option>
                </select>
            </label>
            <label class="filter-label">
                <span>RefSeq</span>
                <select id="gcf-filter">
                    <option value="">All</option>
                    <option value="yes">Has GCF</option>
                    <option value="no">GCA only</option>
                </select>
            </label>
            <div class="col-toggle-wrap">
                <button class="col-toggle-btn" id="col-toggle-btn">⚙ Columns</button>
                <div class="col-panel" id="col-panel"></div>
            </div>
            <button class="export-btn secondary" id="flt-clear"
                    style="padding:9px 16px;border:2px solid var(--border);background:white;color:var(--muted);font-weight:700;text-transform:uppercase;letter-spacing:0.4px;">
                ✕ Clear
            </button>
        </div>
    </div>
    <div class="filter-chips" id="filter-chips"></div>

    <div class="snapshot" id="snapshot"></div>

    <div class="controls">
        <div class="search-wrapper">
            <input type="text" id="search" placeholder="Search accession, country, source, strain, BioProject...">
        </div>
        <div class="export-bar">
            <span class="sel-counter" id="sel-counter">0 selected</span>
            <select class="scope-select" id="export-scope">
                <option value="visible">Filtered rows</option>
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
                <tbody id="table-body">
                    <tr><td colspan="12"><div class="loading-banner">⏳ Loading genomes…</div></td></tr>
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
            and ≤5% contamination are labeled "pass"; genomes without any CheckM assessment
            are labeled "no CheckM." The <strong>RefSeq</strong> column shows whether a
            genome has a corresponding GCF assembly in RefSeq.
        </p>
        <p style="margin-top:10px;">
            The <strong>⚙ Columns</strong> panel toggles additional QC and provenance columns
            — CheckM scores, BUSCO completeness, GC%, N50, sequencing platform, submitter,
            release date, WGS project accession, and dual GCA/GCF accessions. Selections
            persist in your browser across sessions.
        </p>
    </div>

</main>

<footer class="argus-footer">
    <div class="footer-line full-name">
        <strong>PSEUDA</strong> — Pseudomonas aeruginosa Unified Surveillance &amp; Data Atlas
    </div>
    <div class="footer-line">
        Part of the <strong style="color:#d4af37;">ARGUS</strong> family ·
        University of Ghana Medical School · MIT License
    </div>
    <div class="footer-line">
        Data updated __GENERATED__ ·
        <a href="https://github.com/bbeckley-hub/pseuda">GitHub</a> ·
        <a href="about.html">About</a> ·
        <a href="mailto:brownbeckley94@gmail.com">Contact</a>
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

# ═══════════════════════════════════════════════════════════════════════════
# BUILD
# ═══════════════════════════════════════════════════════════════════════════
def build_html(rows, stats, out_path):
    # 1. Write genome rows to separate JSON
    data_dir = out_path.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    genomes_file = data_dir / "geography_genomes.json"
    genomes_file.write_text(
        json.dumps(rows, ensure_ascii=False, separators=(",", ":")),
        encoding="utf-8",
    )
    genome_size_mb = genomes_file.stat().st_size / (1024 * 1024)
    print(f"   Genomes:   {genomes_file} ({genome_size_mb:.1f} MB)")

    # 2. Build shell with STATS + COLUMNS embedded
    stats_json = json.dumps(stats, ensure_ascii=False, separators=(",", ":"))
    columns_json = json.dumps(ALL_COLUMNS, ensure_ascii=False)
    default_visible_json = json.dumps([k for k, _, _ in DEFAULT_COLUMNS])
    continent_colors_json = json.dumps(CONTINENT_COLORS)

    js = (JS
        .replace("__STATS__", stats_json)
        .replace("__COLUMNS__", columns_json)
        .replace("__DEFAULT_VISIBLE__", default_visible_json)
        .replace("__CONTINENT_COLORS__", continent_colors_json)
    )

    def opts_html(key, limit=None):
        vals = stats["filter_values"].get(key, [])
        if limit:
            vals = vals[:limit]
        return "".join(f'<option value="{v}">{v}</option>' for v in vals)

    year_range = f"{stats['year_min']}–{stats['year_max']}" if stats["year_min"] else "—"

    html = (HTML
        .replace("__LEAFLET_CSS__", LEAFLET_CSS)
        .replace("__LEAFLET_JS__", LEAFLET_JS)
        .replace("__CSS__", CSS)
        .replace("__JS__", js)
        .replace("__COUNTRY_OPTS__", opts_html("country"))
        .replace("__SOURCE_OPTS__", opts_html("source"))
        .replace("__HOST_OPTS__", opts_html("host", limit=200))
        .replace("__YEAR_OPTS__", opts_html("year"))
        .replace("__ASM_OPTS__", opts_html("assembly_level"))
        .replace("__TOTAL__", f"{stats['total']:,}")
        .replace("__NCOUNTRIES__", str(stats["countries"]))
        .replace("__NSOURCES__", str(stats["sources"]))
        .replace("__QCPASS__", f"{stats['qc_pass']:,}")
        .replace("__QCPASS_PCT__", str(stats["qc_pass_pct"]))
        .replace("__GCFYES__", f"{stats['gcf_yes']:,}")
        .replace("__GCF_PCT__", str(stats["gcf_pct"]))
        .replace("__YEAR_RANGE__", year_range)
        .replace("__GENERATED__", stats["generated"])
    )
    out_path.write_text(html, encoding="utf-8")
    print(f"   Shell:     {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    return out_path

# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════
def main():
    ap = argparse.ArgumentParser(description="Generate PSEUDA Geography page (v2)")
    ap.add_argument("-i", "--input", default=str(DEFAULT_METADATA))
    ap.add_argument("-o", "--output", default=str(DEFAULT_OUTPUT))
    args = ap.parse_args()

    in_path = Path(args.input)
    out_path = Path(args.output)
    if not in_path.exists():
        print(f"❌ Metadata not found: {in_path}", file=sys.stderr)
        sys.exit(1)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("PSEUDA GEOGRAPHY GENERATOR (v2)")
    print("=" * 60)

    print(f"📖 Reading {in_path}")
    rows = load_metadata(in_path)
    print(f"   {len(rows):,} rows loaded")

    print("📊 Computing stats...")
    stats = compute_stats(rows)
    print(f"   Countries:  {stats['countries']}")
    print(f"   Sources:    {stats['sources']}")
    print(f"   QC pass:    {stats['qc_pass']:,} ({stats['qc_pass_pct']}%)")
    print(f"   Unassessed: {stats['qc_unassessed']:,}")
    print(f"   GCF:        {stats['gcf_yes']:,} ({stats['gcf_pct']}%)")
    print(f"   Year range: {stats['year_min']}–{stats['year_max']}")
    print(f"   Map:        {len(stats['country_markers'])} plotted, "
          f"{stats['map_skipped']} skipped (no centroid)")

    print("🎨 Building HTML + data...")
    build_html(rows, stats, out_path)
    print("✅ Done.")


if __name__ == "__main__":
    main()
