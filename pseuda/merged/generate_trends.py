#!/usr/bin/env python3
r"""
generate_trends.py — PSEUDA temporal trends page (v2, Chart.js).

Reads:   merged/metadata.tsv, merged/mlst_all.tsv, merged/past_all.tsv,
         merged/amr_all.tsv
Writes:  docs/trends.html  (runtime asset: docs/assets/chart.min.js)

PSEUDA-flavoured adaptation of the SAURUS trends template:
  * submissions-per-year bars + cumulative line (dual axis)
  * continent share, top STs (Pasteur MLST), O-antigen composition
  * AMR gene-family timeline + acquired carbapenemase prevalence
  * dual year-range sliders, Counts/% metric toggle, shareable URL sync
All typing joins use THE BETTER WAY: only well-formed ST\d+ / O\d+ tokens.

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import re
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

GENERATED_AT = datetime.now().strftime('%Y-%m-%d %H:%M')

# =========================================================================
# CONFIG
# =========================================================================
ROOT         = Path(__file__).resolve().parent.parent
MERGED       = ROOT / "merged"
DOCS         = ROOT / "docs"
METADATA     = MERGED / "metadata.tsv"
MLST_FILE    = MERGED / "mlst_all.tsv"
PAST_FILE    = MERGED / "past_all.tsv"
AMR_FILE     = MERGED / "amr_all.tsv"

PAGE_ACCENT  = "#06b6d4"
MIN_YEAR     = 2000
MAX_YEAR     = datetime.now().year

TOP_STS      = 10
TOP_OS       = 8
TOP_FAMS     = 8
TOP_SOURCES  = 8
CORE_PREV    = 0.90          # families above this prevalence are 'core anchors'

HIGH_RISK_STS = ["ST235", "ST111", "ST175", "ST244", "ST357"]
CLINICAL_OS   = ["O6", "O11"]

CONTINENTS = ["Africa", "Asia", "Europe", "North America",
              "South America", "Oceania", "Other", "Unknown"]

# Headline AMR families (verbatim from generate_gene_page.py) — raw genes
# are mapped onto these clinical labels for the family trend
# verbatim family set from generate_gene_page.py HEADLINE_GENES['amr']
HEADLINE_AMR = [
    {
        "id": "blapdc",
        "label": "blaPDC",
        "patterns": [
            "blaPDC"
        ]
    },
    {
        "id": "blaoxa50",
        "label": "blaOXA-50",
        "patterns": [
            "blaOXA-50"
        ]
    },
    {
        "id": "blavim",
        "label": "blaVIM",
        "patterns": [
            "blaVIM"
        ]
    },
    {
        "id": "blaimp",
        "label": "blaIMP",
        "patterns": [
            "blaIMP"
        ]
    },
    {
        "id": "blandm",
        "label": "blaNDM",
        "patterns": [
            "blaNDM"
        ]
    },
    {
        "id": "blakpc",
        "label": "blaKPC",
        "patterns": [
            "blaKPC"
        ]
    },
    {
        "id": "blaspm",
        "label": "blaSPM",
        "patterns": [
            "blaSPM"
        ]
    },
    {
        "id": "blages",
        "label": "blaGES",
        "patterns": [
            "blaGES"
        ]
    },
    {
        "id": "blaoxa23",
        "label": "blaOXA-23",
        "patterns": [
            "blaOXA-23"
        ]
    },
    {
        "id": "blaoxa24",
        "label": "blaOXA-24/40",
        "patterns": [
            "blaOXA-24",
            "blaOXA-40"
        ]
    },
    {
        "id": "blaoxa48",
        "label": "blaOXA-48",
        "patterns": [
            "blaOXA-48"
        ]
    },
    {
        "id": "blaoxa58",
        "label": "blaOXA-58",
        "patterns": [
            "blaOXA-58"
        ]
    },
    {
        "id": "aac6ib",
        "label": "aac(6')-Ib",
        "patterns": [
            "aac(6')-Ib"
        ]
    },
    {
        "id": "aac6ibcr",
        "label": "aac(6')-Ib-cr",
        "patterns": [
            "aac(6')-Ib-cr"
        ]
    },
    {
        "id": "aada",
        "label": "aadA",
        "patterns": [
            "aadA"
        ]
    },
    {
        "id": "arma",
        "label": "armA",
        "patterns": [
            "armA"
        ]
    },
    {
        "id": "rmtb",
        "label": "rmtB",
        "patterns": [
            "rmtB"
        ]
    },
    {
        "id": "mcr1",
        "label": "mcr-1",
        "patterns": [
            "mcr-1"
        ]
    },
    {
        "id": "mcr9",
        "label": "mcr-9",
        "patterns": [
            "mcr-9"
        ]
    },
    {
        "id": "fosa",
        "label": "fosA",
        "patterns": [
            "fosA"
        ]
    },
    {
        "id": "catb7",
        "label": "catB7",
        "patterns": [
            "catB7"
        ]
    },
    {
        "id": "cmra",
        "label": "cmrA",
        "patterns": [
            "cmrA"
        ]
    },
    {
        "id": "sul1",
        "label": "sul1",
        "patterns": [
            "sul1"
        ]
    },
    {
        "id": "dfra",
        "label": "dfrA",
        "patterns": [
            "dfrA"
        ]
    },
    {
        "id": "teta",
        "label": "tet(A)",
        "patterns": [
            "tet(A)"
        ]
    },
    {
        "id": "tetm",
        "label": "tet(M)",
        "patterns": [
            "tet(M)"
        ]
    },
    {
        "id": "ermb",
        "label": "erm(B)",
        "patterns": [
            "erm(B)"
        ]
    },
    {
        "id": "mpha",
        "label": "mph(A)",
        "patterns": [
            "mph(A)"
        ]
    },
    {
        "id": "gyra_mut",
        "label": "gyrA mut.",
        "patterns": [
            "gyrA_mut"
        ]
    },
    {
        "id": "parc_mut",
        "label": "parC mut.",
        "patterns": [
            "parC_mut"
        ]
    },
    {
        "id": "pmrb_mut",
        "label": "pmrB mut.",
        "patterns": [
            "pmrB_mut"
        ]
    },
    {
        "id": "mexr_mut",
        "label": "mexR mut.",
        "patterns": [
            "mexR_mut"
        ]
    },
    {
        "id": "oprd_mut",
        "label": "oprD mut.",
        "patterns": [
            "oprD_mut"
        ]
    }
]

# Acquired carbapenemase markers (prefix-matched, longest first)
CARBA_GENES = [
    ("blaVIM", ["blaVIM"]),
    ("blaIMP", ["blaIMP"]),
    ("blaNDM", ["blaNDM"]),
    ("blaKPC", ["blaKPC"]),
    ("blaSPM", ["blaSPM"]),
    ("blaGES", ["blaGES"]),
    ("blaOXA-23", ["blaOXA-23"]),
    ("blaOXA-24/40", ["blaOXA-24", "blaOXA-40"]),
    ("blaOXA-48", ["blaOXA-48"]),
    ("blaOXA-58", ["blaOXA-58"]),
]

NA_TOKENS = {"", "na", "n/a", "none", "unknown", "missing", "not determined",
             "not collected", "not provided", "nan", "restricted access",
             "-", "—", "–", "not assigned"}   # incl. dashes + 'Not Assigned'

BAD_VALUES = NA_TOKENS              # same idea, for the MLST/PAST token cleaners


def clean_st(raw: str):
    """THE BETTER WAY for ST tokens — bare numerals, ST-prefixed, NA-ish."""
    s = (raw or "").strip()
    if not s or s.lower() in BAD_VALUES or s.lower().startswith("not assigned"):
        return "Not Assigned"
    m = re.match(r"^(?:ST)?\s*(\d+)$", s, re.IGNORECASE)
    return f"ST{m.group(1)}" if m else s


def clean_o(raw: str):
    """THE BETTER WAY for O-serotype tokens."""
    s = (raw or "").strip()
    if not s or s.lower() in BAD_VALUES or s.lower().startswith("not assigned"):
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


def norm_acc(raw):
    s = (raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


FAMILY_PATTERNS = [
    (re.compile(r"^(bla[A-Z0-9-]+)_", re.I), lambda m: m.group(1).upper()),
    (re.compile(r"^(aac\([^)]+\)[-a-zA-Z]*)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(aad[A-Z])_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(ant\([^)]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(aph\([^)]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(dfr[A-Z])_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(erm\([A-Z]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(tet\([A-Z]\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(sul\d)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(cat[A-Z0-9]?)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(fos[A-Z0-9]?)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(qnr[A-Z0-9]+)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(mcr-\d+)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^([a-z]+_mut)$", re.I), lambda m: m.group(1)),
]


def extract_family(gene):
    for pattern, formatter in FAMILY_PATTERNS:
        m = pattern.match(gene)
        if m:
            return formatter(m)
    parts = gene.rsplit("_", 1)
    if len(parts) == 2 and parts[1].isdigit():
        return parts[0]
    return gene

# =========================================================================
# LOADERS
# =========================================================================
def load_metadata(path):
    meta = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found — metadata columns will be empty")
        return meta
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = norm_acc(row.get("accession"))
            if not acc:
                continue
            country = (row.get("country") or "").strip()
            source  = (row.get("source")  or "").strip()
            # house law: junk/NA tokens become "" — never pollute counts
            if country.lower() in NA_TOKENS:
                country = ""
            if source.lower() in NA_TOKENS:
                source = ""
            meta[acc] = {
                "country": country,
                "source":  source,
                "year":    (row.get("year")    or "").strip(),
            }
    return meta


def load_typing(mlst_path, past_path):
    r"""acc -> ST / O-antigen. Only well-formed ST\d+ / O\d+ survive."""
    st_map, o_map = {}, {}
    if mlst_path.exists():
        with open(mlst_path, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                acc = norm_acc(row.get("accession"))
                if acc and acc not in st_map:
                    st = clean_st(row.get("ST"))
                    st_map[acc] = st if re.fullmatch(r"ST\d+", st) else ""
    else:
        print("⚠️  mlst_all.tsv not found — ST trends disabled")
    if past_path.exists():
        with open(past_path, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                acc = norm_acc(row.get("accession"))
                if acc and acc not in o_map:
                    o = clean_o(row.get("O_Serotype"))
                    o_map[acc] = o if re.fullmatch(r"O\d+", o) else ""
    else:
        print("⚠️  past_all.tsv not found — O-antigen trends disabled")
    return st_map, o_map


def load_amr(path):
    """acc -> set of AMR family labels; acc -> set of carbapenemase labels."""
    fams = defaultdict(set)
    carba = defaultdict(set)
    if not path.exists():
        print("⚠️  amr_all.tsv not found — AMR trends disabled")
        return fams, carba
    compiled = []
    for g in HEADLINE_AMR:
        for p in g["patterns"]:
            compiled.append((len(p), re.compile("^" + re.escape(p), re.I),
                             g["label"]))
    compiled.sort(key=lambda x: -x[0])
    carba_rx = []
    for label, names in CARBA_GENES:
        for nm in names:
            carba_rx.append((len(nm), re.compile("^" + re.escape(nm), re.I),
                             label))
    carba_rx.sort(key=lambda x: -x[0])
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = norm_acc(row.get("accession"))
            gene = (row.get("gene") or "").strip()
            if not acc or not gene:
                continue
            fam = None
            for _, rx, label in compiled:
                if rx.match(gene):
                    fam = label
                    break
            if fam is None:
                fam = extract_family(gene)
            fams[acc].add(fam)
            for _, rx, label in carba_rx:
                if rx.match(gene):
                    carba[acc].add(label)
                    break
    return fams, carba

# =========================================================================
# AGGREGATION
# =========================================================================
def build_by_year(meta, st_map, o_map, fams, carba):
    by_year = defaultdict(lambda: {
        "total": 0, "st_typed": 0, "o_typed": 0, "carba_n": 0,
        "st": Counter(), "o": Counter(), "fam": Counter(),
        "carba": Counter(), "source": Counter(), "continent": Counter(),
    })
    for acc, m in meta.items():
        y = m["year"]
        if not y.isdigit():
            continue
        yi = int(y)
        if not (MIN_YEAR <= yi <= MAX_YEAR):
            continue
        slot = by_year[yi]
        slot["total"] += 1
        slot["source"][m["source"] or "Unknown"] += 1
        slot["continent"][derive_continent(m["country"])] += 1
        st = st_map.get(acc, "")
        if st:
            slot["st"][st] += 1
            slot["st_typed"] += 1
        o = o_map.get(acc, "")
        if o:
            slot["o"][o] += 1
            slot["o_typed"] += 1
        for fam in fams.get(acc, ()):
            slot["fam"][fam] += 1
        cbs = carba.get(acc, ())
        for cb in cbs:
            slot["carba"][cb] += 1
        if cbs:
            slot["carba_n"] += 1
    return by_year


def compute_stats(by_year, meta):
    years = sorted(by_year.keys())
    if not years:
        return {"error": f"no genomes with a valid collection year "
                         f"({MIN_YEAR}-{MAX_YEAR})"}

    total = [by_year[y]["total"] for y in years]
    cumulative = []
    run = 0
    for n in total:
        run += n
        cumulative.append(run)

    st_typed = [by_year[y]["st_typed"] for y in years]
    o_typed  = [by_year[y]["o_typed"] for y in years]

    # ---- continent share (%) ----
    cont_share = {c: [] for c in CONTINENTS}
    for y in years:
        ct = by_year[y]["continent"]
        tot = sum(ct.values()) or 1
        for c in CONTINENTS:
            cont_share[c].append(round(ct.get(c, 0) / tot * 100, 2))

    # ---- typing counters over all years ----
    st_all, o_all, fam_all = Counter(), Counter(), Counter()
    for y in years:
        st_all.update(by_year[y]["st"])
        o_all.update(by_year[y]["o"])
        fam_all.update(by_year[y]["fam"])

    total_with_year = sum(total)
    top_st, top_st_n = st_all.most_common(1)[0] if st_all else ("", 0)
    top_o, top_o_n = o_all.most_common(1)[0] if o_all else ("", 0)

    # ---- top STs ----
    top_sts = [k for k, _ in st_all.most_common(TOP_STS)]
    st_series = {k: [by_year[y]["st"].get(k, 0) for y in years]
                 for k in top_sts}

    # ---- top Os + Other ----
    top_os = [k for k, _ in o_all.most_common(TOP_OS)]
    o_series = {k: [by_year[y]["o"].get(k, 0) for y in years] for k in top_os}
    o_series["Other"] = [
        sum(n for k, n in by_year[y]["o"].items() if k not in top_os)
        for y in years
    ]

    # ---- AMR families: drop ubiquitous core anchors, trend the rest ----
    core_fams = sorted(k for k, n in fam_all.items()
                       if total_with_year and n / total_with_year >= CORE_PREV)
    core_set = set(core_fams)
    trendable = Counter({k: n for k, n in fam_all.items() if k not in core_set})
    top_fams = [k for k, _ in trendable.most_common(TOP_FAMS)]
    fam_series = {k: [by_year[y]["fam"].get(k, 0) for y in years]
                  for k in top_fams}
    fam_series["Other"] = [
        sum(n for k, n in by_year[y]["fam"].items() if k not in top_fams)
        for y in years
    ]

    # ---- carbapenemases ----
    carba_all = Counter()
    for y in years:
        carba_all.update(by_year[y]["carba"])
    carbas = [k for k, _ in carba_all.most_common()]
    carba_series = {k: [by_year[y]["carba"].get(k, 0) for y in years]
                    for k in carbas}
    carba_genomes = sum(by_year[y]["carba_n"] for y in years)

    # ---- source composition ----
    src_all = Counter()
    for y in years:
        src_all.update(by_year[y]["source"])
    top_src = [k for k, _ in src_all.most_common(TOP_SOURCES)]
    src_series = {k: [by_year[y]["source"].get(k, 0) for y in years]
                  for k in top_src}
    src_series["Other"] = [
        sum(n for k, n in by_year[y]["source"].items() if k not in top_src)
        for y in years
    ]

    return {
        "total_with_year": total_with_year,
        "total_all": len(meta),
        "year_min": years[0],
        "year_max": years[-1],
        "years": years,
        "total": total,
        "cumulative": cumulative,
        "st_typed": st_typed,
        "o_typed": o_typed,
        "continents": CONTINENTS,
        "cont_share": cont_share,
        "top_sts": top_sts,
        "st_series": st_series,
        "top_os": top_os + ["Other"],
        "o_series": o_series,
        "top_fams": top_fams,
        "fam_series": fam_series,
        "core_fams": core_fams,
        "carbas": carbas,
        "carba_series": carba_series,
        "carba_genomes": carba_genomes,
        "top_sources": top_src + ["Other"],
        "src_series": src_series,
        "top_st": top_st, "top_st_n": top_st_n,
        "top_o": top_o, "top_o_n": top_o_n,
    }

# =========================================================================
# CSS — PSEUDA cyan brand (master chassis) + trends panels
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

CSS_TRENDS = """
/* ── Controls (year range + metric toggle) ── */
.controls{background:var(--card);border-radius:12px;padding:16px 20px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);margin-bottom:22px;display:flex;flex-wrap:wrap;gap:16px;align-items:center;}
.range-wrap{display:flex;align-items:center;gap:10px;font-size:.88em;color:var(--muted);font-weight:600;}
.range-wrap input[type=range]{width:220px;accent-color:var(--accent);}
.range-wrap .year-label{font-family:'SF Mono',Monaco,monospace;font-weight:700;color:var(--text);font-size:.95em;min-width:110px;}
.reset-btn{padding:9px 16px;border:none;border-radius:8px;background:#64748b;color:#fff;font-weight:600;cursor:pointer;font-family:inherit;margin-left:auto;}
.reset-btn:hover{background:#475569;}

/* ── Chart grid ── */
.chart-grid{display:grid;gap:22px;margin-bottom:22px;}
.chart-grid.two{grid-template-columns:repeat(auto-fit,minmax(440px,1fr));}
.chart-grid.full{grid-template-columns:1fr;}
.chart-card{background:var(--card);border-radius:14px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);padding:20px 22px;}
.chart-card h3{font-size:1.05em;color:var(--navy);font-weight:800;margin-bottom:4px;}
.chart-sub{font-size:.82em;color:var(--muted);margin-bottom:16px;}
.chart-canvas-wrap{position:relative;height:340px;}
.chart-canvas-wrap.tall{height:460px;}
.chart-fallback{display:none;background:#fffbeb;border:1px solid #fde68a;color:#78350f;border-radius:10px;padding:14px 18px;margin-bottom:22px;font-size:.9em;font-weight:600;}
.chart-fallback code{background:#fef3c7;padding:1px 6px;border-radius:4px;font-family:'SF Mono',Monaco,monospace;}

@media (max-width:700px){.range-wrap input[type=range]{width:140px;}.chart-grid.two{grid-template-columns:1fr;}.reset-btn{margin-left:0;}}
"""

CSS = CSS_BASE + CSS_TRENDS
# =========================================================================
# HTML
# =========================================================================
HTML_DOC = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Trends — PSEUDA</title>
<style>__CSS__</style>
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
        <a href="trends.html" class="active">Trends</a>
        <a href="compare.html">Compare</a>
        <a href="geography.html">Geography</a>
        <a href="statistics.html">Statistics</a>
        <a href="lineages.html">Lineages</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="eyebrow">📈 PSEUDA TRENDS VIEW</div>
        <h1>📈 Temporal Trends</h1>
        <div class="subtitle">How the collection, clones, and resistance change over time</div>
    </div>
    <div class="stat-row" id="stat-row"></div>
</header>

<main>
    <details class="howto">
        <summary>📖 How to read this page</summary>
        <div class="howto-body">
            <ul>
                <li><strong>Drag the year sliders</strong> — every chart re-renders to the selected
                    range, and the URL updates so you can share an exact view
                    (<code>?from=2015&amp;to=2020</code>).</li>
                <li><strong>Counts / % toggle</strong> switches the ST, O-antigen and AMR-family
                    charts between raw genome counts and percent of that year's genomes
                    (ST and O use that year's <em>typed</em> genomes as the denominator).</li>
                <li><strong>Click legend items</strong> to hide or show individual series; the ST
                    chart draws the high-risk MDR clones (ST235, ST111, ST175, ST244, ST357)
                    with thicker lines.</li>
                <li><strong>Ubiquitous core genes</strong> (present in ≥90% of genomes, e.g.
                    chromosomal <code>blaPDC</code>, <code>blaOXA-50</code>) are excluded from the
                    AMR-family trend so acquired resistance stands out.</li>
            </ul>
        </div>
    </details>

    <div class="controls">
        <div class="range-wrap">
            <label for="year-min">Year range</label>
            <input type="range" id="year-min" min="__YEAR_MIN__" max="__YEAR_MAX__" value="__YEAR_MIN__">
            <input type="range" id="year-max" min="__YEAR_MIN__" max="__YEAR_MAX__" value="__YEAR_MAX__">
            <span class="year-label" id="year-label">__YEAR_MIN__ – __YEAR_MAX__</span>
        </div>
        <div class="mode-toggle" id="metric-toggle">
            <button class="mode-btn active" data-metric="counts">Counts</button>
            <button class="mode-btn" data-metric="pct">%</button>
        </div>
        <button class="reset-btn" id="reset-filters">↺ Reset range</button>
    </div>

    <div class="chart-fallback" id="chart-fallback">⚠️ Chart.js not found — copy
        <code>chart.min.js</code> into <code>docs/assets/</code> and refresh.
        The stat cards above still work.</div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>📈 Submissions per year</h3>
            <div class="chart-sub">Genomes deposited (bars) · cumulative total (line)</div>
            <div class="chart-canvas-wrap"><canvas id="chartSubmissions"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>🌍 Continent share of sequencing output</h3>
            <div class="chart-sub">Percent of genomes deposited per year, by continent</div>
            <div class="chart-canvas-wrap"><canvas id="chartContinent"></canvas></div>
        </div>
    </div>

    <div class="chart-grid full">
        <div class="chart-card">
            <h3>🧬 Top __N_STS__ sequence types over time</h3>
            <div class="chart-sub">Pasteur MLST · thick lines = high-risk MDR clones · toggle Counts/% above</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSts"></canvas></div>
        </div>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🦫 O-antigen composition over time</h3>
            <div class="chart-sub">PAST serotypes — top __N_OS__ plus Other · toggle Counts/%</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartOs"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>💊 AMR gene families over time</h3>
            <div class="chart-sub">Top __N_FAMS__ acquired families (core anchors excluded) · toggle Counts/%</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartFams"></canvas></div>
        </div>
    </div>

    <div class="chart-grid two">
        <div class="chart-card">
            <h3>🚨 Acquired carbapenemases over time</h3>
            <div class="chart-sub">Percent of that year's genomes carrying each marker</div>
            <div class="chart-canvas-wrap"><canvas id="chartCarba"></canvas></div>
        </div>
        <div class="chart-card">
            <h3>💉 Source composition over time</h3>
            <div class="chart-sub">Stacked area — top __N_SRC__ source categories plus Other</div>
            <div class="chart-canvas-wrap tall"><canvas id="chartSource"></canvas></div>
        </div>
    </div>

    <div class="note-block">
        <strong>📊 Reading these trends</strong>
        <p>Charts use the collection year from NCBI BioSample; only genomes with a plausible year
        (__YEAR_MIN__–__YEAR_MAX__) are charted. Sequencing output reflects real epidemiology plus
        deposition behaviour — a spike can mean a large study was published, not that infections
        surged. ST calls use the Pasteur scheme and O-antigen calls the PAST caller, matching the
        <a href="pages/mlst.html">MLST</a> and <a href="pages/past.html">PAST</a> pages. Core
        chromosomal β-lactamase anchors are filtered out of the AMR-family panel; carbapenemase
        percentages are relative to all genomes deposited that year.</p>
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

<script src="assets/chart.min.js"></script>
<script>
__JS__
</script>
</body>
</html>"""

# =========================================================================
# JS — Chart.js panels (vanilla data, no frameworks)
# =========================================================================
JS = r"""
// =========================================================================
// PSEUDA trends — __GENERATED_AT__
// =========================================================================
const DATA = __STATS_JSON__;
const GENERATED_AT = '__GENERATED_AT__';
const HIGH_RISK = new Set(__HIGH_RISK__);

const PALETTE = ['#06b6d4','#3b82f6','#10b981','#f59e0b','#dc2626','#8b5cf6',
                 '#14b8a6','#ec4899','#6366f1','#f97316','#84cc16','#a855f7'];
const CONT_COLORS = {
    'Africa':'#f59e0b','Asia':'#dc2626','Europe':'#3b82f6',
    'North America':'#10b981','South America':'#8b5cf6',
    'Oceania':'#14b8a6','Other':'#94a3b8','Unknown':'#cbd5e1',
};

let yearMin = DATA.year_min;
let yearMax = DATA.year_max;
let metric = 'counts';
const charts = {};

function esc(s) {
    return String(s ?? '')
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

// indices of DATA.years inside the selected range
function idxs() {
    const out = [];
    for (let i = 0; i < DATA.years.length; i++) {
        const y = DATA.years[i];
        if (y >= yearMin && y <= yearMax) out.push(i);
    }
    return out;
}
function col(series, idxList) {
    return idxList.map(i => (series && series[i] !== undefined) ? series[i] : 0);
}
function shortLabel(s, n) {
    n = n || 22; s = String(s);
    return s.length <= n ? s : s.slice(0, n - 1) + '…';
}
function round1(v) { return Math.round(v * 10) / 10; }
function ySuffix() { return metric === 'pct' ? '%' : ''; }
function toPct(raw, idxList, denom) {
    return raw.map((v, k) => denom[idxList[k]] ? round1(v / denom[idxList[k]] * 100) : 0);
}

// ---------- stat cards ----------
function renderStats() {
    const row = document.getElementById('stat-row');
    const withYear = DATA.total_with_year.toLocaleString();
    const pct = DATA.total_all
        ? (DATA.total_with_year / DATA.total_all * 100).toFixed(0) + '%' : '—';
    const cards = [
        { v: withYear, l: 'Genomes with year' },
        { v: pct, l: 'Year coverage' },
        { v: DATA.year_min + '–' + DATA.year_max, l: 'Year range' },
        { v: DATA.top_st ? DATA.top_st + ' (' + DATA.top_st_n.toLocaleString() + ')' : '—', l: 'Top ST' },
        { v: DATA.top_o ? DATA.top_o + ' (' + DATA.top_o_n.toLocaleString() + ')' : '—', l: 'Top O-antigen' },
        { v: DATA.carba_genomes.toLocaleString(), l: 'Carbapenemase genomes' },
    ];
    row.innerHTML = cards.map(c =>
        '<div class="stat-card"><div class="value">' + esc(c.v) + '</div>' +
        '<div class="label">' + esc(c.l) + '</div></div>'
    ).join('');
}

// ---------- 1. submissions + cumulative ----------
function renderSubmissions() {
    const idx = idxs();
    const labels = idx.map(i => DATA.years[i]);
    charts.sub?.destroy();
    charts.sub = new Chart(document.getElementById('chartSubmissions'), {
        type: 'bar',
        data: {
            labels,
            datasets: [
                { type: 'bar', label: 'Genomes deposited',
                  data: col(DATA.total, idx),
                  backgroundColor: 'rgba(6,182,212,0.75)', borderWidth: 0,
                  yAxisID: 'y' },
                { type: 'line', label: 'Cumulative',
                  data: col(DATA.cumulative, idx),
                  borderColor: '#f59e0b', backgroundColor: 'rgba(245,158,11,0.12)',
                  borderWidth: 2.5, tension: 0.3, pointRadius: 3,
                  pointHoverRadius: 6, fill: true, yAxisID: 'y1' },
            ],
        },
        options: {
            responsive: true, maintainAspectRatio: false,
            interaction: { mode: 'index', intersect: false },
            plugins: { legend: { position: 'top' } },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, position: 'left', grid: { color: '#f1f5f9' },
                     title: { display: true, text: 'per year' } },
                y1: { beginAtZero: true, position: 'right',
                      grid: { drawOnChartArea: false },
                      title: { display: true, text: 'cumulative' } },
            },
        },
    });
}

// ---------- 2. continent share (always %) ----------
function renderContinent() {
    const idx = idxs();
    const labels = idx.map(i => DATA.years[i]);
    const datasets = DATA.continents.map(c => ({
        label: c,
        data: col(DATA.cont_share[c], idx),
        backgroundColor: CONT_COLORS[c] || '#94a3b8',
        stack: 'cont', fill: true, borderWidth: 1, borderColor: '#fff',
    }));
    charts.cont?.destroy();
    charts.cont = new Chart(document.getElementById('chartContinent'), {
        type: 'line',
        data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            interaction: { mode: 'index', intersect: false },
            plugins: {
                legend: { position: 'top' },
                tooltip: { callbacks: {
                    label: ctx => ctx.dataset.label + ': ' + ctx.parsed.y.toFixed(1) + '%',
                } },
            },
            scales: {
                x: { grid: { display: false } },
                y: { stacked: true, beginAtZero: true, max: 100,
                     ticks: { callback: v => v + '%' }, grid: { color: '#f1f5f9' } },
            },
            elements: { point: { radius: 0, hoverRadius: 5 } },
        },
    });
}

// ---------- 3. top STs (Counts/% aware, high-risk emphasis) ----------
function renderSts() {
    const idx = idxs();
    const labels = idx.map(i => DATA.years[i]);
    const denom = DATA.st_typed;
    const datasets = DATA.top_sts.map((st, i) => {
        const raw = col(DATA.st_series[st], idx);
        const data = metric === 'pct' ? toPct(raw, idx, denom) : raw;
        const hr = HIGH_RISK.has(st);
        return {
            label: st, data,
            borderColor: PALETTE[i % PALETTE.length],
            backgroundColor: 'transparent',
            borderWidth: hr ? 3.5 : 2, tension: 0.3,
            pointRadius: hr ? 3 : 2, pointHoverRadius: 6,
        };
    });
    charts.sts?.destroy();
    charts.sts = new Chart(document.getElementById('chartSts'), {
        type: 'line', data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            interaction: { mode: 'index', intersect: false },
            plugins: { legend: { position: 'top' } },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, grid: { color: '#f1f5f9' },
                     ticks: { callback: v => v.toLocaleString() + ySuffix() } },
            },
        },
    });
}

// ---------- 4. O-antigen composition (stacked, Counts/% aware) ----------
function renderOs() {
    const idx = idxs();
    const labels = idx.map(i => DATA.years[i]);
    const denom = DATA.o_typed;
    const datasets = DATA.top_os.map((o, i) => {
        const raw = col(DATA.o_series[o], idx);
        const data = metric === 'pct' ? toPct(raw, idx, denom) : raw;
        return {
            label: o, data,
            backgroundColor: o === 'Other' ? '#cbd5e1' : PALETTE[i % PALETTE.length],
            stack: 'o', fill: true, borderWidth: 1, borderColor: '#fff',
        };
    });
    charts.os?.destroy();
    charts.os = new Chart(document.getElementById('chartOs'), {
        type: 'line', data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            interaction: { mode: 'index', intersect: false },
            plugins: { legend: { position: 'top' } },
            scales: {
                x: { grid: { display: false } },
                y: { stacked: true, beginAtZero: true, grid: { color: '#f1f5f9' },
                     ticks: { callback: v => v.toLocaleString() + ySuffix() } },
            },
            elements: { point: { radius: 0, hoverRadius: 5 } },
        },
    });
}

// ---------- 5. AMR families (Counts/% aware) ----------
function renderFams() {
    const idx = idxs();
    const labels = idx.map(i => DATA.years[i]);
    const denom = DATA.total;
    const datasets = DATA.top_fams.map((fam, i) => {
        const raw = col(DATA.fam_series[fam], idx);
        const data = metric === 'pct' ? toPct(raw, idx, denom) : raw;
        return {
            label: shortLabel(fam, 18), data,
            borderColor: PALETTE[i % PALETTE.length],
            backgroundColor: 'transparent',
            borderWidth: 2, tension: 0.3, pointRadius: 2, pointHoverRadius: 5,
        };
    });
    charts.fams?.destroy();
    charts.fams = new Chart(document.getElementById('chartFams'), {
        type: 'line', data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            interaction: { mode: 'index', intersect: false },
            plugins: { legend: { position: 'top' } },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, grid: { color: '#f1f5f9' },
                     ticks: { callback: v => v.toLocaleString() + ySuffix() } },
            },
        },
    });
}

// ---------- 6. carbapenemases (always % of that year's genomes) ----------
function renderCarba() {
    const idx = idxs();
    const labels = idx.map(i => DATA.years[i]);
    const denom = DATA.total;
    const datasets = DATA.carbas.map((cb, i) => ({
        label: cb,
        data: toPct(col(DATA.carba_series[cb], idx), idx, denom),
        borderColor: PALETTE[i % PALETTE.length],
        backgroundColor: 'transparent',
        borderWidth: 2, tension: 0.3, pointRadius: 2, pointHoverRadius: 5,
    }));
    charts.carba?.destroy();
    charts.carba = new Chart(document.getElementById('chartCarba'), {
        type: 'line', data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            interaction: { mode: 'index', intersect: false },
            plugins: {
                legend: { position: 'top' },
                tooltip: { callbacks: {
                    label: ctx => ctx.dataset.label + ': ' + ctx.parsed.y.toFixed(1) + '%',
                } },
            },
            scales: {
                x: { grid: { display: false } },
                y: { beginAtZero: true, grid: { color: '#f1f5f9' },
                     ticks: { callback: v => v + '%' } },
            },
        },
    });
}

// ---------- 7. source composition (stacked counts) ----------
function renderSource() {
    const idx = idxs();
    const labels = idx.map(i => DATA.years[i]);
    const datasets = DATA.top_sources.map((s, i) => {
        return {
            label: shortLabel(s, 18),
            data: col(DATA.src_series[s], idx),
            backgroundColor: s === 'Other' ? '#cbd5e1' : PALETTE[i % PALETTE.length],
            stack: 'src', fill: true, borderWidth: 1, borderColor: '#fff',
        };
    });
    charts.src?.destroy();
    charts.src = new Chart(document.getElementById('chartSource'), {
        type: 'line', data: { labels, datasets },
        options: {
            responsive: true, maintainAspectRatio: false,
            interaction: { mode: 'index', intersect: false },
            plugins: { legend: { position: 'top' } },
            scales: {
                x: { grid: { display: false } },
                y: { stacked: true, beginAtZero: true, grid: { color: '#f1f5f9' },
                     ticks: { callback: v => v.toLocaleString() } },
            },
            elements: { point: { radius: 0, hoverRadius: 5 } },
        },
    });
}

function renderAll() {
    renderSubmissions();
    renderContinent();
    renderSts();
    renderOs();
    renderFams();
    renderCarba();
    renderSource();
}

// ---------- year controls ----------
const yMinEl = document.getElementById('year-min');
const yMaxEl = document.getElementById('year-max');
const yLabel = document.getElementById('year-label');

function updateLabel() { yLabel.textContent = yearMin + ' – ' + yearMax; }

function onSlider() {
    let a = parseInt(yMinEl.value, 10);
    let b = parseInt(yMaxEl.value, 10);
    if (a > b) { const t = a; a = b; b = t; }
    yearMin = a; yearMax = b;
    updateLabel();
    renderAll();
    pushUrl();
}

yMinEl.addEventListener('input', onSlider);
yMaxEl.addEventListener('input', onSlider);

// ---------- metric toggle (Counts / %) ----------
document.querySelectorAll('#metric-toggle .mode-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        metric = btn.dataset.metric;
        document.querySelectorAll('#metric-toggle .mode-btn')
            .forEach(b => b.classList.toggle('active', b === btn));
        renderAll();
        pushUrl();
    });
});

// ---------- URL sync ----------
function pushUrl() {
    const p = new URLSearchParams();
    if (yearMin !== DATA.year_min) p.set('from', yearMin);
    if (yearMax !== DATA.year_max) p.set('to', yearMax);
    if (metric !== 'counts') p.set('m', metric);
    const qs = p.toString();
    history.replaceState(null, '', qs ? '?' + qs : location.pathname);
}

function readUrl() {
    const p = new URLSearchParams(location.search);
    const f = parseInt(p.get('from') || '', 10);
    const t = parseInt(p.get('to') || '', 10);
    if (!isNaN(f)) yMinEl.value = f;
    if (!isNaN(t)) yMaxEl.value = t;
    if (!isNaN(f) && !isNaN(t) && f <= t) { yearMin = f; yearMax = t; }
    const m = p.get('m');
    if (m === 'pct' || m === 'counts') {
        metric = m;
        document.querySelectorAll('#metric-toggle .mode-btn')
            .forEach(b => b.classList.toggle('active', b.dataset.metric === m));
    }
}

document.getElementById('reset-filters').addEventListener('click', () => {
    yMinEl.value = DATA.year_min;
    yMaxEl.value = DATA.year_max;
    yearMin = DATA.year_min;
    yearMax = DATA.year_max;
    metric = 'counts';
    document.querySelectorAll('#metric-toggle .mode-btn')
        .forEach(b => b.classList.toggle('active', b.dataset.metric === 'counts'));
    updateLabel();
    renderAll();
    pushUrl();
});

// ---------- init ----------
renderStats();
readUrl();
updateLabel();

if (typeof Chart === 'undefined') {
    const fb = document.getElementById('chart-fallback');
    if (fb) fb.style.display = 'block';
} else {
    Chart.defaults.font.family = "'Inter', -apple-system, sans-serif";
    Chart.defaults.color = '#475569';
    Chart.defaults.plugins.legend.labels.boxWidth = 12;
    Chart.defaults.plugins.legend.labels.padding = 10;
    renderAll();
}

// generated-at (null-guarded)
const gaEl = document.getElementById('generated-at');
if (gaEl) gaEl.textContent = GENERATED_AT;
"""

# =========================================================================
# HTML BUILDER
# =========================================================================
def build_html(stats):
    css = CSS.replace("__ACCENT__", PAGE_ACCENT)
    js = (JS
          .replace("__STATS_JSON__", json.dumps(stats, ensure_ascii=False))
          .replace("__GENERATED_AT__", GENERATED_AT)
          .replace("__HIGH_RISK__", json.dumps(HIGH_RISK_STS)))
    doc = (HTML_DOC
           .replace("__CSS__", css)
           .replace("__JS__", js)
           .replace("__YEAR_MIN__", str(stats["year_min"]))
           .replace("__YEAR_MAX__", str(stats["year_max"]))
           .replace("__N_STS__", str(len(stats["top_sts"])))
           .replace("__N_OS__", str(len(stats["top_os"]) - 1))
           .replace("__N_FAMS__", str(len(stats["top_fams"])))
           .replace("__N_SRC__", str(len(stats["top_sources"]) - 1)))
    return doc


# =========================================================================
# MAIN
# =========================================================================
def main():
    ap = argparse.ArgumentParser(description="Generate the PSEUDA trends page")
    ap.add_argument("--outdir", default=str(DOCS),
                    help=f"Output directory (default: {DOCS})")
    args = ap.parse_args()
    out_dir = Path(args.outdir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "trends.html"

    print("=" * 60)
    print("PSEUDA TRENDS PAGE GENERATOR (v2 — Chart.js)")
    print("=" * 60)

    print("📖 Loading metadata...")
    meta = load_metadata(METADATA)
    print(f"   {len(meta):,} accessions")

    print("📖 Loading typing lookups...")
    st_map, o_map = load_typing(MLST_FILE, PAST_FILE)
    n_st = sum(1 for v in st_map.values() if v)
    n_o = sum(1 for v in o_map.values() if v)
    print(f"   ST (Pasteur): {n_st:,} typed · O (PAST): {n_o:,} typed")

    print("📖 Loading AMR genes...")
    fams, carba = load_amr(AMR_FILE)
    print(f"   {len(fams):,} genomes with AMR hits")

    print("📊 Aggregating by year...")
    by_year = build_by_year(meta, st_map, o_map, fams, carba)

    print("📊 Computing stats...")
    stats = compute_stats(by_year, meta)
    if "error" in stats:
        print(f"❌ {stats['error']}")
        return
    print(f"   {stats['total_with_year']:,} genomes with valid year "
          f"({stats['year_min']}–{stats['year_max']})")
    print(f"   Top ST / O:   {stats['top_st']} ({stats['top_st_n']:,}) / "
          f"{stats['top_o']} ({stats['top_o_n']:,})")
    print(f"   Top STs: {len(stats['top_sts'])} · Top Os: {len(stats['top_os']) - 1} · "
          f"AMR families: {len(stats['top_fams'])} "
          f"(core anchors excluded: {len(stats['core_fams'])})")
    print(f"   Carbapenemase genomes: {stats['carba_genomes']:,}")

    print("🎨 Building HTML...")
    out_path.write_text(build_html(stats), encoding="utf-8")
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    print("   ℹ️  Charts need docs/assets/chart.min.js (copy from the SAURUS repo).")


if __name__ == "__main__":
    main()
