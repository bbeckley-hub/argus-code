#!/usr/bin/env python3
"""
generate_gene_page.py — PSEUDA gene retrieval pages (AMR + Virulence + Plasmid) — v2.1.

v2.1 (NCBI-link round 3, rendering-only):
  * Accession cells in the sample table are clickable links to the NCBI
    Datasets genome page (https://www.ncbi.nlm.nih.gov/datasets/genome/{acc})
  * How-to panel documents the links and the datasets CLI download flow
  * Accessions export ends with a trailing newline
  * Chunk schema and column storage are untouched

v2 (SAURUS/Master-chassis upgrade):
  * Chunked sample index  : data/{key}_samples.NNN.json + {key}_samples_manifest.json
  * Typing join           : ST (Pasteur MLST) + O-antigen (PAST) on every sample
  * Rich metadata         : continent, country, source, host, collection year
  * Compound retrieval    : gene chips (Match ANY / ALL) + ST / O-antigen / continent /
                            country / source / host filters + year range + boolean search
  * Exports               : TSV / CSV / JSON / accessions incl. typing + metadata

Reads : merged/{key}_all.tsv, merged/{key}_gene_freq.tsv,
        merged/mlst_all.tsv, merged/past_all.tsv, merged/metadata.tsv
Writes: docs/pages/{key}.html
        docs/pages/data/{key}_samples.NNN.json + {key}_samples_manifest.json
"""

import csv
import json
import re
import sys
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# =========================================================================
# CONFIG
# =========================================================================
GENERATED_AT = datetime.now().strftime("%Y-%m-%d %H:%M")
ROOT         = Path(__file__).resolve().parent.parent
MERGED       = ROOT / "merged"
DOCS         = ROOT / "docs"
DATA_DIR     = DOCS / "pages" / "data"
METADATA     = MERGED / "metadata.tsv"
MLST_FILE    = MERGED / "mlst_all.tsv"
PAST_FILE    = MERGED / "past_all.tsv"

CHUNK_SIZE = 12800                 # samples per chunk file (SAURUS v2 pattern)

# Page accent — PSEUDA color law: cyan everywhere, gold only in the footer ARGUS mention
PAGE_ACCENT = "#06b6d4"

# Highlight sets shared with the MLST / PAST / Master pages
HIGH_RISK_STS      = ["ST235", "ST111", "ST175", "ST244", "ST357"]
CLINICAL_SEROTYPES = ["O6", "O11"]


DB_CONFIG = {
    "amr": {
        "key":         "amr",
        "title":       "Antimicrobial Resistance Genes",
        "subtitle":    "Search & retrieve P. aeruginosa genomes by resistance determinants",
        "accent":      PAGE_ACCENT,
        "freq_tsv":    "amr_gene_freq.tsv",
        "raw_tsv":     "amr_all.tsv",
        "index_base":  "amr_samples",
        "out_html":    "amr.html",
        "short_name":  "AMR",
        "icon":        "\U0001f48a",
        "noun":        "gene",
        "noun_pl":     "genes",
        "data_sources": [
            "<strong>AMRFinderPlus</strong> (NCBI)",
            "<strong>ABRicate</strong> against CARD, ResFinder, NCBI_AMR, MEGARes, ARG-ANNOT",
            "<strong>Point mutation detection</strong> for chromosomal resistance genes",
        ],
        "filter_note": ("Only ~{n} clinically meaningful gene families are shown here, not the "
                        "full raw output. Variants collapse to family (e.g. <code>blaPDC-5</code> \u2192 "
                        "<code>blaPDC</code>), and cross-database duplicates are counted once."),
    },
    "vir": {
        "key":         "vir",
        "title":       "Virulence Factors",
        "subtitle":    "Search & retrieve P. aeruginosa genomes by virulence determinants",
        "accent":      PAGE_ACCENT,
        "freq_tsv":    "vir_gene_freq.tsv",
        "raw_tsv":     "vir_all.tsv",
        "index_base":  "vir_samples",
        "out_html":    "vir.html",
        "short_name":  "Virulence",
        "icon":        "\U0001f994",
        "noun":        "gene",
        "noun_pl":     "genes",
        "data_sources": [
            "<strong>ABRicate</strong> against <strong>VFDB</strong>",
        ],
        "filter_note": ("Only ~{n} clinically meaningful virulence gene families are shown here, "
                        "not the full raw output. Variants collapse to family, and "
                        "cross-database duplicates are counted once."),
    },
    "plasmid": {
        "key":         "plasmid",
        "title":       "Plasmid Replicons",
        "subtitle":    "Search & retrieve P. aeruginosa genomes by plasmid replicon content",
        "accent":      PAGE_ACCENT,
        "freq_tsv":    "plasmid_gene_freq.tsv",
        "raw_tsv":     "plasmid_all.tsv",
        "index_base":  "plasmid_samples",
        "out_html":    "plasmid.html",
        "short_name":  "Plasmid",
        "icon":        "\U0001f9eb",
        "noun":        "replicon",
        "noun_pl":     "replicons",
        "data_sources": [
            "<strong>ABRicate</strong> against <strong>PlasmidFinder</strong>",
        ],
        "filter_note": ("All PlasmidFinder hits are kept \u2014 no curated filter. Replicon copies "
                        "collapse to the group name (e.g. <code>IncQ2_1</code> \u2192 <code>IncQ2</code>, "
                        "<code>rep13_3_rep(pWBG1773)</code> \u2192 <code>rep13</code>), and cross-batch "
                        "duplicates are counted once."),
    },
}


NA = "—"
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



# =========================================================================
# HEADLINE GENES — P. aeruginosa clinical set
# =========================================================================
HEADLINE_GENES = {
    "amr": [
        # Chromosomal beta-lactamases (always present — sanity anchors)
        {"id": "blapdc",    "label": "blaPDC",      "patterns": ["blaPDC"]},
        {"id": "blaoxa50",  "label": "blaOXA-50",   "patterns": ["blaOXA-50"]},
        # Acquired carbapenemases (MDR markers)
        {"id": "blavim",    "label": "blaVIM",      "patterns": ["blaVIM"]},
        {"id": "blaimp",    "label": "blaIMP",      "patterns": ["blaIMP"]},
        {"id": "blandm",    "label": "blaNDM",      "patterns": ["blaNDM"]},
        {"id": "blakpc",    "label": "blaKPC",      "patterns": ["blaKPC"]},
        {"id": "blaspm",    "label": "blaSPM",      "patterns": ["blaSPM"]},
        {"id": "blages",    "label": "blaGES",      "patterns": ["blaGES"]},
        {"id": "blaoxa23",  "label": "blaOXA-23",   "patterns": ["blaOXA-23"]},
        {"id": "blaoxa24",  "label": "blaOXA-24/40","patterns": ["blaOXA-24", "blaOXA-40"]},
        {"id": "blaoxa48",  "label": "blaOXA-48",   "patterns": ["blaOXA-48"]},
        {"id": "blaoxa58",  "label": "blaOXA-58",   "patterns": ["blaOXA-58"]},
        # Aminoglycoside
        {"id": "aac6ib",    "label": "aac(6')-Ib",  "patterns": ["aac(6')-Ib"]},
        {"id": "aac6ibcr",  "label": "aac(6')-Ib-cr","patterns": ["aac(6')-Ib-cr"]},
        {"id": "aada",      "label": "aadA",        "patterns": ["aadA"]},
        {"id": "arma",      "label": "armA",        "patterns": ["armA"]},
        {"id": "rmtb",      "label": "rmtB",        "patterns": ["rmtB"]},
        # Polymyxin
        {"id": "mcr1",      "label": "mcr-1",       "patterns": ["mcr-1"]},
        {"id": "mcr9",      "label": "mcr-9",       "patterns": ["mcr-9"]},
        # Other acquired
        {"id": "fosa",      "label": "fosA",        "patterns": ["fosA"]},
        {"id": "catb7",     "label": "catB7",       "patterns": ["catB7"]},
        {"id": "cmra",      "label": "cmrA",        "patterns": ["cmrA"]},
        {"id": "sul1",      "label": "sul1",        "patterns": ["sul1"]},
        {"id": "dfra",      "label": "dfrA",        "patterns": ["dfrA"]},
        {"id": "teta",      "label": "tet(A)",      "patterns": ["tet(A)"]},
        {"id": "tetm",      "label": "tet(M)",      "patterns": ["tet(M)"]},
        {"id": "ermb",      "label": "erm(B)",      "patterns": ["erm(B)"]},
        {"id": "mpha",      "label": "mph(A)",      "patterns": ["mph(A)"]},
        # Resistance mutations
        {"id": "gyra_mut",  "label": "gyrA mut.",   "patterns": ["gyrA_mut"]},
        {"id": "parc_mut",  "label": "parC mut.",   "patterns": ["parC_mut"]},
        {"id": "pmrb_mut",  "label": "pmrB mut.",   "patterns": ["pmrB_mut"]},
        {"id": "mexr_mut",  "label": "mexR mut.",   "patterns": ["mexR_mut"]},
        {"id": "oprd_mut",  "label": "oprD mut.",   "patterns": ["oprD_mut"]},
    ],
    "vir": [
        # T3SS
        {"id": "exos",   "label": "exoS",  "patterns": ["exoS"], "desc": "T3SS effector"},
        {"id": "exot",   "label": "exoT",  "patterns": ["exoT"], "desc": "T3SS effector"},
        {"id": "exou",   "label": "exoU",  "patterns": ["exoU"], "desc": "T3SS phospholipase"},
        {"id": "exoy",   "label": "exoY",  "patterns": ["exoY"], "desc": "T3SS adenylate cyclase"},
        {"id": "pcrv",   "label": "pcrV",  "patterns": ["pcrV"], "desc": "T3SS translocon"},
        # T6SS
        {"id": "hcp1",   "label": "hcp1",  "patterns": ["hcp1"], "desc": "T6SS effector"},
        {"id": "hcp2",   "label": "hcp2",  "patterns": ["hcp2"]},
        {"id": "hcp3",   "label": "hcp3",  "patterns": ["hcp3"]},
        {"id": "vgrg",   "label": "vgrG",  "patterns": ["vgrG"], "desc": "T6SS spike"},
        {"id": "clpv",   "label": "clpV",  "patterns": ["clpV"]},
        # Toxins
        {"id": "toxa",   "label": "toxA",  "patterns": ["toxA"], "desc": "Exotoxin A"},
        {"id": "exla",   "label": "exlA",  "patterns": ["exlA"], "desc": "Exolysin"},
        {"id": "plch",   "label": "plcH",  "patterns": ["plcH"], "desc": "Hemolytic PLC"},
        {"id": "plcn",   "label": "plcN",  "patterns": ["plcN"]},
        # Phenazines
        {"id": "phza",   "label": "phzA",  "patterns": ["phzA"], "desc": "Pyocyanin biosynthesis"},
        {"id": "phzm",   "label": "phzM",  "patterns": ["phzM"]},
        {"id": "phzs",   "label": "phzS",  "patterns": ["phzS"]},
        # Siderophores
        {"id": "pvda",   "label": "pvdA",  "patterns": ["pvdA"], "desc": "Pyoverdine"},
        {"id": "pvds",   "label": "pvdS",  "patterns": ["pvdS"]},
        {"id": "fpva",   "label": "fpvA",  "patterns": ["fpvA"]},
        {"id": "pcha",   "label": "pchA",  "patterns": ["pchA"], "desc": "Pyochelin"},
        {"id": "pche",   "label": "pchE",  "patterns": ["pchE"]},
        # Pili / flagella
        {"id": "pila",   "label": "pilA",  "patterns": ["pilA"], "desc": "Type IV pili"},
        {"id": "pilb",   "label": "pilB",  "patterns": ["pilB"]},
        {"id": "pilq",   "label": "pilQ",  "patterns": ["pilQ"]},
        {"id": "flic",   "label": "fliC",  "patterns": ["fliC"], "desc": "Flagellin"},
        # Alginate / biofilm
        {"id": "algd",   "label": "algD",  "patterns": ["algD"], "desc": "Alginate"},
        {"id": "algu",   "label": "algU",  "patterns": ["algU"]},
        {"id": "muca",   "label": "mucA",  "patterns": ["mucA"], "desc": "Mucoid phenotype"},
        {"id": "pela",   "label": "pelA",  "patterns": ["pelA"], "desc": "PEL polysaccharide"},
        {"id": "psla",   "label": "pslA",  "patterns": ["pslA"], "desc": "PSL polysaccharide"},
        {"id": "cdra",   "label": "cdrA",  "patterns": ["cdrA"]},
        # Proteases
        {"id": "lasa",   "label": "lasA",  "patterns": ["lasA"], "desc": "LasA protease"},
        {"id": "lasb",   "label": "lasB",  "patterns": ["lasB"], "desc": "Elastase LasB"},
        {"id": "apra",   "label": "aprA",  "patterns": ["aprA"], "desc": "Alkaline protease"},
        # Quorum sensing
        {"id": "lasi",   "label": "lasI",  "patterns": ["lasI"], "desc": "Las QS"},
        {"id": "lasr",   "label": "lasR",  "patterns": ["lasR"]},
        {"id": "rhli",   "label": "rhlI",  "patterns": ["rhlI"], "desc": "Rhl QS"},
        {"id": "rhlr",   "label": "rhlR",  "patterns": ["rhlR"]},
        {"id": "pqsa",   "label": "pqsA",  "patterns": ["pqsA"], "desc": "PQS QS"},
        {"id": "pqsr",   "label": "pqsR",  "patterns": ["pqsR"]},
    ],
    "plasmid": [
        # IncP — broad-host-range (RP4-like); PlasmidFinder writes IncP1 and IncP-1 styles
        {"id": "incp1",  "label": "IncP-1",  "patterns": ["IncP1", "IncP-1"], "desc": "Broad-host-range (RP4-like)"},
        {"id": "incp2",  "label": "IncP-2",  "patterns": ["IncP2", "IncP-2"], "desc": "P. aeruginosa group"},
        {"id": "incp4",  "label": "IncP-4",  "patterns": ["IncP4", "IncP-4"]},
        {"id": "incp6",  "label": "IncP-6",  "patterns": ["IncP6", "IncP-6"], "desc": "Carbapenemase carrier"},
        {"id": "incp7",  "label": "IncP-7",  "patterns": ["IncP7", "IncP-7"], "desc": "P. aeruginosa-associated"},
        # IncQ — small broad-host-range
        {"id": "incq1",  "label": "IncQ1",   "patterns": ["IncQ1", "IncQ-1"]},
        {"id": "incq2",  "label": "IncQ2",   "patterns": ["IncQ2", "IncQ-2"], "desc": "Broad-host-range"},
        {"id": "incq3",  "label": "IncQ3",   "patterns": ["IncQ3", "IncQ-3"]},
        # Other groups seen in P. aeruginosa
        {"id": "incu",   "label": "IncU",    "patterns": ["IncU"], "desc": "P. aeruginosa-associated"},
        {"id": "incc",   "label": "IncC",    "patterns": ["IncC"], "desc": "IncA/C-like"},
        {"id": "incn",   "label": "IncN",    "patterns": ["IncN"], "desc": "incl. IncN5"},
        {"id": "incx",   "label": "IncX",    "patterns": ["IncX"]},
        {"id": "inci",   "label": "IncI",    "patterns": ["IncI"]},
        {"id": "incf",   "label": "IncF",    "patterns": ["IncF"]},
        {"id": "inch",   "label": "IncH",    "patterns": ["IncH"]},
        # Col-like small plasmids (top hits in this dataset)
        {"id": "colphad","label": "Col(pHAD28)", "patterns": ["Col(pHAD28)"]},
        {"id": "col440", "label": "Col440II",    "patterns": ["Col440"]},
        {"id": "colmg",  "label": "Col(MG828)",  "patterns": ["Col(MG828)"]},
        {"id": "colbs512","label": "Col(BS512)", "patterns": ["Col(BS512)", "ColBS512"]},
        {"id": "colpvc", "label": "ColpVC",     "patterns": ["ColpVC"]},
        {"id": "colrnai","label": "ColRNAI",    "patterns": ["ColRNAI"]},
        # Generic fallbacks
        {"id": "col",    "label": "Col (other)", "patterns": ["Col"]},
        {"id": "rep",    "label": "rep (untyped)", "patterns": ["rep"]},
    ],
}

# =========================================================================
# METADATA + TYPING LOADERS
# =========================================================================
META_FIELDS = ["country", "source", "host", "year", "region", "strain"]


def norm_acc(raw):
    s = (raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


def load_metadata(path: Path) -> dict:
    meta = {}
    if not path.exists():
        print(f"\u26a0\ufe0f  metadata.tsv not found at {path} \u2014 metadata columns will be empty")
        return meta
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            if not acc:
                continue
            rec = {c: (row.get(c) or "").strip() for c in META_FIELDS}
            rec["continent"] = derive_continent(rec["country"])
            meta[acc] = rec
    return meta


def load_typing(mlst_path: Path, past_path: Path):
    """acc -> ST (Pasteur MLST) and acc -> O-serotype (PAST). 'Not Assigned' = untyped."""
    st_map, o_map = {}, {}
    if mlst_path.exists():
        with open(mlst_path, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                acc = norm_acc(row.get("accession"))
                if acc and acc not in st_map:
                    st = clean_st(row.get("ST"))
                    # THE BETTER WAY: keep only well-formed ST\d+ — junk
                    # ("ND", "Not Assigned", ...) becomes "" and never
                    # pollutes filters or counts
                    st_map[acc] = st if re.fullmatch(r"ST\d+", st) else ""
    else:
        print("\u26a0\ufe0f  mlst_all.tsv not found \u2014 ST column will be empty")
    if past_path.exists():
        with open(past_path, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                acc = norm_acc(row.get("accession"))
                if acc and acc not in o_map:
                    o = clean_o(row.get("O_Serotype"))
                    o_map[acc] = o if re.fullmatch(r"O\d+", o) else ""
    else:
        print("\u26a0\ufe0f  past_all.tsv not found \u2014 O-antigen column will be empty")
    return st_map, o_map


# =========================================================================
# SAMPLE INDEX BUILDER (typing + metadata enriched)
# =========================================================================
def build_sample_index(all_tsv_path, headline_genes, meta, st_map, o_map):
    # Pattern \u2192 idx map. Match either exact family names ("ampR_mut") or
    # prefixes ("blaPDC-5"); longest pattern wins.
    compiled = []
    for idx, g in enumerate(headline_genes):
        for p in g["patterns"]:
            regex = re.compile(r"^" + re.escape(p), re.IGNORECASE)
            compiled.append((len(p), regex, idx))
    compiled.sort(key=lambda x: -x[0])

    samples_sets = defaultdict(set)
    gene_counts = Counter()
    unmatched = Counter()

    with open(all_tsv_path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            raw = (row.get("gene") or "").strip()
            if not raw:
                continue
            acc = (row.get("accession") or "").strip()
            if not acc:
                continue
            matched = None
            for _, regex, idx in compiled:
                if regex.match(raw):
                    matched = idx
                    break
            if matched is None:
                unmatched[raw] += 1
                continue
            samples_sets[acc].add(matched)
            gene_counts[matched] += 1

    # Enriched slim rows: [acc, [gene idx...], st, o, continent, country, source, host, year]
    rows = []
    for acc in sorted(samples_sets):
        info = meta.get(acc, {})
        rows.append([
            acc,
            sorted(samples_sets[acc]),
            st_map.get(acc, ""),
            o_map.get(acc, ""),
            info.get("continent") or "",
            info.get("country") or "",
            info.get("source") or "",
            info.get("host") or "",
            info.get("year") or "",
        ])
    total_samples = len(rows)

    genes_out = []
    for idx, g in enumerate(headline_genes):
        count = gene_counts[idx]
        prev = round(count / total_samples * 100, 2) if total_samples else 0
        genes_out.append({
            "id":          g["id"],
            "label":       g["label"],
            "patterns":    g["patterns"],
            "desc":        g.get("desc", ""),
            "num_genomes": count,
            "prev_pct":    prev,
        })
    return genes_out, rows, unmatched


def write_index(rows: list, index_base: str, data_dir: Path):
    """Chunked sample index (SAURUS v2 pattern) + manifest + stale cleanup."""
    data_dir.mkdir(parents=True, exist_ok=True)
    n_chunks = max(1, (len(rows) + CHUNK_SIZE - 1) // CHUNK_SIZE)
    total_bytes = 0
    for i in range(n_chunks):
        cf = data_dir / f"{index_base}.{i + 1:03d}.json"
        part = rows[i * CHUNK_SIZE:(i + 1) * CHUNK_SIZE]
        cf.write_text(
            json.dumps(part, ensure_ascii=False, separators=(",", ":")),
            encoding="utf-8",
        )
        total_bytes += cf.stat().st_size

    # Remove chunk files left over from a previous, larger run
    for f in data_dir.glob(f"{index_base}.*.json"):
        try:
            idx = int(f.name.split(".")[1])
        except (IndexError, ValueError):
            continue
        if idx > n_chunks:
            f.unlink()

    stale = data_dir / f"{index_base}.json"      # v1 single-file index
    if stale.exists():
        stale.unlink()

    (data_dir / f"{index_base}_manifest.json").write_text(
        json.dumps({"chunks": n_chunks, "total": len(rows)}),
        encoding="utf-8",
    )
    print(f"   Samples:            {n_chunks} chunk file(s), "
          f"{total_bytes / (1024 * 1024):.1f} MB total")


# =========================================================================
# FREQUENCY TABLE
# =========================================================================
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


def load_freq(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            gene = (row.get("gene") or "").strip()
            if not gene:
                continue
            try:
                ng = int(row.get("num_genomes", 0) or 0)
            except ValueError:
                ng = 0
            try:
                prev = float(row.get("prevalence_pct", 0) or 0)
            except ValueError:
                prev = 0.0
            try:
                occ = int(row.get("num_occurrences", 0) or 0)
            except ValueError:
                occ = 0
            rows.append({
                "gene": gene,
                "family": extract_family(gene),
                "num_genomes": ng,
                "prevalence": prev,
                "occurrences": occ,
            })
    return rows


# =========================================================================
# CSS — master-validated chassis (cyan per PSEUDA color law) + gene additions
# =========================================================================
CSS = """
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
.controls{background:var(--card);border-radius:12px;padding:16px 20px;box-shadow:0 2px 8px rgba(0,0,0,.04);border:1px solid var(--border);margin-bottom:20px;display:flex;flex-wrap:wrap;gap:12px;align-items:flex-end;}
.search-wrapper{position:relative;}
.search-wrapper input{width:100%;padding:10px 14px 10px 40px;border:2px solid var(--border);border-radius:8px;font-size:.95em;font-family:inherit;outline:none;transition:border .15s;}
.search-wrapper input:focus{border-color:var(--accent);box-shadow:0 0 0 3px __ACCENT__22;}
.search-wrapper::before{content:'🔍';position:absolute;left:14px;top:14px;font-size:14px;opacity:.6;}
/* v2: search tips are BIG and BOLD (ARGUS family standard) */
.search-hint{font-size:.88em;color:#334155;font-weight:700;margin-top:6px;padding-left:2px;line-height:1.6;}
.search-hint code{background:#ecfeff;color:#0e7490;font-weight:800;padding:1px 7px;border-radius:5px;font-size:.94em;border:1px solid #a5f3fc;font-family:'SF Mono',Monaco,monospace;}
.filter-label{display:flex;flex-direction:column;gap:4px;font-size:.78em;color:var(--muted);font-weight:600;text-transform:uppercase;letter-spacing:.3px;}
.filter-select{padding:9px 12px;border:2px solid var(--border);border-radius:8px;background:#fff;font-size:.9em;font-family:inherit;color:var(--text);min-width:140px;cursor:pointer;outline:none;transition:border .15s;}
.filter-select:focus{border-color:var(--accent);}
.filter-datalist{cursor:text;}
.filter-datalist::placeholder{color:#94a3b8;font-style:italic;}
.filter-year{min-width:100px;}
.filter-year::placeholder{color:#94a3b8;}
.filter-clear{padding:9px 14px;border:2px solid var(--border);border-radius:8px;background:#fff;font-family:inherit;font-size:.88em;font-weight:700;color:var(--muted);cursor:pointer;transition:all .15s;}
.filter-clear:hover:not(:disabled){border-color:var(--accent);color:var(--accent);}
.filter-clear:disabled{opacity:.45;cursor:not-allowed;}

/* ── Loading banner (chunked loading) ── */
.loading-banner{display:flex;align-items:center;gap:10px;background:#ecfeff;border:1px solid #a5f3fc;color:#155e75;border-radius:10px;padding:12px 18px;margin-bottom:14px;font-size:.9em;font-weight:600;}
.loading-banner .load-emoji{animation:loadpulse 1s ease-in-out infinite;}
@keyframes loadpulse{0%,100%{opacity:.4;}50%{opacity:1;}}
.loading-banner .load-progress{color:var(--accent-dark);font-weight:800;}
.loading-banner.done{display:none;}
.loading-banner.error{background:#fef2f2;border-color:#fecaca;color:#b91c1c;}
.loading-cell{text-align:center;color:var(--muted);padding:40px 20px !important;font-style:italic;}

/* ── Export bar ── */
.export-bar{display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin-left:auto;}
.scope-select{padding:8px 12px;border:2px solid var(--border);border-radius:8px;background:#fff;font-size:.88em;font-family:inherit;cursor:pointer;font-weight:600;color:var(--muted);}
.export-btn{padding:9px 16px;border:none;border-radius:8px;font-size:.88em;font-weight:600;cursor:pointer;transition:all .15s;color:#fff;background:var(--accent);font-family:inherit;}
.export-btn:hover{transform:translateY(-1px);box-shadow:0 4px 12px __ACCENT__55;}
.export-btn.secondary{background:#64748b;}
.sel-counter{padding:6px 12px;background:#cffafe;color:#155e75;border-radius:20px;font-size:.82em;font-weight:700;white-space:nowrap;}

/* ── Column panel ── */
.col-toggle-wrap{position:relative;}
.col-toggle-btn{padding:9px 14px;border:2px solid var(--border);border-radius:8px;background:#fff;font-family:inherit;font-size:.88em;font-weight:700;color:var(--muted);cursor:pointer;transition:all .15s;display:flex;align-items:center;gap:6px;}
.col-toggle-btn:hover{border-color:var(--accent);color:var(--accent);}
.col-panel{position:absolute;right:0;top:calc(100% + 6px);background:#fff;border:1px solid var(--border);border-radius:10px;box-shadow:0 10px 30px rgba(0,0,0,.12);padding:10px 14px;min-width:240px;max-height:400px;overflow-y:auto;z-index:50;display:none;}
.col-panel.open{display:block;}
.col-panel label{display:flex;align-items:center;gap:8px;padding:6px 4px;font-size:.88em;color:var(--text);cursor:pointer;border-radius:4px;}
.col-panel label:hover{background:#f8fafc;}
.col-panel input[type=checkbox]{cursor:pointer;accent-color:var(--accent);}
.col-panel-actions{display:flex;gap:8px;margin-bottom:8px;padding-bottom:8px;border-bottom:1px solid var(--border);}
.col-panel-actions button{flex:1;padding:6px 10px;border:1px solid var(--border);border-radius:6px;background:#fff;font-family:inherit;font-size:.82em;font-weight:700;color:var(--text);cursor:pointer;}
.col-panel-actions button:hover{border-color:var(--accent);color:var(--accent);}

/* ── Table ── */
.table-wrap{background:var(--card);border-radius:12px;border:1px solid var(--border);overflow:hidden;box-shadow:0 2px 8px rgba(0,0,0,.04);}
.table-scroll{max-height:70vh;overflow:auto;}
table{width:100%;border-collapse:collapse;font-size:.9em;}
thead th{background:#f1f5f9;padding:12px 14px;text-align:left;font-weight:700;color:#334155;font-size:.85em;text-transform:uppercase;letter-spacing:.3px;position:sticky;top:0;z-index:5;cursor:pointer;user-select:none;border-bottom:2px solid var(--border);white-space:nowrap;}
thead th:hover{background:#e2e8f0;}
thead th.sortable::after{content:' ⇅';opacity:.35;font-size:.85em;}
thead th.sorted-asc::after{content:' ▲';opacity:1;color:var(--accent);}
thead th.sorted-desc::after{content:' ▼';opacity:1;color:var(--accent);}
thead th.checkbox-col,tbody td.checkbox-col{width:40px;text-align:center;padding:8px;}
tbody td{padding:11px 14px;border-bottom:1px solid #f1f5f9;vertical-align:top;}
tbody tr:hover td{background:#fafbfc;}
tbody tr.selected td{background:#cffafe !important;}
.o-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#ede9fe;color:#5b21b6;font-weight:700;font-size:.85em;font-family:'SF Mono',Monaco,monospace;}
.continent-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#e0f2fe;color:#0369a1;font-weight:600;font-size:.85em;}
.cc-na{color:#94a3b8;font-style:italic;font-size:.9em;}
.acc-link{color:var(--navy);text-decoration:none;border-bottom:1px dotted #94a3b8;font-weight:700;font-family:'SF Mono',Monaco,monospace;font-size:.9em;}
.acc-link:hover{color:var(--accent-dark);border-bottom-color:var(--accent);}
.ext-link{color:#0e7490;text-decoration:none;border-bottom:1px dotted #94a3b8;font-weight:600;}
.ext-link:hover{color:var(--accent-dark);border-bottom-color:var(--accent);}
.cov-100{color:#059669;font-weight:700;}
.cov-high{color:#0891b2;font-weight:700;}
.cov-low{color:#dc2626;font-weight:700;}
.hits-multi{color:#059669;font-weight:800;}
.status-assigned{color:#15803d;font-weight:600;}
.status-missing{color:#b91c1c;font-weight:600;}
.o-clinical{display:inline-block;padding:3px 10px;border-radius:12px;background:linear-gradient(135deg,#8b5cf6 0%,#6d28d9 100%);color:#fff;font-weight:800;font-size:.85em;font-family:'SF Mono',Monaco,monospace;box-shadow:0 2px 6px rgba(139,92,246,.4);}
.st-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#cffafe;color:#155e75;font-weight:700;font-size:.85em;font-family:'SF Mono',Monaco,monospace;}
.st-hr{display:inline-block;padding:3px 10px;border-radius:12px;background:linear-gradient(135deg,#f59e0b 0%,#d97706 100%);color:#fff;font-weight:800;font-size:.85em;font-family:'SF Mono',Monaco,monospace;box-shadow:0 2px 6px rgba(245,158,11,.4);}
.ty-both{display:inline-block;padding:3px 10px;border-radius:12px;background:#d1fae5;color:#065f46;font-weight:700;font-size:.8em;}
.ty-part{display:inline-block;padding:3px 10px;border-radius:12px;background:#fef3c7;color:#92400e;font-weight:700;font-size:.8em;}
.ty-none{display:inline-block;padding:3px 10px;border-radius:12px;background:#fee2e2;color:#991b1b;font-weight:700;font-size:.8em;}
.conf-high{color:#059669;font-weight:700;}
.conf-medium{color:#d97706;font-weight:700;}
.conf-low{color:#dc2626;font-weight:700;}
.allele-profile{font-family:'SF Mono',Monaco,monospace;font-size:.82em;color:#475569;}
.stat-card.warn{background:rgba(245,158,11,.16);border-color:rgba(245,158,11,.45);}
.stat-card.warn .value{color:#fcd34d;}
.mono-cell{font-family:'SF Mono',Monaco,monospace;font-size:.82em;color:#475569;}
.country-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#dbeafe;color:#1e40af;font-weight:700;font-size:.85em;}
.source-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#cffafe;color:#155e75;font-weight:700;font-size:.85em;}
.year-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#d1fae5;color:#065f46;font-weight:700;font-size:.85em;font-family:'SF Mono',Monaco,monospace;}
.gcf-yes{display:inline-block;padding:3px 10px;border-radius:12px;background:#d1fae5;color:#065f46;font-weight:800;font-size:.82em;}
.qc-pass{color:#059669;font-weight:700;}
.qc-mid{color:#d97706;font-weight:700;}
.qc-fail{color:#dc2626;font-weight:700;}

/* ── Pagination ── */
.pagination{display:flex;gap:12px;align-items:center;justify-content:center;padding:14px 18px;background:#f8fafc;border-top:1px solid var(--border);font-size:.88em;flex-wrap:wrap;}
.pagination button{padding:7px 14px;border:1px solid var(--border);background:#fff;border-radius:6px;cursor:pointer;font-weight:600;color:var(--text);font-family:inherit;}
.pagination button:hover:not(:disabled){background:var(--accent);color:#fff;border-color:var(--accent);}
.pagination button:disabled{opacity:.4;cursor:not-allowed;}
.pagination .page-info{color:var(--muted);font-weight:600;}
.page-size-label{display:flex;align-items:center;gap:6px;font-size:.85em;color:var(--muted);font-weight:700;margin-left:auto;white-space:nowrap;}
.page-size-label select{padding:5px 8px;border:1px solid var(--border);border-radius:6px;background:#fff;font-family:inherit;font-size:1em;cursor:pointer;font-weight:700;color:var(--text);}
.empty-state{text-align:center;padding:60px 20px;color:var(--muted);}
.empty-state .icon{font-size:3em;opacity:.4;margin-bottom:12px;}

/* ── Note ── */
.note-block{background:#f0fdfa;border:1px solid #a5f3fc;border-radius:12px;padding:18px 22px;margin-top:24px;font-size:.9em;color:#155e75;}
.note-block h3{font-size:1em;margin-bottom:8px;color:#0e7490;}
.note-block p{margin:6px 0;}
.note-block code{background:#cffafe;padding:1px 6px;border-radius:4px;font-family:'SF Mono',Monaco,monospace;font-size:.88em;}
.note-block .cite{margin-top:10px;padding-top:10px;border-top:1px dashed #a5f3fc;}
.note-block .warn{background:#fffbeb;border:1px solid #fde68a;color:#78350f;border-radius:8px;padding:10px 14px;margin-top:10px;}
/* ── Tabs (Master Table / ST × O-Antigen) ── */
.tabs{display:flex;gap:6px;margin-bottom:18px;background:var(--card);padding:8px;border-radius:12px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);width:fit-content;}
.tab-btn{padding:10px 22px;border:none;border-radius:8px;background:transparent;color:var(--muted);font-size:.92em;font-weight:700;cursor:pointer;transition:all .15s;font-family:inherit;}
.tab-btn:hover{background:#f1f5f9;color:var(--text);}
.tab-btn.active{background:var(--accent);color:#fff;box-shadow:0 3px 10px __ACCENT__55;}
.tab-panel{display:none;}
.tab-panel.active{display:block;}

/* ── ST × O matrix ── */
.matrix-bar{display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin-bottom:14px;color:var(--muted);font-size:.9em;}
.matrix-bar select{padding:7px 10px;border:2px solid var(--border);border-radius:8px;background:#fff;font-family:inherit;font-weight:700;color:var(--text);}
.matrix-wrap{background:var(--card);border-radius:12px;border:1px solid var(--border);overflow:hidden;box-shadow:0 2px 8px rgba(0,0,0,.04);margin-bottom:24px;}
.matrix-wrap h3{padding:14px 18px;background:#f8fafc;color:#334155;border-bottom:1px solid var(--border);font-size:1.05em;font-weight:700;}
.matrix-scroll{max-height:70vh;overflow:auto;}
.matrix-wrap table{font-size:.85em;}
.matrix-wrap thead th{padding:10px 10px;font-size:.78em;text-align:center;cursor:default;}
.matrix-wrap thead th:first-child{text-align:left;}
.matrix-wrap tbody td{padding:7px 10px;text-align:center;}
.matrix-wrap tbody td:first-child{text-align:left;position:sticky;left:0;background:#fff;z-index:2;}
td.heat{cursor:pointer;font-family:'SF Mono',Monaco,monospace;font-weight:700;transition:outline .1s;}
td.heat:hover{outline:2px solid var(--accent);outline-offset:-2px;}
td.heat-zero{color:#e2e8f0;}
.pct-bar{height:6px;background:#e2e8f0;border-radius:3px;overflow:hidden;min-width:70px;margin-top:3px;}
.pct-fill{height:100%;background:var(--accent);}
.top-st-chip{display:inline-block;margin:2px 4px 2px 0;padding:2px 9px;border-radius:10px;background:#f1f5f9;color:#334155;font-size:.85em;font-weight:600;cursor:pointer;}
.top-st-chip:hover{background:#cffafe;color:#155e75;}
.top-st-chip b{font-family:'SF Mono',Monaco,monospace;}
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
.gene-picker{background:var(--card);border-radius:12px;border:1px solid var(--border);padding:20px;box-shadow:0 2px 8px rgba(0,0,0,.04);margin-bottom:18px;}
.picker-label{font-size:.82em;color:var(--muted);font-weight:700;text-transform:uppercase;letter-spacing:.5px;margin-bottom:10px;display:block;}
.chip-row{display:flex;flex-wrap:wrap;gap:6px;margin-bottom:16px;}
.gene-chip{padding:6px 14px;border-radius:16px;border:2px solid var(--border);background:#fff;color:var(--text);font-size:.85em;font-weight:700;cursor:pointer;transition:all .15s;font-family:'SF Mono',Monaco,monospace;}
.gene-chip:hover{border-color:var(--accent);color:var(--accent);}
.gene-chip.selected{background:var(--accent);border-color:var(--accent);color:#fff;box-shadow:0 3px 8px __ACCENT__55;}
.gene-chip.disabled{opacity:.4;cursor:not-allowed;background:#f1f5f9;}
.selected-bar{display:flex;align-items:center;gap:10px;padding:12px 16px;border-radius:10px;background:#f8fafc;border:1px solid var(--border);margin-bottom:14px;min-height:54px;flex-wrap:wrap;}
.selected-bar .label{font-size:.82em;color:var(--muted);font-weight:700;text-transform:uppercase;letter-spacing:.5px;}
.selected-gene{display:inline-flex;align-items:center;gap:6px;padding:6px 12px;border-radius:16px;background:var(--accent);color:#fff;font-size:.85em;font-weight:700;font-family:'SF Mono',Monaco,monospace;}
.selected-gene .remove{cursor:pointer;font-weight:900;padding:0 4px;opacity:.8;}
.selected-gene .remove:hover{opacity:1;}
.selected-empty{color:var(--muted);font-style:italic;font-size:.9em;}
.mode-toggle{display:flex;gap:2px;background:#f1f5f9;padding:4px;border-radius:8px;margin-left:auto;}
.mode-btn{padding:6px 16px;border:none;border-radius:6px;background:transparent;cursor:pointer;font-size:.85em;font-weight:700;color:var(--muted);font-family:inherit;transition:all .15s;}
.mode-btn.active{background:#fff;color:var(--accent);box-shadow:0 1px 3px rgba(0,0,0,.08);}
.result-bar{display:flex;align-items:center;justify-content:space-between;gap:12px;margin-bottom:14px;flex-wrap:wrap;}
.result-count{font-size:1.05em;font-weight:700;color:var(--text);}
.result-count strong{color:var(--accent);font-size:1.15em;}
.result-hint{color:var(--muted);font-size:.92em;}
.match-yes{color:#059669;font-weight:800;font-size:1.1em;text-align:center;}
.match-no{color:#cbd5e1;text-align:center;}
.meta-cell{font-size:.85em;color:#475569;}
.copy-btn{padding:4px 10px;font-size:.78em;font-weight:700;border-radius:6px;border:1px solid var(--border);background:#fff;cursor:pointer;font-family:inherit;color:var(--muted);transition:all .15s;}
.copy-btn:hover{border-color:var(--accent);color:var(--accent);}
.freq-controls{display:flex;gap:12px;margin-bottom:14px;flex-wrap:wrap;background:var(--card);padding:14px 18px;border-radius:12px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);}
.freq-controls input,.freq-controls select{padding:9px 12px;border:2px solid var(--border);border-radius:8px;font-size:.9em;font-family:inherit;color:var(--text);outline:none;}
.freq-controls input{flex:1;min-width:200px;}
.freq-controls input:focus,.freq-controls select:focus{border-color:var(--accent);}
.prev-bar-track{flex:1;height:10px;background:#f1f5f9;border-radius:5px;overflow:hidden;}
.prev-bar-fill{height:100%;background:linear-gradient(90deg,var(--accent) 0%,#155e75 100%);border-radius:5px;}
.prev-cell{display:flex;align-items:center;gap:10px;min-width:180px;}
.prev-value{font-weight:700;font-size:.88em;min-width:52px;text-align:right;}
.num-cell{font-family:'SF Mono',Monaco,monospace;font-weight:700;color:#334155;text-align:right;}
.gene-name{font-family:'SF Mono',Monaco,monospace;font-weight:700;color:var(--text);}
.family-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#f1f5f9;color:#475569;font-family:'SF Mono',Monaco,monospace;font-weight:700;font-size:.78em;}
.host-cell{font-family:'SF Mono',Monaco,monospace;font-size:.82em;color:#475569;}
.about-content{background:var(--card);border-radius:12px;padding:30px 36px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);max-width:900px;}
.about-content h2{color:var(--navy);margin-bottom:14px;font-size:1.5em;border-bottom:3px solid var(--accent);padding-bottom:10px;display:inline-block;}
.about-content h3{color:#334155;margin:24px 0 10px;font-size:1.1em;}
.about-content p{margin-bottom:12px;color:#475569;}
.about-content ul,.about-content ol{padding-left:24px;margin-bottom:14px;}
.about-content li{margin-bottom:6px;color:#475569;}
.about-content code{background:#f1f5f9;padding:2px 6px;border-radius:4px;font-size:.9em;font-family:'SF Mono',Monaco,monospace;}
.about-content a{color:var(--accent);text-decoration:none;font-weight:600;}
"""


JS = r"""
// =========================================================================
// PSEUDA __DB_KEY__ gene retrieval — v2 (chunked SAURUS/Master chassis)
// =========================================================================
const GENE_META = __GENE_META__;
const FREQ_DATA = __FREQ_DATA__;
const MANIFEST_URL = 'data/__DB_KEY___samples_manifest.json';
function chunkUrl(i) {
    return 'data/__DB_KEY___samples.' + String(i).padStart(3, '0') + '.json';
}
const HIGH_RISK = new Set(__HIGH_RISK__);
const CLINICAL_OS = new Set(__CLINICAL_OS__);
const GENERATED_AT = '__GENERATED_AT__';
const DB_KEY = '__DB_KEY__';
const NOUN = '__NOUN__';
const NOUN_PL = '__NOUN_PL__';
const MAX_GENES = 5;

let ALL = [];
let filtered = [];
let selected = [];
let matchMode = 'ANY';
let currentPage = 1;
let pageSize = 100;
let dataLoaded = false;
const GENE_IDX = {};
GENE_META.forEach((g, i) => { GENE_IDX[g.id] = i; });

// NCBI Datasets links (same scheme as the MLST / PAST / Master pages)
const NCBI_URLS = {
    accession: 'https://www.ncbi.nlm.nih.gov/datasets/genome/',
};
function ncbiLink(v, base) {
    const s = v == null ? '' : String(v).trim();
    if (!s || s === '—' || s.toLowerCase() === 'na') return '<span class="cc-na">—</span>';
    return '<a class="acc-link" target="_blank" rel="noopener" href="' +
        base + encodeURIComponent(s) + '">' + esc(s) + '</a>';
}

const tbody = document.getElementById('table-body');
const thead = document.getElementById('table-head');
const searchInput = document.getElementById('search');
const paginationEl = document.getElementById('pagination');
const resultCount = document.getElementById('result-count');
const selectedBar = document.getElementById('selected-bar');
const chipRow = document.getElementById('chip-row');
const loadingBanner = document.getElementById('loading-banner');

function esc(s) {
    return String(s ?? '')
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

function setProgress(loaded, total) {
    document.getElementById('load-progress').textContent =
        loaded.toLocaleString() + ' / ' + total.toLocaleString() + ' rows';
}

function loadingDone() {
    loadingBanner.classList.add('done');
    dataLoaded = true;
}

function loadFail(what, err) {
    const msg = err && err.message ? err.message : String(err);
    loadingBanner.classList.remove('done');
    loadingBanner.classList.add('error');
    loadingBanner.innerHTML = '⚠️ Failed to load ' + esc(what) + ': '
        + esc(msg) + ' — refresh to retry.';
    tbody.innerHTML = '';
}

// Sample rows are slim arrays:
//   [acc, [gene idx...], st, o, continent, country, source, host, year]
function rowRec(arr) {
    return {
        a: arr[0],
        g: new Set(arr[1] || []),
        st: arr[2] || '',
        o: arr[3] || '',
        ct: arr[4] || '',
        c: arr[5] || '',
        s: arr[6] || '',
        h: arr[7] || '',
        y: arr[8] || '',
    };
}

// ---------- FILTER OPTIONS (computed client-side from loaded rows) ---------
function populateFilters() {
    const stVals = new Set(), oVals = new Set(), ctVals = new Set(), hVals = new Set();
    const cCount = new Map(), sCount = new Map();
    for (const r of ALL) {
        if (r.st) stVals.add(r.st);
        if (r.o) oVals.add(r.o);
        if (r.ct) ctVals.add(r.ct);
        if (r.h) hVals.add(r.h);
        if (r.c) cCount.set(r.c, (cCount.get(r.c) || 0) + 1);
        if (r.s) sCount.set(r.s, (sCount.get(r.s) || 0) + 1);
    }
    const numSort = re => (a, b) => {
        const ma = String(a).match(re), mb = String(b).match(re);
        const na = ma ? parseInt(ma[1], 10) : NaN;
        const nb = mb ? parseInt(mb[1], 10) : NaN;
        if (!isNaN(na) && !isNaN(nb)) return na - nb;
        return String(a).localeCompare(String(b));
    };
    document.getElementById('dl-st').innerHTML = [...stVals].sort(numSort(/^ST(\d+)$/))
        .map(v => '<option value="' + esc(v) + '"></option>').join('');
    document.getElementById('dl-h').innerHTML = [...hVals].sort()
        .map(v => '<option value="' + esc(v) + '"></option>').join('');
    const oOpts = [...oVals].sort(numSort(/^O(\d+)$/))
        .map(v => '<option value="' + esc(v) + '">' + esc(v) + '</option>').join('');
    const ctOpts = [...ctVals].sort()
        .map(v => '<option value="' + esc(v) + '">' + esc(v) + '</option>').join('');
    const byCount = m => [...m.entries()]
        .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]));
    const cOpts = byCount(cCount)
        .map(([k, n]) => '<option value="' + esc(k) + '">' + esc(k) + ' (' + n.toLocaleString() + ')</option>').join('');
    const sOpts = byCount(sCount)
        .map(([k, n]) => '<option value="' + esc(k) + '">' + esc(k) + ' (' + n.toLocaleString() + ')</option>').join('');
    document.getElementById('flt-o').innerHTML = '<option value="">All O-types</option>' + oOpts;
    document.getElementById('flt-ct').innerHTML = '<option value="">All continents</option>' + ctOpts;
    document.getElementById('flt-c').innerHTML = '<option value="">All countries</option>' + cOpts;
    document.getElementById('flt-s').innerHTML = '<option value="">All sources</option>' + sOpts;
}

// ---------- BOOLEAN SEARCH (master machinery, gene-page haystack) ----------
function tokPositive(row, tok) {
    if (/^st\d+$/.test(tok)) {
        return String(row.st ?? '').toLowerCase() === tok;
    }
    if (/^o\d+$/.test(tok)) {
        return String(row.o ?? '').toLowerCase() === tok;
    }
    for (const k of ['a', 'st', 'o', 'ct', 'c', 's', 'h', 'y']) {
        if (String(row[k] ?? '').toLowerCase().includes(tok)) return true;
    }
    return false;
}
function tokMatch(row, tok) {
    if (tok.startsWith('-') && tok.length > 1) return !tokPositive(row, tok.slice(1));
    return tokPositive(row, tok);
}
function groupMatches(row, group) {
    const toks = group.trim().split(/\s+/).filter(Boolean);
    if (!toks.length) return true;
    return toks.every(t => tokMatch(row, t));
}
function rowMatches(row, term) {
    if (!term) return true;
    const groups = term.toLowerCase().trim().split(/\s+or\s+/);
    return groups.some(g => groupMatches(row, g));
}

function applyFilters() {
    if (!dataLoaded) return;
    const term = searchInput.value.trim();
    const activeFilters = {};
    document.querySelectorAll('.filter-select[data-filter-key]').forEach(sel => {
        const key = sel.dataset.filterKey;
        const raw = (sel.value || '').trim();
        if (!raw) return;
        // Datalist inputs only apply on an exact option match, so partial
        // typing never empties the table
        if (sel.classList.contains('filter-datalist')) {
            const dl = document.getElementById('dl-' + key);
            const valid = dl ? Array.from(dl.options).some(o => o.value === raw) : true;
            if (!valid) return;
        }
        activeFilters[key] = raw;
    });
    const yFrom = parseInt(document.getElementById('year-from').value, 10);
    const yTo = parseInt(document.getElementById('year-to').value, 10);
    const hasRange = !isNaN(yFrom) || !isNaN(yTo);

    filtered = ALL.filter(row => {
        if (!rowMatches(row, term)) return false;
        if (hasRange) {
            const y = parseInt(String(row.y || ''), 10);
            if (isNaN(y)) return false;
            if (!isNaN(yFrom) && y < yFrom) return false;
            if (!isNaN(yTo) && y > yTo) return false;
        }
        for (const key of Object.keys(activeFilters)) {
            if (String(row[key] ?? '') !== activeFilters[key]) return false;
        }
        // Gene layer: skipped entirely when no chips are selected
        // (pure metadata retrieval), ANY/ALL otherwise
        if (selected.length) {
            const flags = selected.map(id => row.g.has(GENE_IDX[id]));
            const ok = matchMode === 'ANY' ? flags.some(x => x) : flags.every(x => x);
            if (!ok) return false;
        }
        return true;
    });
    currentPage = 1;
    renderHead();
    renderBody();
    renderPagination();
    const clr = document.getElementById('filter-clear');
    if (clr) clr.disabled = !(term || Object.keys(activeFilters).length || hasRange);
}

// ---------- TABLE ----------
function renderHead() {
    const cols = ['Accession'];
    for (const id of selected) {
        const g = GENE_META.find(x => x.id === id);
        cols.push(g ? g.label : id);
    }
    cols.push('ST', 'O-Antigen', 'Continent', 'Country', 'Source', 'Host', 'Year', 'Copy');
    let html = '<tr>';
    for (const c of cols) html += '<th>' + esc(c) + '</th>';
    html += '</tr>';
    thead.innerHTML = html;
}

function pill(cls, text, title) {
    return '<span class="' + cls + '"' +
        (title ? ' title="' + esc(title) + '"' : '') + '>' + esc(text) + '</span>';
}

function renderBody() {
    if (filtered.length === 0) {
        tbody.innerHTML = '<tr><td colspan="15"><div class="empty-state"><div class="icon">🔍</div>' +
            '<div>No samples match your criteria</div></div></td></tr>';
        resultCount.innerHTML = '<span class="result-hint">0 samples match</span>';
        paginationEl.innerHTML = '';
        document.querySelectorAll('.export-btn').forEach(b => b.disabled = true);
        return;
    }
    const totalPages = Math.max(1, Math.ceil(filtered.length / pageSize));
    if (currentPage > totalPages) currentPage = totalPages;
    const start = (currentPage - 1) * pageSize;
    const slice = filtered.slice(start, start + pageSize);
    tbody.innerHTML = slice.map(r => {
        let cells = '<td class="accession-cell">' + ncbiLink(r.a, NCBI_URLS.accession) + '</td>';
        for (const id of selected) {
            const ok = r.g.has(GENE_IDX[id]);
            cells += '<td class="' + (ok ? 'match-yes' : 'match-no') + '">' + (ok ? '✓' : '·') + '</td>';
        }
        cells += '<td>' + (r.st
            ? pill(HIGH_RISK.has(r.st) ? 'st-pill st-hr' : 'st-pill', r.st,
                   HIGH_RISK.has(r.st) ? 'High-risk MDR clone' : '')
            : '<span class="cc-na">—</span>') + '</td>';
        cells += '<td>' + (r.o
            ? pill(CLINICAL_OS.has(r.o) ? 'o-pill o-clinical' : 'o-pill', r.o,
                   CLINICAL_OS.has(r.o) ? 'Clinically dominant serotype' : '')
            : '<span class="cc-na">—</span>') + '</td>';
        cells += '<td>' + (r.ct ? pill('continent-pill', r.ct) : '<span class="cc-na">—</span>') + '</td>';
        cells += '<td>' + (r.c ? pill('country-pill', r.c) : '<span class="cc-na">—</span>') + '</td>';
        cells += '<td>' + (r.s ? pill('source-pill', r.s) : '<span class="cc-na">—</span>') + '</td>';
        cells += '<td class="host-cell">' + esc(r.h || '—') + '</td>';
        cells += '<td>' + (r.y ? pill('year-pill', r.y) : '<span class="cc-na">—</span>') + '</td>';
        cells += '<td><button class="copy-btn" data-acc="' + esc(r.a) + '">📋</button></td>';
        return '<tr>' + cells + '</tr>';
    }).join('');
    tbody.querySelectorAll('.copy-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            navigator.clipboard.writeText(btn.dataset.acc);
            const old = btn.textContent;
            btn.textContent = '✓';
            setTimeout(() => { btn.textContent = old; }, 1200);
        });
    });
    resultCount.innerHTML = '<strong>' + filtered.length.toLocaleString() + '</strong> sample' +
        (filtered.length === 1 ? '' : 's') + ' match';
    document.querySelectorAll('.export-btn').forEach(b => b.disabled = false);
}

function renderPagination() {
    const totalPages = Math.max(1, Math.ceil(filtered.length / pageSize));
    paginationEl.innerHTML =
        '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>← Prev</button>'
        + '<span class="page-info">Page ' + currentPage + ' / ' + totalPages
        + ' · ' + filtered.length.toLocaleString() + ' rows</span>'
        + '<button id="next-page"' + (currentPage === totalPages ? ' disabled' : '') + '>Next →</button>'
        + '<label class="page-size-label">Show '
        + '<select id="page-size" aria-label="Rows per page">'
        + '<option value="20"' + (pageSize === 20 ? ' selected' : '') + '>20</option>'
        + '<option value="50"' + (pageSize === 50 ? ' selected' : '') + '>50</option>'
        + '<option value="100"' + (pageSize === 100 ? ' selected' : '') + '>100</option>'
        + '<option value="500"' + (pageSize === 500 ? ' selected' : '') + '>500</option>'
        + '</select> per page</label>';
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

// ---------- GENE CHIPS + SELECTED BAR ----------
function renderChips() {
    chipRow.innerHTML = GENE_META.map(g => {
        const isSel = selected.includes(g.id);
        const isDisabled = !isSel && selected.length >= MAX_GENES;
        const cls = 'gene-chip' + (isSel ? ' selected' : '') + (isDisabled ? ' disabled' : '');
        const desc = g.desc ? ' — ' + g.desc : '';
        return '<button class="' + cls + '" data-gene="' + g.id + '" title="' +
            esc(g.label + desc + ' — ' + g.prev_pct + '% of samples') + '">' + esc(g.label) + '</button>';
    }).join('');
    chipRow.querySelectorAll('.gene-chip').forEach(btn => {
        btn.addEventListener('click', () => {
            const id = btn.dataset.gene;
            if (selected.includes(id)) {
                selected = selected.filter(x => x !== id);
            } else if (selected.length < MAX_GENES) {
                selected.push(id);
            }
            renderSelectedBar(); renderChips(); applyFilters();
        });
    });
}

function renderSelectedBar() {
    if (selected.length === 0) {
        selectedBar.innerHTML = '<span class="label">Selected ' + NOUN_PL + '</span>' +
            '<span class="selected-empty">Pick up to ' + MAX_GENES + ' ' + NOUN_PL +
            ' — or leave empty for pure metadata retrieval</span>';
        return;
    }
    const chips = selected.map(id => {
        const g = GENE_META.find(x => x.id === id);
        return '<span class="selected-gene">' + esc(g.label) +
            '<span class="remove" data-id="' + id + '">×</span></span>';
    }).join('');
    selectedBar.innerHTML = '<span class="label">Selected ' + NOUN_PL + '</span>' + chips +
        '<div class="mode-toggle">' +
        '<button class="mode-btn ' + (matchMode === 'ANY' ? 'active' : '') + '" data-mode="ANY">Match ANY</button>' +
        '<button class="mode-btn ' + (matchMode === 'ALL' ? 'active' : '') + '" data-mode="ALL">Match ALL</button>' +
        '</div>';
    selectedBar.querySelectorAll('.remove').forEach(el => {
        el.addEventListener('click', () => {
            selected = selected.filter(x => x !== el.dataset.id);
            renderSelectedBar(); renderChips(); applyFilters();
        });
    });
    selectedBar.querySelectorAll('.mode-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            matchMode = btn.dataset.mode;
            renderSelectedBar(); applyFilters();
        });
    });
}

// ---------- EXPORTS (TSV / CSV / JSON / accessions) ----------
document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        if (filtered.length === 0) return;
        const fmt = btn.dataset.fmt;
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'pseuda_' + DB_KEY +
            (selected.length ? '_' + selected.join('_') : '_all') + '_' + stamp;
        if (fmt === 'accessions') {
            download(base + '_accessions.txt',
                filtered.map(r => r.a).join('\n') + '\n', 'text/plain');
            return;
        }
        const geneLabels = selected.map(id => GENE_META.find(x => x.id === id).label);
        const header = ['Accession', ...geneLabels,
            'ST', 'O-Antigen', 'Continent', 'Country', 'Source', 'Host', 'Year'];
        if (fmt === 'tsv' || fmt === 'csv') {
            const sep = fmt === 'tsv' ? '\t' : ',';
            const q = fmt === 'csv';
            const lines = [header.map(h => q ? '"' + h + '"' : h).join(sep)];
            for (const r of filtered) {
                const vals = [r.a,
                    ...selected.map(id => r.g.has(GENE_IDX[id]) ? '1' : '0'),
                    r.st, r.o, r.ct, r.c, r.s, r.h, r.y];
                lines.push(vals.map(v => {
                    const s = String(v ?? '');
                    return q ? '"' + s.replace(/"/g, '""') + '"' : s;
                }).join(sep));
            }
            download(base + '.' + fmt, lines.join('\n'),
                fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
        } else if (fmt === 'json') {
            const out = filtered.map(r => {
                const o = { accession: r.a };
                selected.forEach(id => {
                    o[GENE_META.find(x => x.id === id).label] = r.g.has(GENE_IDX[id]);
                });
                o.st = r.st; o.o_antigen = r.o; o.continent = r.ct;
                o.country = r.c; o.source = r.s; o.host = r.h; o.year = r.y;
                return o;
            });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        }
    });
});

// ---------- FILTER WIRING (shells are static in the HTML) ----------
let _searchTimer;
searchInput.addEventListener('input', () => {
    clearTimeout(_searchTimer);
    _searchTimer = setTimeout(applyFilters, 200);
});
document.querySelectorAll('.filter-select[data-filter-key]').forEach(sel => {
    sel.addEventListener('change', applyFilters);
});
['year-from', 'year-to'].forEach(id => {
    document.getElementById(id).addEventListener('change', applyFilters);
});
document.getElementById('filter-clear').addEventListener('click', () => {
    searchInput.value = '';
    document.querySelectorAll('.filter-select[data-filter-key]').forEach(sel => { sel.value = ''; });
    document.getElementById('year-from').value = '';
    document.getElementById('year-to').value = '';
    applyFilters();
});

// ---------- FREQUENCY TABLE ----------
let freqSortKey = 'prevalence', freqSortAsc = false;
function freqApplySort() {
    FREQ_DATA.sort((a, b) => {
        const av = a[freqSortKey], bv = b[freqSortKey];
        if (typeof av === 'number' && typeof bv === 'number') {
            return freqSortAsc ? av - bv : bv - av;
        }
        return freqSortAsc ? String(av).localeCompare(String(bv)) : String(bv).localeCompare(String(av));
    });
}
function freqRender() {
    const term = (document.getElementById('freq-search').value || '').toLowerCase();
    const family = document.getElementById('freq-family').value;
    const minPrev = parseFloat(document.getElementById('freq-min-prev').value) || 0;
    const rows = FREQ_DATA.filter(r => {
        if (term && !(r.gene.toLowerCase().includes(term) || r.family.toLowerCase().includes(term))) return false;
        if (family && r.family !== family) return false;
        if (r.prevalence < minPrev) return false;
        return true;
    });
    freqApplySort();
    const tbody2 = document.getElementById('freq-body');
    const thead2 = document.getElementById('freq-head');
    const cols = [
        { key: 'gene', label: 'Gene' },
        { key: 'family', label: 'Family' },
        { key: 'num_genomes', label: 'Genomes' },
        { key: 'prevalence', label: 'Prevalence' },
        { key: 'occurrences', label: 'Occurrences' },
    ];
    thead2.innerHTML = '<tr>' + cols.map(c => {
        const cls = freqSortKey === c.key ? (freqSortAsc ? 'sorted-asc' : 'sorted-desc') : '';
        return '<th class="sortable ' + cls + '" data-fkey="' + c.key + '">' + c.label + '</th>';
    }).join('') + '</tr>';
    thead2.querySelectorAll('th.sortable').forEach(th => {
        th.addEventListener('click', () => {
            const k = th.dataset.fkey;
            if (freqSortKey === k) freqSortAsc = !freqSortAsc;
            else { freqSortKey = k; freqSortAsc = false; }
            freqRender();
        });
    });
    if (rows.length === 0) {
        tbody2.innerHTML = '<tr><td colspan="5"><div class="empty-state"><div class="icon">🔍</div><div>No ' + NOUN_PL + ' match</div></div></td></tr>';
        return;
    }
    tbody2.innerHTML = rows.slice(0, 1000).map(r => {
        const barWidth = Math.max(1, Math.min(100, r.prevalence));
        const color = r.prevalence >= 50 ? '#991b1b' : (r.prevalence >= 10 ? '#b45309' : '#64748b');
        return '<tr>' +
            '<td><span class="gene-name">' + esc(r.gene) + '</span></td>' +
            '<td><span class="family-pill">' + esc(r.family) + '</span></td>' +
            '<td class="num-cell">' + r.num_genomes.toLocaleString() + '</td>' +
            '<td><div class="prev-cell">' +
                '<div class="prev-bar-track"><div class="prev-bar-fill" style="width:' + barWidth + '%;"></div></div>' +
                '<span class="prev-value" style="color:' + color + '">' + r.prevalence.toFixed(1) + '%</span>' +
            '</div></td>' +
            '<td class="num-cell">' + r.occurrences.toLocaleString() + '</td>' +
            '</tr>';
    }).join('');
}

// ---------- TABS ----------
document.querySelectorAll('.tab-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
        document.querySelectorAll('.tab-panel').forEach(p => p.classList.remove('active'));
        btn.classList.add('active');
        document.getElementById('tab-' + btn.dataset.tab).classList.add('active');
        if (btn.dataset.tab === 'freq') freqRender();
    });
});

['freq-search', 'freq-family', 'freq-min-prev'].forEach(id => {
    const el = document.getElementById(id);
    if (!el) return;
    el.addEventListener('input', () => { clearTimeout(window._ft); window._ft = setTimeout(freqRender, 200); });
    el.addEventListener('change', freqRender);
});

// ---------- INIT (chunked SAURUS v2 pattern) ----------
async function init() {
    let man;
    try {
        const r = await fetch(MANIFEST_URL);
        if (!r.ok) throw new Error('HTTP ' + r.status);
        man = await r.json();
    } catch (e) {
        loadFail('manifest (data/' + DB_KEY + '_samples_manifest.json)', e);
        return;
    }
    for (let ci = 1; ci <= man.chunks; ci++) {
        try {
            const r = await fetch(chunkUrl(ci));
            if (!r.ok) throw new Error('HTTP ' + r.status);
            ALL = ALL.concat((await r.json()).map(rowRec));
        } catch (e) {
            loadFail('chunk ' + ci + ' of ' + man.chunks, e);
            return;
        }
        setProgress(ALL.length, man.total);
        loadingDone();
        populateFilters();
        renderHead();
        applyFilters();
    }
    console.info('PSEUDA ' + DB_KEY.toUpperCase() + ' GENE PAGE: ' + ALL.length.toLocaleString()
        + ' samples loaded in ' + man.chunks + ' chunk(s)');
}

// generated-at (null-guarded)
const gaEl = document.getElementById('generated-at');
if (gaEl) gaEl.textContent = GENERATED_AT;

renderChips();
renderSelectedBar();
renderHead();
applyFilters();
freqRender();
init();

"""


HTML_DOC = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>__TITLE__ — PSEUDA</title>
<style>__CSS__</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="../index.html">
        <span class="brand-emoji">💧</span>
        <span class="brand-text">
            <span class="brand-name">PSEUDA</span>
            <span class="brand-tagline">Pseudomonas aeruginosa Surveillance, Epidemiology &amp; Unified Data Atlas</span>
        </span>
    </a>
    <div class="links">
        <a href="../index.html">Home</a>
        <a href="../pages/mlst.html">MLST</a>
        <a href="../pages/past.html">PAST</a>
        <a href="../pages/master.html">MASTER</a>
        <a href="../pages/amr.html"__ACTIVE_AMR__>AMR</a>
        <a href="../pages/vir.html"__ACTIVE_VIR__>Virulence</a>
        <a href="../pages/plasmid.html"__ACTIVE_PLASMID__>Plasmids</a>
        <a href="../trends.html">Trends</a>
        <a href="../compare.html">Compare</a>
        <a href="../geography.html">Geography</a>
        <a href="../statistics.html">Statistics</a>
        <a href="../lineages.html">Lineages</a>
        <a href="../downloads.html">Downloads</a>
        <a href="../manual.html">CLI Manual</a>
        <a href="../about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="eyebrow">__ICON__ __SHORT_NAME__ VIEW</div>
        <h1>__TITLE__</h1>
        <div class="subtitle">__SUBTITLE__</div>
    </div>
</header>

<main>
    <details class="howto">
        <summary>📖 How to read this page</summary>
        <div class="howto-body">
            <ul>
                <li><strong>Pick __NOUN_PL__ with the chips</strong> — up to 5. <strong>Match ANY</strong>
                    keeps samples carrying at least one selected __NOUN__; <strong>Match ALL</strong>
                    keeps only samples carrying every selected __NOUN__. Leave all chips empty to
                    retrieve by metadata alone (ST, O-antigen, continent, country, source, host, year).</li>
                <li><strong>Compound queries</strong> are the point: set <strong>ST235</strong>,
                    <strong>O11</strong>, year <strong>2015</strong>, source <strong>urinary</strong>,
                    then click the <code>exoS</code>-style chip — the table narrows on every keystroke
                    and each filter change.</li>
                <li><strong>Search like a pro</strong> — the box supports booleans:
                    <code>st235</code> for an exact ST · <code>o6 or o11</code> for either serotype ·
                    <code>-st235</code> to exclude · <code>st235 o6 2015 urinary</code> to combine
                    terms (space = AND, <code> or </code> = OR). The haystack covers accession, ST,
                    O-antigen, continent, country, source, host and year.</li>
                <li><strong>Amber ST pills</strong> mark the high-risk MDR clones (ST235, ST111, ST175,
                    ST244, ST357); <strong>filled O pills</strong> mark the clinically dominant
                    serotypes O6 and O11. Every export (TSV, CSV, JSON, 🧬 Accessions) follows your
                    current filters and gene selection.</li>
                <li><strong>Every accession is a link</strong> — click one to open the genome in
                    the NCBI Datasets browser (assembly viewer, BioSample, download options).</li>
                <li><strong>Downloading genomes</strong> — save the 🧬 Accessions export as
                    <code>list.txt</code>, then run
                    <code>datasets download genome accession --inputfile list.txt</code>.</li>
            </ul>
        </div>
    </details>

    <div class="tabs">
        <button class="tab-btn active" data-tab="search">🔎 __SHORT_NAME__ Search</button>
        <button class="tab-btn" data-tab="freq">📊 All __NOUN_PL_TITLE__</button>
        <button class="tab-btn" data-tab="about">ℹ️ About</button>
    </div>

    <div class="tab-panel active" id="tab-search">

    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="search" placeholder="Search accession, ST, O-type, country, host, year… booleans welcome!">
            </div>
            <div class="search-hint">
                Try: <code>st235 o6 2015 urinary</code> compound query &nbsp;·&nbsp; <code>o6 or o11</code> either serotype &nbsp;·&nbsp; <code>-st235</code> exclude &nbsp;·&nbsp; space = AND
            </div>
        </div>
        <label class="filter-label">
            <span>ST</span>
            <input type="text" id="flt-st" class="filter-select filter-datalist" list="dl-st"
                   data-filter-key="st" placeholder="e.g. ST235" autocomplete="off">
            <datalist id="dl-st"></datalist>
        </label>
        <label class="filter-label">
            <span>O-Antigen</span>
            <select id="flt-o" class="filter-select" data-filter-key="o">
                <option value="">All</option>
            </select>
        </label>
        <label class="filter-label">
            <span>Continent</span>
            <select id="flt-ct" class="filter-select" data-filter-key="ct">
                <option value="">All</option>
            </select>
        </label>
        <label class="filter-label">
            <span>Country</span>
            <select id="flt-c" class="filter-select" data-filter-key="c">
                <option value="">All</option>
            </select>
        </label>
        <label class="filter-label">
            <span>Source</span>
            <select id="flt-s" class="filter-select" data-filter-key="s">
                <option value="">All</option>
            </select>
        </label>
        <label class="filter-label">
            <span>Host</span>
            <input type="text" id="flt-h" class="filter-select filter-datalist" list="dl-h"
                   data-filter-key="h" placeholder="e.g. Human" autocomplete="off">
            <datalist id="dl-h"></datalist>
        </label>
        <label class="filter-label">
            <span>Year from</span>
            <input type="number" id="year-from" class="filter-select filter-year"
                   placeholder="From" min="0" max="2100" autocomplete="off">
        </label>
        <label class="filter-label">
            <span>Year to</span>
            <input type="number" id="year-to" class="filter-select filter-year"
                   placeholder="To" min="0" max="2100" autocomplete="off">
        </label>
        <div class="export-bar">
            <button class="export-btn" data-fmt="tsv">⬇ TSV</button>
            <button class="export-btn" data-fmt="csv">⬇ CSV</button>
            <button class="export-btn" data-fmt="json">⬇ JSON</button>
            <button class="export-btn secondary" data-fmt="accessions">🧬 Accessions</button>
            <button class="filter-clear" id="filter-clear">✕ Clear</button>
        </div>
    </div>

    <div class="gene-picker">
        <span class="picker-label">Quick pick — click up to 5 __NOUN_PL__ to add the gene layer</span>
        <div class="chip-row" id="chip-row"></div>
    </div>

    <div class="selected-bar" id="selected-bar"></div>

    <div class="result-bar">
        <div class="result-count" id="result-count"><span class="result-hint">Loading samples…</span></div>
        <div class="result-hint">No __NOUN_PL__ selected = pure metadata retrieval · chips add the gene layer</div>
    </div>

    <div class="loading-banner" id="loading-banner">
        <span class="load-emoji">⏳</span>
        <span>Loading sample index…</span>
        <span class="load-progress" id="load-progress"></span>
    </div>

    <div class="table-wrap">
        <div class="table-scroll">
            <table>
                <thead id="table-head"></thead>
                <tbody id="table-body">
                    <tr><td colspan="15" class="loading-cell">Loading samples…</td></tr>
                </tbody>
            </table>
        </div>
        <div class="pagination" id="pagination"></div>
    </div>

    </div>

    <div class="tab-panel" id="tab-freq">
        <div class="freq-controls">
            <input type="text" id="freq-search" placeholder="🔍 Search gene name or family...">
            <select id="freq-family"><option value="">All families</option>__FAMILY_OPTIONS__</select>
            <input type="number" id="freq-min-prev" value="0" min="0" max="100" step="1"
                   style="width:130px;" placeholder="Min prevalence %">
        </div>
        <div class="table-wrap">
            <div class="table-scroll">
                <table><thead id="freq-head"></thead><tbody id="freq-body"></tbody></table>
            </div>
        </div>
    </div>

    <div class="tab-panel" id="tab-about">
        <div class="about-content">
            <h2>About this dataset</h2><!-- helpfix-v1 -->
            <p>This page joins <strong>__SHORT_NAME__</strong> __NOUN__ calls with
            <strong>Pasteur MLST</strong> sequence types,
            <strong>PAST</strong> O-antigen serotypes and full collection metadata.
            Step-by-step usage lives in the <strong>📖 How to read this page</strong>
            panel above the table.</p>

            <h3>Data source</h3>
            <p>__SHORT_NAME__ presence is derived from <strong>PseudoScope v1.3.0</strong> running:</p>
            <ul>
                __DATA_SOURCE_LIS__
            </ul>

            <h3>Hit filter</h3>
            <p>__ABOUT_FILTER__</p>

            <h3>How to use it</h3><!-- helpfix-v1 -->
            <p>Click <strong>🧬 Accessions</strong> to download the matching accession
            list, then feed it to <code>datasets download genome accession --inputfile list.txt</code>.
            The chip logic and filters are covered in the <strong>📖 How to read this
            page</strong> panel above the table.</p>
            <h3>Cite</h3>
            <ul>
                <li>Beckley B. <em>PseudoScope v1.3.0</em>. GitHub 2026.
                    <a href="https://github.com/bbeckley-hub/pseudoscope" target="_blank">GitHub</a></li>
            </ul>
        </div>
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
          <li><a href="../manual.html">CLI manual</a> · <a href="../about.html">About</a></li>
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
</html>"""



# =========================================================================
# HTML BUILDER
# =========================================================================
def build_html(cfg, gene_meta, freq_rows):
    active_amr = ' class="active"' if cfg["key"] == "amr" else ""
    active_vir = ' class="active"' if cfg["key"] == "vir" else ""
    active_plasmid = ' class="active"' if cfg["key"] == "plasmid" else ""
    data_source_lis = "".join(f"<li>{s}</li>" for s in cfg["data_sources"])
    about_filter = cfg["filter_note"].replace("{n}", str(len(gene_meta)))
    families = sorted(set(r["family"] for r in freq_rows))
    family_options = "".join(f'<option value="{f}">{f}</option>' for f in families)

    css = CSS.replace("__ACCENT__", cfg["accent"])
    js = (JS
          .replace("__GENE_META__", json.dumps(gene_meta, ensure_ascii=False))
          .replace("__FREQ_DATA__", json.dumps(freq_rows, ensure_ascii=False))
          .replace("__HIGH_RISK__", json.dumps(HIGH_RISK_STS))
          .replace("__CLINICAL_OS__", json.dumps(CLINICAL_SEROTYPES))
          .replace("__GENERATED_AT__", GENERATED_AT)
          .replace("__DB_KEY__", cfg["key"])
          .replace("__NOUN_PL_TITLE__", cfg["noun_pl"].title())
          .replace("__NOUN_PL__", cfg["noun_pl"])
          .replace("__NOUN__", cfg["noun"]))

    doc = (HTML_DOC
           .replace("__CSS__", css)
           .replace("__JS__", js)
           .replace("__TITLE__", cfg["title"])
           .replace("__SUBTITLE__", cfg["subtitle"])
           .replace("__ICON__", cfg["icon"])
           .replace("__SHORT_NAME__", cfg["short_name"])
           .replace("__NOUN_PL_TITLE__", cfg["noun_pl"].title())
           .replace("__NOUN_PL__", cfg["noun_pl"])
           .replace("__NOUN__", cfg["noun"])
           .replace("__ACTIVE_AMR__", active_amr)
           .replace("__ACTIVE_VIR__", active_vir)
           .replace("__ACTIVE_PLASMID__", active_plasmid)
           .replace("__FAMILY_OPTIONS__", family_options)
           .replace("__DATA_SOURCE_LIS__", data_source_lis)
           .replace("__ABOUT_FILTER__", about_filter)
           .replace("__GENERATED_AT__", GENERATED_AT))
    return doc


# =========================================================================
# BUILD ONE DB
# =========================================================================
def build_one(cfg, meta, st_map, o_map):
    freq_path = MERGED / cfg["freq_tsv"]
    all_path = MERGED / cfg["raw_tsv"]
    if not freq_path.exists() or not all_path.exists():
        print(f"\u26a0\ufe0f  Missing {freq_path.name} or {all_path.name} \u2014 skipping {cfg['key']}")
        return

    print(f"\n\u25b6 {cfg['short_name']}")
    headline = HEADLINE_GENES.get(cfg["key"], [])
    gene_meta, rows, unmatched = build_sample_index(all_path, headline, meta, st_map, o_map)
    print(f"   {len(gene_meta)} headline genes")
    print(f"   Samples indexed:    {len(rows):,}")
    if unmatched:
        print(f"   {len(unmatched)} unmatched gene names (top 5):")
        for g, c in unmatched.most_common(5):
            print(f"      {g}: {c}")

    n_st = sum(1 for r in rows if r[2])
    n_o = sum(1 for r in rows if r[3])
    n_both = sum(1 for r in rows if r[2] and r[3])
    n_ct = sum(1 for r in rows if r[4])
    print(f"   Typing join:        ST {n_st:,} \u00b7 O {n_o:,} \u00b7 ST+O {n_both:,}")
    print(f"   Continent mapped:   {n_ct:,}/{len(rows):,}")

    write_index(rows, cfg["index_base"], DATA_DIR)

    freq_rows = load_freq(freq_path)
    print(f"   {len(freq_rows)} {cfg['noun_pl']} in freq table")

    html = build_html(cfg, gene_meta, freq_rows)
    (DOCS / "pages").mkdir(parents=True, exist_ok=True)
    out_path = DOCS / "pages" / cfg["out_html"]
    out_path.write_text(html, encoding="utf-8")
    print(f"   \u2713 {out_path.name} ({out_path.stat().st_size / 1024:.0f} KB)")


def main():
    ap = argparse.ArgumentParser(description="Generate PSEUDA gene retrieval pages (v2)")
    ap.add_argument("--db", "-d", default="all", choices=["all", "amr", "vir", "plasmid"])
    args = ap.parse_args()

    DOCS.mkdir(exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("PSEUDA GENE PAGE GENERATOR (v2 \u2014 chunked + typing + metadata)")
    print("=" * 60)

    meta = load_metadata(METADATA)
    print(f"Loaded metadata for {len(meta):,} accessions")

    st_map, o_map = load_typing(MLST_FILE, PAST_FILE)
    print(f"Typing maps: {len(st_map):,} ST \u00b7 {len(o_map):,} O-serotype")

    keys = list(DB_CONFIG.keys()) if args.db == "all" else [args.db]
    for k in keys:
        build_one(DB_CONFIG[k], meta, st_map, o_map)

    print("\n\u2705 Done")


if __name__ == "__main__":
    main()
