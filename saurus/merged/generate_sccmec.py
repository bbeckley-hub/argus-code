#!/usr/bin/env python3
"""
generate_sccmec.py — SAURUS SCCmec typing browser (v2.1).

v2.1 changes (NCBI links + download guide + footer tools):
  - Clickable NCBI links: Accession -> NCBI Datasets genome record;
    BioSample / BioProject / SRA run / SRA experiment / WGS accession
    cells link to their NCBI records (all open in a new tab). Multiple
    SRA runs in one cell each get their own link.
  - "How to read this page" now carries a Downloading guide: genomes via
    NCBI datasets CLI; raw reads via SRA Explorer (wget/curl, nothing to
    install) or fastq-dl for retries and logging.
  - Footer Tools & Pipelines extended with saurus-fsspec, Kleboscope
    and PseudoScope.
  - Column set unchanged -> COL_KEY stays as it is.

What changed from v0.2.x:
  - Typing rows now load from chunked JSON in pages/data/ instead of being
    injected inline into the HTML. The page stays small and fills in with
    a visible loading banner as each chunk arrives.
  - Year range filter (from / to).
  - Continent column + filter, derived from country; Source filter is now
    a searchable text box. SCCmec type / subtype filters are searchable too.
  - The 14 NCBI assembly/QC columns (same set as Geography/MLST/spa) are
    baked in and read straight from metadata.tsv.
  - Columns panel with Show all / Reset per tab; storage keys bumped to
    saurus_sccmec_cols_v2_<tab> (the column sets changed).
  - Collapsible "How to read this page" panel: CGE SCCmecFinder, Robert
    Petit III's SCCmec scheme (RPet) via StaphScope, mec/ccr complexes and
    the Unified agreement logic.

Everything from v0.2.x is preserved: three tabs, MRSA/type/subtype/gene
pills, all seven export formats, sorting, row selection, pagination.

Reads:   sccmec_cge_all.tsv, sccmec_rpet_all.tsv, metadata.tsv (via saurus_common)
Writes:  ../docs/pages/sccmec.html
         ../docs/pages/data/sccmec.json            (aggregates + filter values)
         ../docs/pages/data/sccmec_manifest.json   ({"chunks": n, "total": n})
         ../docs/pages/data/sccmec_genomes.001.json ...

Run from ~/saurus/merged:
    python generate_sccmec.py

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import re
import sys
import html
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter

import saurus_common

# =========================================================================
# CONFIG
# =========================================================================
MODULE_KEY      = "sccmec"
MODULE_TITLE    = "SCCmec Typing"
MODULE_SUBTITLE = "Staphylococcal Cassette Chromosome mec"
MODULE_ACCENT   = "#f59e0b"        # amber
CGE_INPUT       = "sccmec_cge_all.tsv"
RPET_INPUT      = "sccmec_rpet_all.tsv"
CHUNK_SIZE      = 12800            # rows per genomes JSON file

METADATA_FILE = "metadata.tsv"
META = saurus_common.load_metadata(METADATA_FILE)

MRSA_VALUES = {"MRSA", "MSSA"}

# Roman numeral match — longest-first so VII beats V
SCCMEC_TYPE_RE = re.compile(
    r"(XIII|XII|XI|VIII|VII|VI|IV|IX|X|V|III|II|I)"
)

NA_TOKENS = {"", "na", "n/a", "none", "unknown", "missing", "not determined",
             "not collected", "not provided", "nan", "restricted access", "-"}

# Columns hidden by default wherever they appear (toggle via Columns panel)
HIDDEN_DEFAULT = {
    "bioproject", "biosample", "sra_run", "sra_experiment",
    "strain_ncbi", "isolate", "wgs_accession",
    "genome_length", "chromosomes", "contigs", "contig_n50",
    "scaffold_n50", "scaffolds", "gc_percent",
    "sequencing_tech", "sequencing_tech_raw",
    "checkm_completeness", "checkm_contamination",
    "assembly_level", "submitter", "refseq_category", "seq_rel_date",
}


def _norm_col(col, default_visible=True):
    """Normalize a column to the dict form TAB_COLUMNS uses, so entries
    coming from saurus_common (which may lack new fields) stay safe."""
    if isinstance(col, dict):
        return {
            "key": col.get("key", ""),
            "label": col.get("label", col.get("key", "")),
            "type": col.get("type", "string"),
            "default_visible": bool(col.get("default_visible", default_visible)),
        }
    key = col[0]
    return {
        "key": key,
        "label": col[1] if len(col) > 1 else key,
        "type": col[2] if len(col) > 2 else "string",
        "default_visible": (
            default_visible if len(col) < 4 else bool(col[3])
        ),
    }


def _has_key(cols, key):
    return any(c["key"] == key for c in cols)


def _add_col(cols, col):
    if col["key"] and not _has_key(cols, key if False else col["key"]):
        cols.append(col)


# ---------------------------------------------------------------------------
# Tab columns (base set from v0.2.x, extended at import time)
# ---------------------------------------------------------------------------
TAB_COLUMNS = {
    "unified": [
        {"key": "accession",            "label": "Accession",       "type": "string", "default_visible": True},
        {"key": "mrsa_final",           "label": "MRSA Status",     "type": "string", "default_visible": True},
        {"key": "cge_sccmec_type",      "label": "SCCmec (CGE)",    "type": "string", "default_visible": True},
        {"key": "rpet_sccmec_type",     "label": "SCCmec (RPet)",   "type": "string", "default_visible": True},
        {"key": "rpet_subtype",         "label": "Subtype",         "type": "string", "default_visible": True},
        {"key": "sccmec_agreement",     "label": "Agreement",       "type": "string", "default_visible": True},
        {"key": "cge_confidence",       "label": "CGE Confidence",  "type": "string", "default_visible": False},
        {"key": "cge_prediction_method","label": "CGE Method",      "type": "string", "default_visible": False},
        {"key": "cge_evidence",         "label": "CGE Evidence",    "type": "string", "default_visible": False},
        {"key": "rpet_mec_class",       "label": "mec Class",       "type": "string", "default_visible": False},
        {"key": "rpet_ccr_complexes",   "label": "ccr Complexes",   "type": "string", "default_visible": False},
        {"key": "rpet_genes",           "label": "RPet Genes",      "type": "string", "default_visible": False},
        {"key": "continent",            "label": "Continent",       "type": "string", "default_visible": True},
        {"key": "strain", "label": "Strain",          "type": "string", "default_visible": False},
        {"key": "year",   "label": "Collection Year", "type": "string", "default_visible": True},
    ],
    "cge": [
        {"key": "accession",            "label": "Accession",       "type": "string", "default_visible": True},
        {"key": "cge_mrsa_status",      "label": "MRSA Status",     "type": "string", "default_visible": True},
        {"key": "cge_sccmec_type",      "label": "SCCmec Type",     "type": "string", "default_visible": True},
        {"key": "cge_confidence",       "label": "Confidence",      "type": "string", "default_visible": True},
        {"key": "cge_prediction_method","label": "Method",          "type": "string", "default_visible": True},
        {"key": "cge_evidence",         "label": "Evidence",        "type": "string", "default_visible": True},
        {"key": "continent",            "label": "Continent",       "type": "string", "default_visible": True},
        {"key": "strain", "label": "Strain",          "type": "string", "default_visible": False},
        {"key": "year",   "label": "Collection Year", "type": "string", "default_visible": True},
    ],
    "rpet": [
        {"key": "accession",            "label": "Accession",       "type": "string", "default_visible": True},
        {"key": "rpet_mrsa_status",     "label": "MRSA Status",     "type": "string", "default_visible": True},
        {"key": "rpet_sccmec_type",     "label": "SCCmec Type",     "type": "string", "default_visible": True},
        {"key": "rpet_subtype",         "label": "Subtype",         "type": "string", "default_visible": True},
        {"key": "rpet_mec_class",       "label": "mec Class",       "type": "string", "default_visible": True},
        {"key": "rpet_ccr_complexes",   "label": "ccr Complexes",   "type": "string", "default_visible": True},
        {"key": "rpet_genes",           "label": "Genes",           "type": "string", "default_visible": True},
        {"key": "continent",            "label": "Continent",       "type": "string", "default_visible": True},
        {"key": "strain", "label": "Strain",          "type": "string", "default_visible": False},
        {"key": "year",   "label": "Collection Year", "type": "string", "default_visible": True},
    ],
}

# saurus_common metadata columns, defensively normalized
try:
    _META_TAB_COLUMNS = saurus_common.META_TAB_COLUMNS
except AttributeError:
    _META_TAB_COLUMNS = []
for _tab_cols in TAB_COLUMNS.values():
    for _c in _META_TAB_COLUMNS:
        _nc = _norm_col(_c)
        _add_col(_tab_cols, _nc)

# ---------------------------------------------------------------------------
# NCBI assembly/QC columns (same set as Geography/MLST/spa), baked in
# ---------------------------------------------------------------------------
NCBI_COLUMNS = [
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

for _tab_cols in TAB_COLUMNS.values():
    for _raw in NCBI_COLUMNS:
        _nc = _norm_col(_raw, default_visible=False)
        _add_col(_tab_cols, _nc)

# Freeze the original visibility so the Reset button has a reference
DEFAULT_VISIBILITY = {
    tab: [c["default_visible"] for c in cols]
    for tab, cols in TAB_COLUMNS.items()
}

FILTER_DEFS = [
    ("mrsa_final",       "MRSA Status"),
    ("rpet_sccmec_type", "SCCmec (RPet)"),
    ("cge_sccmec_type",  "SCCmec (CGE)"),
    ("rpet_subtype",     "Subtype"),
    ("sccmec_agreement", "Agreement"),
    ("year",             "Collection Year"),
    ("continent",        "Continent"),
    ("source",           "Source"),
]

try:
    _META_FILTER_DEFS = saurus_common.META_FILTER_DEFS
except AttributeError:
    _META_FILTER_DEFS = []
for _fd in _META_FILTER_DEFS:
    _key = _fd[0] if isinstance(_fd, (list, tuple)) else _fd.get("key", "")
    _label = _fd[1] if isinstance(_fd, (list, tuple)) else _fd.get("label", _key)
    if not any(k == _key for k, _ in FILTER_DEFS):
        FILTER_DEFS.append((_key, _label))

# Fields that become searchable datalist inputs instead of plain dropdowns
DATALIST_FIELDS = {
    "cge_sccmec_type", "rpet_sccmec_type", "rpet_subtype", "source",
}

NA = "—"


# ---------------------------------------------------------------------------
# Country to continent (same mapping as the Geography page)
# ---------------------------------------------------------------------------
CONTINENT = {
    "Algeria":"Africa","Angola":"Africa","Benin":"Africa","Botswana":"Africa","Burkina Faso":"Africa","Burundi":"Africa","Cameroon":"Africa","Cape Verde":"Africa","Central African Republic":"Africa","Chad":"Africa","Comoros":"Africa","Congo":"Africa","DR Congo":"Africa","Democratic Republic of the Congo":"Africa","Djibouti":"Africa","Egypt":"Africa","Equatorial Guinea":"Africa","Eritrea":"Africa","Eswatini":"Africa","Ethiopia":"Africa","Gabon":"Africa","Gambia":"Africa","Ghana":"Africa","Guinea":"Africa","Guinea-Bissau":"Africa","Ivory Coast":"Africa","Côte d'Ivoire":"Africa","Kenya":"Africa","Lesotho":"Africa","Liberia":"Africa","Libya":"Africa","Madagascar":"Africa","Malawi":"Africa","Mali":"Africa","Mauritania":"Africa","Mauritius":"Africa","Morocco":"Africa","Mozambique":"Africa","Namibia":"Africa","Niger":"Africa","Nigeria":"Africa","Rwanda":"Africa","Senegal":"Africa","Seychelles":"Africa","Sierra Leone":"Africa","Somalia":"Africa","South Africa":"Africa","South Sudan":"Africa","Sudan":"Africa","Tanzania":"Africa","Togo":"Africa","Tunisia":"Africa","Uganda":"Africa","Zambia":"Africa","Zimbabwe":"Africa",
    "Afghanistan":"Asia","Armenia":"Asia","Azerbaijan":"Asia","Bahrain":"Asia","Bangladesh":"Asia","Bhutan":"Asia","Brunei":"Asia","Cambodia":"Asia","China":"Asia","Cyprus":"Asia","Georgia":"Asia","Hong Kong":"Asia","India":"Asia","Indonesia":"Asia","Iran":"Asia","Iraq":"Asia","Israel":"Asia","Japan":"Asia","Jordan":"Asia","Kazakhstan":"Asia","Kuwait":"Asia","Kyrgyzstan":"Asia","Laos":"Asia","Lebanon":"Asia","Macau":"Asia","Malaysia":"Asia","Maldives":"Asia","Mongolia":"Asia","Myanmar":"Asia","Nepal":"Asia","North Korea":"Asia","Oman":"Asia","Pakistan":"Asia","Palestine":"Asia","Philippines":"Asia","Qatar":"Asia","Saudi Arabia":"Asia","Singapore":"Asia","South Korea":"Asia","Sri Lanka":"Asia","Syria":"Asia","Taiwan":"Asia","Tajikistan":"Asia","Thailand":"Asia","Timor-Leste":"Asia","Turkey":"Asia","Turkmenistan":"Asia","United Arab Emirates":"Asia","Uzbekistan":"Asia","Vietnam":"Asia","Yemen":"Asia",
    "Albania":"Europe","Andorra":"Europe","Austria":"Europe","Belarus":"Europe","Belgium":"Europe","Bosnia and Herzegovina":"Europe","Bulgaria":"Europe","Croatia":"Europe","Czechia":"Europe","Denmark":"Europe","Estonia":"Europe","Finland":"Europe","France":"Europe","Germany":"Europe","Greece":"Europe","Hungary":"Europe","Iceland":"Europe","Ireland":"Europe","Italy":"Europe","Kosovo":"Europe","Latvia":"Europe","Liechtenstein":"Europe","Lithuania":"Europe","Luxembourg":"Europe","Malta":"Europe","Moldova":"Europe","Monaco":"Europe","Montenegro":"Europe","Netherlands":"Europe","North Macedonia":"Europe","Norway":"Europe","Poland":"Europe","Portugal":"Europe","Romania":"Europe","Russia":"Europe","San Marino":"Europe","Serbia":"Europe","Slovakia":"Europe","Slovenia":"Europe","Spain":"Europe","Sweden":"Europe","Switzerland":"Europe","Ukraine":"Europe","United Kingdom":"Europe","Vatican City":"Europe",
    "Antigua and Barbuda":"North America","Bahamas":"North America","Barbados":"North America","Belize":"North America","Canada":"North America","Costa Rica":"North America","Cuba":"North America","Dominica":"North America","Dominican Republic":"North America","El Salvador":"North America","Grenada":"North America","Guatemala":"North America","Haiti":"North America","Honduras":"North America","Jamaica":"North America","Mexico":"North America","Nicaragua":"North America","Panama":"North America","Puerto Rico":"North America","Saint Kitts and Nevis":"North America","Saint Lucia":"North America","Trinidad and Tobago":"North America","United States":"North America",
    "Argentina":"South America","Bolivia":"South America","Brazil":"South America","Chile":"South America","Colombia":"South America","Ecuador":"South America","Guyana":"South America","Paraguay":"South America","Peru":"South America","Suriname":"South America","Uruguay":"South America","Venezuela":"South America",
    "Australia":"Oceania","Fiji":"Oceania","Kiribati":"Oceania","Marshall Islands":"Oceania","Micronesia":"Oceania","Nauru":"Oceania","New Zealand":"Oceania","Palau":"Oceania","Papua New Guinea":"Oceania","Samoa":"Oceania","Solomon Islands":"Oceania","Tonga":"Oceania","Tuvalu":"Oceania","Vanuatu":"Oceania",
}

# Spellings seen in metadata that don't match the continent table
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


# ---------------------------------------------------------------------------
# NCBI metadata reader (columns read straight from metadata.tsv)
# ---------------------------------------------------------------------------
def load_ncbi_meta(path: Path) -> dict:
    wanted = [c[0] for c in NCBI_COLUMNS]
    out = {}
    if not path.exists():
        print(f"⚠️  {path} not found — NCBI columns will be empty")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = (r.get("accession") or "").strip()
            if not acc:
                continue
            rec = {}
            for k in wanted:
                v = (r.get(k) or "").strip()
                if v and v.lower() not in NA_TOKENS:
                    rec[k] = v
            if rec:
                out[acc] = rec
    print(f"   NCBI extra metadata: {len(out):,} rows read from metadata.tsv")
    return out


EXTRA_META = load_ncbi_meta(Path(METADATA_FILE))


# ---------------------------------------------------------------------------
# Cleaning helpers
# ---------------------------------------------------------------------------
def normalize_acc(raw):
    if not raw:
        return ""
    s = str(raw).strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


def clean_mrsa(raw):
    s = str(raw or "").strip().upper()
    return s if s in MRSA_VALUES else "Unknown"


def clean_type(raw):
    s = str(raw or "").strip()
    if not s or s in ("-", "ND", "Not Assigned", "None", "nan"):
        return "Not Assigned"
    return s


def clean_simple(raw, default="—"):
    s = str(raw or "").strip()
    if not s or s in ("-", "ND", "Not Assigned", "None", "nan", "NA", "N/A"):
        return default
    return s


def extract_roman(s):
    if not s or s == "Not Assigned":
        return ""
    m = SCCMEC_TYPE_RE.search(s)
    return m.group(1) if m else ""


def compute_agreement(cge_type, rpet_type):
    cge_has = cge_type != "Not Assigned"
    rpet_has = rpet_type != "Not Assigned"
    if not cge_has and not rpet_has:
        return "Both Missing"
    if not cge_has or not rpet_has:
        return "One Missing"
    return "Agree" if extract_roman(cge_type) == extract_roman(rpet_type) else "Disagree"


# ---------------------------------------------------------------------------
# Metadata helpers
# ---------------------------------------------------------------------------
def _meta_lookup(acc: str, key: str) -> str:
    try:
        m = META.get(acc) if isinstance(META, dict) else None
    except Exception:
        return ""
    if isinstance(m, dict):
        return (m.get(key) or "").strip()
    return ""


def pick(row: dict, key: str) -> str:
    """First usable value for key in the row itself, else the META table."""
    v = str(row.get(key) or "").strip()
    if v and v.lower() not in NA_TOKENS:
        return v
    v = _meta_lookup(row.get("accession", ""), key)
    if v and v.lower() not in NA_TOKENS:
        return v
    return ""


def derive_continent(row: dict) -> str:
    v = pick(row, "continent")
    if v:
        return v
    country = pick(row, "country")
    if not country:
        return "Unknown"
    c = COUNTRY_FIXES.get(country.lower(), country)
    return CONTINENT.get(c, "Other")


def clean_year(raw) -> str:
    s = str(raw or "").strip()
    if not s or s.lower() in NA_TOKENS:
        return ""
    try:
        return str(int(float(s)))
    except (ValueError, TypeError):
        return s


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------
def load_cge(path):
    data = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found — skipping")
        return data
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            data[acc] = {
                "cge_sccmec_type":       clean_type(row.get("SCCmec_Type", "")),
                "cge_mrsa_status":       clean_mrsa(row.get("MRSA_Status", "")),
                "cge_confidence":        clean_simple(row.get("Confidence", "")),
                "cge_prediction_method": clean_simple(row.get("Prediction_Method", "")),
                "cge_evidence":          clean_simple(row.get("Evidence", ""), ""),
            }
    return data


def load_rpet(path):
    data = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found — skipping")
        return data
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            data[acc] = {
                "rpet_sccmec_type":   clean_type(row.get("sccmec_type", "")),
                "rpet_subtype":       clean_type(row.get("sccmec_subtype", "")),
                "rpet_mrsa_status":   clean_mrsa(row.get("mrsa_status", "")),
                "rpet_mec_class":     clean_simple(row.get("mec_class", "")),
                "rpet_ccr_complexes": clean_simple(row.get("ccr_complexes", "")),
                "rpet_genes":         clean_simple(row.get("sccmec_genes", ""), ""),
            }
    return data


def merge_rows(cge_data, rpet_data):
    all_acc = sorted(set(cge_data) | set(rpet_data))
    rows = []
    for acc in all_acc:
        c = cge_data.get(acc, {})
        r = rpet_data.get(acc, {})

        cge_type  = c.get("cge_sccmec_type", "Not Assigned")
        rpet_type = r.get("rpet_sccmec_type", "Not Assigned")
        cge_mrsa  = c.get("cge_mrsa_status", "Unknown")
        rpet_mrsa = r.get("rpet_mrsa_status", "Unknown")

        if rpet_mrsa in MRSA_VALUES:
            mrsa_final = rpet_mrsa
        elif cge_mrsa in MRSA_VALUES:
            mrsa_final = cge_mrsa
        else:
            mrsa_final = "Unknown"

        row = {
            "accession":        acc,
            "mrsa_final":       mrsa_final,
            "sccmec_agreement": compute_agreement(cge_type, rpet_type),
        }
        row.update(c)
        row.update(r)

        # Guarantee every key exists so JS never sees undefined
        for k in ("cge_sccmec_type", "cge_mrsa_status", "cge_confidence",
                  "cge_prediction_method", "cge_evidence",
                  "rpet_sccmec_type", "rpet_subtype", "rpet_mrsa_status",
                  "rpet_mec_class", "rpet_ccr_complexes", "rpet_genes"):
            row.setdefault(k, "—")

        saurus_common.attach_metadata(row, META)

        ex = EXTRA_META.get(acc) or {}
        for k, v in ex.items():
            row.setdefault(k, v)

        if not pick(row, "source"):
            row["source"] = ""
        row["year"] = clean_year(pick(row, "year"))
        row["country"] = pick(row, "country")
        row["continent"] = derive_continent(row)

        rows.append(row)
    return rows


def _build_filter_values(rows):
    """Dropdown option-list for every key in FILTER_DEFS."""
    out = {}
    for key, _label in FILTER_DEFS:
        vals = Counter(
            (r.get(key, "") or "").strip() for r in rows
        )
        vals.pop("", None)
        vals.pop(NA, None)
        out[key] = saurus_common.sort_filter_values(list(vals), key)
    return out


def compute_stats(rows):
    total = len(rows)
    mrsa = sum(1 for r in rows if r["mrsa_final"] == "MRSA")
    mssa = sum(1 for r in rows if r["mrsa_final"] == "MSSA")
    unknown = total - mrsa - mssa

    cge_typed     = sum(1 for r in rows if r["cge_sccmec_type"]  != "Not Assigned")
    rpet_typed    = sum(1 for r in rows if r["rpet_sccmec_type"] != "Not Assigned")
    subtype_typed = sum(1 for r in rows if r["rpet_subtype"]     != "Not Assigned")

    agree        = sum(1 for r in rows if r["sccmec_agreement"] == "Agree")
    disagree     = sum(1 for r in rows if r["sccmec_agreement"] == "Disagree")
    one_missing  = sum(1 for r in rows if r["sccmec_agreement"] == "One Missing")
    both_missing = sum(1 for r in rows if r["sccmec_agreement"] == "Both Missing")
    typed_pairs  = agree + disagree
    agree_rate   = round(agree / typed_pairs * 100, 1) if typed_pairs else 0

    year_ints = sorted(
        int(v) for r in rows
        for v in [str(r.get("year") or "").strip()]
        if v.isdigit()
    )

    return {
        "total": total,
        "mrsa": mrsa, "mssa": mssa, "unknown": unknown,
        "mrsa_rate": round(mrsa / total * 100, 1) if total else 0,
        "mssa_rate": round(mssa / total * 100, 1) if total else 0,
        "cge_typed": cge_typed, "rpet_typed": rpet_typed,
        "subtype_typed": subtype_typed,
        "agree": agree, "disagree": disagree,
        "one_missing": one_missing, "both_missing": both_missing,
        "agree_rate": agree_rate,
        "year_min": year_ints[0] if year_ints else "",
        "year_max": year_ints[-1] if year_ints else "",
        "filter_values": _build_filter_values(rows),
        "generated": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }


# ---------------------------------------------------------------------------
# Chunked data writer
# ---------------------------------------------------------------------------
def write_data(rows: list[dict], stats: dict, data_dir: Path):
    data_dir.mkdir(parents=True, exist_ok=True)
    # Union of every column key across tabs so any tab can render fully
    keys = set()
    for tab_cols in TAB_COLUMNS.values():
        for c in tab_cols:
            keys.add(c["key"])
    keep = sorted(keys)
    slim = [{k: r.get(k, "") for k in keep} for r in rows]

    n_chunks = max(1, (len(slim) + CHUNK_SIZE - 1) // CHUNK_SIZE)
    total_bytes = 0
    for i in range(n_chunks):
        cf = data_dir / f"{MODULE_KEY}_genomes.{i + 1:03d}.json"
        part = slim[i * CHUNK_SIZE:(i + 1) * CHUNK_SIZE]
        cf.write_text(
            json.dumps(part, ensure_ascii=False, separators=(",", ":")),
            encoding="utf-8",
        )
        total_bytes += cf.stat().st_size

    # Remove chunk files left over from a previous, larger run
    for f in data_dir.glob(f"{MODULE_KEY}_genomes.*.json"):
        try:
            idx = int(f.name.split(".")[1])
        except (IndexError, ValueError):
            continue
        if idx > n_chunks:
            f.unlink()

    stale = data_dir / f"{MODULE_KEY}_genomes.json"
    if stale.exists():
        stale.unlink()

    (data_dir / f"{MODULE_KEY}_manifest.json").write_text(
        json.dumps({"chunks": n_chunks, "total": len(slim)}),
        encoding="utf-8",
    )
    acct = data_dir / f"{MODULE_KEY}.json"
    acct.write_text(json.dumps(stats, ensure_ascii=False), encoding="utf-8")

    print(f"   Genomes:           {n_chunks} chunk file(s), "
          f"{total_bytes / (1024 * 1024):.1f} MB total")
    print(f"   Aggregates:        {acct} ({acct.stat().st_size / 1024:.0f} KB)")


# ---------------------------------------------------------------------------
# Filter bar
# ---------------------------------------------------------------------------
def build_filter_html(stats: dict) -> str:
    parts = []
    for key, label in FILTER_DEFS:
        if key == "year":
            continue
        vals = stats["filter_values"].get(key, [])
        if key in DATALIST_FIELDS:
            opts = "".join(
                f'<option value="{html.escape(str(v), quote=True)}">'
                for v in vals
            )
            parts.append(f'''        <label class="filter-label">
            <span>{label}</span>
            <input class="filter-select filter-datalist"
                   type="text"
                   list="dl-{key}"
                   data-filter-key="{key}"
                   placeholder="All — type to search"
                   autocomplete="off">
            <datalist id="dl-{key}">{opts}</datalist>
        </label>''')
        else:
            opts = "".join(
                f'<option value="{html.escape(str(v), quote=True)}">'
                f'{html.escape(str(v))}</option>'
                for v in vals
            )
            parts.append(f'''        <label class="filter-label">
            <span>{label}</span>
            <select class="filter-select" data-filter-key="{key}">
                <option value="">All</option>
                {opts}
            </select>
        </label>''')
    return "\n".join(parts)

# ---------------------------------------------------------------------------
# CSS (plain string — no f-string brace escaping needed)
# ---------------------------------------------------------------------------
CSS = """
:root {
    --gold: #d4af37;
    --navy: #0a1628;
    --accent: __ACCENT__;
    --bg: #f8fafc;
    --card: #ffffff;
    --text: #1e293b;
    --muted: #64748b;
    --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
body {
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.5;
}

.saurus-nav {
    background: var(--navy);
    color: white;
    padding: 16px 32px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 24px;
    box-shadow: 0 2px 12px rgba(0,0,0,0.1);
    position: sticky;
    top: 0;
    z-index: 100;
}
.saurus-nav .brand { display: flex; align-items: center; gap: 16px; text-decoration: none; flex-shrink: 0; }
.saurus-nav .brand-emoji { font-size: 5.6em; line-height: 1; flex-shrink: 0; }
.saurus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.saurus-nav .brand-name { font-weight: 800; font-size: 3.45em; letter-spacing: 1px; color: var(--gold); line-height: 1; }
.saurus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.saurus-nav .links { display: flex; gap: 2px; align-items: center; flex-wrap: wrap; }
.saurus-nav .links a {
    color: #cbd5e1; text-decoration: none; padding: 6px 10px;
    border-radius: 6px; font-size: 0.85em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap;
}
.saurus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.saurus-nav .links a.active { background: var(--gold); color: var(--navy); font-weight: 600; }

.page-header {
    background: linear-gradient(135deg, var(--navy) 0%, #1e293b 100%);
    color: white; padding: 40px 32px 32px;
}
.page-header h1 { font-size: 2.2em; margin-bottom: 6px; font-weight: 700; }
.page-header .subtitle { color: #94a3b8; font-size: 1.05em; margin-bottom: 24px; }
.stat-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 14px; max-width: 1400px; }
.stat-card {
    background: rgba(255,255,255,0.06); border: 1px solid rgba(255,255,255,0.1);
    border-radius: 10px; padding: 16px 18px; backdrop-filter: blur(8px);
}
.stat-card .value { font-size: 1.9em; font-weight: 800; color: var(--gold); line-height: 1.1; }
.stat-card .label { font-size: 0.82em; color: #cbd5e1; text-transform: uppercase; letter-spacing: 0.5px; margin-top: 4px; }

main { max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }

.howto {
    background: var(--card); border: 1px solid var(--border); border-radius: 12px;
    margin-bottom: 20px; box-shadow: 0 2px 8px rgba(0,0,0,0.04); overflow: hidden;
}
.howto summary {
    cursor: pointer; padding: 12px 20px; font-weight: 700; font-size: 0.92em;
    color: var(--text); user-select: none; list-style: none;
    display: flex; align-items: center; gap: 8px;
}
.howto summary::-webkit-details-marker { display: none; }
.howto summary::after {
    content: '▸'; margin-left: auto; color: var(--muted);
    transition: transform 0.15s; font-size: 1.1em;
}
.howto[open] summary::after { transform: rotate(90deg); }
.howto summary:hover { color: var(--accent); }
.howto-body {
    padding: 4px 20px 16px; font-size: 0.9em; color: #334155;
    border-top: 1px solid var(--border);
}
.howto-body ul { margin: 10px 0 4px; padding-left: 20px; }
.howto-body li { margin-bottom: 6px; }
.howto-body code { background: #f1f5f9; padding: 1px 5px; border-radius: 3px; font-size: 0.95em; }

/* ---------- Tab strip ---------- */
.tabs {
    display: flex; gap: 6px; margin-bottom: 18px;
    background: var(--card); padding: 8px;
    border-radius: 12px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    width: fit-content;
}
.tab-btn {
    padding: 10px 22px; border: none; border-radius: 8px;
    background: transparent; color: var(--muted);
    font-size: 0.92em; font-weight: 700;
    cursor: pointer; transition: all 0.15s;
    font-family: inherit;
}
.tab-btn:hover { background: #f1f5f9; color: var(--text); }
.tab-btn.active { background: var(--accent); color: white; box-shadow: 0 3px 10px __ACCENT__55; }

/* ---------- Controls ---------- */
.controls {
    background: var(--card); border-radius: 12px; padding: 16px 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border);
    margin-bottom: 20px;
    display: flex; flex-wrap: wrap; gap: 12px; align-items: center;
}
.search-wrapper { position: relative; flex: 1; min-width: 260px; }
.search-wrapper input {
    width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none;
    transition: border 0.15s;
}
.search-wrapper input:focus { border-color: var(--accent); box-shadow: 0 0 0 3px __ACCENT__22; }
.search-wrapper::before {
    content: '🔍'; position: absolute; left: 14px; top: 50%;
    transform: translateY(-50%); font-size: 14px; opacity: 0.6;
}
.search-hint { font-size: 0.72em; color: var(--muted); margin-top: 4px; padding-left: 4px; }
.search-hint code { background: #f1f5f9; padding: 1px 5px; border-radius: 3px; }

.filter-label {
    display: flex; flex-direction: column; gap: 4px;
    font-size: 0.78em; color: var(--muted); font-weight: 600;
    text-transform: uppercase; letter-spacing: 0.3px;
}
.filter-select {
    padding: 9px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.9em; font-family: inherit;
    color: var(--text); min-width: 130px; cursor: pointer; outline: none;
    transition: border 0.15s;
}
.filter-select:focus { border-color: var(--accent); }
.filter-datalist { cursor: text; }
.filter-datalist::placeholder { color: #94a3b8; font-style: italic; }
.filter-year { min-width: 100px; }
.filter-year::placeholder { color: #94a3b8; }

.loading-banner {
    display: flex; align-items: center; gap: 10px;
    background: #fffbeb; border: 1px solid #fde68a; color: #92400e;
    border-radius: 10px; padding: 12px 18px; margin-bottom: 14px;
    font-size: 0.9em; font-weight: 600;
}
.loading-banner .load-emoji { animation: loadpulse 1s ease-in-out infinite; }
@keyframes loadpulse {
    0%, 100% { opacity: 0.4; }
    50% { opacity: 1; }
}
.loading-banner .load-progress { color: #d97706; font-weight: 700; }
.loading-banner.done { display: none; }
.loading-banner.error {
    background: #fef2f2; border-color: #fecaca; color: #b91c1c;
}
.loading-cell { text-align: center; color: var(--muted); padding: 40px 20px !important; font-style: italic; }

/* Column toggle */
.col-toggle-wrap { position: relative; }
.col-toggle-btn {
    padding: 9px 14px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-family: inherit; font-size: 0.88em; font-weight: 700;
    color: var(--muted); cursor: pointer; transition: all 0.15s;
    display: flex; align-items: center; gap: 6px;
}
.col-toggle-btn:hover { border-color: var(--accent); color: var(--accent); }
.col-panel {
    position: absolute; right: 0; top: calc(100% + 6px);
    background: white; border: 1px solid var(--border); border-radius: 10px;
    box-shadow: 0 10px 30px rgba(0,0,0,0.12);
    padding: 10px 14px; min-width: 220px; max-height: 320px; overflow-y: auto;
    z-index: 50; display: none;
}
.col-panel.open { display: block; }
.col-panel label {
    display: flex; align-items: center; gap: 8px;
    padding: 6px 4px; font-size: 0.88em; color: var(--text);
    cursor: pointer; border-radius: 4px;
}
.col-panel label:hover { background: #f8fafc; }
.col-panel input[type=checkbox] { cursor: pointer; }
.col-panel-actions {
    display: flex; gap: 8px; margin-bottom: 8px; padding-bottom: 8px;
    border-bottom: 1px solid var(--border);
}
.col-panel-actions button {
    flex: 1; padding: 6px 10px; border: 1px solid var(--border); border-radius: 6px;
    background: white; font-family: inherit; font-size: 0.82em; font-weight: 700;
    color: var(--text); cursor: pointer;
}
.col-panel-actions button:hover {
    border-color: var(--accent); color: var(--accent);
}

/* Export bar */
.export-bar { display: flex; gap: 8px; align-items: center; flex-wrap: wrap; margin-left: auto; }
.scope-select {
    padding: 8px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.88em; font-family: inherit;
    cursor: pointer; font-weight: 600; color: var(--muted);
}
.export-btn {
    padding: 9px 16px; border: none; border-radius: 8px;
    font-size: 0.88em; font-weight: 600; cursor: pointer;
    transition: all 0.15s; color: white; background: var(--accent); font-family: inherit;
}
.export-btn:hover { transform: translateY(-1px); box-shadow: 0 4px 12px __ACCENT__55; }
.export-btn.secondary { background: #64748b; }
.sel-counter {
    padding: 6px 12px; background: #fef3c7; color: #92400e;
    border-radius: 20px; font-size: 0.82em; font-weight: 700; white-space: nowrap;
}

/* ---------- Table ---------- */
.table-wrap {
    background: var(--card); border-radius: 12px; border: 1px solid var(--border);
    overflow: hidden; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
}
.table-scroll { max-height: 70vh; overflow: auto; }
table { width: 100%; border-collapse: collapse; font-size: 0.9em; }
thead th {
    background: #f1f5f9; padding: 12px 14px; text-align: left;
    font-weight: 700; color: #334155; font-size: 0.85em;
    text-transform: uppercase; letter-spacing: 0.3px;
    position: sticky; top: 0; z-index: 5;
    cursor: pointer; user-select: none;
    border-bottom: 2px solid var(--border); white-space: nowrap;
}
thead th:hover { background: #e2e8f0; }
thead th.sortable::after { content: ' ⇅'; opacity: 0.35; font-size: 0.85em; }
thead th.sorted-asc::after { content: ' ▲'; opacity: 1; color: var(--accent); }
thead th.sorted-desc::after { content: ' ▼'; opacity: 1; color: var(--accent); }
thead th.checkbox-col, tbody td.checkbox-col { width: 40px; text-align: center; padding: 8px; }
tbody td { padding: 11px 14px; border-bottom: 1px solid #f1f5f9; vertical-align: top; }
tbody tr:hover td { background: #f8fafc; }
tbody tr.selected td { background: #fef3c7 !important; }

/* MRSA pills */
.mrsa-pill { display: inline-block; padding: 3px 12px; border-radius: 12px; font-weight: 800; font-size: 0.82em; letter-spacing: 0.3px; }
.mrsa-positive { background: #fee2e2; color: #991b1b; }
.mrsa-negative { background: #dbeafe; color: #1e40af; }
.mrsa-unknown  { background: #f1f5f9; color: #64748b; font-style: italic; font-weight: 600; }

/* SCCmec type pills */
.sccmec-pill {
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    font-weight: 700; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace;
    white-space: nowrap;
}
.sccmec-I    { background: #dbeafe; color: #1e40af; }
.sccmec-II   { background: #d1fae5; color: #065f46; }
.sccmec-III  { background: #fef3c7; color: #92400e; }
.sccmec-IV   { background: #fee2e2; color: #991b1b; }
.sccmec-V    { background: #f3e8ff; color: #6b21a8; }
.sccmec-VI   { background: #ccfbf1; color: #115e59; }
.sccmec-VII  { background: #fce7f3; color: #9f1239; }
.sccmec-VIII { background: #ffedd5; color: #9a3412; }
.sccmec-X    { background: #f1f5f9; color: #475569; }
.sccmec-NA   { color: #94a3b8; font-style: italic; font-size: 0.9em; }

/* Subtype pill */
.subtype-pill {
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #ffedd5; color: #9a3412;
    font-weight: 700; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
}
.subtype-NA { color: #94a3b8; font-style: italic; }

/* Agreement pill */
.agree-pill { display: inline-block; padding: 3px 12px; border-radius: 12px; font-weight: 700; font-size: 0.82em; }
.agree-yes     { background: #d1fae5; color: #065f46; }
.agree-no      { background: #fee2e2; color: #991b1b; }
.agree-partial { background: #fef3c7; color: #92400e; }
.agree-none    { background: #f1f5f9; color: #64748b; font-style: italic; font-weight: 600; }

/* Continent pill */
.continent-pill {
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #e0f2fe; color: #0369a1;
    font-weight: 600; font-size: 0.85em;
}

/* Confidence */
.conf-high { color: #15803d; font-weight: 700; }
.conf-med  { color: #b45309; font-weight: 700; }
.conf-low  { color: #b91c1c; font-weight: 700; }

/* Mono small */
.mono-field {
    font-family: 'SF Mono', Monaco, monospace;
    font-size: 0.85em; color: #475569;
}
.dim { color: #94a3b8; font-style: italic; }

/* Genes expander */
.genes-expander { font-size: 0.85em; }
.genes-expander summary {
    cursor: pointer; color: var(--accent); font-weight: 700;
    padding: 2px 10px; background: #fef3c7; border-radius: 6px;
    display: inline-block; list-style: none;
}
.genes-expander summary::-webkit-details-marker { display: none; }
.genes-expander summary::before { content: '▸ '; }
.genes-expander[open] summary::before { content: '▾ '; }
.genes-expander .gene-tags {
    margin-top: 6px; display: flex; flex-wrap: wrap; gap: 4px;
    max-width: 400px; max-height: 220px; overflow: auto;
    padding: 8px; background: #f8fafc; border-radius: 6px;
    border: 1px solid #e2e8f0;
}
.gene-tag {
    display: inline-block;
    background: #fef3c7; color: #92400e;
    padding: 2px 8px; border-radius: 10px;
    font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
}
.ev-tags { display: flex; flex-wrap: wrap; gap: 4px; max-width: 340px; }
.ev-tags .gene-tag { background: #e0f2fe; color: #075985; }

/* ---------- Pagination ---------- */
.pagination {
    display: flex; gap: 12px; align-items: center; justify-content: center;
    padding: 14px 18px; background: #f8fafc;
    border-top: 1px solid var(--border); font-size: 0.88em; flex-wrap: wrap;
}
.pagination button {
    padding: 7px 14px; border: 1px solid var(--border); background: white;
    border-radius: 6px; cursor: pointer; font-weight: 600;
    color: var(--text); font-family: inherit;
}
.pagination button:hover:not(:disabled) { background: var(--accent); color: white; border-color: var(--accent); }
.pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.pagination .page-info { color: var(--muted); font-weight: 600; }
.page-size-label {
    display: flex; align-items: center; gap: 6px;
    font-size: 0.85em; color: var(--muted); font-weight: 600;
    margin-left: auto; white-space: nowrap;
}
.page-size-label select {
    padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px;
    background: white; font-family: inherit; font-size: 1em;
    cursor: pointer; font-weight: 700; color: var(--text);
}

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted); }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }

/* ---------- Footer ---------- */
.saurus-footer {
    background: var(--navy); color: #94a3b8; padding: 32px;
    text-align: center; font-size: 0.88em; margin-top: 60px;
}
.saurus-footer a { color: var(--gold); text-decoration: none; }
.saurus-footer a:hover { text-decoration: underline; }
.saurus-footer .footer-line { margin: 6px 0; }
.saurus-footer .full-name { color: #cbd5e1; font-size: 0.95em; letter-spacing: 0.2px; }

@media (max-width: 900px) {
    .saurus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .saurus-nav .brand-tagline { max-width: 100%; }
    .saurus-nav .brand-emoji { font-size: 3.6em; }
    .saurus-nav .brand-name { font-size: 2.2em; }
}
@media (max-width: 700px) {
    .controls { flex-direction: column; align-items: stretch; }
    .export-bar { margin-left: 0; }
    .page-header { padding: 28px 20px 24px; }
    main { padding: 20px 16px 40px; }
    .saurus-nav { padding: 14px 16px; }
    .page-size-label { margin-left: 0; }
    .tabs { width: 100%; flex-direction: column; }
}
"""
# ---------------------------------------------------------------------------
# CSS (plain string — no f-string brace escaping needed)
# ---------------------------------------------------------------------------
CSS = """
:root {
    --gold: #d4af37;
    --navy: #0a1628;
    --accent: __ACCENT__;
    --bg: #f8fafc;
    --card: #ffffff;
    --text: #1e293b;
    --muted: #64748b;
    --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
body {
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.5;
}

.saurus-nav {
    background: var(--navy);
    color: white;
    padding: 16px 32px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 24px;
    box-shadow: 0 2px 12px rgba(0,0,0,0.1);
    position: sticky;
    top: 0;
    z-index: 100;
}
.saurus-nav .brand { display: flex; align-items: center; gap: 16px; text-decoration: none; flex-shrink: 0; }
.saurus-nav .brand-emoji { font-size: 5.6em; line-height: 1; flex-shrink: 0; }
.saurus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.saurus-nav .brand-name { font-weight: 800; font-size: 3.45em; letter-spacing: 1px; color: var(--gold); line-height: 1; }
.saurus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.saurus-nav .links { display: flex; gap: 2px; align-items: center; flex-wrap: wrap; }
.saurus-nav .links a {
    color: #cbd5e1; text-decoration: none; padding: 6px 10px;
    border-radius: 6px; font-size: 0.85em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap;
}
.saurus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.saurus-nav .links a.active { background: var(--gold); color: var(--navy); font-weight: 600; }

.page-header {
    background: linear-gradient(135deg, var(--navy) 0%, #1e293b 100%);
    color: white; padding: 40px 32px 32px;
}
.page-header h1 { font-size: 2.2em; margin-bottom: 6px; font-weight: 700; }
.page-header .subtitle { color: #94a3b8; font-size: 1.05em; margin-bottom: 24px; }
.stat-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 14px; max-width: 1400px; }
.stat-card {
    background: rgba(255,255,255,0.06); border: 1px solid rgba(255,255,255,0.1);
    border-radius: 10px; padding: 16px 18px; backdrop-filter: blur(8px);
}
.stat-card .value { font-size: 1.9em; font-weight: 800; color: var(--gold); line-height: 1.1; }
.stat-card .label { font-size: 0.82em; color: #cbd5e1; text-transform: uppercase; letter-spacing: 0.5px; margin-top: 4px; }

main { max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }

.howto {
    background: var(--card); border: 1px solid var(--border); border-radius: 12px;
    margin-bottom: 20px; box-shadow: 0 2px 8px rgba(0,0,0,0.04); overflow: hidden;
}
.howto summary {
    cursor: pointer; padding: 12px 20px; font-weight: 700; font-size: 0.92em;
    color: var(--text); user-select: none; list-style: none;
    display: flex; align-items: center; gap: 8px;
}
.howto summary::-webkit-details-marker { display: none; }
.howto summary::after {
    content: '▸'; margin-left: auto; color: var(--muted);
    transition: transform 0.15s; font-size: 1.1em;
}
.howto[open] summary::after { transform: rotate(90deg); }
.howto summary:hover { color: var(--accent); }
.howto-body {
    padding: 4px 20px 16px; font-size: 0.9em; color: #334155;
    border-top: 1px solid var(--border);
}
.howto-body ul { margin: 10px 0 4px; padding-left: 20px; }
.howto-body li { margin-bottom: 6px; }
.howto-body code { background: #f1f5f9; padding: 1px 5px; border-radius: 3px; font-size: 0.95em; }

/* ---------- Tab strip ---------- */
.tabs {
    display: flex; gap: 6px; margin-bottom: 18px;
    background: var(--card); padding: 8px;
    border-radius: 12px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    width: fit-content;
}
.tab-btn {
    padding: 10px 22px; border: none; border-radius: 8px;
    background: transparent; color: var(--muted);
    font-size: 0.92em; font-weight: 700;
    cursor: pointer; transition: all 0.15s;
    font-family: inherit;
}
.tab-btn:hover { background: #f1f5f9; color: var(--text); }
.tab-btn.active { background: var(--accent); color: white; box-shadow: 0 3px 10px __ACCENT__55; }

/* ---------- Controls ---------- */
.controls {
    background: var(--card); border-radius: 12px; padding: 16px 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border);
    margin-bottom: 20px;
    display: flex; flex-wrap: wrap; gap: 12px; align-items: center;
}
.search-wrapper { position: relative; flex: 1; min-width: 260px; }
.search-wrapper input {
    width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none;
    transition: border 0.15s;
}
.search-wrapper input:focus { border-color: var(--accent); box-shadow: 0 0 0 3px __ACCENT__22; }
.search-wrapper::before {
    content: '🔍'; position: absolute; left: 14px; top: 50%;
    transform: translateY(-50%); font-size: 14px; opacity: 0.6;
}
.search-hint { font-size: 0.72em; color: var(--muted); margin-top: 4px; padding-left: 4px; }
.search-hint code { background: #f1f5f9; padding: 1px 5px; border-radius: 3px; }

.filter-label {
    display: flex; flex-direction: column; gap: 4px;
    font-size: 0.78em; color: var(--muted); font-weight: 600;
    text-transform: uppercase; letter-spacing: 0.3px;
}
.filter-select {
    padding: 9px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.9em; font-family: inherit;
    color: var(--text); min-width: 130px; cursor: pointer; outline: none;
    transition: border 0.15s;
}
.filter-select:focus { border-color: var(--accent); }
.filter-datalist { cursor: text; }
.filter-datalist::placeholder { color: #94a3b8; font-style: italic; }
.filter-year { min-width: 100px; }
.filter-year::placeholder { color: #94a3b8; }

.loading-banner {
    display: flex; align-items: center; gap: 10px;
    background: #fffbeb; border: 1px solid #fde68a; color: #92400e;
    border-radius: 10px; padding: 12px 18px; margin-bottom: 14px;
    font-size: 0.9em; font-weight: 600;
}
.loading-banner .load-emoji { animation: loadpulse 1s ease-in-out infinite; }
@keyframes loadpulse {
    0%, 100% { opacity: 0.4; }
    50% { opacity: 1; }
}
.loading-banner .load-progress { color: #d97706; font-weight: 700; }
.loading-banner.done { display: none; }
.loading-banner.error {
    background: #fef2f2; border-color: #fecaca; color: #b91c1c;
}
.loading-cell { text-align: center; color: var(--muted); padding: 40px 20px !important; font-style: italic; }

/* Column toggle */
.col-toggle-wrap { position: relative; }
.col-toggle-btn {
    padding: 9px 14px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-family: inherit; font-size: 0.88em; font-weight: 700;
    color: var(--muted); cursor: pointer; transition: all 0.15s;
    display: flex; align-items: center; gap: 6px;
}
.col-toggle-btn:hover { border-color: var(--accent); color: var(--accent); }
.col-panel {
    position: absolute; right: 0; top: calc(100% + 6px);
    background: white; border: 1px solid var(--border); border-radius: 10px;
    box-shadow: 0 10px 30px rgba(0,0,0,0.12);
    padding: 10px 14px; min-width: 220px; max-height: 320px; overflow-y: auto;
    z-index: 50; display: none;
}
.col-panel.open { display: block; }
.col-panel label {
    display: flex; align-items: center; gap: 8px;
    padding: 6px 4px; font-size: 0.88em; color: var(--text);
    cursor: pointer; border-radius: 4px;
}
.col-panel label:hover { background: #f8fafc; }
.col-panel input[type=checkbox] { cursor: pointer; }
.col-panel-actions {
    display: flex; gap: 8px; margin-bottom: 8px; padding-bottom: 8px;
    border-bottom: 1px solid var(--border);
}
.col-panel-actions button {
    flex: 1; padding: 6px 10px; border: 1px solid var(--border); border-radius: 6px;
    background: white; font-family: inherit; font-size: 0.82em; font-weight: 700;
    color: var(--text); cursor: pointer;
}
.col-panel-actions button:hover {
    border-color: var(--accent); color: var(--accent);
}

/* Export bar */
.export-bar { display: flex; gap: 8px; align-items: center; flex-wrap: wrap; margin-left: auto; }
.scope-select {
    padding: 8px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.88em; font-family: inherit;
    cursor: pointer; font-weight: 600; color: var(--muted);
}
.export-btn {
    padding: 9px 16px; border: none; border-radius: 8px;
    font-size: 0.88em; font-weight: 600; cursor: pointer;
    transition: all 0.15s; color: white; background: var(--accent); font-family: inherit;
}
.export-btn:hover { transform: translateY(-1px); box-shadow: 0 4px 12px __ACCENT__55; }
.export-btn.secondary { background: #64748b; }
.sel-counter {
    padding: 6px 12px; background: #fef3c7; color: #92400e;
    border-radius: 20px; font-size: 0.82em; font-weight: 700; white-space: nowrap;
}

/* ---------- Table ---------- */
.table-wrap {
    background: var(--card); border-radius: 12px; border: 1px solid var(--border);
    overflow: hidden; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
}
.table-scroll { max-height: 70vh; overflow: auto; }
table { width: 100%; border-collapse: collapse; font-size: 0.9em; }
thead th {
    background: #f1f5f9; padding: 12px 14px; text-align: left;
    font-weight: 700; color: #334155; font-size: 0.85em;
    text-transform: uppercase; letter-spacing: 0.3px;
    position: sticky; top: 0; z-index: 5;
    cursor: pointer; user-select: none;
    border-bottom: 2px solid var(--border); white-space: nowrap;
}
thead th:hover { background: #e2e8f0; }
thead th.sortable::after { content: ' ⇅'; opacity: 0.35; font-size: 0.85em; }
thead th.sorted-asc::after { content: ' ▲'; opacity: 1; color: var(--accent); }
thead th.sorted-desc::after { content: ' ▼'; opacity: 1; color: var(--accent); }
thead th.checkbox-col, tbody td.checkbox-col { width: 40px; text-align: center; padding: 8px; }
tbody td { padding: 11px 14px; border-bottom: 1px solid #f1f5f9; vertical-align: top; }
tbody tr:hover td { background: #f8fafc; }
tbody tr.selected td { background: #fef3c7 !important; }

/* MRSA pills */
.mrsa-pill { display: inline-block; padding: 3px 12px; border-radius: 12px; font-weight: 800; font-size: 0.82em; letter-spacing: 0.3px; }
.mrsa-positive { background: #fee2e2; color: #991b1b; }
.mrsa-negative { background: #dbeafe; color: #1e40af; }
.mrsa-unknown  { background: #f1f5f9; color: #64748b; font-style: italic; font-weight: 600; }

/* SCCmec type pills */
.sccmec-pill {
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    font-weight: 700; font-size: 0.82em;
    font-family: 'SF Mono', Monaco, monospace;
    white-space: nowrap;
}
.sccmec-I    { background: #dbeafe; color: #1e40af; }
.sccmec-II   { background: #d1fae5; color: #065f46; }
.sccmec-III  { background: #fef3c7; color: #92400e; }
.sccmec-IV   { background: #fee2e2; color: #991b1b; }
.sccmec-V    { background: #f3e8ff; color: #6b21a8; }
.sccmec-VI   { background: #ccfbf1; color: #115e59; }
.sccmec-VII  { background: #fce7f3; color: #9f1239; }
.sccmec-VIII { background: #ffedd5; color: #9a3412; }
.sccmec-X    { background: #f1f5f9; color: #475569; }
.sccmec-NA   { color: #94a3b8; font-style: italic; font-size: 0.9em; }

/* Subtype pill */
.subtype-pill {
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #ffedd5; color: #9a3412;
    font-weight: 700; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
}
.subtype-NA { color: #94a3b8; font-style: italic; }

/* Agreement pill */
.agree-pill { display: inline-block; padding: 3px 12px; border-radius: 12px; font-weight: 700; font-size: 0.82em; }
.agree-yes     { background: #d1fae5; color: #065f46; }
.agree-no      { background: #fee2e2; color: #991b1b; }
.agree-partial { background: #fef3c7; color: #92400e; }
.agree-none    { background: #f1f5f9; color: #64748b; font-style: italic; font-weight: 600; }

/* Continent pill */
.continent-pill {
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #e0f2fe; color: #0369a1;
    font-weight: 600; font-size: 0.85em;
}

/* Confidence */
.conf-high { color: #15803d; font-weight: 700; }
.conf-med  { color: #b45309; font-weight: 700; }
.conf-low  { color: #b91c1c; font-weight: 700; }

/* Mono small */
.mono-field {
    font-family: 'SF Mono', Monaco, monospace;
    font-size: 0.85em; color: #475569;
}
.dim { color: #94a3b8; font-style: italic; }

/* Genes expander */
.genes-expander { font-size: 0.85em; }
.genes-expander summary {
    cursor: pointer; color: var(--accent); font-weight: 700;
    padding: 2px 10px; background: #fef3c7; border-radius: 6px;
    display: inline-block; list-style: none;
}
.genes-expander summary::-webkit-details-marker { display: none; }
.genes-expander summary::before { content: '▸ '; }
.genes-expander[open] summary::before { content: '▾ '; }
.genes-expander .gene-tags {
    margin-top: 6px; display: flex; flex-wrap: wrap; gap: 4px;
    max-width: 400px; max-height: 220px; overflow: auto;
    padding: 8px; background: #f8fafc; border-radius: 6px;
    border: 1px solid #e2e8f0;
}
.gene-tag {
    display: inline-block;
    background: #fef3c7; color: #92400e;
    padding: 2px 8px; border-radius: 10px;
    font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
}
.ev-tags { display: flex; flex-wrap: wrap; gap: 4px; max-width: 340px; }
.ev-tags .gene-tag { background: #e0f2fe; color: #075985; }

/* ---------- Pagination ---------- */
.pagination {
    display: flex; gap: 12px; align-items: center; justify-content: center;
    padding: 14px 18px; background: #f8fafc;
    border-top: 1px solid var(--border); font-size: 0.88em; flex-wrap: wrap;
}
.pagination button {
    padding: 7px 14px; border: 1px solid var(--border); background: white;
    border-radius: 6px; cursor: pointer; font-weight: 600;
    color: var(--text); font-family: inherit;
}
.pagination button:hover:not(:disabled) { background: var(--accent); color: white; border-color: var(--accent); }
.pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.pagination .page-info { color: var(--muted); font-weight: 600; }
.page-size-label {
    display: flex; align-items: center; gap: 6px;
    font-size: 0.85em; color: var(--muted); font-weight: 600;
    margin-left: auto; white-space: nowrap;
}
.page-size-label select {
    padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px;
    background: white; font-family: inherit; font-size: 1em;
    cursor: pointer; font-weight: 700; color: var(--text);
}

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted); }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }

/* ---------- Footer ---------- */
.saurus-footer {
    background: var(--navy); color: #94a3b8; padding: 32px;
    text-align: center; font-size: 0.88em; margin-top: 60px;
}
.saurus-footer a { color: var(--gold); text-decoration: none; }
.saurus-footer a:hover { text-decoration: underline; }
.saurus-footer .footer-line { margin: 6px 0; }
.saurus-footer .full-name { color: #cbd5e1; font-size: 0.95em; letter-spacing: 0.2px; }

@media (max-width: 900px) {
    .saurus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .saurus-nav .brand-tagline { max-width: 100%; }
    .saurus-nav .brand-emoji { font-size: 3.6em; }
    .saurus-nav .brand-name { font-size: 2.2em; }
}
@media (max-width: 700px) {
    .controls { flex-direction: column; align-items: stretch; }
    .export-bar { margin-left: 0; }
    .page-header { padding: 28px 20px 24px; }
    main { padding: 20px 16px 40px; }
    .saurus-nav { padding: 14px 16px; }
    .page-size-label { margin-left: 0; }
    .tabs { width: 100%; flex-direction: column; }
}
"""
# ---------------------------------------------------------------------------
# JS (plain string; tokens replaced in build_html)
# ---------------------------------------------------------------------------
JS = r"""
const TAB_COLUMNS = __TAB_COLUMNS__;
const DEFAULT_VISIBILITY = __DEFAULT_VISIBILITY__;
const ACCENT = "__ACCENT__";
const STATS_URL = 'data/sccmec.json';
const MANIFEST_URL = 'data/sccmec_manifest.json';
const chunkUrl = i => 'data/sccmec_genomes.' + String(i).padStart(3, '0') + '.json';
const COL_KEY_PREFIX = 'saurus_sccmec_cols_v2_';
const NA_LABEL = 'Not Assigned';

let STATS = null;
let activeTab = 'unified';
let ALL_GENOMES = [];
let filtered = [];
let currentPage = 1;
let pageSize = 100;
let sortKey = null;
let sortAsc = true;
let dataLoaded = false;
const selected = new Set();

const tbody = document.getElementById('table-body');
const thead = document.getElementById('table-head');
const searchInput = document.getElementById('search');
const paginationEl = document.getElementById('pagination');
const selCounter = document.getElementById('sel-counter');
const statRow = document.getElementById('stat-row');
const colPanel = document.getElementById('col-panel');
const colToggleBtn = document.getElementById('col-toggle-btn');
const loadBanner = document.getElementById('load-banner');
const loadText = document.getElementById('load-text');
const yearFrom = document.getElementById('year-from');
const yearTo = document.getElementById('year-to');

// ---------- loading banner ----------
function setProgress(done, total) {
    loadText.innerHTML = '⏳ Loading genomes… <span class="load-progress">' +
        done.toLocaleString() + ' / ' + total.toLocaleString() + ' rows</span>';
}
function loadingDone() {
    loadBanner.classList.add('done');
}
function loadFail(msg) {
    loadBanner.classList.remove('done');
    loadBanner.classList.add('error');
    loadBanner.querySelector('.load-emoji').textContent = '⚠️';
    loadText.innerHTML = 'Failed to load data: ' + esc(msg) +
        ' — try a hard refresh (Ctrl+Shift+R).';
}

// ---------- helpers ----------
function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}
function extractRoman(s) {
    const m = String(s).match(/(XIII|XII|XI|VIII|VII|VI|IV|IX|X|V|III|II|I)/);
    return m ? m[1] : 'X';
}
function naVal(v) {
    return v == null || v === '' || v === '—' || v === 'nan';
}

const NCBI_URLS = {
    accession:  'https://www.ncbi.nlm.nih.gov/datasets/genome/',
    biosample:  'https://www.ncbi.nlm.nih.gov/biosample/',
    bioproject: 'https://www.ncbi.nlm.nih.gov/bioproject/',
    sra:        'https://www.ncbi.nlm.nih.gov/sra/',
    wgs:        'https://www.ncbi.nlm.nih.gov/nuccore/'
};
function ncbiLink(v, base) {
    if (!v || v === 'NA' || v.toLowerCase() === 'na' || v === '—')
        return '<span class="dim">—</span>';
    return '<a class="ext-link" target="_blank" rel="noopener" href="'
        + (base || NCBI_URLS.sra) + encodeURIComponent(v) + '">' + esc(v) + '</a>';
}

// ---------- stat cards ----------
function renderStats() {
    const cards = [
        { value: STATS.total.toLocaleString(), label: 'Total Samples' },
        { value: STATS.mrsa.toLocaleString(), label: 'MRSA (' + STATS.mrsa_rate + '%)' },
        { value: STATS.mssa.toLocaleString(), label: 'MSSA (' + STATS.mssa_rate + '%)' },
        { value: STATS.unknown.toLocaleString(), label: 'Unknown MRSA' },
        { value: STATS.cge_typed.toLocaleString(), label: 'CGE-typed' },
        { value: STATS.rpet_typed.toLocaleString(), label: 'RPet-typed' },
        { value: STATS.subtype_typed.toLocaleString(), label: 'Subtype-typed' },
        { value: STATS.agree_rate + '%', label: 'CGE↔RPet Agreement' },
    ];
    statRow.innerHTML = cards.map(c =>
        '<div class="stat-card"><div class="value">' + c.value + '</div><div class="label">' + c.label + '</div></div>'
    ).join('');
    document.getElementById('generated-at').textContent = STATS.generated;
}

// ---------- column state (persisted per tab) ----------
function getColumnState(tab) {
    const cols = TAB_COLUMNS[tab];
    const saved = localStorage.getItem(COL_KEY_PREFIX + tab);
    if (saved) {
        try {
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === cols.length) return arr;
        } catch (e) {}
    }
    return DEFAULT_VISIBILITY[tab].slice();
}
function saveColumnState(tab, state) {
    localStorage.setItem(COL_KEY_PREFIX + tab, JSON.stringify(state));
}
function getVisibleColumns() {
    const state = getColumnState(activeTab);
    return TAB_COLUMNS[activeTab].filter((c, i) => state[i]);
}

// ---------- column panel ----------
function renderColumnPanel() {
    const cols = TAB_COLUMNS[activeTab];
    const state = getColumnState(activeTab);
    colPanel.innerHTML =
        '<div class="col-panel-actions">' +
        '<button type="button" id="cols-show-all">Show all</button>' +
        '<button type="button" id="cols-reset">Reset</button>' +
        '</div>' +
        cols.map((col, i) =>
            '<label><input type="checkbox" data-col-idx="' + i + '"' + (state[i] ? ' checked' : '') +
            '><span>' + esc(col.label) + '</span></label>'
        ).join('');
    colPanel.querySelectorAll('input[type=checkbox]').forEach(cb => {
        cb.addEventListener('change', e => {
            const idx = parseInt(e.target.dataset.colIdx, 10);
            const newState = getColumnState(activeTab);
            newState[idx] = e.target.checked;
            saveColumnState(activeTab, newState);
            renderHead();
            renderBody();
        });
    });
    document.getElementById('cols-show-all').addEventListener('click', () => {
        const state = TAB_COLUMNS[activeTab].map(() => true);
        saveColumnState(activeTab, state);
        renderColumnPanel();
        renderHead();
        renderBody();
    });
    document.getElementById('cols-reset').addEventListener('click', () => {
        saveColumnState(activeTab, DEFAULT_VISIBILITY[activeTab].slice());
        renderColumnPanel();
        renderHead();
        renderBody();
    });
}

colToggleBtn.addEventListener('click', e => {
    e.stopPropagation();
    colPanel.classList.toggle('open');
});
document.addEventListener('click', e => {
    if (!colPanel.contains(e.target) && e.target !== colToggleBtn) colPanel.classList.remove('open');
});

// ---------- table head ----------
function renderHead() {
    // A sort key that belongs to another tab no longer makes sense here
    if (sortKey && !TAB_COLUMNS[activeTab].some(c => c.key === sortKey)) {
        sortKey = null;
        sortAsc = true;
    }
    const cols = getVisibleColumns();
    let html = '<tr><th class="checkbox-col"><input type="checkbox" id="select-all"></th>';
    for (const col of cols) {
        let cls = 'sortable';
        if (col.key === sortKey) cls += sortAsc ? ' sorted-asc' : ' sorted-desc';
        html += '<th class="' + cls + '" data-key="' + esc(col.key) + '">' + esc(col.label) + '</th>';
    }
    html += '</tr>';
    thead.innerHTML = html;

    thead.querySelectorAll('th.sortable').forEach(th => {
        th.addEventListener('click', () => {
            const key = th.dataset.key;
            if (sortKey === key) sortAsc = !sortAsc;
            else { sortKey = key; sortAsc = true; }
            applySort();
            renderHead();
            renderBody();
        });
    });

    document.getElementById('select-all').addEventListener('change', e => {
        if (e.target.checked) filtered.forEach(r => selected.add(r.accession));
        else filtered.forEach(r => selected.delete(r.accession));
        renderBody();
    });
}

// ---------- search ----------
function rowMatches(row, term) {
    if (!term) return true;
    const tokens = term.toLowerCase().trim().split(/\s+/).filter(Boolean);
    for (const tok of tokens) {
        let found = false;
        for (const k in row) {
            if (String(row[k] == null ? '' : row[k]).toLowerCase().includes(tok)) {
                found = true; break;
            }
        }
        if (!found) return false;
    }
    return true;
}

// ---------- sort ----------
function applySort() {
    if (!sortKey) return;
    filtered.sort((a, b) => {
        const av = a[sortKey] == null ? '' : a[sortKey];
        const bv = b[sortKey] == null ? '' : b[sortKey];
        const an = parseFloat(String(av).replace(/[^0-9.\-]/g, ''));
        const bn = parseFloat(String(bv).replace(/[^0-9.\-]/g, ''));
        if (!isNaN(an) && !isNaN(bn)) return sortAsc ? an - bn : bn - an;
        return sortAsc
            ? String(av).localeCompare(String(bv))
            : String(bv).localeCompare(String(av));
    });
}

// ---------- filters ----------
function applyFilters() {
    if (!dataLoaded) return;
    const term = searchInput.value.trim();
    const activeFilters = {};
    document.querySelectorAll('.filter-select').forEach(sel => {
        const key = sel.dataset.filterKey;
        if (!key) return;          // year from/to inputs have no filter key
        const raw = (sel.value || '').trim();
        if (!raw) return;
        // Datalist inputs only filter when the typed value exactly matches an option
        if (sel.classList.contains('filter-datalist')) {
            const dl = document.getElementById('dl-' + key);
            const valid = dl ? Array.from(dl.options).some(o => o.value === raw) : true;
            if (!valid) return;
        }
        activeFilters[key] = raw;
    });

    const yf = parseInt(yearFrom.value, 10);
    const yt = parseInt(yearTo.value, 10);
    const yearActive = !isNaN(yf) || !isNaN(yt);

    filtered = ALL_GENOMES.filter(row => {
        if (!rowMatches(row, term)) return false;
        for (const k in activeFilters) {
            if (String(row[k] == null ? '' : row[k]) !== activeFilters[k]) return false;
        }
        if (yearActive) {
            const y = parseInt(String(row.year == null ? '' : row.year), 10);
            if (isNaN(y)) return false;
            if (!isNaN(yf) && y < yf) return false;
            if (!isNaN(yt) && y > yt) return false;
        }
        return true;
    });

    applySort();
    currentPage = 1;
    renderBody();
    renderPagination();
}

// ---------- body ----------
function getVisibleRows() {
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}

function renderBody() {
    const cols = getVisibleColumns();
    if (!dataLoaded) {
        tbody.innerHTML = '<tr><td class="loading-cell" colspan="' + (cols.length + 1) + '">Waiting for data…</td></tr>';
        return;
    }
    const rows = getVisibleRows();
    if (rows.length === 0) {
        tbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '"><div class="empty-state"><div class="icon">🔍</div><div>No matching rows</div></div></td></tr>';
        updateSelCounter(); updateSelectAll(); return;
    }
    tbody.innerHTML = rows.map(row => {
        const isSel = selected.has(row.accession);
        let cells = '<td class="checkbox-col"><input type="checkbox" class="row-check" data-acc="' + esc(row.accession) + '"' + (isSel ? ' checked' : '') + '></td>';
        for (const col of cols) {
            cells += '<td>' + formatCell(col.key, row[col.key]) + '</td>';
        }
        return '<tr class="' + (isSel ? 'selected' : '') + '" data-acc="' + esc(row.accession) + '">' + cells + '</tr>';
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
    const allSel = filtered.length > 0 && filtered.every(r => selected.has(r.accession));
    const anySel = filtered.some(r => selected.has(r.accession));
    cb.checked = allSel;
    cb.indeterminate = anySel && !allSel;
}

// ---------- cell formatting ----------
function formatCell(key, val) {
    const v = val == null ? '' : String(val);
    if (key === 'accession') {
        if (!v) return '<span class="dim">—</span>';
        return '<a class="acc-link" target="_blank" rel="noopener" href="'
            + NCBI_URLS.accession + encodeURIComponent(v) + '">' + esc(v) + '</a>';
    }
    if (key === 'biosample')  return ncbiLink(v, NCBI_URLS.biosample);
    if (key === 'bioproject') return ncbiLink(v, NCBI_URLS.bioproject);
    if (key === 'sra_experiment') return ncbiLink(v, NCBI_URLS.sra);
    if (key === 'sra_run') {
        const runs = String(v).split(/[;,\s]+/).map(s => s.trim())
            .filter(s => s && s !== 'NA');
        if (!runs.length) return '<span class="dim">—</span>';
        return runs.map(r => ncbiLink(r, NCBI_URLS.sra)).join(' ');
    }
    if (key === 'wgs_accession') return ncbiLink(v, NCBI_URLS.wgs);

    if (key.indexOf('mrsa') !== -1) {
        const u = v.toUpperCase();
        let cls = 'mrsa-unknown';
        if (u === 'MRSA') cls = 'mrsa-positive';
        else if (u === 'MSSA') cls = 'mrsa-negative';
        return '<span class="mrsa-pill ' + cls + '">' + esc(v || '—') + '</span>';
    }

    if (key.indexOf('sccmec_type') !== -1) {
        if (v === NA_LABEL || naVal(v)) {
            return '<span class="sccmec-NA">Not Assigned</span>';
        }
        const roman = extractRoman(v);
        return '<span class="sccmec-pill sccmec-' + roman + '">' + esc(v) + '</span>';
    }

    if (key === 'rpet_subtype') {
        if (v === NA_LABEL || naVal(v)) {
            return '<span class="subtype-NA">—</span>';
        }
        return '<span class="subtype-pill">' + esc(v) + '</span>';
    }

    if (key === 'sccmec_agreement') {
        const map = { 'Agree': 'agree-yes', 'Disagree': 'agree-no', 'One Missing': 'agree-partial', 'Both Missing': 'agree-none' };
        const cls = map[v] || 'agree-none';
        return '<span class="agree-pill ' + cls + '">' + esc(v || '—') + '</span>';
    }

    if (key === 'continent') {
        if (naVal(v) || v === 'Unknown' || v === 'Other') return '<span class="dim">' + esc(v || '—') + '</span>';
        return '<span class="continent-pill">' + esc(v) + '</span>';
    }

    if (key === 'cge_confidence') {
        const u = v.toUpperCase();
        let cls = '';
        if (u.indexOf('VERY') !== -1) cls = 'conf-high';
        else if (u.indexOf('HIGH') !== -1) cls = 'conf-high';
        else if (u.indexOf('MEDIUM') !== -1 || u.indexOf('MODERATE') !== -1) cls = 'conf-med';
        else if (u.indexOf('LOW') !== -1) cls = 'conf-low';
        return cls ? '<span class="' + cls + '">' + esc(v) + '</span>' : esc(v);
    }

    if (key === 'rpet_genes') {
        if (naVal(v) || v === NA_LABEL) return '<span class="dim">—</span>';
        const genes = v.split(';').map(g => g.trim()).filter(Boolean);
        if (genes.length === 0) return '<span class="dim">—</span>';
        const tags = genes.map(g => '<span class="gene-tag">' + esc(g) + '</span>').join('');
        return '<details class="genes-expander"><summary>' + genes.length + ' gene' + (genes.length === 1 ? '' : 's') + '</summary><div class="gene-tags">' + tags + '</div></details>';
    }

    if (key === 'cge_evidence') {
        if (naVal(v)) return '<span class="dim">—</span>';
        const ev = v.split(/\s+/).filter(Boolean);
        const tags = ev.map(e => '<span class="gene-tag">' + esc(e) + '</span>').join('');
        return '<div class="ev-tags">' + tags + '</div>';
    }

    if (key === 'rpet_mec_class' || key === 'rpet_ccr_complexes' || key === 'cge_prediction_method') {
        if (naVal(v)) return '<span class="dim">—</span>';
        return '<span class="mono-field">' + esc(v) + '</span>';
    }

    return esc(v);
}

// ---------- pagination ----------
function renderPagination() {
    const totalPages = Math.max(1, Math.ceil(filtered.length / pageSize));
    paginationEl.innerHTML =
        '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>← Prev</button>' +
        '<span class="page-info">Page ' + currentPage + ' / ' + totalPages + ' · ' + filtered.length.toLocaleString() + ' rows</span>' +
        '<button id="next-page"' + (currentPage === totalPages ? ' disabled' : '') + '>Next →</button>' +
        '<label class="page-size-label">Show <select id="page-size">' +
        '<option value="20"' + (pageSize === 20 ? ' selected' : '') + '>20</option>' +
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

// ---------- selection counter ----------
function updateSelCounter() {
    selCounter.textContent = selected.size.toLocaleString() + ' selected';
}

// ---------- tab switching ----------
document.querySelectorAll('.tab-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
        btn.classList.add('active');
        activeTab = btn.dataset.tab;
        renderColumnPanel();
        renderHead();
        applyFilters();
    });
});

// ---------- export ----------
function getExportRows() {
    const scope = document.getElementById('export-scope').value;
    if (scope === 'selected') return ALL_GENOMES.filter(r => selected.has(r.accession));
    return filtered;
}
function download(filename, content, mime) {
    const blob = new Blob([content], { type: mime + ';charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    URL.revokeObjectURL(url);
}

document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        const fmt = btn.dataset.fmt;
        const rows = getExportRows();
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'saurus_sccmec_' + stamp;
        const cols = getVisibleColumns();

        if (fmt === 'tsv' || fmt === 'csv') {
            const sep = fmt === 'tsv' ? '\t' : ',';
            const quote = fmt === 'csv';
            const hdr = cols.map(c => quote ? '"' + c.label + '"' : c.label).join(sep);
            const lines = [hdr];
            for (const r of rows) {
                const vals = cols.map(c => {
                    const v = String(r[c.key] == null ? '' : r[c.key]);
                    if (quote) return '"' + v.replace(/"/g, '""') + '"';
                    return v.replace(/\t/g, ' ');
                });
                lines.push(vals.join(sep));
            }
            download(base + '.' + fmt, lines.join('\n'), fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
        } else if (fmt === 'json') {
            const out = rows.map(r => {
                const o = {};
                for (const c of cols) o[c.key] = r[c.key];
                return o;
            });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        } else if (fmt === 'accessions') {
            download(base + '_accessions.txt', rows.map(r => r.accession).join('\n'), 'text/plain');
        } else if (fmt === 'sra') {
            const runs = [...new Set(rows.flatMap(r => String(r.sra_run || '').split(',').map(s => s.trim()).filter(s => s && s !== 'NA')))].sort();
            download(base + '_sra_runs.txt', runs.join('\n') + '\n', 'text/plain');
        } else if (fmt === 'biosample') {
            const samples = [...new Set(rows.map(r => (r.biosample || '').trim()).filter(Boolean))].sort();
            download(base + '_biosamples.txt', samples.join('\n') + '\n', 'text/plain');
        } else if (fmt === 'bioproject') {
            const projects = [...new Set(rows.map(r => (r.bioproject || '').trim()).filter(Boolean))].sort();
            download(base + '_bioprojects.txt', projects.join('\n') + '\n', 'text/plain');
        }
    });
});

// ---------- wire up ----------
searchInput.addEventListener('input', () => {
    clearTimeout(window._searchTimer);
    window._searchTimer = setTimeout(applyFilters, 180);
});
document.querySelectorAll('.filter-select').forEach(sel => {
    sel.addEventListener('change', applyFilters);
});
let _yearTimer = null;
function yearChanged() {
    clearTimeout(_yearTimer);
    _yearTimer = setTimeout(applyFilters, 250);
}
yearFrom.addEventListener('input', yearChanged);
yearTo.addEventListener('input', yearChanged);

// ---------- init ----------
renderHead();
renderBody();

(async function init() {
    try {
        const sres = await fetch(STATS_URL);
        if (!sres.ok) throw new Error('HTTP ' + sres.status + ' on stats');
        STATS = await sres.json();
        renderStats();
    } catch (e) { loadFail('stats — ' + (e.message || e)); return; }

    let manifest;
    try {
        const mres = await fetch(MANIFEST_URL);
        if (!mres.ok) throw new Error('HTTP ' + mres.status + ' on manifest');
        manifest = await mres.json();
    } catch (e) { loadFail('manifest — ' + (e.message || e)); return; }

    setProgress(0, manifest.total);
    try {
        for (let ci = 1; ci <= manifest.chunks; ci++) {
            const res = await fetch(chunkUrl(ci));
            if (!res.ok) throw new Error('HTTP ' + res.status + ' on chunk ' + ci);
            const part = await res.json();
            ALL_GENOMES = ALL_GENOMES.concat(part);
            setProgress(ALL_GENOMES.length, manifest.total);
            if (ci === 1) { renderHead(); renderColumnPanel(); }
            dataLoaded = true;
            applyFilters();
        }
        loadingDone();
    } catch (e) { loadFail(e.message || e); }
})();
"""
# ---------------------------------------------------------------------------
# HTML builder
# ---------------------------------------------------------------------------
def build_html(rows, stats):
    tab_columns_json = json.dumps(TAB_COLUMNS, ensure_ascii=False)
    default_vis_json = json.dumps(DEFAULT_VISIBILITY)
    filter_html = build_filter_html(stats)
    year_from_ph = str(stats.get("year_min") or "1900")
    year_to_ph = str(stats.get("year_max") or "2026")
    sub = "data"

    css = CSS.replace("__ACCENT__", MODULE_ACCENT)
    js = (JS.replace("__TAB_COLUMNS__", tab_columns_json)
            .replace("__DEFAULT_VISIBILITY__", default_vis_json)
            .replace("__ACCENT__", MODULE_ACCENT))

    return f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{MODULE_TITLE} — SAURUS</title>
<style>
{css}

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
</style>
</head>
<body>

<nav class="saurus-nav">
    <a class="brand" href="../index.html">
        <span class="brand-emoji">🦖</span>
        <span class="brand-text">
            <span class="brand-name">SAURUS</span>
            <span class="brand-tagline">Staphylococcus aureus Unified Resource for Universal Surveillance</span>
        </span>
    </a>
    <div class="links">
        <a href="../index.html">Home</a>
        <a href="../pages/mlst.html">MLST</a>
        <a href="../pages/spa.html">spa</a>
        <a href="../pages/sccmec.html" class="active">SCCmec</a>
        <a href="../pages/capsule.html">Capsule</a>
        <a href="../pages/agr.html">agr</a>
        <a href="../pages/mrsa.html">MRSA</a>
        <a href="../pages/amr.html">AMR</a>
        <a href="../pages/vfdb.html">Virulence</a>
        <a href="../pages/plasmid.html">Plasmid</a>
        <a href="../statistics.html">Statistics</a>
        <a href="../trends.html">Trends</a>
        <a href="../compare.html">Compare</a>
        <a href="../geography.html">Geography</a>
        <a href="../lineages.html">Lineages</a>
        <a href="../downloads.html">Downloads</a>
        <a href="../manual.html">CLI Manual</a>
        <a href="../about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <h1>{MODULE_TITLE}</h1>
    <div class="subtitle">{MODULE_SUBTITLE}</div>
    <div class="stat-row" id="stat-row"></div>
</header>

<main>
    <details class="howto">
        <summary>How to read this page</summary>
        <div class="howto-body">
            <ul>
                <li><strong>SCCmec</strong> is the staphylococcal cassette chromosome carrying the methicillin-resistance
                    gene <code>mecA</code>/<code>mecC</code>. It is classified into types I–XIII by the combination of its
                    <code>mec</code> complex and <code>ccr</code> gene complex; subtypes are lettered (IIA, IIB, …).</li>
                <li><strong>CGE tab</strong> — types assigned by
                    <a href="https://cge.food.dtu.dk/services/SCCmecFinder/" target="_blank" rel="noopener">CGE SCCmecFinder</a>,
                    with its Confidence and Evidence tags. Missing/uncalled types are shown as <em>Not Assigned</em>.</li>
                <li><strong>RPet tab</strong> — types assigned with Robert Petit III's
                    <a href="https://github.com/rpetit3/sccmec" target="_blank" rel="noopener">SCCmec scheme</a>
                    (shortened <strong>RPet</strong> here), called through StaphScope. It reports the type,
                    subtype, mec class, ccr complexes and the SCCmec genes present.</li>
                <li><strong>Unified tab</strong> merges both callers per genome: MRSA status prefers RPet and falls back to
                    CGE, and <em>Agreement</em> compares the two roman-numeral types —
                    <em>Agree</em>, <em>Disagree</em>, <em>One Missing</em> or <em>Both Missing</em>.</li>
                <li>Use the ⚙ <strong>Columns</strong> menu to reveal hidden fields — including the 14 NCBI
                    assembly/QC columns (contigs, N50, GC %, CheckM, platform, …) — and <em>Show all</em>/<em>Reset</em>
                    on each tab. Type, subtype and source boxes are searchable; the continent is derived from
                    the sampling country.</li>
                <li><strong>Downloading genomes (bioinformaticians):</strong> every
                    <em>Accession</em> cell is a clickable link to that genome's record at NCBI
                    (BioSample, BioProject, WGS and SRA cells link out too — toggle them on in
                    <strong>⚙ Columns</strong>). To batch-download assemblies: export with
                    <strong>🧬 Accessions</strong>, then run
                    <code>datasets download genome accession --inputfile accessions.txt</code>
                    from the NCBI Datasets command-line tools.</li>
                <li><strong>Downloading raw reads — no tools to install:</strong>
                    (1) export <strong>📥 SRA Runs</strong> (or click any SRA run cell in the table);
                    (2) open <a href="https://sra-explorer.info/" target="_blank" rel="noopener">SRA Explorer</a>
                    and paste the run accession(s) (SRR…) into the search box, then
                    <em>Add to collection</em>;
                    (3) click <em>Bash script for downloading FastQ</em> and copy it;
                    (4) paste into your terminal — <code>curl</code>/<code>wget</code> saves each
                    <code>.fastq.gz</code> directly. Prefer retries and logging? Use
                    <code>fastq-dl</code> instead, one run per line:
                    <code>while read acc; do fastq-dl --accession "$acc" --provider SRA --outdir fastqs; done &lt; saurus_sccmec_sra_runs.txt</code></li>
            </ul>
        </div>
    </details>

    <div class="tabs">
        <button class="tab-btn active" data-tab="unified">Unified (CGE + RPet)</button>
        <button class="tab-btn" data-tab="cge">CGE only</button>
        <button class="tab-btn" data-tab="rpet">RPet only</button>
    </div>

    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="search" placeholder="Search accession, SCCmec type, subtype, genes...">
            </div>
            <div class="search-hint">
                Tip: search across <em>all</em> fields — including hidden columns
            </div>
        </div>
        {filter_html}
        <label class="filter-label">
            <span>Year from</span>
            <input class="filter-select filter-year" type="text" id="year-from"
                   placeholder="{year_from_ph}" inputmode="numeric" autocomplete="off">
        </label>
        <label class="filter-label">
            <span>Year to</span>
            <input class="filter-select filter-year" type="text" id="year-to"
                   placeholder="{year_to_ph}" inputmode="numeric" autocomplete="off">
        </label>
        <div class="col-toggle-wrap">
            <button class="col-toggle-btn" id="col-toggle-btn">⚙ Columns</button>
            <div class="col-panel" id="col-panel"></div>
        </div>
        <div class="export-bar">
            <span class="sel-counter" id="sel-counter">0 selected</span>
            <select class="scope-select" id="export-scope">
                <option value="visible">Visible rows</option>
                <option value="selected">Selected rows</option>
            </select>
            <button class="export-btn" data-fmt="tsv">⬇ TSV</button>
            <button class="export-btn" data-fmt="csv">⬇ CSV</button>
            <button class="export-btn" data-fmt="json">⬇ JSON</button>
            <button class="export-btn secondary" data-fmt="accessions">🧬 Accessions</button>
            <button class="export-btn secondary" data-fmt="biosample">🧪 BioSamples</button>
            <button class="export-btn secondary" data-fmt="sra">📥 SRA Runs</button>
            <button class="export-btn secondary" data-fmt="bioproject">📦 BioProjects</button>
        </div>
    </div>

    <div class="loading-banner" id="load-banner">
        <span class="load-emoji">⏳</span>
        <span id="load-text">⏳ Loading genomes…</span>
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
          <li><a href="../manual.html">CLI manual</a> · <a href="../about.html">About</a></li>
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

<script>
{js}
</script>
</body>
</html>'''


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Generate the SCCmec page for SAURUS")
    parser.add_argument("-c", "--cge", default=CGE_INPUT, help="CGE TSV (default: %(default)s)")
    parser.add_argument("-r", "--rpet", default=RPET_INPUT, help="RPet TSV (default: %(default)s)")
    parser.add_argument("-o", "--output", default="../docs/pages/sccmec.html",
                        help="Output HTML (default: %(default)s)")
    args = parser.parse_args()

    cge_path = Path(args.cge)
    rpet_path = Path(args.rpet)
    out_path = Path(args.output)

    if not cge_path.exists() and not rpet_path.exists():
        print("❌ Neither sccmec_cge_all.tsv nor sccmec_rpet_all.tsv found", file=sys.stderr)
        sys.exit(1)

    print("=" * 60)
    print("SAURUS SCCmec PAGE GENERATOR (v2.1)")
    print("=" * 60)

    print(f"📖 Reading {cge_path.name}")
    cge_data = load_cge(cge_path)
    print(f"   {len(cge_data):,} CGE rows")

    print(f"📖 Reading {rpet_path.name}")
    rpet_data = load_rpet(rpet_path)
    print(f"   {len(rpet_data):,} RPet rows")

    print("🔗 Building merged view...")
    rows = merge_rows(cge_data, rpet_data)
    print(f"   {len(rows):,} unique accessions")

    stats = compute_stats(rows)

    cont_mapped = sum(
        1 for r in rows
        if r.get("continent") not in ("", "Unknown", "Other")
    )
    cont_rate = round(cont_mapped / len(rows) * 100, 1) if rows else 0

    print("📊 Computing stats...")
    print(f"   MRSA {stats['mrsa']:,} · MSSA {stats['mssa']:,} · "
          f"Unknown {stats['unknown']:,}")
    print(f"   CGE typed {stats['cge_typed']:,} · RPet typed {stats['rpet_typed']:,} · "
          f"Subtype {stats['subtype_typed']:,}")
    print(f"   Agreement {stats['agree_rate']}% "
          f"(agree {stats['agree']:,} · disagree {stats['disagree']:,} · "
          f"one-missing {stats['one_missing']:,} · both-missing {stats['both_missing']:,})")
    if stats["year_min"]:
        print(f"   Year range: {stats['year_min']}–{stats['year_max']}")
    print(f"   Continent mapped: {cont_mapped:,}/{len(rows):,} ({cont_rate}%)")

    print("📦 Writing chunked data…")
    write_data(rows, stats, out_path.parent / "data")

    print("🎨 Building HTML...")
    html_doc = build_html(rows, stats)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html_doc, encoding="utf-8")
    print(f"   Shell:             {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    print("✅ Done.")


if __name__ == "__main__":
    main()