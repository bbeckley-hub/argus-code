#!/usr/bin/env python3
"""
generate_spa.py — SAURUS spa typing browser (v2.1).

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
  - Genome rows now load from chunked JSON in pages/data/ instead of being
    injected inline into the HTML. The page stays small and fills in with
    a visible loading banner as each chunk arrives.
  - Year range filter (from / to).
  - Continent column + filter, derived from country.
  - Columns panel with Show all / Reset; storage key bumped to
    saurus_spa_cols_v2 (the column set changed).
  - The 14 NCBI assembly/QC columns (same set as Geography/MLST) are baked
    in and read straight from metadata.tsv.
  - Novel spa types handled properly: a spa_Type value that is not a tNNN
    type but looks like a repeat pattern (e.g. 26-23-17-34-...) is a real
    typing result that just is not registered in the spa database yet.
    Those rows are labelled "Novel spa type", counted separately, and no
    longer inflate the unique spa type counts.
  - Collapsible "How to read this page" panel: Ridom SpaServer definitions
    and the spaTyper scoring done through StaphScope.

Everything from v0.2.x is preserved: tNNN exact search tokens, all seven
export formats, table sorting, row selection, pagination.

Reads:   spa_all.tsv, metadata.tsv (via saurus_common)
Writes:  ../docs/pages/spa.html
         ../docs/pages/data/spa.json            (aggregates + filter values)
         ../docs/pages/data/spa_manifest.json   ({"chunks": n, "total": n})
         ../docs/pages/data/spa_genomes.001.json ...

Run from ~/saurus/merged:
    python generate_spa.py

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
from collections import Counter, defaultdict

import saurus_common

# =========================================================================
# CONFIG
# =========================================================================
MODULE_KEY      = "spa"
MODULE_TITLE    = "spa Typing"
MODULE_SUBTITLE = "Staphylococcal Protein A Typing"
MODULE_ACCENT   = "#10b981"        # green
SAMPLE_COL      = "accession"
CHUNK_SIZE      = 12800            # rows per genomes JSON file

METADATA_FILE = "metadata.tsv"
META = saurus_common.load_metadata(METADATA_FILE)

DISPLAY_COLUMNS = [
    ("accession",        "Accession",       "string"),
    ("spa_Type_display", "spa Type",        "string"),
    ("Repeat_Pattern",   "Repeat Pattern",  "string"),
    ("Repeat_Count",     "Repeat Count",    "number"),
    ("Confidence",       "Confidence",      "string"),
    ("Status",           "Status",          "string"),
    ("Identity",         "Identity",        "string"),
    ("Coverage",         "Coverage",        "string"),
    ("continent",        "Continent",       "string"),
    ("strain",  "Strain",           "string"),
    ("year",    "Collection Year",  "string"),
]


def _merge_columns(base, extra):
    have = {c[0] for c in base}
    for col in extra:
        if col[0] not in have:
            base.append(col)
            have.add(col[0])


_merge_columns(DISPLAY_COLUMNS, saurus_common.META_DISPLAY_COLUMNS)

FILTER_COLUMNS = [
    ("spa_Type_display", "spa Type"),
    ("Confidence",       "Confidence"),
    ("Status",           "Status"),
    ("year",             "Collection Year"),
    ("continent",        "Continent"),
    ("source",           "Source"),
]
_merge_columns(FILTER_COLUMNS, saurus_common.META_FILTER_COLUMNS)

# Fields that become searchable datalist inputs instead of plain dropdowns
DATALIST_FIELDS = {"spa_Type_display", "source"}

# Columns hidden by default in the table (toggle via the Columns panel)
HIDDEN_DEFAULT = {
    "bioproject", "biosample", "sra_run", "sra_experiment",
    "strain_ncbi", "isolate", "wgs_accession",
    "genome_length", "chromosomes", "contigs", "contig_n50",
    "scaffold_n50", "scaffolds", "gc_percent",
    "sequencing_tech", "sequencing_tech_raw",
    "checkm_completeness", "checkm_contamination",
    "assembly_level", "submitter", "refseq_category", "seq_rel_date",
}

# Exact-match search column for "t<digits>" tokens
SPA_EXACT_COLUMN = "spa_Type_display"

NA = "—"
NA_TOKENS = {"", "na", "n/a", "none", "unknown", "missing", "not determined",
             "not collected", "not provided", "nan", "restricted access", "-"}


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
# spa type cleaning: registered / novel / not assigned
# ---------------------------------------------------------------------------
SPA_TYPE_RE = re.compile(r"^t\d+$", re.IGNORECASE)
REPEAT_RE   = re.compile(r"^\d+(?:-\d+)+$")

NOVEL_LABEL = "Novel spa type"
NOVEL_TITLE = ("Repeat pattern typed but not registered in the spa "
               "database — raw pattern in the Repeat Pattern column")


def clean_spa_type(raw):
    """Classify a spa_Type value as (display_value, category).

      registered   — a tNNN type present in the spa database
      novel        — a repeat pattern was typed but the type is not in the
                     spa database, so it has no tNNN yet
      not_assigned — nothing usable in the field
    """
    s = str(raw or "").strip()
    if not s or s.lower() in NA_TOKENS or s in ("ND", "None", "Not Assigned"):
        return "Not Assigned", "not_assigned"
    if SPA_TYPE_RE.match(s):
        return s, "registered"
    if REPEAT_RE.match(s):
        return NOVEL_LABEL, "novel"
    return "Not Assigned", "not_assigned"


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
    v = (row.get(key) or "").strip()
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


# ---------------------------------------------------------------------------
# NCBI assembly/QC columns (same set as the Geography/MLST pages)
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

# Read the new columns straight from metadata.tsv so they fill even when
# saurus_common doesn't attach them. Tiled once at startup.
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

_merge_columns(DISPLAY_COLUMNS, NCBI_COLUMNS)


# ---------------------------------------------------------------------------
# spa loader
# ---------------------------------------------------------------------------
def load_tsv(path: Path) -> list[dict]:
    """Read the merged spa TSV, normalizing accession and spa type."""
    rows = []
    counts = Counter()
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            acc = (row.get(SAMPLE_COL) or "").strip()
            for ext in (".fna", ".fasta", ".fa"):
                if acc.endswith(ext):
                    acc = acc[: -len(ext)]
            row["accession"] = acc

            display, category = clean_spa_type(row.get("spa_Type", ""))
            row["spa_Type_display"] = display
            row["spa_Category"] = category
            counts[category] += 1

            # Clean repeat count
            rc = str(row.get("Repeat_Count", "") or "").strip()
            row["Repeat_Count"] = rc if rc.isdigit() else ""

            saurus_common.attach_metadata(row, META)

            ex = EXTRA_META.get(acc) or {}
            for k, v in ex.items():
                row.setdefault(k, v)

            if not pick(row, "source"):
                row["source"] = ""
            row["continent"] = derive_continent(row)

            rows.append(row)

    print(f"   Registered tNNN: {counts['registered']:,} · "
          f"Novel (not in database): {counts['novel']:,} · "
          f"Not assigned: {counts['not_assigned']:,}")
    return rows


# ---------------------------------------------------------------------------
# Stats
# ---------------------------------------------------------------------------
def compute_stats(rows: list[dict]) -> dict:
    total = len(rows)
    registered = sum(1 for r in rows if r["spa_Category"] == "registered")
    novel = sum(1 for r in rows if r["spa_Category"] == "novel")
    not_assigned = sum(1 for r in rows if r["spa_Category"] == "not_assigned")
    typed = registered + novel
    typed_rate = round(typed / total * 100, 1) if total else 0
    success = sum(
        1 for r in rows
        if str(r.get("Status", "")).strip().lower() == "success"
        and r["spa_Category"] != "not_assigned"
    )

    # Only registered tNNN types count towards unique spa types — repeat
    # patterns from novel rows never inflate the numbers.
    type_counter = Counter(
        r["spa_Type_display"] for r in rows if r["spa_Category"] == "registered"
    )
    unique_types = len(type_counter)
    top = type_counter.most_common(1)[0] if type_counter else ("—", 0)

    pattern_counter = Counter(
        (r.get("Repeat_Pattern") or "").strip()
        for r in rows
        if r["spa_Category"] == "novel" and (r.get("Repeat_Pattern") or "").strip()
    )
    unique_patterns = len(pattern_counter)

    filter_values = {}
    for key, _ in FILTER_COLUMNS:
        vals = Counter(v for r in rows for v in [(r.get(key, "") or "").strip()] if v)
        filter_values[key] = saurus_common.sort_filter_values(vals, key)

    year_ints = sorted(
        int(v) for r in rows
        for v in [str(r.get("year") or "").strip()]
        if v.isdigit()
    )

    return {
        "total": total,
        "registered": registered,
        "novel": novel,
        "not_assigned": not_assigned,
        "typed": typed,
        "typed_rate": typed_rate,
        "success": success,
        "unique_types": unique_types,
        "unique_patterns": unique_patterns,
        "top_type": top[0],
        "top_type_count": top[1],
        "year_min": year_ints[0] if year_ints else "",
        "year_max": year_ints[-1] if year_ints else "",
        "filter_values": filter_values,
        "generated": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }
def write_data(rows: list[dict], stats: dict, data_dir: Path):
    data_dir.mkdir(parents=True, exist_ok=True)
    keep = [k for k, _, _ in DISPLAY_COLUMNS]
    slim = [{k: r.get(k, "") for k in keep} for r in rows]

    n_chunks = max(1, (len(slim) + CHUNK_SIZE - 1) // CHUNK_SIZE)
    total_bytes = 0
    for i in range(n_chunks):
        cf = data_dir / f"spa_genomes.{i + 1:03d}.json"
        part = slim[i * CHUNK_SIZE:(i + 1) * CHUNK_SIZE]
        cf.write_text(
            json.dumps(part, ensure_ascii=False, separators=(",", ":")),
            encoding="utf-8",
        )
        total_bytes += cf.stat().st_size

    # Remove chunk files left over from a previous, larger run
    for f in data_dir.glob("spa_genomes.*.json"):
        try:
            idx = int(f.name.split(".")[1])
        except (IndexError, ValueError):
            continue
        if idx > n_chunks:
            f.unlink()

    stale = data_dir / "spa_genomes.json"
    if stale.exists():
        stale.unlink()

    (data_dir / "spa_manifest.json").write_text(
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
    for key, label in FILTER_COLUMNS:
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
# HTML builder
# ---------------------------------------------------------------------------
def build_html(stats: dict) -> str:
    columns_json = json.dumps(DISPLAY_COLUMNS, ensure_ascii=False)
    hidden_json = json.dumps(sorted(HIDDEN_DEFAULT))
    filter_html = build_filter_html(stats)
    year_from_ph = str(stats.get("year_min") or "1900")
    year_to_ph = str(stats.get("year_max") or "2026")
    n_table_cols = len(DISPLAY_COLUMNS) + 1
    sub = "data"

    html_doc = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{MODULE_TITLE} — SAURUS</title>
<style>
:root {{
    --gold: #d4af37;
    --navy: #0a1628;
    --accent: {MODULE_ACCENT};
    --bg: #f8fafc;
    --card: #ffffff;
    --text: #1e293b;
    --muted: #64748b;
    --border: #e2e8f0;
}}
* {{ margin: 0; padding: 0; box-sizing: border-box; }}
body {{
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.5;
}}

.saurus-nav {{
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
}}
.saurus-nav .brand {{
    display: flex; align-items: center; gap: 16px;
    text-decoration: none; flex-shrink: 0;
}}
.saurus-nav .brand-emoji {{ font-size: 5.6em; line-height: 1; flex-shrink: 0; }}
.saurus-nav .brand-text {{ display: flex; flex-direction: column; gap: 3px; }}
.saurus-nav .brand-name {{
    font-weight: 800; font-size: 3.45em; letter-spacing: 1px;
    color: var(--gold); line-height: 1;
}}
.saurus-nav .brand-tagline {{
    font-size: 1.0em; font-weight: 400; color: #94a3b8;
    line-height: 1.15; max-width: 520px;
}}
.saurus-nav .links {{ display: flex; gap: 2px; align-items: center; flex-wrap: wrap; }}
.saurus-nav .links a {{
    color: #cbd5e1; text-decoration: none;
    padding: 6px 10px; border-radius: 6px;
    font-size: 0.85em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap;
}}
.saurus-nav .links a:hover {{ background: rgba(255,255,255,0.08); color: white; }}
.saurus-nav .links a.active {{ background: var(--gold); color: var(--navy); font-weight: 600; }}

.page-header {{
    background: linear-gradient(135deg, var(--navy) 0%, #1e293b 100%);
    color: white; padding: 40px 32px 32px;
}}
.page-header h1 {{ font-size: 2.2em; margin-bottom: 6px; font-weight: 700; }}
.page-header .subtitle {{ color: #94a3b8; font-size: 1.05em; margin-bottom: 24px; }}
.stat-row {{
    display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
    gap: 14px; max-width: 1400px;
}}
.stat-card {{
    background: rgba(255,255,255,0.06);
    border: 1px solid rgba(255,255,255,0.1);
    border-radius: 10px; padding: 16px 18px; backdrop-filter: blur(8px);
}}
.stat-card .value {{
    font-size: 1.9em; font-weight: 800;
    color: var(--gold); line-height: 1.1;
}}
.stat-card .label {{
    font-size: 0.82em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.5px; margin-top: 4px;
}}

main {{ max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }}

.howto {{
    background: var(--card); border: 1px solid var(--border); border-radius: 12px;
    margin-bottom: 20px; box-shadow: 0 2px 8px rgba(0,0,0,0.04); overflow: hidden;
}}
.howto summary {{
    cursor: pointer; padding: 12px 20px; font-weight: 700; font-size: 0.92em;
    color: var(--text); user-select: none; list-style: none;
    display: flex; align-items: center; gap: 8px;
}}
.howto summary::-webkit-details-marker {{ display: none; }}
.howto summary::after {{
    content: '▸'; margin-left: auto; color: var(--muted);
    transition: transform 0.15s; font-size: 1.1em;
}}
.howto[open] summary::after {{ transform: rotate(90deg); }}
.howto summary:hover {{ color: var(--accent); }}
.howto-body {{
    padding: 4px 20px 16px; font-size: 0.9em; color: #334155;
    border-top: 1px solid var(--border);
}}
.howto-body ul {{ margin: 10px 0 4px; padding-left: 20px; }}
.howto-body li {{ margin-bottom: 6px; }}
.howto-body code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 3px; font-size: 0.95em; }}

.controls {{
    background: var(--card); border-radius: 12px; padding: 16px 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border);
    margin-bottom: 20px;
    display: flex; flex-wrap: wrap; gap: 12px; align-items: center;
}}
.search-wrapper {{ position: relative; flex: 1; min-width: 260px; }}
.search-wrapper input {{
    width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none;
    transition: border 0.15s;
}}
.search-wrapper input:focus {{
    border-color: var(--accent);
    box-shadow: 0 0 0 3px {MODULE_ACCENT}22;
}}
.search-wrapper::before {{
    content: '🔍'; position: absolute; left: 14px; top: 50%;
    transform: translateY(-50%); font-size: 14px; opacity: 0.6;
}}
.search-hint {{ font-size: 0.72em; color: var(--muted); margin-top: 4px; padding-left: 4px; }}
.search-hint code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 3px; font-size: 0.95em; }}

.filter-label {{
    display: flex; flex-direction: column; gap: 4px;
    font-size: 0.78em; color: var(--muted); font-weight: 600;
    text-transform: uppercase; letter-spacing: 0.3px;
}}
.filter-select {{
    padding: 9px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.9em; font-family: inherit;
    color: var(--text); min-width: 140px; cursor: pointer; outline: none;
    transition: border 0.15s;
}}
.filter-select:focus {{ border-color: var(--accent); }}
.filter-datalist {{ cursor: text; }}
.filter-datalist::placeholder {{ color: #94a3b8; font-style: italic; }}
.filter-year {{ min-width: 100px; }}
.filter-year::placeholder {{ color: #94a3b8; }}

.loading-banner {{
    display: flex; align-items: center; gap: 10px;
    background: #ecfdf5; border: 1px solid #a7f3d0; color: #065f46;
    border-radius: 10px; padding: 12px 18px; margin-bottom: 14px;
    font-size: 0.9em; font-weight: 600;
}}
.loading-banner .load-emoji {{ animation: loadpulse 1s ease-in-out infinite; }}
@keyframes loadpulse {{
    0%, 100% {{ opacity: 0.4; }}
    50% {{ opacity: 1; }}
}}
.loading-banner .load-progress {{ color: #059669; font-weight: 700; }}
.loading-banner.done {{ display: none; }}
.loading-banner.error {{
    background: #fef2f2; border-color: #fecaca; color: #b91c1c;
}}
.loading-cell {{ text-align: center; color: var(--muted); padding: 40px 20px !important; font-style: italic; }}

.export-bar {{ display: flex; gap: 8px; align-items: center; flex-wrap: wrap; margin-left: auto; }}
.scope-select {{
    padding: 8px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.88em; font-family: inherit;
    cursor: pointer; font-weight: 600; color: var(--muted);
}}
.export-btn {{
    padding: 9px 16px; border: none; border-radius: 8px;
    font-size: 0.88em; font-weight: 600; cursor: pointer;
    transition: all 0.15s; color: white; background: var(--accent); font-family: inherit;
}}
.export-btn:hover {{ transform: translateY(-1px); box-shadow: 0 4px 12px {MODULE_ACCENT}55; }}
.export-btn.secondary {{ background: #64748b; }}
/* ---- column toggle ---- */
.col-toggle-wrap {{ position: relative; }}
.col-toggle-btn {{
    padding: 9px 14px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-family: inherit; font-size: 0.88em; font-weight: 700;
    color: var(--muted); cursor: pointer; transition: all 0.15s;
    display: flex; align-items: center; gap: 6px;
}}
.col-toggle-btn:hover {{ border-color: var(--accent); color: var(--accent); }}
.col-panel {{
    position: absolute; right: 0; top: calc(100% + 6px);
    background: white; border: 1px solid var(--border); border-radius: 10px;
    box-shadow: 0 10px 30px rgba(0,0,0,0.12);
    padding: 10px 14px; min-width: 220px; max-height: 320px; overflow-y: auto;
    z-index: 50; display: none;
}}
.col-panel.open {{ display: block; }}
.col-panel label {{
    display: flex; align-items: center; gap: 8px;
    padding: 6px 4px; font-size: 0.88em; color: var(--text);
    cursor: pointer; border-radius: 4px;
}}
.col-panel label:hover {{ background: #f8fafc; }}
.col-panel input[type=checkbox] {{ cursor: pointer; }}
.col-panel-actions {{
    display: flex; gap: 8px; margin-bottom: 8px; padding-bottom: 8px;
    border-bottom: 1px solid var(--border);
}}
.col-panel-actions button {{
    flex: 1; padding: 6px 10px; border: 1px solid var(--border); border-radius: 6px;
    background: white; font-family: inherit; font-size: 0.82em; font-weight: 700;
    color: var(--text); cursor: pointer;
}}
.col-panel-actions button:hover {{
    border-color: var(--accent); color: var(--accent);
}}
.sel-counter {{
    padding: 6px 12px; background: #d1fae5; color: #047857;
    border-radius: 20px; font-size: 0.82em; font-weight: 700; white-space: nowrap;
}}

.table-wrap {{
    background: var(--card); border-radius: 12px;
    border: 1px solid var(--border); overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
}}
.table-scroll {{ max-height: 70vh; overflow: auto; }}
table {{ width: 100%; border-collapse: collapse; font-size: 0.9em; }}
thead th {{
    background: #f1f5f9; padding: 12px 14px; text-align: left;
    font-weight: 700; color: #334155; font-size: 0.85em;
    text-transform: uppercase; letter-spacing: 0.3px;
    position: sticky; top: 0; z-index: 5;
    cursor: pointer; user-select: none;
    border-bottom: 2px solid var(--border); white-space: nowrap;
}}
thead th:hover {{ background: #e2e8f0; }}
thead th.sortable::after {{ content: ' ⇅'; opacity: 0.35; font-size: 0.85em; }}
thead th.sorted-asc::after {{ content: ' ▲'; opacity: 1; color: var(--accent); }}
thead th.sorted-desc::after {{ content: ' ▼'; opacity: 1; color: var(--accent); }}
thead th.checkbox-col, tbody td.checkbox-col {{ width: 40px; text-align: center; padding: 8px; }}
tbody td {{ padding: 11px 14px; border-bottom: 1px solid #f1f5f9; vertical-align: top; }}
tbody tr:hover td {{ background: #f8fafc; }}
tbody tr.selected td {{ background: #d1fae5 !important; }}

.spa-pill {{
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #d1fae5; color: #065f46;
    font-weight: 700; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
}}
.spa-novel-pill {{
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #dbeafe; color: #1e40af;
    font-weight: 700; font-size: 0.85em;
    font-family: 'SF Mono', Monaco, monospace;
}}
.spa-na {{ color: #94a3b8; font-style: italic; font-size: 0.9em; }}
.continent-pill {{
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #e0f2fe; color: #0369a1;
    font-weight: 600; font-size: 0.85em;
}}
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
.cc-na {{ color: #94a3b8; font-style: italic; font-size: 0.9em; }}
.status-success {{ color: #15803d; font-weight: 600; }}
.status-failed {{ color: #b91c1c; font-weight: 600; }}
.repeat-pattern {{
    font-family: 'SF Mono', Monaco, monospace;
    font-size: 0.82em; color: #475569;
}}
.confidence-high {{ color: #059669; font-weight: 700; }}
.confidence-medium {{ color: #d97706; font-weight: 700; }}
.confidence-low {{ color: #dc2626; font-weight: 700; }}

.pagination {{
    display: flex; gap: 12px; align-items: center; justify-content: center;
    padding: 14px 18px; background: #f8fafc;
    border-top: 1px solid var(--border); font-size: 0.88em; flex-wrap: wrap;
}}
.pagination button {{
    padding: 7px 14px; border: 1px solid var(--border); background: white;
    border-radius: 6px; cursor: pointer; font-weight: 600;
    color: var(--text); font-family: inherit;
}}
.pagination button:hover:not(:disabled) {{
    background: var(--accent); color: white; border-color: var(--accent);
}}
.pagination button:disabled {{ opacity: 0.4; cursor: not-allowed; }}
.pagination .page-info {{ color: var(--muted); font-weight: 600; }}
.page-size-label {{
    display: flex; align-items: center; gap: 6px;
    font-size: 0.85em; color: var(--muted); font-weight: 600;
    margin-left: auto; white-space: nowrap;
}}
.page-size-label select {{
    padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px;
    background: white; font-family: inherit; font-size: 1em;
    cursor: pointer; font-weight: 700; color: var(--text);
}}

.empty-state {{ text-align: center; padding: 60px 20px; color: var(--muted); }}
.empty-state .icon {{ font-size: 3em; opacity: 0.4; margin-bottom: 12px; }}

.saurus-footer {{
    background: var(--navy); color: #94a3b8; padding: 32px;
    text-align: center; font-size: 0.88em; margin-top: 60px;
}}
.saurus-footer a {{ color: var(--gold); text-decoration: none; }}
.saurus-footer a:hover {{ text-decoration: underline; }}
.saurus-footer .footer-line {{ margin: 6px 0; }}
.saurus-footer .full-name {{ color: #cbd5e1; font-size: 0.95em; letter-spacing: 0.2px; }}

@media (max-width: 900px) {{
    .saurus-nav {{ flex-direction: column; align-items: flex-start; gap: 12px; }}
    .saurus-nav .brand-tagline {{ max-width: 100%; }}
}}
@media (max-width: 700px) {{
    .controls {{ flex-direction: column; align-items: stretch; }}
    .export-bar {{ margin-left: 0; }}
    .page-header {{ padding: 28px 20px 24px; }}
    main {{ padding: 20px 16px 40px; }}
    .saurus-nav {{ padding: 14px 16px; }}
    .page-size-label {{ margin-left: 0; }}
}}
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
        <a href="../pages/spa.html" class="active">spa</a>
        <a href="../pages/sccmec.html">SCCmec</a>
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
        <summary>📖 How to read this page</summary>
        <div class="howto-body">
            <ul>
                <li><strong>spa typing</strong> reads the highly variable X region of the
                    protein A gene (<em>spa</em>), a chain of short repeats written as
                    numeric codes, e.g. <code>15-12-16-02-16-02-25-17-24</code>. The ordered
                    code list is the strain's fingerprint.</li>
                <li>Each unique repeat order is a <strong>spa type</strong> named
                    <code>tNNN</code> (t002, t012…), following the definitions at the
                    <a href="https://spa.ridom.de/" target="_blank" rel="noopener">Ridom
                    SpaServer</a> — the reference database for spa types. Types here are
                    computed with the <strong>spaTyper</strong> tool via StaphScope.</li>
                <li>A blue <strong>Novel</strong> pill means the repeat pattern was typed
                    successfully but is not in the spa database (Ridom SpaServer or the
                    local database used at compute time), so it has no tNNN yet — the raw
                    pattern is in the Repeat Pattern column. Novel rows are counted
                    separately and do not inflate the unique-type numbers.</li>
                <li>To explore: type <code>t002</code> for an exact spa type, use the year
                    range and the searchable Source box, and open <strong>⚙ Columns</strong>
                    (Show all / Reset) to reveal hidden fields like BioSample, SRA runs
                    and CheckM QC metrics.</li>
                <li>Every export (TSV, CSV, JSON, accessions, SRA runs…) follows your
                    current filters and selection.</li>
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
                    <code>while read acc; do fastq-dl --accession "$acc" --provider SRA --outdir fastqs; done &lt; saurus_spa_sra_runs.txt</code></li>
            </ul>
        </div>
    </details>

    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="search" placeholder="Search accession, spa type, repeat pattern...">
            </div>
            <div class="search-hint">
                Tip: type <code>t002</code> for exact spa type; novel patterns carry a blue <em>Novel</em> pill
            </div>
        </div>
{filter_html}
        <label class="filter-label">
            <span>Year from</span>
            <input type="number" id="year-from" class="filter-select filter-year"
                   placeholder="{year_from_ph}" min="0" max="2100" autocomplete="off">
        </label>
        <label class="filter-label">
            <span>Year to</span>
            <input type="number" id="year-to" class="filter-select filter-year"
                   placeholder="{year_to_ph}" min="0" max="2100" autocomplete="off">
        </label>
        <div class="col-toggle-wrap">
            <button class="col-toggle-btn" id="col-toggle-btn">&#9881; Columns</button>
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

    <div class="loading-banner" id="loading-banner">
        <span class="load-emoji">⏳</span>
        <span>Loading genomes…</span>
        <span class="load-progress" id="load-progress"></span>
    </div>

    <div class="table-wrap">
        <div class="table-scroll">
            <table id="data-table">
                <thead id="table-head"></thead>
                <tbody id="table-body">
                    <tr><td colspan="{n_table_cols}" class="loading-cell">Loading genomes…</td></tr>
                </tbody>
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
const STATS_URL = '{sub}/{MODULE_KEY}.json';
const MANIFEST_URL = '{sub}/{MODULE_KEY}_manifest.json';
function chunkUrl(i) {{
    return '{sub}/{MODULE_KEY}_genomes.' + String(i).padStart(3, '0') + '.json';
}}
const COLUMNS = {columns_json};
const HIDDEN_DEFAULT = new Set({hidden_json});
const COL_KEY = 'saurus_spa_cols_v2';
const SPA_EXACT_COLUMN = '{SPA_EXACT_COLUMN}';

const COL_TYPE = {{}};
COLUMNS.forEach(c => {{ COL_TYPE[c[0]] = c[2] || 'string'; }});

const NCBI_URLS = {{
    accession:  'https://www.ncbi.nlm.nih.gov/datasets/genome/',
    biosample:  'https://www.ncbi.nlm.nih.gov/biosample/',
    bioproject: 'https://www.ncbi.nlm.nih.gov/bioproject/',
    sra:        'https://www.ncbi.nlm.nih.gov/sra/',
    wgs:        'https://www.ncbi.nlm.nih.gov/nuccore/'
}};
function ncbiLink(v, base) {{
    if (!v || v === 'NA' || v.toLowerCase() === 'na' || v === '—')
        return '<span class="cc-na">—</span>';
    return '<a class="ext-link" target="_blank" rel="noopener" href="'
        + (base || NCBI_URLS.sra) + encodeURIComponent(v) + '">' + esc(v) + '</a>';
}}

let STATS = {{}};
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
const colPanel = document.getElementById('col-panel');
const colToggleBtn = document.getElementById('col-toggle-btn');
const statRow = document.getElementById('stat-row');
const loadingBanner = document.getElementById('loading-banner');

function esc(s) {{
    return String(s ?? '')
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}}

function download(filename, content, mime) {{
    const blob = new Blob([content], {{ type: mime + ';charset=utf-8' }});
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    URL.revokeObjectURL(url);
}}

function setProgress(loaded, total) {{
    document.getElementById('load-progress').textContent =
        loaded.toLocaleString() + ' / ' + total.toLocaleString() + ' rows';
}}

function loadingDone() {{
    loadingBanner.classList.add('done');
    dataLoaded = true;
}}

function loadFail(what, err) {{
    const msg = err && err.message ? err.message : String(err);
    loadingBanner.classList.remove('done');
    loadingBanner.classList.add('error');
    loadingBanner.innerHTML = '⚠️ Failed to load ' + esc(what) + ': '
        + esc(msg) + ' — refresh to retry.';
    tbody.innerHTML = '';
}}

function renderStats() {{
    const cards = [
        {{ value: STATS.total.toLocaleString(), label: 'Total Samples' }},
        {{ value: STATS.typed_rate + '%', label: 'Typed Rate' }},
        {{ value: STATS.registered.toLocaleString(), label: 'Registered (tNNN)' }},
        {{ value: STATS.novel.toLocaleString(), label: 'Novel (Not in DB)' }},
        {{ value: STATS.unique_types.toLocaleString(), label: 'Unique spa Types' }},
        {{ value: STATS.unique_patterns.toLocaleString(), label: 'Unique Novel Patterns' }},
        {{ value: STATS.top_type, label: 'Most Common spa Type' }},
        {{ value: STATS.top_type_count.toLocaleString(), label: 'Samples in Top Type' }},
    ];
    statRow.innerHTML = cards.map(c =>
        '<div class="stat-card">'
        + '<div class="value">' + esc(c.value) + '</div>'
        + '<div class="label">' + esc(c.label) + '</div>'
        + '</div>'
    ).join('');
    document.getElementById('generated-at').textContent = STATS.generated || '';
}}

// ---------- Column visibility (key v2 — the column set changed) ----------
function getColumnState() {{
    const saved = localStorage.getItem(COL_KEY);
    if (saved) {{
        try {{
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === COLUMNS.length) return arr;
        }} catch (e) {{}}
    }}
    return COLUMNS.map(c => !HIDDEN_DEFAULT.has(c[0]));
}}
function saveColumnState(state) {{
    localStorage.setItem(COL_KEY, JSON.stringify(state));
}}
function getVisibleColumns() {{
    const state = getColumnState();
    return COLUMNS.filter((c, i) => state[i]);
}}

function renderHead() {{
    const cols = getVisibleColumns();
    let html = '<tr>';
    html += '<th class="checkbox-col"><input type="checkbox" id="select-all" aria-label="Select all filtered rows"></th>';
    for (const [key, label] of cols) {{
        html += '<th class="sortable" data-key="' + esc(key) + '">' + esc(label) + '</th>';
    }}
    html += '</tr>';
    thead.innerHTML = html;

    thead.querySelectorAll('th.sortable').forEach(th => {{
        th.addEventListener('click', () => {{
            const key = th.dataset.key;
            if (sortKey === key) sortAsc = !sortAsc;
            else {{ sortKey = key; sortAsc = true; }}
            applySort();
            renderBody();
        }});
    }});

    document.getElementById('select-all').addEventListener('change', e => {{
        if (e.target.checked) filtered.forEach(r => selected.add(r.accession));
        else filtered.forEach(r => selected.delete(r.accession));
        renderBody();
        updateSelectAll();
    }});
}}

function renderColumnPanel() {{
    const state = getColumnState();
    const defs = COLUMNS.map(c => c[0]);
    colPanel.innerHTML = '<div class="col-panel-actions">'
        + '<button type="button" id="col-show-all">Show all</button>'
        + '<button type="button" id="col-reset">Reset</button>'
        + '</div>'
        + COLUMNS.map((col, i) =>
            '<label><input type="checkbox" data-col-idx="' + i + '"'
            + (state[i] ? ' checked' : '')
            + '><span>' + esc(col[1]) + '</span></label>'
        ).join('');
    colPanel.querySelectorAll('input[type=checkbox]').forEach(cb => {{
        cb.addEventListener('change', e => {{
            const idx = parseInt(e.target.dataset.colIdx);
            const newState = getColumnState();
            newState[idx] = e.target.checked;
            saveColumnState(newState);
            renderHead();
            renderBody();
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

function rowMatches(row, term) {{
    if (!term) return true;
    const tokens = term.toLowerCase().trim().split(/\\s+/).filter(Boolean);
    for (const tok of tokens) {{
        if (/^t\\d+$/.test(tok)) {{
            if (String(row[SPA_EXACT_COLUMN] ?? '').toLowerCase() !== tok) return false;
            continue;
        }}
        let found = false;
        for (const [k] of COLUMNS) {{
            if (String(row[k] ?? '').toLowerCase().includes(tok)) {{
                found = true; break;
            }}
        }}
        if (!found) return false;
    }}
    return true;
}}

function applySort() {{
    if (!sortKey) return;
    const numeric = COL_TYPE[sortKey] === 'number' || sortKey === 'year';
    filtered.sort((a, b) => {{
        const av = a[sortKey] ?? '';
        const bv = b[sortKey] ?? '';
        if (numeric) {{
            const an = parseFloat(String(av).replace(/^t/i, ''));
            const bn = parseFloat(String(bv).replace(/^t/i, ''));
            if (!isNaN(an) && !isNaN(bn)) return sortAsc ? an - bn : bn - an;
            if (!isNaN(an)) return sortAsc ? -1 : 1;
            if (!isNaN(bn)) return sortAsc ? 1 : -1;
        }}
        return sortAsc
            ? String(av).localeCompare(String(bv))
            : String(bv).localeCompare(String(av));
    }});
}}

function applyFilters() {{
    const term = searchInput.value.trim();
    const activeFilters = {{}};
    document.querySelectorAll('.filter-select[data-filter-key]').forEach(sel => {{
        const key = sel.dataset.filterKey;
        const raw = (sel.value || '').trim();
        if (!raw) return;
        // Datalist inputs only apply on an exact option match, so partial
        // typing never empties the table
        if (sel.classList.contains('filter-datalist')) {{
            const dl = document.getElementById('dl-' + key);
            const valid = dl ? Array.from(dl.options).some(o => o.value === raw) : true;
            if (!valid) return;
        }}
        activeFilters[key] = raw;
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
        for (const key in activeFilters) {{
            if (String(row[key] ?? '') !== activeFilters[key]) return false;
        }}
        return true;
    }});

    applySort();
    currentPage = 1;
    if (dataLoaded) {{
        renderBody();
        renderPagination();
    }}
}}

function getVisibleRows() {{
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}}

function renderBody() {{
    const cols = getVisibleColumns();
    const rows = getVisibleRows();
    if (rows.length === 0) {{
        tbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '">'
            + '<div class="empty-state"><div class="icon">🔍</div>'
            + '<div>No matching rows</div></div></td></tr>';
        updateSelCounter(); updateSelectAll(); return;
    }}

    tbody.innerHTML = rows.map(row => {{
        const isSel = selected.has(row.accession);
        let cells = '<td class="checkbox-col">'
            + '<input type="checkbox" class="row-check" data-acc="' + esc(row.accession) + '"'
            + (isSel ? ' checked' : '') + '></td>';
        for (const [key] of cols) cells += '<td>' + formatCell(key, row[key]) + '</td>';
        return '<tr class="' + (isSel ? 'selected' : '') + '" data-acc="'
            + esc(row.accession) + '">' + cells + '</tr>';
    }}).join('');

    tbody.querySelectorAll('.row-check').forEach(cb => {{
        cb.addEventListener('change', e => {{
            const acc = e.target.dataset.acc;
            if (e.target.checked) selected.add(acc);
            else selected.delete(acc);
            e.target.closest('tr').classList.toggle('selected', e.target.checked);
            updateSelCounter(); updateSelectAll();
        }});
    }});

    updateSelCounter();
    updateSelectAll();
}}

function updateSelectAll() {{
    const cb = document.getElementById('select-all');
    if (!cb) return;
    const allSel = filtered.length > 0 && filtered.every(r => selected.has(r.accession));
    const anySel = filtered.some(r => selected.has(r.accession));
    cb.checked = allSel;
    cb.indeterminate = anySel && !allSel;
}}

function formatCell(key, val) {{
    const v = val ?? '';
    if (key === 'accession') {{
        if (!v) return '<span class="cc-na">—</span>';
        return '<a class="acc-link" target="_blank" rel="noopener" href="'
            + NCBI_URLS.accession + encodeURIComponent(v) + '">' + esc(v) + '</a>';
    }}
    if (key === 'biosample')  return ncbiLink(v, NCBI_URLS.biosample);
    if (key === 'bioproject') return ncbiLink(v, NCBI_URLS.bioproject);
    if (key === 'sra_experiment') return ncbiLink(v, NCBI_URLS.sra);
    if (key === 'sra_run') {{
        const runs = String(v).split(/[;,\\s]+/).map(s => s.trim())
            .filter(s => s && s !== 'NA');
        if (!runs.length) return '<span class="cc-na">—</span>';
        return runs.map(r => ncbiLink(r, NCBI_URLS.sra)).join(' ');
    }}
    if (key === 'wgs_accession') return ncbiLink(v, NCBI_URLS.wgs);
    if (key === 'spa_Type_display') {{
        if (v === 'Not Assigned') return '<span class="spa-na">Not Assigned</span>';
        if (v === '{NOVEL_LABEL}') return '<span class="spa-novel-pill" title="{NOVEL_TITLE}">Novel</span>';
        return '<span class="spa-pill">' + esc(v) + '</span>';
    }}
    if (key === 'continent') {{
        if (!v || v === 'Unknown') return '<span class="cc-na">—</span>';
        return '<span class="continent-pill">' + esc(v) + '</span>';
    }}
    if (key === 'Status') {{
        const cls = String(v).toLowerCase() === 'success' ? 'status-success' : 'status-failed';
        return '<span class="' + cls + '">' + esc(v) + '</span>';
    }}
    if (key === 'Confidence') {{
        const lc = String(v).toLowerCase();
        let cls = '';
        if (lc.includes('very high') || lc.includes('high')) cls = 'confidence-high';
        else if (lc.includes('moderate') || lc.includes('medium')) cls = 'confidence-medium';
        else if (lc.includes('low')) cls = 'confidence-low';
        return cls ? '<span class="' + cls + '">' + esc(v) + '</span>' : esc(v);
    }}
    if (key === 'Repeat_Pattern') {{
        return '<span class="repeat-pattern">' + esc(v) + '</span>';
    }}
    return esc(v);
}}

function renderPagination() {{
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
    selCounter.textContent = selected.size.toLocaleString() + ' selected';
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
        const base = 'saurus_{MODULE_KEY}_' + stamp;
        const cols = getVisibleColumns();
        const keys = cols.map(c => c[0]);
        const headers = cols.map(c => c[1]);

        if (fmt === 'tsv') {{
            const lines = [headers.join('\\t')];
            for (const r of rows) lines.push(keys.map(k => String(r[k] ?? '').replace(/\\t/g, ' ')).join('\\t'));
            download(base + '.tsv', lines.join('\\n'), 'text/tab-separated-values');
        }} else if (fmt === 'csv') {{
            const h = headers.map(x => '"' + x + '"');
            const lines = [h.join(',')];
            for (const r of rows) lines.push(keys.map(k => '"' + String(r[k] ?? '').replace(/"/g, '""') + '"').join(','));
            download(base + '.csv', lines.join('\\n'), 'text/csv');
        }} else if (fmt === 'json') {{
            download(base + '.json', JSON.stringify(rows, null, 2), 'application/json');
        }} else if (fmt === 'accessions') {{
            const accs = rows.map(r => r.accession).join('\\n');
            download(base + '_accessions.txt', accs, 'text/plain');
        }} else if (fmt === 'sra') {{
            const runs = [...new Set(rows.flatMap(r => String(r.sra_run || '').split(',').map(s => s.trim()).filter(s => s && s !== 'NA')))].sort();
            download(base + '_sra_runs.txt', runs.join('\\n') + '\\n', 'text/plain');
        }} else if (fmt === 'biosample') {{
            const samples = [...new Set(rows.map(r => (r.biosample || '').trim()).filter(Boolean))].sort();
            download(base + '_biosamples.txt', samples.join('\\n') + '\\n', 'text/plain');
        }} else if (fmt === 'bioproject') {{
            const projects = [...new Set(rows.map(r => (r.bioproject || '').trim()).filter(Boolean))].sort();
            download(base + '_bioprojects.txt', projects.join('\\n') + '\\n', 'text/plain');
        }}
    }});
}});

searchInput.addEventListener('input', () => {{
    clearTimeout(window._searchTimer);
    window._searchTimer = setTimeout(applyFilters, 180);
}});
document.querySelectorAll('.filter-select[data-filter-key]').forEach(sel => {{
    sel.addEventListener('change', applyFilters);
}});
['year-from', 'year-to'].forEach(id => {{
    document.getElementById(id).addEventListener('input', () => {{
        clearTimeout(window._yearTimer);
        window._yearTimer = setTimeout(applyFilters, 250);
    }});
}});
colToggleBtn.addEventListener('click', e => {{
    e.stopPropagation();
    colPanel.classList.toggle('open');
}});
document.addEventListener('click', e => {{
    if (!colPanel.contains(e.target) && e.target !== colToggleBtn) {{
        colPanel.classList.remove('open');
    }}
}});

async function init() {{
    let agg;
    try {{
        const r = await fetch(STATS_URL);
        if (!r.ok) throw new Error('HTTP ' + r.status);
        agg = await r.json();
    }} catch (e) {{
        loadFail('aggregates ({sub}/{MODULE_KEY}.json)', e);
        return;
    }}
    STATS = agg;
    renderStats();

    let man;
    try {{
        const r = await fetch(MANIFEST_URL);
        if (!r.ok) throw new Error('HTTP ' + r.status);
        man = await r.json();
    }} catch (e) {{
        loadFail('manifest ({sub}/{MODULE_KEY}_manifest.json)', e);
        return;
    }}

    for (let ci = 1; ci <= man.chunks; ci++) {{
        try {{
            const r = await fetch(chunkUrl(ci));
            if (!r.ok) throw new Error('HTTP ' + r.status);
            ALL_GENOMES = ALL_GENOMES.concat(await r.json());
        }} catch (e) {{
            loadFail('chunk ' + ci + ' of ' + man.chunks, e);
            return;
        }}
        setProgress(ALL_GENOMES.length, man.total);
        if (ci === 1) {{ renderHead(); renderColumnPanel(); }}
        filtered = ALL_GENOMES.slice();
        loadingDone();
        applyFilters();
    }}
    console.info('SAURUS spa: ' + ALL_GENOMES.length.toLocaleString()
        + ' rows loaded in ' + man.chunks + ' chunk(s)');
}}

init();
</script>
</body>
</html>'''

    return html_doc


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description=f"Generate the {MODULE_TITLE} page for SAURUS")
    parser.add_argument("-i", "--input", default=f"{MODULE_KEY}_all.tsv")
    parser.add_argument("-o", "--output", default=f"../docs/pages/{MODULE_KEY}.html",
                        help="output HTML path (default: ../docs/pages/spa.html)")
    args = parser.parse_args()

    in_path = Path(args.input)
    out_path = Path(args.output)

    if not in_path.exists():
        print(f"❌ Input not found: {in_path}", file=sys.stderr)
        sys.exit(1)

    print("=" * 60)
    print("SAURUS spa PAGE GENERATOR (v2.1)")
    print("=" * 60)

    print(f"📖 Reading {in_path}")
    rows = load_tsv(in_path)
    print(f"   {len(rows):,} rows loaded")

    mapped = sum(1 for r in rows if r.get("continent") not in ("", "Unknown"))
    pct = round(mapped / len(rows) * 100, 1) if rows else 0
    print(f"   Continent mapped: {mapped:,}/{len(rows):,} ({pct}%)")

    print("📊 Computing stats...")
    stats = compute_stats(rows)
    print(f"   {stats['registered']:,} registered tNNN · {stats['novel']:,} novel · "
          f"{stats['unique_types']} unique spa types · "
          f"{stats['unique_patterns']} unique novel patterns")
    print(f"   Top type: {stats['top_type']} ({stats['top_type_count']:,}) · "
          f"{stats['typed_rate']}% typed · "
          f"Year range: {stats['year_min']}–{stats['year_max']}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    data_dir = out_path.parent / "data"

    print("📦 Writing chunked data…")
    write_data(rows, stats, data_dir)

    print("🎨 Building HTML...")
    page = build_html(stats)
    out_path.write_text(page, encoding="utf-8")
    print(f"   Shell:             {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    print("✅ Done.")


if __name__ == "__main__":
    main()