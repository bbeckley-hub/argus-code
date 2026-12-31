#!/usr/bin/env python3
"""
generate_mlst.py — PSEUDA MLST browser (v2.1) — chunked-data edition.

v2.1 change (NCBI links):
  - Accession cells (and BioSample / BioProject / WGS project / GCA / GCF
    cells, toggleable via the Columns panel) link to their NCBI records,
    all opening in a new tab. Rendering-only; the chunk data is unchanged.

What changed from v0.2.x:
  - Genome rows now load from CHUNKED JSON in pages/data/ instead of being
    injected inline into the HTML. The page shell stays small and fills in
    with a visible loading banner as each chunk arrives — same architecture
    as SAURUS v2, so the repo can never breach GitHub's 100 MB per-file cap.
  - PSEUDA's original identity restored: accent cyan #06b6d4 everywhere
    (nav brand-name, active link, stat values, footer). Gold is GONE except
    the single ARGUS family mention in the footer.
  - STUNKNOWN and friends are finally handled properly: STUNKNOWN, UNKNOWN,
    U, ND, blank and any non-numeric ST all normalize to "Not Assigned"
    (excluded from ST counts and the ST filter); numeric values normalize
    to ST<n>. The run prints how many were normalized.
  - BOOLEAN SEARCH:  st5 or st8   (OR)
                     st235 ghana  (AND — tokens combine)
                     -st175       (NOT — exclude an ST)
                     st235        (exact Pasteur ST)
  - Continent column + searchable Continent filter (derived from country
    via a full country→continent map + spelling fixes).
  - Year from/to range filters.
  - Collapsible "How to read this page" panel (PseudoScope / Pasteur MLST).
  - Columns panel with Show all / Reset; storage key bumped to
    pseuda_mlst_cols_v2 (the column set changed).
  - Exports follow the filters: TSV, CSV, JSON, 🧬 Accessions,
    🧪 BioSamples, 📦 BioProjects.
  - The generated-at stamp is null-guarded (a missing element can no
    longer kill the whole page script).

Reads:   merged/mlst_all.tsv, merged/metadata.tsv
Writes:  docs/pages/mlst.html
         docs/pages/data/mlst.json            (aggregates)
         docs/pages/data/mlst_manifest.json   ({"chunks": n, "total": n})
         docs/pages/data/mlst_genomes.001.json ...

Run from the repo (or anywhere):
    python3 generate_mlst.py
    python3 generate_mlst.py --mlst merged/mlst_all.tsv --metadata merged/metadata.tsv

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import csv
import json
import re
import sys
import html
from collections import Counter
from datetime import datetime
from pathlib import Path

# =========================================================================
# CONFIG
# =========================================================================
MODULE_KEY      = "mlst"
MODULE_TITLE    = "MLST Typing"
MODULE_SUBTITLE = "Pasteur Multi-Locus Sequence Typing"
MODULE_ACCENT   = "#06b6d4"          # PSEUDA cyan — the one and only accent
SAMPLE_COL      = "accession"
CHUNK_SIZE      = 12800              # rows per genomes JSON file

ROOT           = Path(__file__).resolve().parent.parent
METADATA_FILE  = ROOT / "merged" / "metadata.tsv"
MLST_FILE      = ROOT / "merged" / "mlst_all.tsv"
DEFAULT_OUTPUT = ROOT / "docs" / "pages" / "mlst.html"

NA = "—"
NA_TOKENS = {"", "na", "n/a", "none", "unknown", "missing", "not determined",
             "not collected", "not provided", "nan", "restricted access",
             "-", "—", "–"}   # incl. em/en dashes used for missing metadata
# Anything in here (after upper()) is an UNASSIGNED ST, not a real ST.
UNASSIGNED_TOKENS = {"", "NA", "N/A", "ND", "U", "UNKNOWN", "STUNKNOWN",
                     "UNKNOWNST", "NOT ASSIGNED", "NOTASSIGNED", "MISSING",
                     "NONE", "-", "—"}


def normalize_st(raw: str):
    """THE BETTER WAY for STUNKNOWN & friends.

    Returns (ST_display or "Not Assigned", was_unassigned).
    Numeric STs (with or without the ST prefix) normalize to ST<n>;
    everything unparseable — STUNKNOWN, UNKNOWN, U, ND, blank — becomes
    "Not Assigned" so it never pollutes ST counts or filters.
    """
    s = (raw or "").strip()
    u = s.upper()
    if u in UNASSIGNED_TOKENS or u.startswith("STUNKNOWN"):
        return "Not Assigned", True
    m = re.fullmatch(r"(?:ST)?(\d+)", u)
    if m:
        return f"ST{m.group(1)}", False
    return "Not Assigned", True


# ---------------------------------------------------------------------------
# Country → continent (same mapping family as ARGUS/SAURUS geography pages)
# ---------------------------------------------------------------------------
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

# =========================================================================
# COLUMNS
# =========================================================================
DISPLAY_COLUMNS = [
    ("accession",           "Accession",          "string"),
    ("ST_display",          "ST",                 "string"),
    ("MLST_Status",         "Status",             "string"),
    ("Confidence",          "Confidence",         "string"),
    ("Allele_Profile",      "Allele Profile",     "string"),
    ("continent",           "Continent",          "string"),
    ("country",             "Country",            "string"),
    ("source",              "Source",             "string"),
    ("year",                "Collection Year",    "string"),
    ("strain",              "Strain",             "string"),
    ("host",                "Host",               "string"),
    ("assembly_level",      "Assembly",           "string"),
    ("gcf_status",          "RefSeq",             "string"),
    # ---- hidden by default (toggle via ⚙ Columns) ----
    ("checkm_completeness", "CheckM comp. (%)",   "number"),
    ("checkm_contamination","CheckM contam. (%)", "number"),
    ("checkm_marker_set",   "CheckM lineage",     "string"),
    ("gc_percent",          "GC %",               "number"),
    ("total_length",        "Total (bp)",         "number"),
    ("n_contigs",           "Contigs",            "number"),
    ("n_scaffolds",         "Scaffolds",          "number"),
    ("n50_contig",          "N50 contig",         "number"),
    ("n50_scaffold",        "N50 scaffold",       "number"),
    ("seq_tech",            "Seq. tech",          "string"),
    ("submitter",           "Submitter",          "string"),
    ("seq_rel_date",        "Release date",       "string"),
    ("wgs_project",         "WGS project",        "string"),
    ("biosample",           "BioSample",          "string"),
    ("bioproject",          "BioProject",         "string"),
    ("gca_accession",       "GCA accession",      "string"),
    ("gcf_accession",       "GCF accession",      "string"),
    ("sra_run",             "SRA run",            "string"),
    ("sra_experiment",      "SRA experiment",     "string"),
    ("sra_sample",          "SRA sample",         "string"),
]

HIDDEN_DEFAULT = {
    "gcf_status",
    "checkm_completeness", "checkm_contamination", "checkm_marker_set",
    "gc_percent", "total_length", "n_contigs", "n_scaffolds",
    "n50_contig", "n50_scaffold",
    "seq_tech", "submitter", "seq_rel_date", "wgs_project",
    "biosample", "bioproject", "gca_accession", "gcf_accession",
    "sra_run", "sra_experiment", "sra_sample",
}

FILTER_COLUMNS = [
    ("ST_display",      "Sequence Type"),
    ("MLST_Status",     "Assignment Status"),
    ("Confidence",      "Confidence"),
    ("continent",       "Continent"),
    ("country",         "Country"),
    ("source",          "Source"),
    ("assembly_level",  "Assembly"),
]

DATALIST_FIELDS = {"ST_display", "continent", "country", "source"}

METADATA_FIELDS = [
    "country", "source", "host", "year", "region", "strain", "assembly_level",
    "gcf_accession", "gca_accession",
    "checkm_completeness", "checkm_contamination", "checkm_marker_set",
    "gc_percent", "total_length", "n_contigs", "n_scaffolds",
    "n50_contig", "n50_scaffold",
    "seq_tech", "submitter", "seq_rel_date", "wgs_project",
    "biosample", "bioproject",
    "sra_run", "sra_experiment", "sra_sample",
]

# =========================================================================
# FILTER VALUE ORDERING
# =========================================================================
def sort_filter_values(counter, key):
    vals = [v for v in counter if v and v != NA]
    if key == "ST_display":
        def k(v):
            try: return (0, int(str(v).replace("ST", "")))
            except ValueError: return (1, str(v))
        return sorted(vals, key=k)
    if key == "year":
        def k(v):
            try: return (0, -int(v))
            except ValueError: return (1, str(v))
        return sorted(vals, key=k)
    if key == "MLST_Status":
        order = {"Assigned": 0, "Not Assigned": 1}
        return sorted(vals, key=lambda v: (order.get(v, 2), v))
    if key == "Confidence":
        order = {"HIGH": 0, "MEDIUM": 1, "LOW": 2}
        return sorted(vals, key=lambda v: (order.get(str(v).upper(), 3), v))
    if key == "assembly_level":
        order = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
        return sorted(vals, key=lambda v: (order.get(v, 4), v))
    if key == "continent":
        order = {"Africa": 0, "Asia": 1, "Europe": 2, "North America": 3,
                 "South America": 4, "Oceania": 5, "Other": 6, "Unknown": 7}
        return sorted(vals, key=lambda v: (order.get(v, 8), v))
    return sorted(vals, key=lambda v: (-counter[v], v))

# =========================================================================
# LOADERS
# =========================================================================
def load_metadata(path: Path) -> dict:
    if not path.exists():
        print(f"⚠️  metadata.tsv not found at {path} — metadata columns will be empty")
        return {}
    meta = {}
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, [])
        if not header:
            return meta
        normalized_header = []
        for name in header:
            if re.fullmatch(r"sra_run.*?sra_experiment", name.strip()):
                normalized_header.extend(["sra_run", "sra_experiment"])
            else:
                normalized_header.append(name)
        for row in csv.DictReader(f, fieldnames=normalized_header, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            if not acc:
                continue
            meta[acc] = {c: (row.get(c) or "").strip() for c in METADATA_FIELDS}
    return meta


def _usable(v: str) -> bool:
    return bool(v) and v.lower() not in NA_TOKENS


def derive_continent(country: str) -> str:
    if not _usable(country):
        return "Unknown"
    c = COUNTRY_FIXES.get(country.lower(), country)
    return CONTINENT.get(c, "Other")


def load_tsv(path: Path, meta: dict):
    rows = []
    n_unassigned = 0
    n_bad_st = 0
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get(SAMPLE_COL) or "").strip()
            for ext in (".fna", ".fasta", ".fa"):
                if acc.endswith(ext):
                    acc = acc[: -len(ext)]
            row["accession"] = acc

            # ---- THE BETTER WAY for STUNKNOWN ----
            raw_st = (row.get("ST") or "").strip()
            st_display, was_unassigned = normalize_st(raw_st)
            row["ST_display"] = st_display
            if was_unassigned:
                n_unassigned += 1
                if raw_st and raw_st.upper().startswith("STUNKNOWN"):
                    n_bad_st += 1
            row["MLST_Status"] = "Assigned" if st_display != "Not Assigned" \
                else "Not Assigned"

            info = meta.get(acc, {})
            for col in METADATA_FIELDS:
                v = info.get(col) or ""
                row[col] = v if v else NA

            gcf = info.get("gcf_accession") or ""
            row["gcf_status"] = "Yes" if _usable(gcf) else NA
            row["continent"] = derive_continent(
                info.get("country") or row.get("country") or "")
            rows.append(row)

    print(f"   ST normalized:      {n_unassigned:,} unassigned "
          f"(incl. {n_bad_st:,} STUNKNOWN) → 'Not Assigned'")
    return rows

# =========================================================================
# STATS
# =========================================================================
def compute_stats(rows: list) -> dict:
    total = len(rows)
    assigned = sum(1 for r in rows if r["ST_display"] != "Not Assigned")
    st_counter = Counter(r["ST_display"] for r in rows
                         if r["ST_display"] != "Not Assigned")
    unique_sts = len(st_counter)
    top_st = st_counter.most_common(1)[0] if st_counter else ("—", 0)

    cont_counter = Counter(r["continent"] for r in rows
                           if r.get("continent") not in ("Unknown", ""))
    top_cont = cont_counter.most_common(1)[0] if cont_counter else ("—", 0)

    def _f(v):
        try:
            return float(v)
        except (ValueError, TypeError):
            return None

    qc_pass = qc_unassessed = 0
    for r in rows:
        c = _f(r.get("checkm_completeness"))
        x = _f(r.get("checkm_contamination"))
        if c is None:
            qc_unassessed += 1
        elif c >= 95 and (x is not None and x <= 5):
            qc_pass += 1

    gcf_yes = sum(1 for r in rows if r["gcf_status"] == "Yes")

    filter_values = {}
    for key, _ in FILTER_COLUMNS:
        vals = Counter((r.get(key, "") or "").strip() for r in rows)
        filter_values[key] = sort_filter_values(vals, key)

    year_ints = sorted(int(v) for r in rows
                       for v in [str(r.get("year") or "").strip()]
                       if v.isdigit())

    return {
        "total": total,
        "assigned": assigned,
        "unassigned": total - assigned,
        "assign_rate": round(assigned / total * 100, 1) if total else 0,
        "unique_sts": unique_sts,
        "top_st": top_st[0],
        "top_st_count": top_st[1],
        "top_continent": top_cont[0],
        "top_continent_count": top_cont[1],
        "continents": len(cont_counter),
        "qc_pass": qc_pass,
        "qc_unassessed": qc_unassessed,
        "gcf_yes": gcf_yes,
        "year_min": year_ints[0] if year_ints else "",
        "year_max": year_ints[-1] if year_ints else "",
        "filter_values": filter_values,
        "generated": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    }

# =========================================================================
# CHUNKED DATA WRITER (SAURUS v2 pattern)
# =========================================================================
def write_data(rows: list, stats: dict, data_dir: Path):
    data_dir.mkdir(parents=True, exist_ok=True)
    keep = [k for k, _, _ in DISPLAY_COLUMNS]
    slim = [{k: r.get(k, "") for k in keep} for r in rows]

    n_chunks = max(1, (len(slim) + CHUNK_SIZE - 1) // CHUNK_SIZE)
    total_bytes = 0
    for i in range(n_chunks):
        cf = data_dir / f"mlst_genomes.{i + 1:03d}.json"
        part = slim[i * CHUNK_SIZE:(i + 1) * CHUNK_SIZE]
        cf.write_text(
            json.dumps(part, ensure_ascii=False, separators=(",", ":")),
            encoding="utf-8",
        )
        total_bytes += cf.stat().st_size

    # Remove chunk files left over from a previous, larger run
    for f in data_dir.glob("mlst_genomes.*.json"):
        try:
            idx = int(f.name.split(".")[1])
        except (IndexError, ValueError):
            continue
        if idx > n_chunks:
            f.unlink()

    stale = data_dir / "mlst_genomes.json"
    if stale.exists():
        stale.unlink()

    (data_dir / "mlst_manifest.json").write_text(
        json.dumps({"chunks": n_chunks, "total": len(slim)}),
        encoding="utf-8",
    )
    acct = data_dir / "mlst.json"
    acct.write_text(json.dumps(stats, ensure_ascii=False, indent=1),
                    encoding="utf-8")

    print(f"   Genomes:            {n_chunks} chunk file(s), "
          f"{total_bytes / (1024 * 1024):.1f} MB total")
    print(f"   Aggregates:         {acct.name} "
          f"({acct.stat().st_size / 1024:.0f} KB)")

# =========================================================================
# FILTER BAR
# =========================================================================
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
            <input class="filter-select filter-datalist" type="text" list="dl-{key}" data-filter-key="{key}" placeholder="All — type to search" autocomplete="off">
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

# =========================================================================
# CSS  (single canonical nav block — the old duplicate pair is gone)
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
.howto summary::after{content:'\\25B8';margin-left:auto;color:var(--muted);transition:transform .15s;font-size:1.1em;}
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
.search-wrapper::before{content:'\\1F50D';position:absolute;left:14px;top:14px;font-size:14px;opacity:.6;}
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
thead th.sortable::after{content:' \\21C5';opacity:.35;font-size:.85em;}
thead th.sorted-asc::after{content:' \\25B2';opacity:1;color:var(--accent);}
thead th.sorted-desc::after{content:' \\25BC';opacity:1;color:var(--accent);}
thead th.checkbox-col,tbody td.checkbox-col{width:40px;text-align:center;padding:8px;}
tbody td{padding:11px 14px;border-bottom:1px solid #f1f5f9;vertical-align:top;}
tbody tr:hover td{background:#fafbfc;}
tbody tr.selected td{background:#cffafe !important;}
.st-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#cffafe;color:#155e75;font-weight:700;font-size:.85em;font-family:'SF Mono',Monaco,monospace;}
.continent-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#e0f2fe;color:#0369a1;font-weight:600;font-size:.85em;}
.cc-na{color:#94a3b8;font-style:italic;font-size:.9em;}
.conf-high{color:#059669;font-weight:700;}
.conf-medium{color:#d97706;font-weight:700;}
.conf-low{color:#dc2626;font-weight:700;}
.status-assigned{color:#15803d;font-weight:600;}
.status-missing{color:#b91c1c;font-weight:600;}
.allele-profile{font-family:'SF Mono',Monaco,monospace;font-size:.8em;color:#475569;}
.mono-cell{font-family:'SF Mono',Monaco,monospace;font-size:.82em;color:#475569;}
.country-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#dbeafe;color:#1e40af;font-weight:700;font-size:.85em;}
.source-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#cffafe;color:#155e75;font-weight:700;font-size:.85em;}
.year-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#d1fae5;color:#065f46;font-weight:700;font-size:.85em;font-family:'SF Mono',Monaco,monospace;}
.gcf-yes{display:inline-block;padding:3px 10px;border-radius:12px;background:#d1fae5;color:#065f46;font-weight:800;font-size:.82em;}
.acc-link{color:var(--navy);text-decoration:none;border-bottom:1px dotted #94a3b8;font-weight:700;font-family:'SF Mono',Monaco,monospace;font-size:.9em;}
.acc-link:hover{color:var(--accent);border-bottom-color:var(--accent);}
.ext-link{color:#0e7490;text-decoration:none;border-bottom:1px dotted #94a3b8;font-family:'SF Mono',Monaco,monospace;font-size:.88em;}
.ext-link:hover{color:var(--accent);border-bottom-color:var(--accent);}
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
"""
# =========================================================================
# JS  (non-f-string — placeholders replaced in build_html; no gold anywhere)
# =========================================================================
JS = r"""
const STATS_URL = 'data/mlst.json';
const MANIFEST_URL = 'data/mlst_manifest.json';
function chunkUrl(i) {
    return 'data/mlst_genomes.' + String(i).padStart(3, '0') + '.json';
}
const COLUMNS = __COLUMNS_JSON__;
const HIDDEN_DEFAULT = new Set(__HIDDEN_JSON__);
const COL_KEY = 'pseuda_mlst_cols_v3';

const COL_TYPE = {};
COLUMNS.forEach(c => { COL_TYPE[c[0]] = c[2] || 'string'; });

const NCBI_URLS = {
    accession:  'https://www.ncbi.nlm.nih.gov/datasets/genome/',
    biosample:  'https://www.ncbi.nlm.nih.gov/biosample/',
    bioproject: 'https://www.ncbi.nlm.nih.gov/bioproject/',
    wgs:        'https://www.ncbi.nlm.nih.gov/nuccore/',
    sra_run:        'https://www.ncbi.nlm.nih.gov/sra/',
    sra_experiment: 'https://www.ncbi.nlm.nih.gov/sra/',
    sra_sample:     'https://www.ncbi.nlm.nih.gov/sra/'
};
function ncbiLink(v, base) {
    const raw = String(v ?? '').trim();
    if (!raw || raw === '—' || /^(na|n\/a|none|unknown|missing)$/i.test(raw))
        return '<span class="cc-na">—</span>';
    const values = raw.split(/[,;\s]+/)
        .map(x => x.trim())
        .filter(x => x && !/^(na|n\/a|none|unknown|missing)$/i.test(x));
    if (!values.length)
        return '<span class="cc-na">—</span>';
    return values.map(x =>
        '<a class="ext-link" target="_blank" rel="noopener" href="'
        + base + encodeURIComponent(x) + '">' + esc(x) + '</a>'
    ).join(', ');
}

let STATS = {};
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

function renderStats() {
    const cards = [
        { value: (STATS.total ?? 0).toLocaleString(), label: 'Total Typed' },
        { value: (STATS.assigned ?? 0).toLocaleString(), label: 'Assigned', hl: true },
        { value: (STATS.assign_rate ?? 0) + '%', label: 'Assignment Rate' },
        { value: (STATS.unique_sts ?? 0).toLocaleString(), label: 'Unique STs' },
        { value: esc(STATS.top_st ?? '—'), label: 'Top ST (' + (STATS.top_st_count ?? 0).toLocaleString() + ')' },
        { value: (STATS.unassigned ?? 0).toLocaleString(), label: 'Not Assigned' },
    ];
    statRow.innerHTML = cards.map(c =>
        '<div class="stat-card ' + (c.hl ? 'highlight' : '') + '">'
        + '<div class="value">' + c.value + '</div>'
        + '<div class="label">' + esc(c.label) + '</div>'
        + '</div>'
    ).join('');
    const _ga = document.getElementById('generated-at');
    if (_ga) _ga.textContent = STATS.generated || '';
}

// ---------- Column visibility (key v2 — the column set changed) ----------
function getColumnState() {
    const saved = localStorage.getItem(COL_KEY);
    if (saved) {
        try {
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === COLUMNS.length) return arr;
        } catch (e) {}
    }
    return COLUMNS.map(c => !HIDDEN_DEFAULT.has(c[0]));
}
function saveColumnState(state) {
    localStorage.setItem(COL_KEY, JSON.stringify(state));
}
function getVisibleColumns() {
    const state = getColumnState();
    return COLUMNS.filter((c, i) => state[i]);
}

function renderHead() {
    const cols = getVisibleColumns();
    let html = '<tr>';
    html += '<th class="checkbox-col"><input type="checkbox" id="select-all" aria-label="Select all filtered rows"></th>';
    for (const [key, label] of cols) {
        html += '<th class="sortable" data-key="' + esc(key) + '" aria-label="Sort by ' + esc(label) + '">' + esc(label) + '</th>';
    }
    html += '</tr>';
    thead.innerHTML = html;

    thead.querySelectorAll('th.sortable').forEach(th => {
        th.addEventListener('click', () => {
            const key = th.dataset.key;
            if (sortKey === key) sortAsc = !sortAsc;
            else { sortKey = key; sortAsc = true; }
            thead.querySelectorAll('th').forEach(x => x.classList.remove('sorted-asc', 'sorted-desc'));
            th.classList.add(sortAsc ? 'sorted-asc' : 'sorted-desc');
            applySort();
            renderBody();
        });
    });

    document.getElementById('select-all').addEventListener('change', e => {
        if (e.target.checked) filtered.forEach(r => selected.add(r.accession));
        else filtered.forEach(r => selected.delete(r.accession));
        renderBody();
        updateSelectAll();
    });
}

function renderColumnPanel() {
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
    colPanel.querySelectorAll('input[type=checkbox]').forEach(cb => {
        cb.addEventListener('change', e => {
            const idx = parseInt(e.target.dataset.colIdx);
            const newState = getColumnState();
            newState[idx] = e.target.checked;
            saveColumnState(newState);
            renderHead();
            renderBody();
        });
    });
    document.getElementById('col-show-all').addEventListener('click', () => {
        saveColumnState(defs.map(() => true));
        renderHead(); renderBody(); renderColumnPanel();
    });
    document.getElementById('col-reset').addEventListener('click', () => {
        saveColumnState(defs.map(k => !HIDDEN_DEFAULT.has(k)));
        renderHead(); renderBody(); renderColumnPanel();
    });
}

// ---------- BOOLEAN SEARCH ----------
//   st235           exact Pasteur ST
//   st5 or st8      OR between groups
//   st235 ghana     AND within a group (all tokens must match)
//   -st175          NOT (exclude)
function tokPositive(row, tok) {
    if (/^st\d+$/.test(tok)) {
        return String(row.ST_display ?? '').toLowerCase() === tok;
    }
    for (const [k] of COLUMNS) {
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

function applySort() {
    if (!sortKey) return;
    const numeric = COL_TYPE[sortKey] === 'number' || sortKey === 'year' || sortKey === 'ST_display';
    filtered.sort((a, b) => {
        const av = a[sortKey] ?? '';
        const bv = b[sortKey] ?? '';
        if (numeric) {
            const an = parseFloat(String(av).replace(/^ST/, ''));
            const bn = parseFloat(String(bv).replace(/^ST/, ''));
            if (!isNaN(an) && !isNaN(bn)) return sortAsc ? an - bn : bn - an;
            if (!isNaN(an)) return sortAsc ? -1 : 1;
            if (!isNaN(bn)) return sortAsc ? 1 : -1;
        }
        return sortAsc
            ? String(av).localeCompare(String(bv))
            : String(bv).localeCompare(String(av));
    });
}

function applyFilters() {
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

    filtered = ALL_GENOMES.filter(row => {
        if (!rowMatches(row, term)) return false;
        if (hasRange) {
            const y = parseInt(String(row.year || ''), 10);
            if (isNaN(y)) return false;
            if (!isNaN(yFrom) && y < yFrom) return false;
            if (!isNaN(yTo) && y > yTo) return false;
        }
        for (const key in activeFilters) {
            if (String(row[key] ?? '') !== activeFilters[key]) return false;
        }
        return true;
    });

    applySort();
    currentPage = 1;
    if (dataLoaded) {
        renderBody();
        renderPagination();
    }
}

function getVisibleRows() {
    const start = (currentPage - 1) * pageSize;
    return filtered.slice(start, start + pageSize);
}

function renderBody() {
    const cols = getVisibleColumns();
    const rows = getVisibleRows();
    if (rows.length === 0) {
        tbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '">'
            + '<div class="empty-state"><div class="icon">🔍</div>'
            + '<div>No matching rows</div></div></td></tr>';
        updateSelCounter(); updateSelectAll(); return;
    }

    tbody.innerHTML = rows.map(row => {
        const isSel = selected.has(row.accession);
        let cells = '<td class="checkbox-col">'
            + '<input type="checkbox" class="row-check" data-acc="' + esc(row.accession) + '"'
            + (isSel ? ' checked' : '') + '></td>';
        for (const [key] of cols) cells += '<td>' + formatCell(key, row[key]) + '</td>';
        return '<tr class="' + (isSel ? 'selected' : '') + '" data-acc="'
            + esc(row.accession) + '">' + cells + '</tr>';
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

    updateSelCounter();
    updateSelectAll();
}

function updateSelectAll() {
    const cb = document.getElementById('select-all');
    if (!cb) return;
    const allSel = filtered.length > 0 && filtered.every(r => selected.has(r.accession));
    const anySel = filtered.some(r => selected.has(r.accession));
    cb.checked = allSel;
    cb.indeterminate = anySel && !allSel;
}

function formatCell(key, val) {
    const v = val == null ? '' : String(val);
    const na = !v || v === '—';
    if (key === 'accession') {
        if (na) return '<span class="cc-na">—</span>';
        return '<a class="acc-link" target="_blank" rel="noopener" href="'
            + NCBI_URLS.accession + encodeURIComponent(v) + '">' + esc(v) + '</a>';
    }
    if (key === 'biosample')  return ncbiLink(v, NCBI_URLS.biosample);
    if (key === 'bioproject') return ncbiLink(v, NCBI_URLS.bioproject);
    if (key === 'wgs_project') return ncbiLink(v, NCBI_URLS.wgs);
    if (key === 'gca_accession' || key === 'gcf_accession')
        return ncbiLink(v, NCBI_URLS.accession);
    if (['sra_run', 'sra_experiment', 'sra_sample'].includes(key))
        return ncbiLink(v, NCBI_URLS[key]);
    if (key === 'ST_display') {
        if (v === 'Not Assigned' || na) return '<span class="cc-na">Not Assigned</span>';
        return '<span class="st-pill">' + esc(v) + '</span>';
    }
    if (key === 'MLST_Status') {
        const cls = v === 'Assigned' ? 'status-assigned' : 'status-missing';
        return '<span class="' + cls + '">' + esc(v) + '</span>';
    }
    if (key === 'Confidence') {
        const u = v.toUpperCase();
        let cls = '';
        if (u === 'HIGH') cls = 'conf-high';
        else if (u === 'MEDIUM') cls = 'conf-medium';
        else if (u === 'LOW') cls = 'conf-low';
        return cls ? '<span class="' + cls + '">' + esc(v) + '</span>' : (na ? '<span class="cc-na">—</span>' : esc(v));
    }
    if (key === 'Allele_Profile') {
        return na ? '<span class="cc-na">—</span>' : '<span class="allele-profile">' + esc(v) + '</span>';
    }
    if (key === 'continent') {
        if (na || v === 'Unknown') return '<span class="cc-na">—</span>';
        return '<span class="continent-pill">' + esc(v) + '</span>';
    }
    if (key === 'country') return na ? '<span class="cc-na">—</span>' : '<span class="country-pill">' + esc(v) + '</span>';
    if (key === 'source') return na ? '<span class="cc-na">—</span>' : '<span class="source-pill">' + esc(v) + '</span>';
    if (key === 'year') return na ? '<span class="cc-na">—</span>' : '<span class="year-pill">' + esc(v) + '</span>';
    if (key === 'gcf_status') {
        return v === 'Yes' ? '<span class="gcf-yes">✓ Yes</span>' : '<span class="cc-na">—</span>';
    }
    if (key === 'checkm_completeness') {
        const f = parseFloat(v);
        if (isNaN(f)) return '<span class="cc-na">—</span>';
        let cls = 'qc-fail';
        if (f >= 95) cls = 'qc-pass';
        else if (f >= 80) cls = 'qc-mid';
        return '<span class="' + cls + '">' + f.toFixed(1) + '</span>';
    }
    if (key === 'checkm_contamination') {
        const f = parseFloat(v);
        if (isNaN(f)) return '<span class="cc-na">—</span>';
        let cls = 'qc-pass';
        if (f > 10) cls = 'qc-fail';
        else if (f > 5) cls = 'qc-mid';
        return '<span class="' + cls + '">' + f.toFixed(1) + '</span>';
    }
    if (['checkm_marker_set', 'gc_percent', 'total_length', 'n_contigs', 'n_scaffolds',
         'n50_contig', 'n50_scaffold', 'seq_tech', 'submitter', 'seq_rel_date',
         'wgs_project', 'biosample', 'bioproject', 'gca_accession', 'gcf_accession',
         'accession', 'strain', 'host', 'assembly_level'].includes(key)) {
        return na ? '<span class="cc-na">—</span>' : '<span class="mono-cell">' + esc(v) + '</span>';
    }
    return na ? '<span class="cc-na">—</span>' : esc(v);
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

function updateSelCounter() {
    selCounter.textContent = selected.size.toLocaleString() + ' selected';
}

function getExportRows() {
    const scope = document.getElementById('export-scope').value;
    if (scope === 'selected') return ALL_GENOMES.filter(r => selected.has(r.accession));
    return filtered;
}

document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        const fmt = btn.dataset.fmt;
        const rows = getExportRows();
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'pseuda_mlst_' + stamp;
        const cols = getVisibleColumns();
        const keys = cols.map(c => c[0]);
        const headers = cols.map(c => c[1]);

        if (fmt === 'tsv') {
            const lines = [headers.join('\t')];
            for (const r of rows) lines.push(keys.map(k => String(r[k] ?? '').replace(/\t/g, ' ')).join('\t'));
            download(base + '.tsv', lines.join('\n'), 'text/tab-separated-values');
        } else if (fmt === 'csv') {
            const h = headers.map(x => '"' + x + '"');
            const lines = [h.join(',')];
            for (const r of rows) lines.push(keys.map(k => '"' + String(r[k] ?? '').replace(/"/g, '""') + '"').join(','));
            download(base + '.csv', lines.join('\n'), 'text/csv');
        } else if (fmt === 'json') {
            download(base + '.json', JSON.stringify(rows, null, 2), 'application/json');
        } else if (fmt === 'accessions') {
            const accs = rows.map(r => r.accession).join('\n');
            download(base + '_accessions.txt', accs, 'text/plain');
        } else if (fmt === 'biosample') {
            const vals = [...new Set(rows.map(r => (r.biosample || '').trim())
                .filter(s => s && s !== '—'))].sort();
            download(base + '_biosamples.txt', vals.join('\n') + '\n', 'text/plain');
        } else if (fmt === 'bioproject') {
            const vals = [...new Set(rows.map(r => (r.bioproject || '').trim())
                .filter(s => s && s !== '—'))].sort();
            download(base + '_bioprojects.txt', vals.join('\n') + '\n', 'text/plain');
        }
    });
});

searchInput.addEventListener('input', () => {
    clearTimeout(window._searchTimer);
    window._searchTimer = setTimeout(applyFilters, 180);
});
document.querySelectorAll('.filter-select[data-filter-key]').forEach(sel => {
    sel.addEventListener('change', applyFilters);
});
['year-from', 'year-to'].forEach(id => {
    document.getElementById(id).addEventListener('input', () => {
        clearTimeout(window._yearTimer);
        window._yearTimer = setTimeout(applyFilters, 250);
    });
});
const filterClearBtn = document.getElementById('filter-clear');
if (filterClearBtn) filterClearBtn.addEventListener('click', () => {
    searchInput.value = '';
    document.querySelectorAll('.filter-select[data-filter-key]').forEach(s => { s.value = ''; });
    document.getElementById('year-from').value = '';
    document.getElementById('year-to').value = '';
    applyFilters();
});
colToggleBtn.addEventListener('click', e => {
    e.stopPropagation();
    colPanel.classList.toggle('open');
});
document.addEventListener('click', e => {
    if (!colPanel.contains(e.target) && e.target !== colToggleBtn) {
        colPanel.classList.remove('open');
    }
});

async function init() {
    let agg;
    try {
        const r = await fetch(STATS_URL);
        if (!r.ok) throw new Error('HTTP ' + r.status);
        agg = await r.json();
    } catch (e) {
        loadFail('aggregates (data/mlst.json)', e);
        return;
    }
    STATS = agg;
    renderStats();

    let man;
    try {
        const r = await fetch(MANIFEST_URL);
        if (!r.ok) throw new Error('HTTP ' + r.status);
        man = await r.json();
    } catch (e) {
        loadFail('manifest (data/mlst_manifest.json)', e);
        return;
    }

    for (let ci = 1; ci <= man.chunks; ci++) {
        try {
            const r = await fetch(chunkUrl(ci));
            if (!r.ok) throw new Error('HTTP ' + r.status);
            ALL_GENOMES = ALL_GENOMES.concat(await r.json());
        } catch (e) {
            loadFail('chunk ' + ci + ' of ' + man.chunks, e);
            return;
        }
        setProgress(ALL_GENOMES.length, man.total);
        if (ci === 1) { renderHead(); renderColumnPanel(); }
        filtered = ALL_GENOMES.slice();
        loadingDone();
        applyFilters();
    }
    console.info('PSEUDA MLST: ' + ALL_GENOMES.length.toLocaleString()
        + ' rows loaded in ' + man.chunks + ' chunk(s)');
}

init();
"""
# =========================================================================
# HTML SHELL  (non-f-string — placeholders replaced in build_html)
# =========================================================================
HTML_DOC = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>MLST Typing — PSEUDA</title>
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
        <a href="../pages/mlst.html" class="active">MLST</a>
        <a href="../pages/past.html">PAST</a>
        <a href="../pages/master.html">MASTER</a>
        <a href="../pages/amr.html">AMR</a>
        <a href="../pages/vir.html">Virulence</a>
        <a href="../pages/plasmid.html">Plasmids</a>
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
        <div class="eyebrow">🧬 TYPING MODULE</div>
        <h1>MLST Typing</h1>
        <div class="subtitle">Pasteur Multi-Locus Sequence Typing</div>
        <div class="stat-row" id="stat-row"></div>
    </div>
</header>

<main>
    <details class="howto"><!-- helpfix-v1 -->        <summary>📖 How to read this page</summary>
        <div class="howto-body">
            <ul>
                <li><strong>Every row is one genome.</strong> <strong>Status</strong> shows whether
                    a full 7-locus profile matched a known Pasteur ST; <strong>Confidence</strong>
                    (HIGH / MEDIUM / LOW) is the quality of that call — the method behind it
                    is described in <strong>About this data</strong> below.</li>
                <li><strong>Search like a pro</strong> — the box supports booleans:
                    <code>st235</code> for an exact ST · <code>st5 or st8</code> for either ·
                    <code>-st175</code> to exclude · <code>st235 ghana blood</code> to combine
                    terms (AND). You can also filter by Continent, Country, Source, Status,
                    Confidence and Assembly, set a collection-year range, and open
                    <strong>⚙ Columns</strong> (Show all / Reset) to reveal QC fields like
                    CheckM, GC%, N50, BioSample and BioProject.</li>
                <li><strong>Try the classics</strong> — ST235, ST111, ST175, ST244 and ST357
                    are the hospital-adapted MDR clones; type <code>st235</code> below.</li>
                <li>Every export (TSV, CSV, JSON, 🧬 Accessions, 🧪 BioSamples, 📦 BioProjects)
                    follows your current filters and selection, so you can pull exactly the
                    subset you plan to download.</li>
                <li><strong>Every accession is a link.</strong> Accession cells open that genome's
                    record at NCBI (Datasets). Toggle BioSample, BioProject, WGS project,
                    GCA, GCF, SRA run, SRA experiment and SRA sample on in
                    <strong>⚙ Columns</strong> to link out from those too —
                    everything opens in a new tab.</li>
                <li><strong>Downloading genomes:</strong> export with <strong>🧬 Accessions</strong>,
                    then run
                    <code>datasets download genome accession --inputfile accessions.txt</code>
                    from the NCBI Datasets command-line tools.</li>
            </ul>
        </div>
    </details>

    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="search" placeholder="Search accession, ST, allele profile, country… booleans welcome!">
            </div>
            <div class="search-hint">
                Try: <code>st235</code> exact ST &nbsp;·&nbsp; <code>st5 or st8</code> either one &nbsp;·&nbsp; <code>-st175</code> exclude &nbsp;·&nbsp; <code>st235 ghana</code> combine terms
            </div>
        </div>
__FILTER_HTML__
        <label class="filter-label">
            <span>Year from</span>
            <input type="number" id="year-from" class="filter-select filter-year"
                   placeholder="__YEAR_FROM__" min="0" max="2100" autocomplete="off">
        </label>
        <label class="filter-label">
            <span>Year to</span>
            <input type="number" id="year-to" class="filter-select filter-year"
                   placeholder="__YEAR_TO__" min="0" max="2100" autocomplete="off">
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
            <button class="export-btn secondary" data-fmt="bioproject">📦 BioProjects</button>
            <button class="filter-clear" id="filter-clear">✕ Clear</button>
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
                    <tr><td colspan="__N_TABLE_COLS__" class="loading-cell">Loading genomes…</td></tr>
                </tbody>
            </table>
        </div>
        <div class="pagination" id="pagination"></div>
    </div>

    <div class="note-block">
        <h3>📖 About this data</h3><!-- helpfix-v1 -->
        <p>
            Sequence types were computed with <strong>PseudoScope</strong> under the
            <strong>Pasteur MLST scheme</strong> — the seven housekeeping loci
            (<code>acsA, aroE, guaA, mutL, nuoD, ppsA, trpE</code>). Allele definitions and
            ST numbers follow the <em>P. aeruginosa</em> scheme at PubMLST.
        </p>
        <p style="margin-top:10px;">
            Novel allele combinations not yet in the PubMLST Pasteur database appear as
            <em>Not Assigned</em> and are candidates for new ST submission.
        </p>
        <div class="warn">
            <strong>Note:</strong> rows typed by older pipeline versions carried the
            placeholder <code>STUNKNOWN</code>; these are now shown as
            <em>Not Assigned</em> and excluded from ST counts and the ST filter.
        </div>
        <p class="cite">
            MLST scheme: PubMLST <em>Pseudomonas aeruginosa</em> (Pasteur) —
            <a href="https://pubmlst.org/organisms/pseudomonas-aeruginosa" target="_blank" rel="noopener">pubmlst.org/organisms/pseudomonas-aeruginosa</a>.
            Genome assemblies and metadata were retrieved from NCBI (GenBank/RefSeq).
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
# BUILD
# =========================================================================
def build_html(stats: dict) -> str:
    columns_json = json.dumps(DISPLAY_COLUMNS, ensure_ascii=False)
    hidden_json = json.dumps(sorted(HIDDEN_DEFAULT), ensure_ascii=False)
    filter_html = build_filter_html(stats)
    year_from = str(stats.get("year_min") or "")
    year_to = str(stats.get("year_max") or "")
    n_table_cols = len(DISPLAY_COLUMNS) + 1

    css = CSS.replace("__ACCENT__", MODULE_ACCENT)
    js = (JS
          .replace("__COLUMNS_JSON__", columns_json)
          .replace("__HIDDEN_JSON__", hidden_json))

    doc = (HTML_DOC
           .replace("__CSS__", css)
           .replace("__FILTER_HTML__", filter_html)
           .replace("__YEAR_FROM__", year_from)
           .replace("__YEAR_TO__", year_to)
           .replace("__N_TABLE_COLS__", str(n_table_cols))
           .replace("__JS__", js))
    return doc


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description=f"Generate the {MODULE_TITLE} page for PSEUDA (chunked data)")
    parser.add_argument("--metadata", default=str(METADATA_FILE),
                        help=f"metadata TSV (default: {METADATA_FILE})")
    parser.add_argument("--mlst", default=str(MLST_FILE),
                        help=f"MLST TSV (default: {MLST_FILE})")
    parser.add_argument("-o", "--output", default=str(DEFAULT_OUTPUT),
                        help=f"output HTML path (default: {DEFAULT_OUTPUT})")
    args = parser.parse_args()

    meta_path = Path(args.metadata)
    mlst_path = Path(args.mlst)
    out_path = Path(args.output)

    if not mlst_path.exists():
        print(f"❌ MLST file not found: {mlst_path}", file=sys.stderr)
        sys.exit(1)

    print("=" * 60)
    print("PSEUDA MLST PAGE GENERATOR (v2 — chunked data)")
    print("=" * 60)

    print(f"📖 Reading {mlst_path}")
    meta = load_metadata(meta_path)
    rows = load_tsv(mlst_path, meta)
    print(f"   {len(rows):,} rows loaded")

    mapped = sum(1 for r in rows if r.get("continent") not in ("Unknown", ""))
    pct = round(mapped / len(rows) * 100, 1) if rows else 0
    print(f"   Continent mapped:   {mapped:,}/{len(rows):,} ({pct}%)")

    print("📊 Computing stats...")
    stats = compute_stats(rows)
    print(f"   {stats['unique_sts']} unique STs · "
          f"Top ST: {stats['top_st']} ({stats['top_st_count']:,})")
    print(f"   Top continent: {stats['top_continent']} "
          f"({stats['top_continent_count']:,}) across {stats['continents']} continents")
    print(f"   {stats['assign_rate']}% assigned · "
          f"Year range: {stats['year_min']}–{stats['year_max']}")
    print(f"   QC: {stats['qc_pass']:,} pass · "
          f"{stats['qc_unassessed']:,} unassessed · RefSeq: {stats['gcf_yes']:,}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    data_dir = out_path.parent / "data"

    print("📦 Writing chunked data…")
    write_data(rows, stats, data_dir)

    print("🎨 Building HTML shell...")
    page = build_html(stats)
    out_path.write_text(page, encoding="utf-8")
    print(f"   Shell:              {out_path} "
          f"({out_path.stat().st_size / 1024:.0f} KB)")
    print("✅ Done.")


if __name__ == "__main__":
    main()
