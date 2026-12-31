#!/usr/bin/env python3
"""
generate_lineages.py -- ECLIPSE Lineage Explorer (ST Clone Catalogue, v2.1).

v2.1. The catalogue is DATA-DERIVED (PSEUDA pattern): the top-100 Achtman
sequence types (by genome count in mlst_all.tsv) are the lineage units, and
every card says plainly that these are data-derived groupings, NOT validated
clones. NO virulence layer: gene cards carry AMR genes + plasmid replicons
only, plus CH typing (fumC/fimH from chtyper_all.tsv).

EcoliLineageDB.py is used two ways:
  * LINEAGE_DATABASE = CURATION OVERLAY: where a curated entry exists for an
    ST (ST131, ST10, ...), the card upgrades in place with its validated
    name / category / risk / pathotypes / references. Counts stay data-derived.
  * PATHOTYPE_DATABASE = the interactive Pathotype Reference grid: click a
    pathotype card to focus the lens on the clones annotated with it.

Per-ST card (e.g. ST131):
  * genome count + share of the typed dataset
  * curated overlay (name, category, risk, pathotypes, references) if any
  * serotype distribution (O157:H7 highlighted) + Clermont phylogroup chips
  * fumC / fimH (CH typing) distributions
  * top isolation sources, countries, continents
  * genomes-per-year mini histogram (pure CSS)
  * acquired determinants: top AMR genes + plasmid replicons
  * client-side exports: accessions .txt, serotype counts .csv, genes .csv

Interactivity: Cards <-> sortable Table views, pathotype lens, phylogroup +
continent + curation filters, live result counter.

Reads (each optional except mlst):  merged/mlst_all.tsv,
        merged/eclipse_metadata.tsv, merged/amr_all.tsv,
        merged/plasmid_all.tsv, merged/serotype_all.tsv,
        merged/phylogroup_all.tsv, merged/chtyper_all.tsv,
        merged/EcoliLineageDB.py
Writes:  docs/lineages.html  (self-contained: no chart library, no fetch)

House chrome is the canonical ECLIPSE style defined by generate_mlst.py:
violet shade-gradient brand, violet accent, sf-* footer (gold ONLY on the
ARGUS line), client-side #generated-at stamp -- NO datetime.now() in output.

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import re
import argparse
import importlib.util
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# =========================================================================
# CONFIG
# =========================================================================
ROOT = Path(__file__).resolve().parent.parent
MERGED = ROOT / "merged"
DOCS = ROOT / "docs"

MODULE_TITLE    = "Lineages"
MODULE_SUBTITLE = "ST Clone Catalogue &#xB7; data-derived top sequence types with curated overlay"

PAGE_ACCENT   = "#7c3aed"          # color law: violet everywhere ...
PAGE_ACCENT_D = "#5b21b6"
GOLD          = "#d4af37"          # ... gold ONLY for the ARGUS family mention

TOP_N_DEFAULT = 100                # clones shown (CLI --top)

# chip budgets (collapsed / expanded share the same stored list)
TOP_OTYPES    = 16
TOP_PHYLOS    = 8
TOP_SOURCES   = 16
TOP_COUNTRIES = 20
TOP_CONTS     = 8
TOP_AMR       = 24
TOP_REP       = 16

NA = "\N{EM DASH}"

NULL_SET = {
    "", NA, "NA", "ND", "not collected", "not provided", "missing",
    "unknown", "na", "n/a", "none", "not applicable", "Not Assigned",
    "-", "nan", "None",
}

GENE_FILES = [
    ("amr", ["amr_all.tsv"],     "AMR genes"),
    ("rep", ["plasmid_all.tsv"], "Plasmid replicons"),
]

# CH typing layer (fumC/fimH; column names as produced by chtyper)
CHTYP_FILE   = "chtyper_all.tsv"
TOP_FUMC     = 8
TOP_FIMH     = 8

# O157:H7 is the STEC headline serotype (semantic color, allowed)
OTYPE_COLORS = {"O157:H7": "#dc2626", "O26": "#f97316"}


# =========================================================================
# HELPERS  (junk never enters counters)
# =========================================================================
def _top(counter, n):
    """Deterministic top-N: count desc, then label asc. Never most_common()."""
    return sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))[:n]


def norm_acc(raw):
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


def clean_st(raw):
    """Well-formed ST tokens only: '131' / 'ST131' -> 'ST131'; junk -> ''."""
    s = str(raw or "").strip()
    m = re.fullmatch(r"(?:ST)?(\d+)", s, re.IGNORECASE)
    return ("ST" + m.group(1)) if m else ""


NULL_SET_U = {n.upper() for n in NULL_SET}


def clean_str(raw):
    s = str(raw or "").strip()
    if s.upper() in NULL_SET_U:          # case-insensitive: kills 'Unknown', 'NA', ...
        return None
    return s


def clean_year(raw):
    s = str(raw or "").strip()
    if s.isdigit() and 1900 <= int(s) <= datetime.now().year:
        return s
    return None


def st_num(st):
    return int(st[2:]) if st.startswith("ST") and st[2:].isdigit() else 99999


def shorten(s, max_len=220):
    if not s:
        return ""
    s = str(s)
    return s if len(s) <= max_len else s[: max_len - 1].rstrip() + "…"


def _json(obj):
    """JSON for inline <script>: escape every '<' (deterministic, no dates)."""
    return json.dumps(obj, ensure_ascii=False, sort_keys=False).replace("<", "\\u003c")


# =========================================================================
# COUNTRY -> CONTINENT
# =========================================================================
CONTINENT = {"Algeria": "Africa", "Angola": "Africa", "Benin": "Africa", "Botswana": "Africa", "Burkina Faso": "Africa", "Burundi": "Africa", "Cameroon": "Africa", "Cape Verde": "Africa", "Central African Republic": "Africa", "Chad": "Africa", "Comoros": "Africa", "Congo": "Africa", "DR Congo": "Africa", "Democratic Republic of the Congo": "Africa", "Djibouti": "Africa", "Egypt": "Africa", "Equatorial Guinea": "Africa", "Eritrea": "Africa", "Eswatini": "Africa", "Ethiopia": "Africa", "Gabon": "Africa", "Gambia": "Africa", "Ghana": "Africa", "Guinea": "Africa", "Guinea-Bissau": "Africa", "Ivory Coast": "Africa", "Côte d'Ivoire": "Africa", "Kenya": "Africa", "Lesotho": "Africa", "Liberia": "Africa", "Libya": "Africa", "Madagascar": "Africa", "Malawi": "Africa", "Mali": "Africa", "Mauritania": "Africa", "Mauritius": "Africa", "Morocco": "Africa", "Mozambique": "Africa", "Namibia": "Africa", "Niger": "Africa", "Nigeria": "Africa", "Rwanda": "Africa", "Senegal": "Africa", "Seychelles": "Africa", "Sierra Leone": "Africa", "Somalia": "Africa", "South Africa": "Africa", "South Sudan": "Africa", "Sudan": "Africa", "Tanzania": "Africa", "Togo": "Africa", "Tunisia": "Africa", "Uganda": "Africa", "Zambia": "Africa", "Zimbabwe": "Africa", "Afghanistan": "Asia", "Armenia": "Asia", "Azerbaijan": "Asia", "Bahrain": "Asia", "Bangladesh": "Asia", "Bhutan": "Asia", "Brunei": "Asia", "Cambodia": "Asia", "China": "Asia", "Cyprus": "Asia", "Georgia": "Asia", "Hong Kong": "Asia", "India": "Asia", "Indonesia": "Asia", "Iran": "Asia", "Iraq": "Asia", "Israel": "Asia", "Japan": "Asia", "Jordan": "Asia", "Kazakhstan": "Asia", "Kuwait": "Asia", "Kyrgyzstan": "Asia", "Laos": "Asia", "Lebanon": "Asia", "Macau": "Asia", "Malaysia": "Asia", "Maldives": "Asia", "Mongolia": "Asia", "Myanmar": "Asia", "Nepal": "Asia", "North Korea": "Asia", "Oman": "Asia", "Pakistan": "Asia", "Palestine": "Asia", "Philippines": "Asia", "Qatar": "Asia", "Saudi Arabia": "Asia", "Singapore": "Asia", "South Korea": "Asia", "Sri Lanka": "Asia", "Syria": "Asia", "Taiwan": "Asia", "Tajikistan": "Asia", "Thailand": "Asia", "Timor-Leste": "Asia", "Turkey": "Asia", "Turkmenistan": "Asia", "United Arab Emirates": "Asia", "Uzbekistan": "Asia", "Vietnam": "Asia", "Yemen": "Asia", "Albania": "Europe", "Andorra": "Europe", "Austria": "Europe", "Belarus": "Europe", "Belgium": "Europe", "Bosnia and Herzegovina": "Europe", "Bulgaria": "Europe", "Croatia": "Europe", "Czechia": "Europe", "Denmark": "Europe", "Estonia": "Europe", "Finland": "Europe", "France": "Europe", "Germany": "Europe", "Greece": "Europe", "Hungary": "Europe", "Iceland": "Europe", "Ireland": "Europe", "Italy": "Europe", "Kosovo": "Europe", "Latvia": "Europe", "Liechtenstein": "Europe", "Lithuania": "Europe", "Luxembourg": "Europe", "Malta": "Europe", "Moldova": "Europe", "Monaco": "Europe", "Montenegro": "Europe", "Netherlands": "Europe", "North Macedonia": "Europe", "Norway": "Europe", "Poland": "Europe", "Portugal": "Europe", "Romania": "Europe", "Russia": "Europe", "San Marino": "Europe", "Serbia": "Europe", "Slovakia": "Europe", "Slovenia": "Europe", "Spain": "Europe", "Sweden": "Europe", "Switzerland": "Europe", "Ukraine": "Europe", "United Kingdom": "Europe", "Vatican City": "Europe", "Antigua and Barbuda": "North America", "Bahamas": "North America", "Barbados": "North America", "Belize": "North America", "Canada": "North America", "Costa Rica": "North America", "Cuba": "North America", "Dominica": "North America", "Dominican Republic": "North America", "El Salvador": "North America", "Grenada": "North America", "Guatemala": "North America", "Haiti": "North America", "Honduras": "North America", "Jamaica": "North America", "Mexico": "North America", "Nicaragua": "North America", "Panama": "North America", "Puerto Rico": "North America", "Saint Kitts and Nevis": "North America", "Saint Lucia": "North America", "Trinidad and Tobago": "North America", "United States": "North America", "Argentina": "South America", "Bolivia": "South America", "Brazil": "South America", "Chile": "South America", "Colombia": "South America", "Ecuador": "South America", "Guyana": "South America", "Paraguay": "South America", "Peru": "South America", "Suriname": "South America", "Uruguay": "South America", "Venezuela": "South America", "Australia": "Oceania", "Fiji": "Oceania", "Kiribati": "Oceania", "Marshall Islands": "Oceania", "Micronesia": "Oceania", "Nauru": "Oceania", "New Zealand": "Oceania", "Palau": "Oceania", "Papua New Guinea": "Oceania", "Samoa": "Oceania", "Solomon Islands": "Oceania", "Tonga": "Oceania", "Tuvalu": "Oceania", "Vanuatu": "Oceania"}


# =========================================================================
# CURATED DB  (EcoliLineageDB.py -- curation overlay + pathotype reference)
# =========================================================================
def load_curated_db():
    """(ST -> curated annotation, [pathotype records]) from EcoliLineageDB.py."""
    db_path = Path(__file__).resolve().parent / "EcoliLineageDB.py"
    if not db_path.exists():
        db_path = MERGED / "EcoliLineageDB.py"
    if not db_path.exists():
        print("   ⏭️  EcoliLineageDB.py not found — cards will be fully data-derived")
        return {}, []
    try:
        spec = importlib.util.spec_from_file_location("_eclipse_lineage_db", db_path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    except Exception as e:
        print(f"   ⚠️  Could not import EcoliLineageDB.py ({e}) — skipping curated overlay")
        return {}, []

    # ---- pathotype reference grid (interactive lens cards) ----
    pathotypes = []
    for name, data in (getattr(mod, "PATHOTYPE_DATABASE", None) or {}).items():
        data = data or {}
        clin = data.get("clinical_manifestations", {}) or {}
        clin_bits = []
        for k, v in clin.items():
            if isinstance(v, list):
                clin_bits.append(f"{k.replace('_', ' ')}: {', '.join(map(str, v))}")
            elif isinstance(v, str):
                clin_bits.append(f"{k.replace('_', ' ')}: {v}")
        resist = data.get("resistance_profile", {}) or {}
        resist_bits = []
        for k, v in resist.items():
            if isinstance(v, list) and v and k != "important_note":
                resist_bits.append(" ".join(k.replace("_", " ").split()) + ": " +
                                   ", ".join(map(str, v)))
            elif isinstance(v, str) and v and k not in ("important_note", "notes"):
                resist_bits.append(f"{k.replace('_', ' ')}: {v}")
        pathotypes.append({
            "name":        name,
            "full_name":   data.get("primary_name", name),
            "category":    data.get("category", ""),
            "risk":        data.get("risk_level", ""),
            "outbreak":    data.get("outbreak_potential", ""),
            "subtypes":    data.get("subtypes", []) or [],
            "key_genes":   (data.get("key_virulence_genes", []) or [])[:14],
            "clinical":    shorten(" · ".join(clin_bits), 260),
            "resistance":  shorten(" · ".join(resist_bits), 200),
            "references":  (data.get("key_references", []) or [])[:6],
        })
    pathotypes.sort(key=lambda p: p["name"])

    out = {}
    for st, data in (getattr(mod, "LINEAGE_DATABASE", None) or {}).items():
        st = clean_st(st)
        if not st:
            continue
        data = data or {}
        res = data.get("resistance_profile", {}) or {}
        res_bits = []
        for k, v in res.items():
            if isinstance(v, list) and v:
                res_bits.append(f"{k.replace('_', ' ')}: {', '.join(map(str, v))}")
            elif isinstance(v, str) and v and k not in ("important_note", "notes"):
                res_bits.append(f"{k.replace('_', ' ')}: {v}")
        epi = data.get("epidemiology", {}) or {}
        epi_geo = epi.get("geographical_distribution", {}) or {}
        epi_summary = ""
        if isinstance(epi_geo, dict):
            epi_summary = " · ".join(
                f"{k.replace('_', ' ')}: {', '.join(map(str, v))}"
                for k, v in epi_geo.items() if isinstance(v, list) and v)
        elif isinstance(epi_geo, str):
            epi_summary = epi_geo
        if not epi_summary:
            epi_summary = epi.get("distribution", "") or epi.get("global_distribution", "")
        clin = data.get("clinical_significance", {}) or {}
        clin_bits = []
        for k, v in clin.items():
            if isinstance(v, list):
                clin_bits.append(f"{k.replace('_', ' ')}: {', '.join(map(str, v))}")
            elif isinstance(v, str):
                clin_bits.append(f"{k.replace('_', ' ')}: {v}")

        out[st] = {
            "name":        data.get("primary_name", ""),
            "category":    data.get("category", ""),
            "risk":        data.get("risk_level", ""),
            "outbreak":    data.get("outbreak_potential", ""),
            "sublineages": data.get("sublineages", []) or [],
            "serotype":    data.get("serotype", ""),
            "phylogroup":  data.get("phylogroup", ""),
            "fumC":        data.get("fumC", ""),
            "fimH":        data.get("fimH", ""),
            "clermont":    data.get("clermont_complex", ""),
            "pathotypes":  data.get("pathotypes", []) or [],
            "key_genes":   data.get("key_virulence_genes", []) or [],
            "resistance":  shorten(" · ".join(res_bits), 220),
            "epi":         shorten(epi_summary, 240),
            "clinical":    shorten(" · ".join(clin_bits), 220),
            "first_seen":  epi.get("first_identified", "") or "",
            "references":  (data.get("key_references", []) or [])[:8],
        }
    return out, pathotypes


# =========================================================================
# LOADERS
# =========================================================================
def load_tsv(path):
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_typing(path):
    """acc -> ST (first call wins; junk STs never enter)."""
    st_map = {}
    for r in load_tsv(path):
        acc = norm_acc(r.get("accession"))
        st = clean_st(r.get("ST"))
        if acc and st and acc not in st_map:
            st_map[acc] = st
    return st_map


def load_metadata(path):
    meta = {}
    for r in load_tsv(path):
        acc = norm_acc(r.get("accession"))
        if not acc:
            continue
        meta[acc] = {
            "country": clean_str(r.get("country")),
            "source":  clean_str(r.get("source")),
            "year":    clean_year(r.get("year")),
        }
    return meta


def load_genes(path):
    """acc -> set of gene names (one row per hit; duplicates collapse)."""
    genes = defaultdict(set)
    for r in load_tsv(path):
        acc = norm_acc(r.get("accession"))
        g = str(r.get("gene") or "").strip()
        if acc and g and g not in NULL_SET:
            genes[acc].add(g)
    return genes


def load_gene_layers():
    layers = {}
    for key, candidates, label in GENE_FILES:
        chosen = next((MERGED / c for c in candidates if (MERGED / c).exists()), None)
        if chosen is None:
            print(f"   ⚠️  {label}: none of {', '.join(candidates)} found — layer skipped")
            layers[key] = {}
            continue
        layers[key] = load_genes(chosen)
        print(f"   ✅ {label}: {chosen.name} ({len(layers[key]):,} genomes with hits)")
    return layers


def _pick_col(fieldnames, patterns, exclude=()):
    for pat in patterns:
        for col in fieldnames:
            if col in exclude:
                continue
            if re.fullmatch(pat, col.strip(), re.IGNORECASE):
                return col
    return None


def load_serotype(path):
    """acc -> full serotype string, e.g. 'O153:H21' (flexible column detection)."""
    if not path.exists():
        return {}
    rows = load_tsv(path)
    if not rows:
        return {}
    cols = list(rows[0].keys())
    ocol = _pick_col(cols, [r"Serotype", r"Serovar", r"O[_ ]?Antigen",
                            r"O[_ ]?Serotype", r"OSerotype"])
    if not ocol:
        print(f"   ⚠️  {path.name}: no serotype column recognised — layer skipped")
        return {}
    out = {}
    for r in rows:
        acc = norm_acc(r.get("accession"))
        v = clean_str(r.get(ocol))
        if acc and v and acc not in out:
            out[acc] = v
    print(f"   ✅ Serotypes: {path.name} (column '{ocol}'; {len(out):,} genomes)")
    return out


def load_phylogroup(path):
    """acc -> Clermont phylogroup (flexible column detection; real col: Clermont_Type)."""
    if not path.exists():
        return {}
    rows = load_tsv(path)
    if not rows:
        return {}
    cols = list(rows[0].keys())
    pcol = _pick_col(cols, [r"Clermont[_ ]?Type", r"Clermont",
                            r"Phylo ?group", r"Phylogroup"])
    if not pcol:
        print(f"   ⚠️  {path.name}: no phylogroup column recognised — layer skipped")
        return {}
    out = {}
    for r in rows:
        acc = norm_acc(r.get("accession"))
        v = clean_str(r.get(pcol))
        if acc and v and acc not in out:
            out[acc] = v
    print(f"   ✅ Phylogroups: {path.name} (column '{pcol}'; {len(out):,} genomes)")
    return out


def load_chtyper(path):
    """acc -> (fumC, fimH) CH types (columns FumC_Type / FimH_Type)."""
    if not path.exists():
        return {}
    out = {}
    for r in load_tsv(path):
        acc = norm_acc(r.get("accession"))
        fumc = clean_str(r.get("FumC_Type"))
        fimh = clean_str(r.get("FimH_Type"))
        if acc and (fumc or fimh) and acc not in out:
            out[acc] = (fumc, fimh)
    print(f"   ✅ CH typing: {path.name} ({len(out):,} genomes with fumC/fimH)")
    return out


# =========================================================================
# AGGREGATE  (the data IS the lineage catalogue)
# =========================================================================
def aggregate(st_map, meta, gene_maps, o_map, phylo_map, ch_map, curated, top_n):
    accs = {}
    for acc, st in st_map.items():
        accs.setdefault(acc, {})["st"] = st
    for acc, m in meta.items():
        info = accs.setdefault(acc, {})
        if m["country"]:
            info["country"] = m["country"]
            info["cont"] = CONTINENT.get(m["country"], "Unknown")
        if m["source"]:
            info["source"] = m["source"]
        if m["year"]:
            info["year"] = m["year"]
    for acc, o in o_map.items():
        if acc in accs:
            accs[acc]["o"] = o
    for acc, p in phylo_map.items():
        if acc in accs:
            accs[acc]["phylo"] = p
    for acc, (fumc, fimh) in ch_map.items():
        if acc in accs:
            if fumc:
                accs[acc]["fumc"] = fumc
            if fimh:
                accs[acc]["fimh"] = fimh

    st_counter = Counter(i["st"] for i in accs.values() if "st" in i)
    typed_total = sum(st_counter.values())
    top_sts = _top(st_counter, top_n)
    top_set = {st for st, _ in top_sts}

    st_to_accs = defaultdict(list)
    for acc, i in accs.items():
        if i.get("st") in top_set:
            st_to_accs[i["st"]].append(acc)

    records = []
    for st, n in top_sts:
        acc_list = sorted(st_to_accs.get(st, []))
        o_c, phy_c, src_c, ctry_c, cont_c, year_c = (Counter(), Counter(), Counter(),
                                                     Counter(), Counter(), Counter())
        fum_c, fim_c = Counter(), Counter()
        amr_c, rep_c = Counter(), Counter()
        gene_counters = {"amr": amr_c, "rep": rep_c}

        for acc in acc_list:
            i = accs[acc]
            if "o" in i:
                o_c[i["o"]] += 1
            if "phylo" in i:
                phy_c[i["phylo"]] += 1
            if "fumc" in i:
                fum_c[i["fumc"]] += 1
            if "fimh" in i:
                fim_c[i["fimh"]] += 1
            if "country" in i:
                ctry_c[i["country"]] += 1
            if "cont" in i:
                cont_c[i["cont"]] += 1
            if "source" in i:
                src_c[i["source"]] += 1
            if "year" in i:
                year_c[i["year"]] += 1
            for key, gmap in zip(("amr", "rep"), gene_maps):
                gset = gmap.get(acc)
                if gset:
                    gene_counters[key].update(gset)

        ann = curated.get(st, {})
        top_o = _top(o_c, 1)
        dom_o = (top_o[0][0], round(top_o[0][1] / sum(o_c.values()) * 100, 1)) if top_o else ("", 0.0)
        years_sorted = sorted(year_c.items())

        records.append({
            "st":          st,
            "n":           n,
            "share":       round(n / typed_total * 100, 1) if typed_total else 0.0,
            "curated":     bool(ann),
            "c_name":      ann.get("name", ""),
            "c_category":  ann.get("category", ""),
            "c_risk":      ann.get("risk", ""),
            "c_outbreak":  ann.get("outbreak", ""),
            "c_sublines":  ann.get("sublineages", []),
            "c_pathos":    ann.get("pathotypes", []),
            "c_keygenes":  ann.get("key_genes", []),
            "c_resistance": ann.get("resistance", ""),
            "c_epi":       ann.get("epi", ""),
            "c_clinical":  ann.get("clinical", ""),
            "c_first":     ann.get("first_seen", ""),
            "c_refs":      ann.get("references", []),
            "otypes":      _top(o_c, TOP_OTYPES),
            "n_otypes":    len(o_c),
            "dom_o":       dom_o[0],
            "dom_o_pct":   dom_o[1],
            "phylos":      _top(phy_c, TOP_PHYLOS),
            "n_phylos":    len(phy_c),
            "sources":     _top(src_c, TOP_SOURCES),
            "n_sources":   len(src_c),
            "countries":   _top(ctry_c, TOP_COUNTRIES),
            "n_countries": len(ctry_c),
            "conts":       _top(cont_c, TOP_CONTS),
            "years":       years_sorted,
            "year_min":    years_sorted[0][0] if years_sorted else "",
            "year_max":    years_sorted[-1][0] if years_sorted else "",
            "fumc":        _top(fum_c, TOP_FUMC),
            "n_fumc":      len(fum_c),
            "fimh":        _top(fim_c, TOP_FIMH),
            "n_fimh":      len(fim_c),
            "amr":         _top(amr_c, TOP_AMR),
            "n_amr":       len(amr_c),
            "rep":         _top(rep_c, TOP_REP),
            "n_rep":       len(rep_c),
        })

    stats = {
        "total":      len(meta),
        "n_typed":    typed_total,
        "n_unique":   len(st_counter),
        "n_clones":   len(records),
        "n_curated":  sum(1 for r in records if r["curated"]),
        "top_st":     records[0]["st"] if records else NA,
        "top_st_n":   records[0]["n"] if records else 0,
        "top_st_pct": records[0]["share"] if records else 0.0,
    }
    accs_by_st = {r["st"]: st_to_accs.get(r["st"], []) for r in records}
    return records, stats, accs_by_st# =========================================================================
# CHROME CSS  (canonical ECLIPSE violet chrome, matches generate_mlst.py)
# =========================================================================
CSS_CHROME = """
:root {
    --gold: #d4af37;
    --navy: #0a1628;
    --accent: __ACCENT__;
    --accent-dark: __ACCENT_D__;
    --accent-light: #ede9fe;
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
    background: var(--bg); color: var(--text); line-height: 1.5;
    -webkit-font-smoothing: antialiased;
}
:focus-visible { outline: 3px solid __ACCENT__88; outline-offset: 2px; }
@media (prefers-reduced-motion: reduce) {
    *, *::before, *::after { transition: none !important; animation: none !important; }
}

/* ---- nav (canonical) ---- */
.argus-nav {
    background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 100;
    border-bottom: 2px solid __ACCENT__44;
}
.argus-nav .brand {
    display: flex; align-items: center; gap: 16px;
    text-decoration: none; flex-shrink: 0;
}
.argus-nav .brand-emoji {
    font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px __ACCENT__aa); flex-shrink: 0;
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
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a {
    color: #cbd5e1; text-decoration: none; padding: 7px 12px;
    border-radius: 6px; font-size: 0.84em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap;
}
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active {
    background: var(--accent); color: white; font-weight: 700;
    box-shadow: 0 3px 10px __ACCENT__66;
}

/* ---- hero ---- */
.page-header {
    background:
        radial-gradient(circle at 20% 25%, __ACCENT__26 0%, transparent 55%),
        radial-gradient(circle at 80% 75%, rgba(30,27,75,0.55) 0%, transparent 50%),
        linear-gradient(135deg, #0a1628 0%, #2e1065 55%, #1e1b4b 100%);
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
.page-header .inner { position: relative; z-index: 1; max-width: 1400px; }
.page-header .module-eyebrow {
    display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.78em; font-weight: 800; letter-spacing: 1.5px;
    text-transform: uppercase; color: #c4b5fd;
    padding: 5px 14px; border-radius: 20px;
    background: __ACCENT__22; border: 1px solid __ACCENT__44;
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
    gap: 12px; max-width: 1400px;
}
.stat-card {
    background: rgba(255,255,255,0.06);
    border: 1px solid rgba(255,255,255,0.12);
    border-radius: 10px; padding: 14px 16px;
    backdrop-filter: blur(8px);
    transition: all 0.2s;
}
.stat-card:hover {
    background: rgba(255,255,255,0.09);
    border-color: __ACCENT__66; transform: translateY(-2px);
}
.stat-card.highlight { background: __ACCENT__33; border-color: __ACCENT__88; }
.stat-card .value {
    font-size: 1.65em; font-weight: 900;
    color: #c4b5fd; line-height: 1.1; letter-spacing: -0.5px;
}
.stat-card.highlight .value { color: #f5f3ff; }
.stat-card .label {
    font-size: 0.74em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.6px;
    margin-top: 4px; font-weight: 600;
}

main { max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }

/* ---- note block (How to read this page) ---- */
.note-block { background: var(--card); border: 1px solid var(--border);
    border-left: 5px solid var(--gold); border-radius: 12px;
    padding: 18px 22px; margin: 36px 0 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.note-block h3 { font-size: 1em; margin-bottom: 8px; color: var(--accent-dark); }
.note-block p { margin: 6px 0; font-size: 0.9em; color: #334155; }
.note-block code { background: var(--accent-light); color: var(--accent-dark);
    font-weight: 800; padding: 1px 6px; border-radius: 4px; font-size: 0.92em;
    font-family: 'SF Mono', Monaco, monospace; }
.note-block .warn { background: #fffbeb; border: 1px solid #fde68a;
    color: #78350f; border-radius: 8px; padding: 10px 14px; margin-top: 10px; }

/* ---- canonical sf-* footer (violet; gold ONLY via var(--gold)) ---- */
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

.sr-only {
    position: absolute; width: 1px; height: 1px;
    padding: 0; margin: -1px; overflow: hidden;
    clip: rect(0,0,0,0); white-space: nowrap; border: 0;
}

/* ---- responsive (chrome) ---- */
@media (max-width: 1100px) {
    .argus-nav .brand-emoji { font-size: 3.4em; }
    .argus-nav .brand-name { font-size: 2.2em; }
}
@media (max-width: 900px) {
    .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .argus-nav .brand-tagline { max-width: 100%; }
    .argus-nav .brand-emoji { font-size: 2.4em; }
    .argus-nav .brand-name { font-size: 1.3em; }
    .sf-grid { grid-template-columns: 1fr 1fr; }
    .stat-card .value { font-size: 1.35em; }
}
@media (max-width: 700px) {
    .controls { flex-direction: column; align-items: stretch; }
}
@media (max-width: 600px) {
    .sf-grid { grid-template-columns: 1fr; }
    .sf-bottom { flex-direction: column; text-align: center; }
}
"""


# =========================================================================
# PAGE CSS  (clone-catalogue specifics; violet reskin of the PSEUDA pattern)
# =========================================================================
CSS_LIN = """
.controls { background: var(--card); border-radius: 12px;
    padding: 16px 20px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); margin-bottom: 22px;
    display: flex; flex-wrap: wrap; gap: 12px; align-items: center; }
.search-wrap { position: relative; flex: 1; min-width: 260px; }
.search-wrap input { width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none; }
.search-wrap input:focus { border-color: var(--accent);
    box-shadow: 0 0 0 3px __ACCENT__26; }
.search-wrap::before { content: '🔍'; position: absolute; left: 14px; top: 50%;
    transform: translateY(-50%); opacity: 0.6; }
.filter-label { display: flex; flex-direction: column; gap: 4px;
    font-size: 0.72em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.4px; }
.filter-select { padding: 9px 12px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-size: 0.9em;
    font-family: inherit; color: var(--text); min-width: 150px;
    cursor: pointer; outline: none; }
.filter-select:focus { border-color: var(--accent); }
.result-count { font-size: 0.85em; color: var(--muted); font-weight: 700; margin-left: auto; }

.lineage-grid { display: grid;
    grid-template-columns: repeat(auto-fill, minmax(400px, 1fr)); gap: 18px; }
.card { background: var(--card); border-radius: 14px;
    border: 1px solid var(--border); overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); transition: all 0.2s; }
.card:hover { box-shadow: 0 8px 24px rgba(0,0,0,0.1); transform: translateY(-2px); }

.card-head { padding: 16px 18px 12px; display: flex; align-items: flex-start; gap: 12px;
    border-bottom: 1px solid var(--border);
    background: linear-gradient(135deg, var(--accent-light) 0%, #ffffff 100%);
    cursor: pointer; user-select: none; }
.card-head:hover { background: linear-gradient(135deg, #ddd6fe 0%, var(--accent-light) 100%); }
.st-badge { display: inline-flex; align-items: center; justify-content: center;
    padding: 6px 12px; border-radius: 8px; font-weight: 900; font-size: 0.95em;
    font-family: 'SF Mono', Monaco, monospace; white-space: nowrap;
    background: var(--accent); color: white; flex-shrink: 0;
    box-shadow: 0 3px 10px __ACCENT__55; }
.card-title { flex: 1; }
.card-name { font-weight: 800; color: var(--navy); font-size: 1.05em; line-height: 1.2; }
.card-sub { font-size: 0.82em; color: var(--muted); margin-top: 3px; font-weight: 600; }
.card-n { font-size: 1.35em; font-weight: 900; color: var(--accent);
    font-family: 'SF Mono', Monaco, monospace; text-align: right; flex-shrink: 0; line-height: 1; }
.card-n-lbl { font-size: 0.65em; color: var(--muted); text-transform: uppercase;
    letter-spacing: 0.5px; font-weight: 700; text-align: right; margin-top: 2px; }

.card-share { height: 6px; background: #e2e8f0; border-radius: 3px;
    overflow: hidden; margin: 0 18px 4px; }
.card-share .fill { height: 100%; border-radius: 3px;
    background: linear-gradient(90deg, var(--accent), #a78bfa); }
.share-lbl { font-size: 0.68em; color: var(--muted); font-weight: 700;
    text-align: right; padding: 0 18px 8px; }

.card-body { padding: 14px 18px; }
.badges { display: flex; flex-wrap: wrap; gap: 5px; margin-bottom: 12px; }
.badge { display: inline-block; padding: 3px 10px; border-radius: 10px;
    font-size: 0.75em; font-weight: 700; letter-spacing: 0.2px; }
.badge.curated { background: var(--accent); color: white; }
.badge.risk-high { background: #fee2e2; color: #991b1b; }
.badge.risk-mod { background: #fef3c7; color: #92400e; }
.badge.risk-low { background: #f1f5f9; color: #475569; }
.badge.data { background: #f1f5f9; color: #64748b; }

.summary-row { font-size: 0.88em; color: #475569; margin-bottom: 12px;
    display: flex; flex-wrap: wrap; gap: 14px; }
.summary-row span strong { color: var(--accent-dark); font-weight: 800;
    font-family: 'SF Mono', Monaco, monospace; }

.detail-label { font-size: 0.72em; font-weight: 800; color: var(--muted);
    text-transform: uppercase; letter-spacing: 0.5px; margin-bottom: 6px; }
.detail-section { margin: 12px 0; padding-top: 10px; border-top: 1px dashed var(--border); }
.detail-text { font-size: 0.88em; color: #475569; line-height: 1.55; }

.tag-list { display: flex; flex-wrap: wrap; gap: 4px; }
.tag { display: inline-block; padding: 2px 8px; border-radius: 8px;
    background: #f1f5f9; color: #334155;
    font-size: 0.75em; font-weight: 600;
    font-family: 'SF Mono', Monaco, monospace; }
.tag .n { opacity: 0.65; margin-left: 3px; }
.tag.otype { background: var(--accent-light); color: var(--accent-dark); }
.tag.o157  { background: #fee2e2; color: #991b1b; font-weight: 800; }
.tag.o26   { background: #ffedd5; color: #9a3412; font-weight: 800; }
.tag.phylo { background: #fef9c3; color: #713f12; }
.tag.amr { background: #fee2e2; color: #991b1b; }
.tag.vir { background: var(--accent-light); color: var(--accent-dark); }
.tag.rep { background: #ccfbf1; color: #115e59; }
.tag.src { background: #dcfce7; color: #166534; }
.tag.geo { background: #fef3c7; color: #78350f; }
.tag.cont { background: #fde68a; color: #78350f; }
.tag.more { background: #e2e8f0; color: #475569; }

.mini-hist { display: flex; align-items: flex-end; gap: 2px; height: 44px; }
.mini-hist .bh { flex: 1 0 auto; min-width: 5px; max-width: 26px;
    background: var(--accent); border-radius: 2px 2px 0 0; opacity: 0.85;
    transition: opacity 0.15s; }
.mini-hist .bh:hover { opacity: 1; background: var(--accent-dark); }
.hist-range { font-size: 0.72em; color: var(--muted); margin-top: 4px; font-weight: 600; }

.expand-btn { display: block; width: 100%; padding: 8px;
    background: transparent; border: none; border-top: 1px solid var(--border);
    color: var(--accent-dark); font-weight: 700; font-size: 0.82em;
    cursor: pointer; font-family: inherit; transition: background 0.15s; }
.expand-btn:hover { background: var(--accent-light); }
.card-expanded { display: none; }
.card.expanded .card-expanded { display: block; }
.card.expanded .expand-btn::after { content: '▲'; }
.card:not(.expanded) .expand-btn::after { content: '▼'; }

.ref-list { display: flex; flex-wrap: wrap; gap: 5px; margin-top: 4px; }
.ref-link { display: inline-block; padding: 2px 8px; border-radius: 6px;
    background: #f3e8ff; color: #6b21a8;
    font-size: 0.75em; font-family: 'SF Mono', Monaco, monospace;
    text-decoration: none; font-weight: 700; }
.ref-link:hover { background: #e9d5ff; }

.export-row { display: flex; gap: 8px; flex-wrap: wrap; }
.export-btn { display: inline-block; padding: 6px 14px; border-radius: 8px;
    background: var(--accent); color: white; text-decoration: none;
    font-size: 0.82em; font-weight: 700; border: none; cursor: pointer;
    font-family: inherit; transition: all 0.15s; }
.export-btn.gene-export { background: var(--accent-dark); }
.export-btn.sero-export { background: #6d28d9; }
.export-btn:hover { transform: translateY(-1px);
    box-shadow: 0 4px 12px __ACCENT__55; }

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted);
    grid-column: 1/-1; }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }

/* ── view toggle (Cards / Table) ── */
.view-toggle { display: flex; background: #f1f5f9; border-radius: 8px;
    padding: 3px; gap: 2px; }
.view-toggle button { padding: 7px 14px; border: none; background: transparent;
    font-family: inherit; font-size: 0.85em; font-weight: 700;
    color: var(--muted); cursor: pointer; border-radius: 6px; transition: all .15s; }
.view-toggle button.active { background: white; color: var(--accent-dark);
    box-shadow: 0 1px 4px rgba(0,0,0,.08); }

/* ── pathotype lens banner ── */
.lens-banner { display: none; align-items: center; gap: 10px; flex-wrap: wrap;
    background: var(--accent-light); border: 1px solid #c4b5fd; border-radius: 10px;
    padding: 10px 16px; margin-bottom: 16px; font-size: 0.9em; font-weight: 600;
    color: var(--accent-dark); }
.lens-banner.on { display: flex; }
.lens-banner .lens-name { font-weight: 900; }
.lens-clear { border: none; background: var(--accent); color: white;
    border-radius: 6px; padding: 5px 12px; font-weight: 700; font-size: 0.85em;
    cursor: pointer; font-family: inherit; }
.lens-clear:hover { background: var(--accent-dark); }

/* ── clone table (Table view; sortable headers) ── */
.table-wrap { overflow-x: auto; background: var(--card); border: 1px solid var(--border);
    border-radius: 12px; box-shadow: 0 2px 8px rgba(0,0,0,.04); }
.clone-table { width: 100%; border-collapse: collapse; font-size: 0.85em; }
.clone-table thead th { background: #f1f5f9; padding: 11px 13px; text-align: left;
    font-weight: 800; color: #334155; font-size: 0.78em; text-transform: uppercase;
    letter-spacing: 0.5px; border-bottom: 2px solid var(--border); cursor: pointer;
    user-select: none; white-space: nowrap; }
.clone-table thead th:hover { background: #e2e8f0; }
.clone-table tbody td { padding: 10px 13px; border-bottom: 1px solid #f1f5f9;
    vertical-align: middle; }
.clone-table tbody tr:hover td { background: var(--accent-light); }
.clone-table .st-cell { font-family: 'SF Mono', Monaco, monospace; font-weight: 800;
    color: var(--accent-dark); }
.clone-table .num-cell { font-family: 'SF Mono', Monaco, monospace; font-weight: 700;
    text-align: right; }

/* ── pathotype reference grid (interactive lens cards) ── */
.section-title { font-size: 1.3em; color: var(--navy); margin: 44px 0 4px;
    font-weight: 800; padding-bottom: 8px; border-bottom: 3px solid var(--accent);
    display: inline-block; }
.section-desc { color: var(--muted); font-size: 0.92em; margin-bottom: 6px;
    max-width: 860px; }
.pathotype-grid { display: grid;
    grid-template-columns: repeat(auto-fill, minmax(340px, 1fr));
    gap: 16px; margin-top: 18px; }
.pathotype-card { background: var(--card); border-radius: 14px;
    border: 1px solid var(--border); border-left: 5px solid var(--accent);
    box-shadow: 0 2px 8px rgba(0,0,0,.04); padding: 18px 20px; transition: all .2s; }
.pathotype-card:hover { box-shadow: 0 8px 24px rgba(0,0,0,.1); transform: translateY(-2px); }
.pathotype-card.lens-on { border-color: var(--accent);
    box-shadow: 0 0 0 3px var(--accent-light), 0 8px 24px rgba(0,0,0,.1); }
.pathotype-card .pt-name { display: flex; align-items: baseline; gap: 10px;
    flex-wrap: wrap; margin-bottom: 6px; }
.pathotype-card .pt-short { font-weight: 900; font-size: 1.2em;
    color: var(--accent-dark); font-family: 'SF Mono', Monaco, monospace;
    letter-spacing: 0.5px; }
.pathotype-card .pt-full { font-size: 0.86em; color: #475569; font-weight: 600; }
.pathotype-card .pt-badges { margin-bottom: 10px; }
.pathotype-card .pt-desc { font-size: 0.87em; color: #475569;
    line-height: 1.55; margin-bottom: 10px; }
.pathotype-card .pt-genes { display: flex; flex-wrap: wrap; gap: 4px;
    margin-bottom: 12px; }
.pathotype-card .pt-gene { display: inline-block; padding: 2px 8px; border-radius: 6px;
    background: #fef3c7; color: #92400e; font-size: 0.72em;
    font-family: 'SF Mono', Monaco, monospace; font-weight: 700; }
.pt-focus-btn { display: inline-block; padding: 6px 14px; border-radius: 8px;
    border: none; background: var(--accent); color: white; font-weight: 700;
    font-size: 0.82em; cursor: pointer; font-family: inherit; transition: all .15s; }
.pt-focus-btn:hover { transform: translateY(-1px); box-shadow: 0 4px 12px __ACCENT__55; }
.pt-detail { margin-top: 12px; padding-top: 10px; border-top: 1px dashed var(--border);
    font-size: 0.85em; color: #475569; line-height: 1.55; }
.pt-detail h4 { font-size: 0.75em; text-transform: uppercase; letter-spacing: 0.5px;
    color: var(--navy); margin: 8px 0 3px; }

/* clickable pathotype pill in clone cards */
.tag.pill-link { cursor: pointer; }
.tag.pill-link:hover { outline: 2px solid var(--accent); }
.tag.pill-active { background: var(--accent); color: white; font-weight: 800; }

@media (max-width: 900px) {
    .lineage-grid { grid-template-columns: 1fr; }
    .pathotype-grid { grid-template-columns: 1fr; }
}
@media (max-width: 700px) {
    main { padding: 20px 16px 40px; }
}
"""


# =========================================================================
# JS  (self-contained; no fetch, no chart library)
# =========================================================================
JS = r"""
const RECORDS = __RECORDS__;
const ACCESSIONS = __ACCESSIONS__;
const PATHOTYPES = __PATHOTYPES__;
const STATS = __STATS__;

let currentView = 'cards';
let sortKey = 'n';
let pathotypeLens = null;

const SORTERS = {
    n:         function(a, b) { return b.n - a.n; },
    st:        function(a, b) { return stNum(a.st) - stNum(b.st); },
    otypes:    function(a, b) { return b.n_otypes - a.n_otypes; },
    amr:       function(a, b) { return b.n_amr - a.n_amr; },
    rep:       function(a, b) { return b.n_rep - a.n_rep; },
    countries: function(a, b) { return b.n_countries - a.n_countries; },
    share:     function(a, b) { return b.share - a.share; }
};

function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

function chips(entries, cls, max) {
    if (!entries || !entries.length) return '';
    const shown = entries.slice(0, max);
    const extra = entries.length - shown.length;
    let html = shown.map(function(e) {
        const label = String(e[0]);
        let klass = cls;
        if (cls === 'otype') {
            if (label === 'O157:H7') klass = 'o157';
            else if (label === 'O26') klass = 'o26';
        }
        return '<span class="tag ' + klass + '">' + esc(label) +
               '<span class="n">' + e[1].toLocaleString() + '</span></span>';
    }).join('');
    if (extra > 0) {
        html += '<span class="tag more">+' + extra + ' more</span>';
    }
    return html;
}

function pathoPills(e) {
    return (e.c_pathos || []).map(function(p) {
        const on = (pathotypeLens === p) ? ' pill-active' : '';
        return '<span class="tag vir pill-link' + on + '" data-pt="' + esc(p) +
               '" title="Focus the lens on ' + esc(p) + ' clones">' + esc(p) + '</span>';
    }).join('');
}

function miniHist(years) {
    if (!years || !years.length) return '';
    const maxC = Math.max.apply(null, years.map(function(e) { return e[1]; }));
    const bars = years.map(function(e) {
        const h = Math.max(6, Math.round(e[1] / maxC * 40));
        return '<div class="bh" style="height:' + h + 'px;" title="' +
               esc(e[0]) + ': ' + e[1].toLocaleString() + '"></div>';
    }).join('');
    return '<div class="mini-hist">' + bars + '</div>' +
           '<div class="hist-range">' + esc(years[0][0]) + ' \u2192 ' +
           esc(years[years.length - 1][0]) + ' \u00B7 ' +
           years.length + ' year' + (years.length === 1 ? '' : 's') + '</div>';
}

function download(name, text, mime) {
    const blob = new Blob([text], { type: mime || 'text/plain' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = name; a.click();
    URL.revokeObjectURL(url);
}

function exportAccessions(st) {
    const accs = ACCESSIONS[st] || [];
    download('ECLIPSE_' + st + '_accessions.txt', accs.join('\n'), 'text/plain');
}

function exportGenomesCsv(st) {
    const e = RECORDS.filter(function(r) { return r.st === st; })[0];
    if (!e) return;
    let csv = 'Serotype\tgenomes\n';
    (e.otypes || []).forEach(function(o) { csv += o[0] + '\t' + o[1] + '\n'; });
    download('ECLIPSE_' + st + '_serotypes.csv', csv, 'text/csv');
}

function exportGenesCsv(st) {
    const e = RECORDS.filter(function(r) { return r.st === st; })[0];
    if (!e) return;
    let csv = 'layer\ttype\tgenomes\n';
    [['fumC', e.fumc], ['fimH', e.fimh], ['amr', e.amr], ['replicon', e.rep]].forEach(function(pair) {
        (pair[1] || []).forEach(function(g) {
            csv += pair[0] + '\t' + g[0] + '\t' + g[1] + '\n';
        });
    });
    download('ECLIPSE_' + st + '_types_genes.csv', csv, 'text/csv');
}

window.toggleCard = function(head) {
    const card = head.parentNode;
    card.classList.toggle('expanded');
    const btn = card.querySelector('.expand-btn');
    btn.textContent = card.classList.contains('expanded') ? 'Hide details' : 'Show all details';
};

function stNum(st) {
    const m = String(st).match(/(\d+)/);
    return m ? parseInt(m[1], 10) : 99999;
}

function riskBadge(e) {
    const r = (e.c_risk || '').toUpperCase();
    if (r.indexOf('VERY HIGH') !== -1 || r.indexOf('HIGH') !== -1)
        return '<span class="badge risk-high">\u26A0 ' + esc(e.c_risk) + ' risk</span>';
    if (r.indexOf('MODERATE') !== -1)
        return '<span class="badge risk-mod">' + esc(e.c_risk) + ' risk</span>';
    if (r)
        return '<span class="badge risk-low">' + esc(e.c_risk) + ' risk</span>';
    return '';
}

function refLinks(refs) {
    return (refs || []).map(function(r) {
        r = String(r);
        if (r.indexOf('PMID:') === 0 || r.indexOf('PMID ') === 0) {
            const pmid = r.replace(/PMID:?\s*/, '').trim();
            return '<a class="ref-link" href="https://pubmed.ncbi.nlm.nih.gov/' + pmid +
                   '/" target="_blank" rel="noopener">PMID ' + pmid + '</a>';
        }
        if (r.indexOf('https://doi.org/') === 0) {
            return '<a class="ref-link" href="' + esc(r) + '" target="_blank" rel="noopener">DOI</a>';
        }
        if (r.indexOf('DOI:') === 0) {
            const doi = r.replace(/^DOI:\s*/, '').trim();
            return '<a class="ref-link" href="https://doi.org/' + esc(doi) +
                   '" target="_blank" rel="noopener">DOI</a>';
        }
        return '<span class="ref-link">' + esc(r.slice(0, 30)) + '</span>';
    }).join('');
}

/* ── clone card ── */
function renderCard(e) {
    const n = e.n || 0;
    const yearRange = (e.year_min && e.year_max) ? e.year_min + '\u2013' + e.year_max : '\u2014';

    const summary = '<div class="summary-row">' +
        '<span><strong>' + e.n_otypes + '</strong> serotypes</span>' +
        '<span><strong>' + e.n_sources + '</strong> sources</span>' +
        '<span><strong>' + e.n_countries + '</strong> countries</span>' +
        '<span><strong>' + e.n_fumc + '</strong> fumC</span>' +
        '<span><strong>' + e.n_fimh + '</strong> fimH</span>' +
        '<span><strong>' + e.n_amr + '</strong> AMR</span>' +
        '<span><strong>' + e.n_rep + '</strong> replicons</span>' +
        '<span>Years <strong>' + esc(yearRange) + '</strong></span>' +
    '</div>';

    const nameBit = e.c_name ? esc(e.c_name) : esc(e.st);
    const subBit = e.curated
        ? 'Curated lineage \u00B7 data-derived counts'
        : 'Achtman MLST \u00B7 data-derived clone';

    const domO = e.dom_o
        ? '<span class="badge data">Dominant serotype: ' + esc(e.dom_o) + ' \u00B7 ' +
          e.dom_o_pct + '% of typed</span>'
        : '';

    const ptPills = (e.c_pathos || []).length
        ? '<span class="badge data">' + pathoPills(e) + '</span>'
        : '';

    const badges = '<div class="badges">' +
        (e.curated ? '<span class="badge curated">\uD83D\uDCDA Curated</span>' : '') +
        riskBadge(e) + domO + '</div>' +
        (ptPills ? '<div class="badges"><span class="badge data">Pathotypes:</span>' +
          pathoPills(e) + '</div>' : '');

    const oCollapsed = e.otypes.length
        ? '<div class="detail-label">Top serotypes</div>' +
          '<div class="tag-list">' + chips(e.otypes, 'otype', 4) + '</div>'
        : '';

    const oSection = e.otypes.length
        ? '<div class="detail-section"><div class="detail-label">Serotypes (' +
          e.n_otypes + ' distinct)</div><div class="tag-list">' +
          chips(e.otypes, 'otype', 16) + '</div></div>'
        : '';

    const phyloSection = e.phylos.length
        ? '<div class="detail-section"><div class="detail-label">Clermont phylogroups (' +
          e.n_phylos + ' distinct)</div><div class="tag-list">' +
          chips(e.phylos, 'phylo', 8) + '</div></div>'
        : '';

    const chSection = (e.fumc.length || e.fimh.length)
        ? '<div class="detail-section"><div class="detail-label">CH typing' +
          (e.fumc.length ? ' \u00B7 fumC (' + e.n_fumc + ')' : '') +
          (e.fimh.length ? ' \u00B7 fimH (' + e.n_fimh + ')' : '') + '</div>' +
          (e.fumc.length ? '<div class="tag-list" style="margin-bottom:4px;">' +
            chips(e.fumc, 'phylo', 8) + '</div>' : '') +
          (e.fimh.length ? '<div class="tag-list">' + chips(e.fimh, 'vir', 8) + '</div>' : '') +
          '</div>'
        : '';

    const srcSection = e.sources.length
        ? '<div class="detail-section"><div class="detail-label">Isolation sources</div>' +
          '<div class="tag-list">' + chips(e.sources, 'src', 16) + '</div></div>'
        : '';

    const geoSection = e.countries.length
        ? '<div class="detail-section"><div class="detail-label">Countries</div>' +
          '<div class="tag-list">' + chips(e.countries, 'geo', 20) + '</div></div>'
        : '';

    const contSection = e.conts.length
        ? '<div class="detail-section"><div class="detail-label">Continents</div>' +
          '<div class="tag-list">' + chips(e.conts, 'cont', 8) + '</div></div>'
        : '';

    const histSection = (e.years && e.years.length)
        ? '<div class="detail-section"><div class="detail-label">Genomes per year</div>' +
          miniHist(e.years) + '</div>'
        : '';

    const amrSection = e.amr.length
        ? '<div class="detail-section"><div class="detail-label">AMR genes observed (' +
          e.n_amr + ' distinct)</div><div class="tag-list">' +
          chips(e.amr, 'amr', 24) + '</div></div>'
        : '';

    const repSection = e.rep.length
        ? '<div class="detail-section"><div class="detail-label">Plasmid replicons observed (' +
          e.n_rep + ' distinct)</div><div class="tag-list">' +
          chips(e.rep, 'rep', 16) + '</div></div>'
        : '';

    const curatedSection = e.curated
        ? '<div class="detail-section"><div class="detail-label">\uD83D\uDCDA Curated annotation' +
          '</div><div class="detail-text">' +
          (e.c_category ? '<div><strong>Category:</strong> ' + esc(e.c_category) + '</div>' : '') +
          (e.c_outbreak ? '<div><strong>Outbreak potential:</strong> ' + esc(e.c_outbreak) + '</div>' : '') +
          ((e.c_sublines || []).length ? '<div><strong>Sublineages:</strong> ' +
            esc(e.c_sublines.join(', ')) + '</div>' : '') +
          (e.c_resistance ? '<div style="margin-top:6px;"><strong>Resistance:</strong> ' +
            esc(e.c_resistance) + '</div>' : '') +
          (e.c_epi ? '<div style="margin-top:6px;"><strong>Epidemiology:</strong> ' +
            esc(e.c_epi) + '</div>' : '') +
          (e.c_clinical ? '<div style="margin-top:6px;"><strong>Clinical:</strong> ' +
            esc(e.c_clinical) + '</div>' : '') +
          ((e.c_refs || []).length ? '<div class="ref-list" style="margin-top:8px;">' +
            refLinks(e.c_refs) + '</div>' : '') +
          '</div></div>'
        : '';

    const exports = '<div class="export-row">' +
        '<button class="export-btn" data-st="' + esc(e.st) + '" data-kind="accs">\uD83E\uDD0C Export ' +
            n.toLocaleString() + ' accessions</button>' +
        (e.otypes.length
            ? '<button class="export-btn sero-export" data-st="' + esc(e.st) +
              '" data-kind="sero">\u2605 Export serotypes</button>'
            : '') +
        (e.amr.length || e.rep.length || e.fumc.length || e.fimh.length
            ? '<button class="export-btn gene-export" data-st="' + esc(e.st) +
              '" data-kind="genes">\uD83E\uDDEA Export types &amp; genes</button>'
            : '') +
    '</div>';

    return '<div class="card" data-st="' + esc(e.st) + '" data-n="' + n + '">' +
        '<div class="card-head" onclick="toggleCard(this)">' +
            '<span class="st-badge">' + esc(e.st) + '</span>' +
            '<div class="card-title">' +
                '<div class="card-name">' + nameBit + '</div>' +
                '<div class="card-sub">' + subBit + '</div>' +
            '</div>' +
            '<div>' +
                '<div class="card-n">' + n.toLocaleString() + '</div>' +
                '<div class="card-n-lbl">genomes</div>' +
            '</div>' +
        '</div>' +
        '<div class="card-share"><div class="fill" style="width:' +
            (e.share || 0) + '%;"></div></div>' +
        '<div class="share-lbl">' + (e.share || 0) + '% of ST-typed dataset</div>' +
        '<div class="card-body">' +
            badges +
            summary +
            oCollapsed +
            '<div class="card-expanded">' +
                oSection +
                phyloSection +
                chSection +
                srcSection +
                geoSection +
                contSection +
                histSection +
                amrSection +
                repSection +
                curatedSection +
                '<div class="detail-section">' + exports + '</div>' +
            '</div>' +
        '</div>' +
        '<button class="expand-btn" onclick="toggleCard(this.parentNode.querySelector(\'.card-head\'))">Show all details</button>' +
    '</div>';
}

/* ── table row (Table view) ── */
function renderTableRow(e) {
    return '<tr>' +
        '<td class="st-cell">' + esc(e.st) + '</td>' +
        '<td>' + esc(e.c_name || '\u2014') + '</td>' +
        '<td>' + (e.curated ? '\uD83D\uDCDA' : '') + '</td>' +
        '<td>' + esc(e.dom_o || '\u2014') + '</td>' +
        '<td>' + ((e.phylos || [])[0] ? esc(e.phylos[0][0]) : '\u2014') + '</td>' +
        '<td class="num-cell">' + e.n_countries + '</td>' +
        '<td class="num-cell">' + e.n_amr + '</td>' +
        '<td class="num-cell">' + e.n_rep + '</td>' +
        '<td class="num-cell">' + e.n.toLocaleString() + '</td>' +
        '<td class="num-cell">' + (e.share || 0) + '%</td>' +
    '</tr>';
}

/* ── pathotype reference card (click = lens) ── */
function renderPathotype(p) {
    const badges = '<div class="pt-badges">' +
        (p.category ? '<span class="badge curated">' + esc(p.category) + '</span>' : '') +
        riskBadge({ c_risk: p.risk }) +
        (p.outbreak ? '<span class="badge data">Outbreak: ' + esc(p.outbreak) + '</span>' : '') +
        '</div>';

    const genes = (p.key_genes || []).map(function(g) {
        return '<span class="pt-gene">' + esc(g) + '</span>';
    }).join('');

    const detail = (p.subtypes || []).length || p.clinical || p.resistance || (p.references || []).length
        ? '<details class="pt-detail"><summary style="cursor:pointer;font-weight:700;color:var(--accent-dark);">Details</summary>' +
          '<div style="margin-top:6px;">' +
          ((p.subtypes || []).length ? '<h4>Subtypes</h4>' + esc(p.subtypes.join(', ')) : '') +
          (p.clinical ? '<h4>Clinical</h4>' + esc(p.clinical) : '') +
          (p.resistance ? '<h4>Resistance</h4>' + esc(p.resistance) : '') +
          ((p.references || []).length ? '<h4>References</h4><div class="ref-list">' +
            refLinks(p.references) + '</div>' : '') +
          '</div></details>'
        : '';

    return '<div class="pathotype-card" data-pt="' + esc(p.name) + '">' +
        '<div class="pt-name">' +
            '<span class="pt-short">' + esc(p.name) + '</span>' +
            '<span class="pt-full">' + esc(p.full_name) + '</span>' +
        '</div>' +
        badges +
        (p.clinical ? '<div class="pt-desc">' + esc(p.clinical) + '</div>' : '') +
        (genes ? '<div class="pt-genes">' + genes + '</div>' : '') +
        '<button class="pt-focus-btn" data-pt="' + esc(p.name) + '">\uD83D\uDD0D Focus clones</button>' +
        detail +
    '</div>';
}

/* ── filters ── */
function populateFilters() {
    const phy = new Set(), con = new Set();
    RECORDS.forEach(function(e) {
        (e.phylos || []).forEach(function(x) { phy.add(x[0]); });
        (e.conts || []).forEach(function(x) { con.add(x[0]); });
    });
    const fill = function(id, values) {
        const sel = document.getElementById(id);
        values.forEach(function(v) {
            const o = document.createElement('option');
            o.value = v; o.textContent = v;
            sel.appendChild(o);
        });
    };
    fill('flt-phylo', Array.from(phy).sort());
    fill('flt-cont', Array.from(con).sort());
}

function getFiltered() {
    const term = (document.getElementById('search').value || '').toLowerCase().trim();
    const cur = document.getElementById('flt-curated').value;
    const phy = document.getElementById('flt-phylo').value;
    const con = document.getElementById('flt-cont').value;

    return RECORDS.filter(function(e) {
        if (cur === 'curated' && !e.curated) return false;
        if (cur === 'data' && e.curated) return false;
        if (phy && !(e.phylos || []).some(function(x) { return x[0] === phy; })) return false;
        if (con && !(e.conts || []).some(function(x) { return x[0] === con; })) return false;
        if (pathotypeLens && (e.c_pathos || []).indexOf(pathotypeLens) === -1) return false;
        if (term) {
            const hay = (e.st + ' ' + (e.c_name || '') + ' ' + (e.c_category || '') +
                ' ' + (e.c_pathos || []).join(' ') + ' ' +
                (e.otypes || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
                (e.phylos || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
                (e.fumc || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
                (e.fimh || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
                (e.sources || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
                (e.countries || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
                (e.amr || []).map(function(x) { return x[0]; }).join(' ') + ' ' +
                (e.rep || []).map(function(x) { return x[0]; }).join(' ')).toLowerCase();
            if (hay.indexOf(term) === -1) return false;
        }
        return true;
    }).sort(SORTERS[sortKey] || SORTERS.n);
}

/* ── lens ── */
function setLens(pt) {
    pathotypeLens = (pathotypeLens === pt) ? null : pt;
    render();
    if (pathotypeLens) {
        document.getElementById('catalogue').scrollIntoView({ behavior: 'smooth' });
    }
}

function renderLensBanner(listLen) {
    const el = document.getElementById('lens-banner');
    if (!pathotypeLens) { el.className = 'lens-banner'; return; }
    el.className = 'lens-banner on';
    el.innerHTML = '\uD83D\uDD0D Lens: <span class="lens-name">' + esc(pathotypeLens) +
        '</span> \u00B7 ' + listLen + ' of ' + RECORDS.length + ' clones annotated with it' +
        '<button class="lens-clear" onclick="setLens(null)">\u2715 Clear lens</button>';
}

/* ── render ── */
function render() {
    const list = getFiltered();
    document.getElementById('result-count').textContent =
        list.length + ' / ' + RECORDS.length + ' clones';
    renderLensBanner(list.length);

    document.getElementById('cards-view').style.display =
        (currentView === 'cards') ? '' : 'none';
    document.getElementById('table-view').style.display =
        (currentView === 'table') ? '' : 'none';

    if (currentView === 'cards') {
        const grid = document.getElementById('grid');
        grid.innerHTML = list.length
            ? list.map(renderCard).join('')
            : '<div class="empty-state"><div class="icon">\uD83D\uDD0D</div>' +
              '<div>No clones match the current filters</div></div>';
    } else {
        document.getElementById('clone-tbody').innerHTML = list.length
            ? list.map(renderTableRow).join('')
            : '<tr><td colspan="10" style="text-align:center;padding:40px;color:#94a3b8;">' +
              'No clones match the current filters.</td></tr>';
    }

    document.querySelectorAll('.pathotype-card').forEach(function(c) {
        c.classList.toggle('lens-on', c.dataset.pt === pathotypeLens);
    });
    document.querySelectorAll('.pt-focus-btn').forEach(function(b) {
        b.textContent = (b.dataset.pt === pathotypeLens)
            ? '\u2715 Lens on \u00B7 click to clear' : '\uD83D\uDD0D Focus clones';
    });
}

/* ── events ── */
document.getElementById('search').addEventListener('input', function() {
    clearTimeout(window._t);
    window._t = setTimeout(render, 120);
});
['sort', 'flt-curated', 'flt-phylo', 'flt-cont'].forEach(function(id) {
    document.getElementById(id).addEventListener('change', function() {
        if (id === 'sort') sortKey = document.getElementById(id).value;
        render();
    });
});

document.querySelectorAll('#view-toggle button').forEach(function(b) {
    b.addEventListener('click', function() {
        document.querySelectorAll('#view-toggle button').forEach(function(x) {
            x.classList.remove('active');
        });
        b.classList.add('active');
        currentView = b.dataset.view;
        render();
    });
});

document.querySelectorAll('.clone-table th[data-sort]').forEach(function(th) {
    th.addEventListener('click', function() {
        sortKey = th.dataset.sort;
        const sel = document.getElementById('sort');
        if (sel) sel.value = sortKey;
        render();
    });
});

/* card-area delegation: export buttons + pathotype pills */
document.getElementById('catalogue').addEventListener('click', function(ev) {
    const pill = ev.target.closest('.pill-link');
    if (pill) { setLens(pill.getAttribute('data-pt')); return; }
    const btn = ev.target.closest('.export-btn');
    if (!btn) return;
    const st = btn.getAttribute('data-st');
    const kind = btn.getAttribute('data-kind');
    if (kind === 'accs') exportAccessions(st);
    else if (kind === 'sero') exportGenomesCsv(st);
    else if (kind === 'genes') exportGenesCsv(st);
});

/* pathotype grid delegation: focus buttons */
document.getElementById('patho-grid').addEventListener('click', function(ev) {
    const btn = ev.target.closest('.pt-focus-btn');
    if (btn) setLens(btn.getAttribute('data-pt'));
});

populateFilters();
document.getElementById('patho-grid').innerHTML = PATHOTYPES.map(renderPathotype).join('');
render();

(function stamp() {
    const el = document.getElementById('generated-at');
    if (el) el.textContent = new Date().toISOString().slice(0, 10);
})();
"""


# =========================================================================
# BRAND + NAV  (exact MLST shade gradient; NAV imported from generate_mlst.py
# at runtime so this page can never drift from the canonical nav)
# =========================================================================
BRAND_NAME_HTML = (
    '<span style="color:#6d28d9">E</span>'
    '<span style="color:#7c3aed">C</span>'
    '<span style="color:#8b5cf6">L</span>'
    '<span style="color:#a78bfa">I</span>'
    '<span style="color:#c4b5fd">P</span>'
    '<span style="color:#ddd6fe">S</span>'
    '<span style="color:#ede9fe">E</span>'
)

NAV_FALLBACK = [
    ("index.html",      "Home",       False),
    ("statistics.html", "Statistics", False),
    ("trends.html",     "Trends",     False),
    ("compare.html",    "Compare",    False),
    ("pages/mlst.html", "MLST",       False),
    ("lineages.html",   "Lineages",   True),
]


def load_nav():
    """Borrow the canonical NAV list from generate_mlst.py when available."""
    try:
        ref = Path(__file__).resolve().parent / "generate_mlst.py"
        spec = importlib.util.spec_from_file_location("_mlst_nav_ref", ref)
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
    return NAV_FALLBACK, "FALLBACK — check hrefs against generate_mlst.py!"


def render_nav(nav):
    """lineages.html is a docs-root page: hrefs used as-is; active = basename match."""
    def is_lin(href):
        return href.rstrip("/").rsplit("/", 1)[-1] == "lineages.html"

    has_link = any(is_lin(h) for h, _l, _a in nav)
    if not has_link:
        # canonical nav has no Lineages entry yet — append one so the page
        # always has its ACTIVE chip (nav list itself stays MLST's).
        nav = list(nav) + [("lineages.html", "Lineages", True)]
    parts = []
    for href, label, _a in nav:
        cls = ' class="active"' if is_lin(href) else ""
        parts.append('<a href="' + href + '"' + cls + '>' + label + '</a>')
    nav_html = "".join(parts)
    assert nav_html.count('class="active"') == 1, "exactly one active nav link expected"
    return nav_html


# =========================================================================
# HTML template  (plain string + __PLACEHOLDER__ swaps; no f-strings)
# =========================================================================
HTML_T = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>__MODULE_TITLE__ &#x2014; ECLIPSE</title>
<meta name="description" content="Data-derived catalogue of the top __N_CLONES__ E. coli sequence types in ECLIPSE, with curated literature annotations.">
<style>
__CSS__
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">&#x1F311;</span>
        <span class="brand-text">
            <span class="brand-name">__BRAND_NAME__</span>
            <span class="brand-tagline">E. coli Library for Integrated Pathogen Surveillance and Epidemiology</span>
        </span>
    </a>
    <div class="links">__NAV__</div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="module-eyebrow">&#x1F9EC; ST CLONE CATALOGUE</div>
        <h1>__MODULE_TITLE__</h1>
        <div class="subtitle">__MODULE_SUBTITLE__</div>
        <div class="stat-row">__STAT_CARDS__</div>
    </div>
</header>

<main>

    <div class="controls">
        <div class="search-wrap">
            <input type="text" id="search" placeholder="Search ST, curated name, gene, serotype, country...">
        </div>
        <div class="filter-label">
            <span>Sort</span>
            <select class="filter-select" id="sort">
                <option value="n">Genome count</option>
                <option value="st">ST number</option>
                <option value="amr">AMR diversity</option>
                <option value="rep">Replicon diversity</option>
                <option value="countries">Country spread</option>
                <option value="otypes">Serotype diversity</option>
                <option value="share">Dataset share</option>
            </select>
        </div>
        <div class="filter-label">
            <span>Curation</span>
            <select class="filter-select" id="flt-curated">
                <option value="">All clones</option>
                <option value="curated">Curated only</option>
                <option value="data">Data-derived only</option>
            </select>
        </div>
        <div class="filter-label">
            <span>Phylogroup</span>
            <select class="filter-select" id="flt-phylo">
                <option value="">All</option>
            </select>
        </div>
        <div class="filter-label">
            <span>Continent</span>
            <select class="filter-select" id="flt-cont">
                <option value="">All</option>
            </select>
        </div>
        <div class="view-toggle" id="view-toggle">
            <button class="active" data-view="cards">Cards</button>
            <button data-view="table">Table</button>
        </div>
        <span class="result-count" id="result-count">__N_CLONES__ / __N_CLONES__ clones</span>
    </div>

    <div id="catalogue">
        <div class="lens-banner" id="lens-banner"></div>

        <div id="cards-view">
            <div class="lineage-grid" id="grid"></div>
        </div>

        <div id="table-view" style="display:none;">
            <div class="table-wrap">
                <table class="clone-table">
                    <thead>
                        <tr>
                            <th data-sort="st">ST</th>
                            <th>Curated name</th>
                            <th>Curated</th>
                            <th>Dominant serotype</th>
                            <th>Top phylogroup</th>
                            <th data-sort="countries" style="text-align:right;">Countries</th>
                            <th data-sort="amr" style="text-align:right;">AMR genes</th>
                            <th data-sort="rep" style="text-align:right;">Replicons</th>
                            <th data-sort="n" style="text-align:right;">Genomes</th>
                            <th data-sort="share" style="text-align:right;">Share</th>
                        </tr>
                    </thead>
                    <tbody id="clone-tbody"></tbody>
                </table>
            </div>
        </div>
    </div>

    <h2 class="section-title">&#x1F9A0; Pathotype reference</h2>
    <p class="section-desc">
        The major <em>E. coli</em> pathotypes &#x2014; diarrheagenic, extraintestinal and
        hybrid. Press <strong>&#x1F50D; Focus clones</strong>
        on any card (or click a pathotype pill on a clone card) to put the lens on the
        top-100 clones annotated with that pathotype. Click again to clear.
    </p>
    <div class="pathotype-grid" id="patho-grid"></div>

    <div class="note-block">
        <h3>How to read this page</h3>
        <p>The catalogue is <strong>data-derived</strong>: each "lineage" is one of the
        top __N_CLONES__ Achtman MLST sequence types by genome count in ECLIPSE
        (deterministic ranking &#x2014; count descending, ST number ascending tie-break).
        Expand a card for serotypes, phylogroups, sources, countries, a genomes-per-year
        histogram, and the top AMR / virulence / plasmid-replicon genes observed among
        that ST's genomes. The export buttons download the underlying accession list
        and gene counts.</p>
        <p>Cards marked <code>&#x1F4DA; Curated</code> carry a validated literature
        annotation (name, category, risk, pathotypes, references);
        their counts still come straight from the data. Every other card is a
        data-derived grouping only. Use the <strong>pathotype lens</strong> in the
        reference grid below to spotlight the clones annotated with a given pathotype,
        and the <strong>Cards / Table</strong> toggle for a sortable overview.</p>
        <div class="warn">&#x26A0;&#xFE0F; Data-derived clones are <strong>not</strong> validated
        international clone definitions. Where no curated entry exists, no alias,
        risk level or reference is claimed &#x2014; the card shows only what the genomes say.</div>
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

<script>
__JS__
</script>
</body>
</html>
"""


# =========================================================================
# Build
# =========================================================================
def stat_cards_html(stats):
    cards = [
        ("Total Genomes",     f"{stats['total']:,}",      False),
        ("ST-Typed Genomes",  f"{stats['n_typed']:,}",    False),
        ("Unique STs",        f"{stats['n_unique']:,}",   False),
        ("Clones Shown",      f"{stats['n_clones']:,}",   True),
        ("Curated Clones",    f"{stats['n_curated']:,}",  False),
        ("Top Clone",         str(stats['top_st']),       False),
        ("Top Clone Share",   f"{stats['top_st_pct']}%",  False),
    ]
    return "".join(
        '<div class="stat-card' + (' highlight' if hl else '') + '">' +
        '<div class="value">' + v + '</div><div class="label">' + l + '</div></div>'
        for l, v, hl in cards
    )


def build_html(records, pathotypes, stats, accs_by_st, nav):
    n_clones = str(stats["n_clones"])
    css = (CSS_CHROME + CSS_LIN)
    css = css.replace("__ACCENT__", PAGE_ACCENT).replace("__ACCENT_D__", PAGE_ACCENT_D)

    js = (JS
          .replace("__RECORDS__", _json(records))
          .replace("__ACCESSIONS__", _json(accs_by_st))
          .replace("__PATHOTYPES__", _json(pathotypes))
          .replace("__STATS__", _json(stats)))

    html = (HTML_T
            .replace("__MODULE_TITLE__", MODULE_TITLE)
            .replace("__MODULE_SUBTITLE__", MODULE_SUBTITLE)
            .replace("__BRAND_NAME__", BRAND_NAME_HTML)
            .replace("__NAV__", render_nav(nav))
            .replace("__STAT_CARDS__", stat_cards_html(stats))
            .replace("__N_CLONES__", n_clones)
            .replace("__CSS__", css)
            .replace("__JS__", js))

    # ---- build asserts (fail loudly, never ship a broken page) ----
    assert "__" + "RECORDS__" not in html, "JS placeholder not replaced"
    assert ("__ACCESSIONS__" not in html and "__STATS__" not in html
            and "__PATHOTYPES__" not in html), "JS placeholders not replaced"
    assert "__CSS__" not in html and "__JS__" not in html, "CSS/JS placeholder not replaced"
    # one active NAV LINK (the view-toggle button's active class is separate & correct)
    assert re.findall(r'<a href="[^"]+" class="active"', html), "active nav link present"
    assert len(re.findall(r'<a [^>]*class="active"', html)) == 1, "exactly one active nav <a>"
    assert html.count(GOLD) == 1, "gold hex must appear exactly once (the :root var)"
    assert html.rstrip().endswith("</html>"), "page must end with </html>"
    return html


# =========================================================================
# Main
# =========================================================================
def main():
    ap = argparse.ArgumentParser(description="Generate the ECLIPSE ST clone-catalogue page")
    ap.add_argument("--top", type=int, default=TOP_N_DEFAULT,
                    help=f"number of top STs to show (default {TOP_N_DEFAULT})")
    ap.add_argument("-o", "--output", default="../docs/lineages.html")
    args = ap.parse_args()

    print("=" * 62)
    print(f"ECLIPSE LINEAGE EXPLORER v2.1 -- ST Clone Catalogue (top {args.top})")
    print("=" * 62)

    print("\n📖 Loading typing data")
    st_map = load_typing(MERGED / "mlst_all.tsv")
    print(f"   ✅ MLST: mlst_all.tsv ({len(st_map):,} genomes with a clean ST call)")
    if not st_map:
        raise SystemExit("\n❌ mlst_all.tsv not found or has no usable ST calls — aborting.")

    print("📖 Loading metadata")
    meta = load_metadata(MERGED / "eclipse_metadata.tsv")
    print(f"   ✅ Metadata: eclipse_metadata.tsv ({len(meta):,} records)")

    print("📖 Loading gene layers")
    gene_maps = load_gene_layers()
    print("📖 Loading serotype / phylogroup / CH-typing layers")
    o_map = load_serotype(MERGED / "serotype_all.tsv")
    phylo_map = load_phylogroup(MERGED / "phylogroup_all.tsv")
    ch_map = load_chtyper(MERGED / CHTYP_FILE)

    print("📖 Loading curated database (EcoliLineageDB.py)")
    curated, pathotypes = load_curated_db()
    if curated:
        print(f"   ✅ Curated entries: {len(curated)} STs (cards upgrade in place)")
    if pathotypes:
        print(f"   ✅ Pathotype reference grid: {len(pathotypes)} pathotypes (interactive lens)")

    print("\n📊 Aggregating per-ST profiles...")
    records, stats, accs_by_st = aggregate(
        st_map, meta, [gene_maps["amr"], gene_maps["rep"]],
        o_map, phylo_map, ch_map, curated, args.top)

    print(f"   {stats['n_typed']:,} ST-typed genomes · {stats['n_unique']:,} unique STs")
    print(f"   showing top {len(records)} clones")
    for r in records[:10]:
        tag = "📚 " + r["c_name"] if r["curated"] else "(data-derived)"
        print(f"     {r['st']:<8} {r['n']:>7,} genomes  {r['share']:>5.1f}%  {tag}")

    print("\n🎨 Building HTML...")
    nav, nav_src = load_nav()
    print(f"   nav: {len(nav)} links — {nav_src}")
    html = build_html(records, pathotypes, stats, accs_by_st, nav)

    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    print("   Open docs/lineages.html and hard-refresh (Ctrl+Shift+R).")


if __name__ == "__main__":
    main()