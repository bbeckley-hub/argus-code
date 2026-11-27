#!/usr/bin/env python3
"""
saurus_common.py — shared utilities for SAURUS page generators.

Provides:
  load_metadata()          read metadata.tsv into {accession: {...}}
  attach_metadata()        in-place: add country/source/host/year to a row
  META_DISPLAY_COLUMNS     (key, label, type) tuples for DISPLAY_COLUMNS
  META_FILTER_COLUMNS      (key, label) tuples for FILTER_COLUMNS
  META_TAB_COLUMNS         dict-form entries for TAB_COLUMNS (sccmec)
  META_MASTER_COLUMNS      dict-form entries for MASTER_COLUMNS (mrsa)
  META_FILTER_DEFS         (key, label) tuples for FILTER_DEFS (mrsa/sccmec)
  META_CROSS_TAB_FIELDS    (key, label) tuples for CROSS_TAB_FIELDS (mrsa)
  NAV_LINKS                canonical site navigation
  nav_html()               render the nav for any page

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

from pathlib import Path
from collections import Counter
import csv

# Where metadata.tsv lives (sibling of this file)
HERE = Path(__file__).resolve().parent
DEFAULT_METADATA = HERE / "metadata.tsv"

# Empty-cell convention used throughout SAURUS
NA = "—"


# ---------------------------------------------------------------------------
# Column definitions for injection into the various generators
# ---------------------------------------------------------------------------

# Flat 3-tuples — for DISPLAY_COLUMNS = [(key, label, type), ...]
META_DISPLAY_COLUMNS = [
    ("country",     "Country",     "string"),
    ("source",      "Source",      "string"),
    ("bioproject",  "BioProject",  "string"),
    ("biosample",   "BioSample",   "string"),
    ("sra_run",     "SRA Run",     "string"),
    ("sra_experiment", "SRA Experiment", "string"),
]

# 2-tuples — for FILTER_COLUMNS = [(key, label), ...]
META_FILTER_COLUMNS = [
    ("country", "Country"),
    ("source",  "Source"),
]

# Dict-form — for generate_sccmec.py's TAB_COLUMNS structure
META_TAB_COLUMNS = [
    {"key": "country",    "label": "Country",    "type": "string", "default_visible": True},
    {"key": "source",     "label": "Source",     "type": "string", "default_visible": True},
    {"key": "bioproject", "label": "BioProject", "type": "string", "default_visible": False},
    {"key": "biosample",  "label": "BioSample",  "type": "string", "default_visible": False},
    {"key": "sra_run",    "label": "SRA Run",    "type": "string", "default_visible": False},
    {"key": "sra_experiment", "label": "SRA Experiment", "type": "string", "default_visible": False},
]

# Dict-form — for generate_mrsa.py's MASTER_COLUMNS structure
META_MASTER_COLUMNS = [
    {"key": "country", "label": "Country", "type": "string", "default_visible": True},
    {"key": "source",  "label": "Source",  "type": "string", "default_visible": True},
]

# Same shape as META_FILTER_COLUMNS, named distinctly for FILTER_DEFS
META_FILTER_DEFS = META_FILTER_COLUMNS

# 2-tuples — for generate_mrsa.py's CROSS_TAB_FIELDS structure
META_CROSS_TAB_FIELDS = [
    ("country", "Country"),
    ("source",  "Intake Source"),
]


# ---------------------------------------------------------------------------
# Canonical site navigation
# ---------------------------------------------------------------------------
# (href, label, active_key)
NAV_LINKS = [
    ("index.html",         "Home",       "home"),
    ("pages/mlst.html",    "MLST",       "mlst"),
    ("pages/spa.html",     "spa",        "spa"),
    ("pages/sccmec.html",  "SCCmec",     "sccmec"),
    ("pages/capsule.html", "Capsule",    "capsule"),
    ("pages/agr.html",     "agr",        "agr"),
    ("pages/mrsa.html",    "MRSA",       "mrsa"),
    ("pages/amr.html",     "AMR",        "amr"),
    ("pages/vfdb.html",    "Virulence",  "vfdb"),
    ("pages/plasmid.html", "Plasmid",    "plasmid"),
    ("statistics.html",    "Statistics", "statistics"),
    ("geography.html",     "Geography",  "geography"),
    ("lineages.html",      "Lineages",   "lineages"),
    ("downloads.html",     "Downloads",  "downloads"),
    ("about.html",         "About",      "about"),
]


def nav_html(prefix="", active_key=None, indent=8):
    """Render the <a>...</a> block for the SAURUS nav.

    prefix:      '' for pages at docs/, '../' for pages at docs/pages/
    active_key:  one of the NAV_LINKS active_key values, or None
    indent:      how many spaces to indent each line
    """
    pad = " " * indent
    parts = []
    for href, label, key in NAV_LINKS:
        cls = ' class="active"' if key == active_key else ""
        parts.append(f'{pad}<a href="{prefix}{href}"{cls}>{label}</a>')
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# Metadata loading + attachment
# ---------------------------------------------------------------------------
def load_metadata(path=DEFAULT_METADATA):
    """Read metadata.tsv -> {accession: {country, source, host, year, region, strain}}.

    Empty/missing values are normalized to "" here. attach_metadata()
    converts "" to NA when building display rows.
    """
    path = Path(path)
    if not path.exists():
        print(f"⚠️  metadata.tsv not found at {path} — country/source will be empty")
        return {}

    meta = {}
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            acc = (row.get("accession") or "").strip()
            if not acc:
                continue
            meta[acc] = {
                "country": (row.get("country") or "").strip(),
                "source":  (row.get("source")  or "").strip(),
                "host":    (row.get("host")    or "").strip(),
                "year":    (row.get("year")    or "").strip(),
                "region":  (row.get("region")  or "").strip(),
                "strain":  (row.get("strain")  or "").strip(),
                "bioproject": (row.get("bioproject") or "").strip(),
                "biosample":  (row.get("biosample")  or "").strip(),
                "sra_run":        (row.get("sra_run")        or "").strip(),
                "sra_experiment": (row.get("sra_experiment") or "").strip(),
            }
    return meta


def attach_metadata(row, meta, key="accession"):
    """Add country/source/host/year to a row in place.

    Missing values become NA ("—"). Accession is normalized (strips
    .fna/.fasta/.fa suffixes) so it matches metadata keys regardless of how
    the source TSV stored it.
    """
    acc = (row.get(key) or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if acc.endswith(ext):
            acc = acc[: -len(ext)]
            break

    info = meta.get(acc) or {}
    row["country"] = info.get("country") or NA
    row["source"]  = info.get("source")  or NA
    row["host"]    = info.get("host")    or NA
    row["year"]    = info.get("year")    or NA
    row["strain"]  = info.get("strain")  or NA
    row["bioproject"] = info.get("bioproject") or NA
    row["biosample"]  = info.get("biosample")  or NA
    row["sra_run"]        = info.get("sra_run")        or NA
    row["sra_experiment"] = info.get("sra_experiment") or NA
    return row


def load_meta_filter_values(meta):
    """Return {'country': [...], 'source': [...]} sorted by count desc then alpha.

    Matches the existing filter-value ordering convention in every generator.
    """
    c = Counter(v.get("country", "") for v in meta.values() if v.get("country"))
    s = Counter(v.get("source",  "") for v in meta.values() if v.get("source"))
    return {
        "country": sorted(c.keys(), key=lambda x: (-c[x], x)),
        "source":  sorted(s.keys(), key=lambda x: (-s[x], x)),
    }

# ============================================================
# v0.8 additions — extended metadata, sort config, VERSION
# ============================================================

VERSION = "0.8"

# Extended metadata columns — displayable on every typing page,
# but hidden by default so the initial view stays focused.
META_EXTENDED_COLUMNS = [
    {"key": "region",          "label": "Region",       "type": "string", "default_visible": False},
    {"key": "assembly_level",  "label": "Assembly",     "type": "string", "default_visible": False},
    {"key": "bioproject",      "label": "BioProject",   "type": "string", "default_visible": False},
    {"key": "biosample",       "label": "BioSample",    "type": "string", "default_visible": False},
    {"key": "sra_run",         "label": "SRA Run",      "type": "string", "default_visible": False},
    {"key": "sra_experiment",  "label": "SRA Experiment", "type": "string", "default_visible": False},
    {"key": "seq_rel_date",    "label": "Release date", "type": "string", "default_visible": False},
    {"key": "submitter",       "label": "Submitter",    "type": "string", "default_visible": False},
    {"key": "refseq_category", "label": "RefSeq cat.",  "type": "string", "default_visible": False},
]

# Extended metadata as filterable fields
META_EXTENDED_FILTERS = [
    ("region",         "Region"),
    ("assembly_level", "Assembly level"),
]

# Sort mode per filter field:
#   alpha   — A→Z (identifiers: country, region)
#   freq    — most frequent first (source, host, sccmec)
#   year    — numeric desc, newest first
#   roman   — I, II, III, IV, V, ...
#   priority — custom order from FILTER_PRIORITY below
FILTER_SORT_MODE = {
    "country":          "alpha",
    "source":           "freq",
    "host":             "freq",
    "year":             "year",
    "region":           "alpha",
    "assembly_level":   "priority",
    "refseq_category":  "priority",
    "status":           "alpha",
    "confidence":       "priority",
    "mrsa_final":       "priority",
    "agr_type":         "roman",
    "cap_type":         "priority",
    "rpet_sccmec_type": "freq",
    "cge_sccmec_type":  "freq",
}

FILTER_PRIORITY = {
    "assembly_level": ["Complete Genome", "Chromosome", "Scaffold", "Contig",
                       "Complete", "Partial", "—"],
    "confidence":     ["Very High", "High", "Medium", "Low", "—"],
    "mrsa_final":     ["MRSA", "MSSA", "Unknown"],
    "cap_type":       ["Type 5", "Type 8", "Not Assigned"],
    "refseq_category":["reference genome", "representative genome",
                       "na", "—"],
}

_ROMAN = {"I":1,"II":2,"III":3,"IV":4,"V":5,"VI":6,"VII":7,"VIII":8,
          "IX":9,"X":10,"XI":11,"XII":12,"XIII":13}

_SENTINELS = {"", "—", "NA", "N/A", "nan", "None", "Not Assigned", "Unknown"}

def sort_filter_values(values, field):
    """Sort filter dropdown values for `field` using FILTER_SORT_MODE.

    `values` can be:
      - a Counter/dict {value: count}   → frequency info used for 'freq'
      - a plain list                    → count defaults to 1
    """
    mode = FILTER_SORT_MODE.get(field, "alpha")

    if isinstance(values, dict):
        counts = {k: v for k, v in values.items() if k not in _SENTINELS}
    else:
        counts = {v: 1 for v in values if v not in _SENTINELS}

    keys = list(counts.keys())

    if mode == "alpha":
        return sorted(keys, key=lambda x: str(x).lower())

    if mode == "freq":
        return sorted(keys, key=lambda x: (-counts[x], str(x).lower()))

    if mode == "year":
        # Dedupe "2020.0" vs "2020" and sort newest-first
        seen = {}
        for k in keys:
            try:
                nk = str(int(float(k)))
            except (ValueError, TypeError):
                nk = str(k)
            seen[nk] = seen.get(nk, 0) + counts.get(k, 0)
        def _yk(v):
            try: return (0, -int(float(v)))
            except (ValueError, TypeError): return (1, str(v))
        return sorted(seen.keys(), key=_yk)

    if mode == "roman":
        def _rk(v):
            u = str(v).upper().strip()
            return (_ROMAN.get(u, 99), u)
        return sorted(keys, key=_rk)

    if mode == "priority":
        order = FILTER_PRIORITY.get(field, [])
        def _pk(v):
            try: return (order.index(v), "")
            except ValueError: return (len(order), str(v).lower())
        return sorted(keys, key=_pk)

    return sorted(keys, key=lambda x: str(x).lower())


# Canonical SCIENCE_QUOTES (unifies generate_index.py and generate_about.py)
SCIENCE_QUOTES = [
    {"text": "Imagination is more important than knowledge.", "author": "Albert Einstein"},
    {"text": "The important thing is not to stop questioning. Curiosity has its own reason for existing.", "author": "Albert Einstein"},
    {"text": "Nothing in life is to be feared, it is only to be understood.", "author": "Marie Curie"},
    {"text": "Somewhere, something incredible is waiting to be known.", "author": "Carl Sagan"},
    {"text": "We are made of star-stuff.", "author": "Carl Sagan"},
    {"text": "Extraordinary claims require extraordinary evidence.", "author": "Carl Sagan"},
    {"text": "The good thing about science is that it's true whether or not you believe in it.", "author": "Neil deGrasse Tyson"},
    {"text": "The first principle is that you must not fool yourself — and you are the easiest person to fool.", "author": "Richard Feynman"},
    {"text": "I would rather have questions that can't be answered than answers that can't be questioned.", "author": "Richard Feynman"},
    {"text": "In science, there are no shortcuts to truth.", "author": "Karl Popper"},
    {"text": "The universe is not required to be in perfect harmony with human ambition.", "author": "Carl Sagan"},
    {"text": "The saddest aspect of life right now is that science gathers knowledge faster than society gathers wisdom.", "author": "Isaac Asimov"},
    {"text": "Chance favors the prepared mind.", "author": "Louis Pasteur"},
    {"text": "Science knows no country, because knowledge belongs to humanity.", "author": "Louis Pasteur"},
    {"text": "The microbe is nothing; the terrain is everything.", "author": "Louis Pasteur"},
    {"text": "Gentlemen, it is the microbes who will have the last word.", "author": "Louis Pasteur"},
    {"text": "The pure culture is the foundation for all research on infectious disease.", "author": "Robert Koch"},
    {"text": "One sometimes finds what one is not looking for.", "author": "Alexander Fleming"},
    {"text": "The single biggest threat to man's continued dominance on the planet is the virus.", "author": "Joshua Lederberg"},
    {"text": "We shall have to learn to aim our therapeutic missiles chemically.", "author": "Paul Ehrlich"},
    {"text": "Medicine is a science of uncertainty and an art of probability.", "author": "William Osler"},
    {"text": "The very first requirement in a hospital is that it should do the sick no harm.", "author": "Florence Nightingale"},
    {"text": "It is not the strongest of the species that survives, but the one most responsive to change.", "author": "Charles Darwin"},
    {"text": "It is not enough to have a good mind; the main thing is to use it well.", "author": "René Descartes"},
    {"text": "Somewhere in the world there is a gene that will change how we see disease.", "author": "Siddhartha Mukherjee"},
    {"text": "Better is possible. It does not take genius. It takes diligence, moral clarity, and ingenuity.", "author": "Atul Gawande"},
    {"text": "Every genome is a story. SAURUS helps you read the chapters on resistance, virulence, and lineage.", "author": "Brown Beckley"},
    {"text": "StaphScope turns raw sequence into structured, decision-ready typing information.", "author": "Brown Beckley"},
    {"text": "Open data saves lives. Surveillance belongs to everyone.", "author": "Brown Beckley"},
    {"text": "Behind every ST, every spa type, every SCCmec cassette, there is an epidemiological story worth telling.", "author": "Brown Beckley"},
    {"text": "Where a pathogen comes from is half the story of where it goes next.", "author": "Brown Beckley"},
    {"text": "Argus Panoptes never slept. Neither should surveillance.", "author": "Brown Beckley"},
    {"text": "One pathogen at a time is how surveillance fails. Seven at once is how it works.", "author": "Brown Beckley"},
]


# ---------------------------------------------------------------------------
# CLI — quick sanity check
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    import sys
    path = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_METADATA
    meta = load_metadata(path)
    print(f"✓ Loaded {len(meta):,} accessions from {path}")

    fv = load_meta_filter_values(meta)
    print(f"\n   Countries: {len(fv['country']):,} unique")
    for c in fv["country"][:10]:
        print(f"      {c}")
    if len(fv["country"]) > 10:
        print(f"      ... and {len(fv['country']) - 10} more")

    print(f"\n   Sources: {len(fv['source']):,} unique")
    for s in fv["source"][:15]:
        print(f"      {s}")
    if len(fv["source"]) > 15:
        print(f"      ... and {len(fv['source']) - 15} more")

    no_country = sum(1 for v in meta.values() if not v.get("country"))
    no_source  = sum(1 for v in meta.values() if not v.get("source"))
    print(f"\n   Rows with no country: {no_country:,}  → shown as '{NA}'")
    print(f"   Rows with no source:  {no_source:,}  → shown as '{NA}'")

    # Sanity: sample the first 3 records
    print("\n   Sample records:")
    for i, (acc, info) in enumerate(meta.items()):
        if i >= 3:
            break
        print(f"      {acc}  country={info['country'] or NA!r}  "
              f"source={info['source'] or NA!r}  host={info['host'] or NA!r}")
