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
    ("country", "Country", "string"),
    ("source",  "Source",  "string"),
]

# 2-tuples — for FILTER_COLUMNS = [(key, label), ...]
META_FILTER_COLUMNS = [
    ("country", "Country"),
    ("source",  "Source"),
]

# Dict-form — for generate_sccmec.py's TAB_COLUMNS structure
META_TAB_COLUMNS = [
    {"key": "country", "label": "Country", "type": "string", "default_visible": True},
    {"key": "source",  "label": "Source",  "type": "string", "default_visible": True},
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
