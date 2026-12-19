#!/usr/bin/env python3
"""
fetch_biosample_meta.py — SAURUS metadata acquisition (BioSample + assembly).

For each accession, queries NCBI `datasets summary genome accession` and
extracts BioSample attributes (country, isolation_source, host,
collection_date, strain) plus assembly-level metadata (assembly_level,
release_date, submitter, refseq_category, biosample, bioproject).

Resumable — skips batches that already have cached output.

Reads:   accessions.txt
Writes:  biosample_meta.tsv
         biosample_batches/batch_NNN.jsonl   (raw cache, safe to keep)

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import re
import subprocess
import sys
import time
from pathlib import Path
from collections import Counter


# =========================================================================
# Cleaning / normalisation
# =========================================================================
COUNTRY_NORM = {
    "USA": "United States", "US": "United States",
    "United States of America": "United States",
    "UK": "United Kingdom", "Great Britain": "United Kingdom",
    "England": "United Kingdom", "Scotland": "United Kingdom",
    "Wales": "United Kingdom", "Northern Ireland": "United Kingdom",
    "Korea": "South Korea", "Republic of Korea": "South Korea",
    "Korea, Republic of": "South Korea",
    "Russia": "Russian Federation",
    "Czech Republic": "Czechia",
    "Viet Nam": "Vietnam",
    "Hong Kong": "China", "Macau": "China",
    "Iran, Islamic Republic of": "Iran",
    "Cote d'Ivoire": "Côte d'Ivoire", "Ivory Coast": "Côte d'Ivoire",
    "The Netherlands": "Netherlands", "Holland": "Netherlands",
    "Deutschland": "Germany",
}


def parse_country(raw):
    """'USA: Michigan' -> ('USA', 'Michigan'); 'Ghana' -> ('Ghana', '')."""
    if not raw:
        return "", ""
    s = str(raw).strip()
    for sep in (":", ":", ";"):
        if sep in s:
            country, region = s.split(sep, 1)
            return country.strip(), region.strip()
    return s, ""


def normalize_country(c):
    if not c:
        return ""
    return COUNTRY_NORM.get(c.strip(), c.strip())


def normalize_source(raw):
    """Map free-text isolation_source to broad categories."""
    if not raw:
        return ""
    s = str(raw).strip().lower()
    if not s:
        return ""
    if any(x in s for x in ("blood", "bacteremia", "septicem")):
        return "blood"
    if any(x in s for x in ("wound", "abscess", "pus", "skin", "ssti", "ulcer")):
        return "skin/wound"
    if any(x in s for x in ("sputum", "lung", "respiratory", "pneumon", "tracheal", "bronch")):
        return "respiratory"
    if any(x in s for x in ("urine", "urinary")):
        return "urinary"
    if any(x in s for x in ("nasal", "nose", "nares", "screening", "carriage", "swab")):
        return "nasal/screening"
    if any(x in s for x in ("food", "meat", "milk", "cheese", "dairy",
                             "pork", "beef", "poultry")):
        return "food"
    if any(x in s for x in ("pig", "swine", "cattle", "cow", "poultry", "chicken",
                             "livestock", "bovine", "sheep", "goat", "horse", "animal")):
        return "animal/livestock"
    if any(x in s for x in ("environment", "water", "soil", "air", "surface")):
        return "environmental"
    if any(x in s for x in ("homo sapiens", "human", "patient", "clinical", "hospital")):
        return "clinical (unspecified)"
    return "other"


def extract_year(raw):
    if not raw:
        return ""
    m = re.search(r"(19|20)\d{2}", str(raw))
    return m.group(0) if m else ""


# =========================================================================
# BioSample parser
# =========================================================================
def parse_biosample_json(record):
    """Return a flat dict for one accession."""
    out = {
        "accession":        "",
        "country":          "",
        "country_raw":      "",
        "region":           "",
        "source":           "",
        "source_raw":       "",
        "host":             "",
        "year":             "",
        "strain":           "",
        "biosample":        "",
        "bioproject":       "",
        "assembly_level":   "",
        "seq_rel_date":     "",
        "submitter":        "",
        "refseq_category":  "",
    }

    reports = record.get("reports", []) or []
    if not reports:
        return out
    r = reports[0]

    acc = r.get("accession", "")
    out["accession"] = acc

    info = r.get("assembly_info", {}) or {}
    bs   = info.get("biosample", {}) or {}

    out["biosample"]       = bs.get("accession", "") or ""
    out["bioproject"]      = (info.get("bioproject_accession", "") or
                              bs.get("bioproject_accession", "") or "")
    out["assembly_level"]  = info.get("assembly_level", "") or ""
    out["seq_rel_date"]    = info.get("release_date", "") or ""
    out["submitter"]       = info.get("submitter", "") or ""
    out["refseq_category"] = info.get("refseq_category", "") or ""

    # BioSample attributes as list of {name, value}
    attrs = {}
    for a in bs.get("attributes", []) or []:
        attrs[a.get("name", "").lower()] = a.get("value", "")

    # Fallback chain for each field
    country_raw = attrs.get("geo_loc_name") or bs.get("geo_loc_name", "")
    if not country_raw:
        country_raw = attrs.get("country", "") or attrs.get("geographic_location", "")

    source_raw = attrs.get("isolation_source") or bs.get("isolation_source", "")
    if not source_raw:
        source_raw = attrs.get("sample_type", "") or attrs.get("isolation source", "")

    host_raw = attrs.get("host") or bs.get("host", "")
    date_raw = attrs.get("collection_date") or bs.get("collection_date", "")
    strain   = attrs.get("strain") or info.get("strain", "")

    country, region = parse_country(country_raw)

    out["country_raw"] = country_raw
    out["country"]     = normalize_country(country)
    out["region"]      = region
    out["source_raw"]  = source_raw
    out["source"]      = normalize_source(source_raw)
    out["host"]        = host_raw
    out["year"]        = extract_year(date_raw)
    out["strain"]      = strain

    return out


# =========================================================================
# Batch processor
# =========================================================================
def process_batch(accessions, batch_name, cache_dir):
    """Run `datasets summary` for one batch; return parsed rows."""
    cache_file = cache_dir / f"{batch_name}.jsonl"

    if cache_file.exists() and cache_file.stat().st_size > 0:
        print(f"   [{batch_name}] using cached {cache_file.name}")
    else:
        tmp = cache_dir / f"{batch_name}.acc.txt"
        tmp.write_text("\n".join(accessions))
        cmd = [
            "datasets", "summary", "genome", "accession",
            "--inputfile", str(tmp),
            "--as-json-lines",
        ]
        print(f"   [{batch_name}] calling datasets ({len(accessions)} accessions)...")
        t0 = time.time()
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        except subprocess.TimeoutExpired:
            print(f"   [{batch_name}] ⚠️ timeout after 30 min")
            return []
        if result.returncode != 0:
            print(f"   [{batch_name}] ⚠️ datasets rc={result.returncode}: "
                  f"{result.stderr[:200]}")
            return []
        cache_file.write_text(result.stdout)
        print(f"   [{batch_name}] ✓ {time.time()-t0:.1f}s")

    rows = []
    for line in cache_file.read_text().strip().split("\n"):
        if not line.strip():
            continue
        try:
            record = json.loads(line)
        except json.JSONDecodeError:
            continue
        rows.append(parse_biosample_json(record))
    return rows


# =========================================================================
# Main
# =========================================================================
def main():
    acc_file = Path(sys.argv[1] if len(sys.argv) > 1 else "accessions.txt")
    out_file = Path(sys.argv[2] if len(sys.argv) > 2 else "biosample_meta.tsv")

    BATCH_SIZE = 200

    print("=" * 64)
    print("SAURUS METADATA ACQUISITION (BioSample + assembly)")
    print("=" * 64)

    if not acc_file.exists():
        print(f"❌ Missing: {acc_file}")
        sys.exit(1)

    with open(acc_file) as f:
        accessions = [l.strip() for l in f if l.strip()]
    print(f"📖 Loaded {len(accessions):,} accessions from {acc_file}")

    cache_dir = Path("biosample_batches")
    cache_dir.mkdir(exist_ok=True)

    batches = [accessions[i:i+BATCH_SIZE]
               for i in range(0, len(accessions), BATCH_SIZE)]
    print(f"📦 {len(batches)} batches of {BATCH_SIZE}")
    print()

    all_rows = []
    t_start = time.time()
    for i, batch in enumerate(batches, 1):
        name = f"batch_{i:03d}"
        elapsed = time.time() - t_start
        print(f"▶ {name}  ({i}/{len(batches)})  elapsed {elapsed/60:.1f}min")
        rows = process_batch(batch, name, cache_dir)
        all_rows.extend(rows)
        time.sleep(1)

    # Write TSV
    fields = ["accession", "country", "country_raw", "region",
              "source", "source_raw", "host", "year",
              "strain", "biosample", "bioproject",
              "assembly_level", "seq_rel_date", "submitter", "refseq_category"]

    with open(out_file, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for r in all_rows:
            writer.writerow(r)

    # Coverage report
    total = len(all_rows)
    have_country = sum(1 for r in all_rows if r["country"])
    have_source  = sum(1 for r in all_rows if r["source"])
    have_host    = sum(1 for r in all_rows if r["host"])
    have_year    = sum(1 for r in all_rows if r["year"])
    have_strain  = sum(1 for r in all_rows if r["strain"])

    total_time = time.time() - t_start

    print()
    print("─" * 64)
    print(f"✓ {out_file} ({out_file.stat().st_size / 1024:.0f} KB)")
    print(f"   Total runtime:  {total_time/60:.1f} min")
    print()
    print(f"Coverage ({total:,} rows):")
    print(f"   country:   {have_country:>7,}  ({have_country/max(1,total)*100:5.1f}%)")
    print(f"   source:    {have_source:>7,}  ({have_source/max(1,total)*100:5.1f}%)")
    print(f"   host:      {have_host:>7,}  ({have_host/max(1,total)*100:5.1f}%)")
    print(f"   year:      {have_year:>7,}  ({have_year/max(1,total)*100:5.1f}%)")
    print(f"   strain:    {have_strain:>7,}  ({have_strain/max(1,total)*100:5.1f}%)")
    print()

    # Top countries
    ctry = Counter(r["country"] for r in all_rows if r["country"])
    if ctry:
        print("Top 10 countries:")
        for c, cnt in ctry.most_common(10):
            print(f"   {c:<32} {cnt:>7,}")

    # Source categories
    src = Counter(r["source"] for r in all_rows if r["source"])
    if src:
        print()
        print("Source categories:")
        for c, cnt in src.most_common():
            print(f"   {c:<32} {cnt:>7,}")


if __name__ == "__main__":
    main()
