#!/usr/bin/env python3
"""
reparse_metadata.py — Re-parse the cached biosample_batches/*.jsonl files
with the corrected parser. No network calls.
"""

import argparse
import csv
import json
import re
from pathlib import Path
from collections import Counter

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
    if not raw:
        return "", ""
    s = str(raw).strip()
    for sep in (":", ";"):
        if sep in s:
            country, region = s.split(sep, 1)
            return country.strip(), region.strip()
    return s, ""


NULL_VALUES = {
    "missing", "not collected", "not provided", "unknown",
    "na", "n/a", "none", "not applicable", "not known",
    "not available: to be reported later", "",
}


def normalize_country(c):
    if not c:
        return ""
    c = c.strip()
    if c.lower() in NULL_VALUES:
        return ""
    return COUNTRY_NORM.get(c, c)


def normalize_source(raw):
    if not raw:
        return ""
    s = str(raw).strip()
    if not s or s.lower() in NULL_VALUES:
        return ""
    sl = s.lower()

    if any(x in sl for x in ("blood", "bacteremia", "septicem", "sepsis")):
        return "blood"
    if any(x in sl for x in ("wound", "abscess", "pus", "skin", "ssti",
                              "ulcer", "soft tissue", "lesion",
                              "diabetic foot")):
        return "skin/wound"
    if any(x in sl for x in ("sputum", "lung", "respiratory", "pneumon",
                              "tracheal", "bronch", "sinus")):
        return "respiratory"
    if any(x in sl for x in ("urine", "urinary")):
        return "urinary"
    if any(x in sl for x in ("nasal", "nose", "nares", "screening",
                              "carriage")):
        return "nasal/screening"
    if any(x in sl for x in ("food", "meat", "milk", "cheese", "dairy",
                              "pork", "beef", "poultry", "wholesale market")):
        return "food"
    if any(x in sl for x in ("pig", "swine", "cattle", "cow", "chicken",
                              "livestock", "bovine", "sheep", "goat",
                              "horse", "equine", "animal")):
        return "animal/livestock"
    if any(x in sl for x in ("environment", "water", "soil", "air",
                              "surface", "nursing home")):
        return "environmental"
    if any(x in sl for x in ("eye", "ocular", "corneal", "conjunctiva",
                              "hordeolum")):
        return "ocular"
    if any(x in sl for x in ("feces", "gut", "gastro", "rectal", "stool")):
        return "gastrointestinal"
    if any(x in sl for x in ("osteomyelitis", "bone", "joint")):
        return "bone/joint"
    if any(x in sl for x in ("oral", "throat", "pharyn")):
        return "oral"
    if any(x in sl for x in ("culture", "laboratory", "single cell",
                              "pure", "bacterial sample",
                              "whole organism")):
        return "culture/lab"
    if any(x in sl for x in ("homo sapiens", "human", "patient",
                              "clinical", "hospital", "infection",
                              "farm worker")):
        return "clinical (unspecified)"
    if any(x in sl for x in ("catheter", "tip", "device", "implant")):
        return "catheter/device"
    if any(x in sl for x in ("bodily fluid", "secretion")):
        return "bodily fluid"

    if "anal swab" in sl:
        return "gastrointestinal"
    if any(x in sl for x in ("cornea", "periorbital", "conjunctiv",
                              "vitreous", "scleral", "otic", "ear swab",
                              "otorrhea", "otitis")):
        return "ocular"
    if any(x in sl for x in ("pleural fluid", "pleural space",
                              "broncoscopy", "bronchoscopy", "bal",
                              "minibal", "balf", "alveolar lavage",
                              "cough swab", "sputa", "phlegm")):
        return "respiratory"
    if any(x in sl for x in ("cerebrospinal fluid", "csf", "spinal fluid",
                              "cerebro-spinal fluid")):
        return "csf"
    if any(x in sl for x in ("drainage", "drain", "purulent",
                              "exudate", "effusion", "pericard",
                              "peritoneal", "synovial", "ascitic",
                              "bile", "dialys", "hydrothorax", "ascite")):
        return "bodily fluid"
    if any(x in sl for x in ("mastitis", "udder", "colostrum")):
        return "animal/livestock"
    if any(x in sl for x in ("retail market", "market", "retail",
                              "rice flour", "rice", "shrimp", "fish",
                              "duck", "turkey", "carcass", "seaweed",
                              "aquatic product", "vegetable product",
                              "soy product", "fruit product",
                              "baked", "salad", "soup", "cream",
                              "cheese", "butter", "yogurt", "sausage",
                              "dumpling", "pastry", "cake",
                              "ice-cream", "caviar")):
        return "food"
    if any(x in sl for x in ("icu", "hospital", "clinic", "ward",
                              "nursery", "unit", "surgery", "surgical",
                              "paediatric", "pediatric", "burn unit",
                              "post mortem", "autopsy")):
        return "healthcare setting"
    if any(x in sl for x in ("whole-genome", "whole genome",
                              "genomic assembly",
                              "single bacterial colony", "bacterial isolate",
                              "bacterial colony", "isolate",
                              "trypticase", "lysogeny broth",
                              "bhi broth", "tsb", "atcc")):
        return "culture/lab"
    if any(x in sl for x in ("tissue", "biopsy", "granuloma",
                              "necrotic", "vegetation", "lesion")):
        return "tissue (unspecified)"
    if any(x in sl for x in ("wall", "floor", "surface", "dust",
                              "incubator", "dander", "dining table",
                              "space station", "community acquired",
                              "community aquired")):
        return "environmental"

    return s


def extract_year(raw):
    if not raw:
        return ""
    m = re.search(r"(19|20)\d{2}", str(raw))
    return m.group(0) if m else ""


def parse_biosample_json(record):
    out = {k: "" for k in [
        "accession", "country", "country_raw", "region",
        "source", "source_raw", "host", "year", "strain",
        "biosample", "bioproject",
        "assembly_level", "seq_rel_date", "submitter", "refseq_category"]}

    if "reports" in record and isinstance(record["reports"], list):
        reports = record["reports"]
        if not reports:
            return out
        r = reports[0]
    else:
        r = record

    out["accession"] = r.get("accession", "") or ""

    info = r.get("assembly_info", {}) or {}
    bs   = info.get("biosample", {}) or {}

    out["biosample"]       = bs.get("accession", "") or ""
    out["bioproject"]      = info.get("bioproject_accession", "") or ""
    out["assembly_level"]  = info.get("assembly_level", "") or ""
    out["seq_rel_date"]    = info.get("release_date", "") or ""
    out["submitter"]       = info.get("submitter", "") or ""
    out["refseq_category"] = info.get("refseq_category", "") or ""

    attrs = {}
    for a in bs.get("attributes", []) or []:
        name = (a.get("name") or "").strip().lower()
        value = a.get("value", "") or ""
        if name:
            attrs[name] = value

    country_raw = (attrs.get("geo_loc_name")
                   or attrs.get("country")
                   or attrs.get("geographic_location")
                   or bs.get("geo_loc_name") or "")
    source_raw  = (attrs.get("isolation_source")
                   or attrs.get("sample_type")
                   or attrs.get("isolation source")
                   or bs.get("isolation_source") or "")
    host_raw    = (attrs.get("host") or bs.get("host") or "")
    date_raw    = (attrs.get("collection_date") or bs.get("collection_date") or "")
    strain      = (attrs.get("strain") or bs.get("strain") or info.get("strain") or "")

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


def main():
    import argparse
    ap = argparse.ArgumentParser(
        description="Re-parse cached biosample_batches/*.jsonl into a TSV."
    )
    ap.add_argument("--cache", default="biosample_batches",
                    help="Cache directory with batch_*.jsonl (default: biosample_batches)")
    ap.add_argument("-o", "--output", default="biosample_meta.tsv",
                    help="Output TSV path (default: biosample_meta.tsv)")
    args = ap.parse_args()

    cache_dir = Path(args.cache)
    out_path = Path(args.output)

    jsonl_files = sorted(cache_dir.glob("batch_*.jsonl"))
    print(f"Re-parsing {len(jsonl_files)} cached batch files from {cache_dir}...")

    all_rows = []
    for jf in jsonl_files:
        for line in jf.read_text().strip().split("\n"):
            if not line.strip():
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            all_rows.append(parse_biosample_json(rec))

    fields = ["accession", "country", "country_raw", "region",
              "source", "source_raw", "host", "year", "strain",
              "biosample", "bioproject",
              "assembly_level", "seq_rel_date", "submitter", "refseq_category"]

    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for r in all_rows:
            writer.writerow(r)

    n = len(all_rows)
    have_country = sum(1 for r in all_rows if r["country"])
    have_source  = sum(1 for r in all_rows if r["source"])
    have_host    = sum(1 for r in all_rows if r["host"])
    have_year    = sum(1 for r in all_rows if r["year"])
    have_strain  = sum(1 for r in all_rows if r["strain"])

    print()
    print(f"OK {out_path} ({out_path.stat().st_size/1024:.0f} KB)")
    print(f"   Rows: {n:,}")
    print(f"   country:  {have_country:>7,}  ({have_country/max(1,n)*100:5.1f}%)")
    print(f"   source:   {have_source:>7,}  ({have_source/max(1,n)*100:5.1f}%)")
    print(f"   host:     {have_host:>7,}  ({have_host/max(1,n)*100:5.1f}%)")
    print(f"   year:     {have_year:>7,}  ({have_year/max(1,n)*100:5.1f}%)")
    print(f"   strain:   {have_strain:>7,}  ({have_strain/max(1,n)*100:5.1f}%)")

    ctry = Counter(r["country"] for r in all_rows if r["country"])
    print()
    print("Top 15 countries:")
    for c, cnt in ctry.most_common(15):
        print(f"   {c:<35} {cnt:>7,}")

    src = Counter(r["source"] for r in all_rows if r["source"])
    print()
    print("Source categories:")
    for c, cnt in src.most_common():
        print(f"   {c:<35} {cnt:>7,}")

    al = Counter(r["assembly_level"] for r in all_rows if r["assembly_level"])
    print()
    print("Assembly levels:")
    for c, cnt in al.most_common():
        print(f"   {c:<35} {cnt:>7,}")


if __name__ == "__main__":
    main()
