#!/usr/bin/env python3
"""
analyze_lineages.py — Diagnostic: what's actually in cc.txt vs the lineage DB?

Reads:
  cc.txt                    (GCA accession | CC | MLST ST)
  staphscope_lineage_database.json   (optional — falls back to embedded DB)

Outputs a full report to stdout: coverage, gaps, and mapping details.
"""

import csv
import json
import re
import sys
import argparse
from pathlib import Path
from collections import Counter, defaultdict

# ---------------------------------------------------------------------------
# Accession normalization
# ---------------------------------------------------------------------------
ACC_RE = re.compile(r"^(GCA_\d+\.\d+)")

def norm_acc(raw):
    if not raw:
        return ""
    m = ACC_RE.match(str(raw).strip())
    return m.group(1) if m else str(raw).strip()


# ---------------------------------------------------------------------------
# Load cc.txt
# ---------------------------------------------------------------------------
def load_cc(path):
    """Return {accession: {"cc": "CC5", "st": "ST5"}}"""
    data = {}
    if not path.exists():
        print(f"❌ {path} not found")
        return data
    with open(path, newline="", encoding="utf-8") as f:
        first = f.readline()
        if first.startswith("#"):
            first = first[1:]
        header = first.rstrip("\n").split("\t")
        # header: [Assembly code, CC, MLST ST]
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if not cols or not cols[0].strip():
                continue
            acc = norm_acc(cols[0])
            if not acc:
                continue
            cc = cols[1].strip() if len(cols) > 1 else ""
            st = cols[2].strip() if len(cols) > 2 else ""
            data[acc] = {"cc": cc, "st": st}
    return data


# ---------------------------------------------------------------------------
# Load lineage DB
# ---------------------------------------------------------------------------
def load_lineage_db(path):
    if path and Path(path).exists():
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    return None


# ---------------------------------------------------------------------------
# Fallback: minimal CC → lineage metadata
# ---------------------------------------------------------------------------
FALLBACK_LINEAGES = {
    "CC1":  {"name": "USA400/Western Samoan", "type": "CA-MRSA"},
    "CC5":  {"name": "USA100/New York-Japan", "type": "HA-MRSA"},
    "CC8":  {"name": "USA300/Pandemic CA-MRSA", "type": "CA/HA-MRSA"},
    "CC9":  {"name": "Asian LA-MRSA", "type": "LA-MRSA"},
    "CC12": {"name": "European MSSA/MRSA", "type": "HA-MRSA"},
    "CC15": {"name": "European MRSA", "type": "HA-MRSA"},
    "CC22": {"name": "EMRSA-15/Barnim", "type": "HA-MRSA"},
    "CC30": {"name": "EMRSA-16/Southwest Pacific", "type": "HA/CA-MRSA"},
    "CC45": {"name": "USA600/Berlin", "type": "HA-MRSA"},
    "CC59": {"name": "Taiwan/Asian-Pacific", "type": "CA-MRSA"},
    "CC80": {"name": "European CA-MRSA", "type": "CA-MRSA"},
    "CC97": {"name": "Bovine/Human Associated", "type": "Animal/Human"},
    "CC121":{"name": "European CA-MRSA", "type": "CA-MRSA"},
    "CC130":{"name": "mecC-MRSA Livestock", "type": "LA-MRSA"},
    "CC152":{"name": "European/Middle Eastern CA-MRSA", "type": "CA-MRSA"},
    "CC398":{"name": "LA-MRSA/Pig-associated", "type": "LA-MRSA"},
    "CC425":{"name": "mecC-MRSA Wildlife", "type": "LA-MRSA"},
    "CC772":{"name": "Bengal Bay Clone", "type": "CA-MRSA"},
    "CC1153":{"name": "Arabian Gulf", "type": "CA-MRSA"},
}


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
def run(cc_path, db_path):
    print("=" * 70)
    print("SAURUS LINEAGE COVERAGE ANALYSIS")
    print("=" * 70)

    print(f"\n📖 Reading {cc_path}")
    data = load_cc(cc_path)
    print(f"   {len(data):,} accessions")

    db = load_lineage_db(db_path)
    if db:
        print(f"📖 Loaded lineage DB: {db_path}")
    else:
        print(f"⚠️  No lineage DB found — using {len(FALLBACK_LINEAGES)}-entry fallback")

    # CC and ST counts
    cc_counter = Counter()
    st_counter = Counter()
    samples_with_cc = 0
    samples_with_st = 0
    samples_na_cc = 0
    samples_na_st = 0

    for acc, v in data.items():
        cc = v["cc"]
        st = v["st"]
        if cc and cc != "NA":
            cc_counter[cc] += 1
            samples_with_cc += 1
        else:
            samples_na_cc += 1
        if st and st not in ("NA", "Not Assigned"):
            st_counter[st] += 1
            samples_with_st += 1
        else:
            samples_na_st += 1

    # Top CCs
    print("\n" + "─" * 70)
    print("📊 CC DISTRIBUTION")
    print("─" * 70)
    print(f"   Unique CCs:           {len(cc_counter):,}")
    print(f"   Samples with CC:      {samples_with_cc:,}")
    print(f"   Samples missing CC:   {samples_na_cc:,}")
    print()
    print(f"   Top 30 CCs by count:")
    for cc, n in cc_counter.most_common(30):
        name = FALLBACK_LINEAGES.get(cc, {}).get("name", "")
        print(f"     {cc:<10} {n:>7,}   {name}")

    # Top STs
    print("\n" + "─" * 70)
    print("📊 ST DISTRIBUTION")
    print("─" * 70)
    print(f"   Unique STs:           {len(st_counter):,}")
    print(f"   Samples with ST:      {samples_with_st:,}")
    print(f"   Samples missing ST:   {samples_na_st:,}")
    print()
    print(f"   Top 30 STs by count:")
    for st, n in st_counter.most_common(30):
        print(f"     {st:<10} {n:>7,}")

    # Coverage vs fallback
    print("\n" + "─" * 70)
    print("🗺️  COVERAGE VS LINEAGE DATABASE")
    print("─" * 70)
    known_ccs = set(FALLBACK_LINEAGES.keys())
    covered_ccs = [(cc, cc_counter[cc]) for cc in known_ccs if cc in cc_counter]
    covered_ccs.sort(key=lambda x: -x[1])
    uncovered_ccs = [(cc, n) for cc, n in cc_counter.items() if cc not in known_ccs]
    uncovered_ccs.sort(key=lambda x: -x[1])
    missing_ccs = sorted(known_ccs - set(cc_counter.keys()))

    covered_samples = sum(n for _, n in covered_ccs)
    uncovered_samples = sum(n for _, n in uncovered_ccs)

    print(f"\n   ✓ CCs in DB AND in data:     {len(covered_ccs):>4}  → {covered_samples:>7,} samples")
    print(f"   ✗ CCs in data NOT in DB:     {len(uncovered_ccs):>4}  → {uncovered_samples:>7,} samples")
    print(f"   ⚠ CCs in DB NOT in data:     {len(missing_ccs):>4}")

    if covered_ccs:
        print(f"\n   ✅ Covered CCs (top 30):")
        for cc, n in covered_ccs[:30]:
            print(f"     {cc:<10} {n:>7,}   {FALLBACK_LINEAGES[cc]['name']}")

    if uncovered_ccs:
        print(f"\n   ❌ Uncovered CCs — NOT in lineage DB (top 30):")
        for cc, n in uncovered_ccs[:30]:
            print(f"     {cc:<10} {n:>7,}")

    if missing_ccs:
        print(f"\n   ⚠ Lineage DB CCs with zero samples in data:")
        for cc in missing_ccs:
            print(f"     {cc:<10}  (0)   {FALLBACK_LINEAGES[cc]['name']}")

    # STs not mapped to any CC in our DB
    print("\n" + "─" * 70)
    print("🧬 ST→CC MAPPING COVERAGE")
    print("─" * 70)

    # From the data itself: how many distinct STs per CC
    cc_to_sts = defaultdict(Counter)
    for acc, v in data.items():
        if v["cc"] and v["cc"] != "NA" and v["st"] and v["st"] not in ("NA", "Not Assigned"):
            cc_to_sts[v["cc"]][v["st"]] += 1

    multi_st_ccs = sum(1 for c, sts in cc_to_sts.items() if len(sts) > 1)
    print(f"   CCs with >1 distinct ST in data:  {multi_st_ccs}")

    print(f"\n   Example: CC5 contains these STs:")
    for st, n in cc_to_sts.get("CC5", {}).most_common(10):
        print(f"     {st:<10} {n:>7,}")
    print(f"\n   Example: CC8 contains these STs:")
    for st, n in cc_to_sts.get("CC8", {}).most_common(10):
        print(f"     {st:<10} {n:>7,}")

    # Top STs overall
    print("\n" + "─" * 70)
    print("📈 TOP 20 STs (overall)")
    print("─" * 70)
    for st, n in st_counter.most_common(20):
        # find its CC
        cc_list = [cc for cc, sts in cc_to_sts.items() if st in sts]
        cc = cc_list[0] if cc_list else "?"
        print(f"   {st:<12} {n:>7,}   {cc}")

    # Output a summary JSON for later use
    summary = {
        "total_samples": len(data),
        "samples_with_cc": samples_with_cc,
        "samples_with_st": samples_with_st,
        "samples_missing_cc": samples_na_cc,
        "unique_ccs": len(cc_counter),
        "unique_sts": len(st_counter),
        "top_ccs": [{"cc": c, "n": n} for c, n in cc_counter.most_common(100)],
        "top_sts": [{"st": s, "n": n} for s, n in st_counter.most_common(200)],
        "covered_ccs": [{"cc": c, "n": n, "name": FALLBACK_LINEAGES[c]["name"]} for c, n in covered_ccs],
        "uncovered_ccs": [{"cc": c, "n": n} for c, n in uncovered_ccs],
    }
    out = Path("cc_analysis.json")
    out.write_text(json.dumps(summary, indent=2))
    print(f"\n💾 Saved summary: {out}")


def main():
    ap = argparse.ArgumentParser(description="Analyze lineage coverage of cc.txt")
    ap.add_argument("--cc", default="cc.txt")
    ap.add_argument("--db", default="staphscope_lineage_database.json")
    args = ap.parse_args()
    run(Path(args.cc), args.db)


if __name__ == "__main__":
    main()
