#!/usr/bin/env python3
"""
merge_pseudoscope.py — Merge PseudoScope batch results into unified TSVs.

Reads:   batches/batch_*/{mlst,past}_summary.csv
Writes:  merged/mlst_all.tsv   (accession, ST, MLST_Status, Confidence, Allele_Profile)
         merged/past_all.tsv   (accession, O_Serotype, Coverage, Hits, Past_Status)

Dedup strategy: when the same accession appears in multiple batches,
keep the highest-quality result (assigned > unassigned, higher confidence,
more hits, higher coverage), with later batch as final tiebreaker.

Designed to extend to additional modules (amr, abricate, mge) later by
adding entries to the MODULES dict.
"""

import argparse
import csv
from collections import Counter
from pathlib import Path

ROOT     = Path(__file__).resolve().parent.parent
BATCHES  = ROOT / "batches"
MERGED   = ROOT / "merged"
METADATA = MERGED / "metadata.tsv"


# ═══════════════════════════════════════════════════════════════════════════
# MODULE CONFIGS
# ═══════════════════════════════════════════════════════════════════════════

def _mlst_quality(row):
    """Lower tuple = better result."""
    st = (row.get("ST") or "").strip()
    is_assigned = 0 if st not in ("", "-", "Not Assigned") else 1
    conf = (row.get("Confidence") or "").strip().upper()
    conf_score = {"HIGH": 0, "MEDIUM": 1, "LOW": 2}.get(conf, 3)
    batch_num = row.get("_batch", 0)
    return (is_assigned, conf_score, -batch_num)


def _past_quality(row):
    """Lower tuple = better result."""
    try:
        hits = int(row.get("Hits", "0") or 0)
    except ValueError:
        hits = 0
    try:
        cov = float(row.get("Coverage", "0") or 0)
    except ValueError:
        cov = 0.0
    batch_num = row.get("_batch", 0)
    return (-hits, -cov, -batch_num)


def _mlst_transform(row):
    sample = (row.get("Sample") or "").strip().replace(".fna", "")
    st = (row.get("ST") or "").strip()
    if st in ("", "-"):
        st = "Not Assigned"
        status = "Not Assigned"
    else:
        status = "Assigned"
    return {
        "accession":      sample,
        "ST":             st,
        "MLST_Status":    status,
        "Confidence":     (row.get("Confidence") or "").strip(),
        "Allele_Profile": (row.get("Allele_Profile") or "").strip(),
    }


def _past_transform(row):
    sample = (row.get("Sample") or "").strip().replace(".fna", "")
    try:
        hits = int(row.get("Hits", "0") or 0)
    except ValueError:
        hits = 0
    o_type = (row.get("Type") or "").strip()
    if hits == 0 or not o_type:
        o_type = "Not Assigned"
        status = "Not Assigned"
    else:
        status = "Assigned"
    return {
        "accession":   sample,
        "O_Serotype":  o_type,
        "Coverage":    (row.get("Coverage") or "").strip(),
        "Hits":        str(hits),
        "Past_Status": status,
    }


MODULES = {
    "mlst": {
        "filename":     "mlst_summary.csv",
        "out_file":     "mlst_all.tsv",
        "output_cols":  ["accession", "ST", "MLST_Status", "Confidence", "Allele_Profile"],
        "transform":    _mlst_transform,
        "quality_sort": _mlst_quality,
        "status_col":   "MLST_Status",
        "dist_col":     "ST",
    },
    "past": {
        "filename":     "past_summary.csv",
        "out_file":     "past_all.tsv",
        "output_cols":  ["accession", "O_Serotype", "Coverage", "Hits", "Past_Status"],
        "transform":    _past_transform,
        "quality_sort": _past_quality,
        "status_col":   "Past_Status",
        "dist_col":     "O_Serotype",
    },
}


# ═══════════════════════════════════════════════════════════════════════════
# LOAD
# ═══════════════════════════════════════════════════════════════════════════

def load_metadata_samples():
    """Load GCA accessions from metadata.tsv (for coverage check)."""
    samples = set()
    with open(METADATA, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            a = (row.get("accession") or "").strip()
            if a:
                samples.add(a)
    return samples


def load_batch_rows(module_cfg):
    """Load all rows from batch_*/{filename}, tracking batch number."""
    rows = []
    batch_dirs = sorted(BATCHES.glob("batch_*"))
    for batch_dir in batch_dirs:
        try:
            batch_num = int(batch_dir.name.split("_")[-1])
        except ValueError:
            continue
        f = batch_dir / module_cfg["filename"]
        if not f.exists():
            continue
        with open(f, newline="") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                row["_batch"] = batch_num
                rows.append(row)
    return rows, batch_dirs


# ═══════════════════════════════════════════════════════════════════════════
# MERGE
# ═══════════════════════════════════════════════════════════════════════════

def merge_module(module_name, module_cfg, all_metadata_samples):
    """Merge one module's batches into a deduplicated TSV."""
    print()
    print(f"=== {module_name} → {module_cfg['out_file']} ===")

    rows, batch_dirs = load_batch_rows(module_cfg)
    if not rows:
        print(f"  ⚠️  No {module_cfg['filename']} found in any batch — skipping")
        return

    batches_with_data = len({r["_batch"] for r in rows})
    print(f"  Batches:    {len(batch_dirs)} dirs, {batches_with_data} with {module_name} data")
    print(f"  Raw rows:   {len(rows):,}")

    # Transform every row
    transformed = [(module_cfg["transform"](r), r) for r in rows]

    # Sort so best result comes first
    transformed.sort(key=lambda pair: module_cfg["quality_sort"](pair[1]))

    # Dedup: keep first (best) occurrence per accession
    seen = set()
    deduped = []
    dup_count = 0
    for out_row, _orig in transformed:
        acc = out_row["accession"]
        if not acc:
            continue
        if acc in seen:
            dup_count += 1
            continue
        seen.add(acc)
        deduped.append(out_row)

    # Sort output by accession for deterministic file
    deduped.sort(key=lambda r: r["accession"])

    print(f"  Unique:     {len(deduped):,}")
    print(f"  Duplicates: {dup_count:,} collapsed")

    # Coverage vs metadata
    missing = set(seen) - all_metadata_samples
    if missing:
        print(f"  ⚠️  {len(missing)} accession(s) not in metadata.tsv:")
        for acc in sorted(missing)[:5]:
            print(f"        {acc}")
        if len(missing) > 5:
            print(f"        ... and {len(missing) - 5} more")

    not_processed = len(all_metadata_samples) - len(seen & all_metadata_samples)
    if not_processed > 0:
        print(f"  ℹ️  {not_processed:,} metadata samples not in {module_name} results (not yet processed)")

    # Status distribution
    status_col = module_cfg["status_col"]
    assigned = sum(1 for r in deduped if r[status_col] == "Assigned")
    total = len(deduped)
    pct = 100 * assigned / total if total else 0
    print(f"  ✓ Assigned: {assigned:,}/{total:,} ({pct:.1f}%)")

    # Top distribution (sanity check)
    if assigned > 0:
        dist_col = module_cfg["dist_col"]
        dist = Counter(r[dist_col] for r in deduped if r[status_col] == "Assigned")
        print(f"\n  Top 10 {dist_col}:")
        for val, n in dist.most_common(10):
            label = f"ST{val}" if module_name == "mlst" else val
            print(f"    {label:<10} {n:>4}  ({100*n/assigned:>5.1f}%)")

    # Write TSV
    out_path = MERGED / module_cfg["out_file"]
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=module_cfg["output_cols"], delimiter="\t")
        writer.writeheader()
        writer.writerows(deduped)

    kb = out_path.stat().st_size / 1024
    print(f"\n  ✅ Wrote {out_path} ({kb:.0f} KB)")


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════

def main():
    ap = argparse.ArgumentParser(description="Merge PseudoScope batch results")
    ap.add_argument("--module", choices=list(MODULES.keys()) + ["all"], default="all",
                    help="Which module to merge (default: all)")
    args = ap.parse_args()

    if not METADATA.exists():
        raise SystemExit(f"❌ {METADATA} not found")
    if not BATCHES.exists():
        raise SystemExit(f"❌ {BATCHES} not found")

    print("=" * 64)
    print("PSEUDOSCOPE MERGER")
    print("=" * 64)

    all_samples = load_metadata_samples()
    print(f"Metadata accessions: {len(all_samples):,}")

    targets = list(MODULES.keys()) if args.module == "all" else [args.module]
    for module_name in targets:
        merge_module(module_name, MODULES[module_name], all_samples)

    print()
    print("=" * 64)
    print("Done. Merged files:")
    for module_name in targets:
        out = MERGED / MODULES[module_name]["out_file"]
        if out.exists():
            print(f"  {out}  ({out.stat().st_size / 1024:.0f} KB)")

    print()
    print("Next step: run the web generator for each module")
    print("  python scripts/generate_mlst.py")


if __name__ == "__main__":
    main()
