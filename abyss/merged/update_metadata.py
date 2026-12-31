#!/usr/bin/env python3
"""
update_metadata.py — ABYSS Step 1b: add assembly-QUALITY columns to abyss_metadata.tsv

Adds ONLY (blank-fill, never overwrites, idempotent):
    total_length, contigs, contig_n50, gc_percent, busco_complete,
    checkm_completeness, checkm_contamination, sequencing_tech

Source: ABYSS_60K_updated.tsv
    - GCA/GCF twin rows collapsed at numeric-stem level (one genome each)
    - RefSeq (GCF) accession preferred as canonical

MLST / Kaptive typing deliberately NOT mixed in here — they live in
mlst_all.tsv and kaptive_all.tsv and join per-page at build time.

Usage:  python3 merged/update_metadata.py
Backup: abyss_metadata.tsv.bak-<timestamp>

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import csv
import io
import re
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
ACC_RE = re.compile(r"GC[FA]_\d+\.\d+")
STEM_RE = re.compile(r"GC[FA]_(\d+)")

ASM_COLS = {
    "Assembly Stats Total Sequence Length": "total_length",
    "Assembly Stats Number of Contigs":     "contigs",
    "Assembly Stats Contig N50":            "contig_n50",
    "Assembly Stats GC Percent":            "gc_percent",
    "Annotation BUSCO Complete":            "busco_complete",
    "CheckM completeness":                  "checkm_completeness",
    "CheckM contamination":                 "checkm_contamination",
    "Assembly Sequencing Tech":             "sequencing_tech",
}
NEW_COLS = list(ASM_COLS.values())


def norm_acc(s):
    m = ACC_RE.search(s or "")
    return m.group(0) if m else None


def stem_of(acc):
    m = STEM_RE.search(acc)
    return m.group(1) if m else acc


def is_blank(v):
    return v is None or str(v).strip() in ("", "n/a", "-", "NaN", "None")


def load_report(path: Path):
    """-> {stem: {'canonical': acc, <quality fields>}} with twins collapsed."""
    by_stem = {}
    with path.open(encoding="utf-8-sig", newline="") as fh:
        sampled = None
        for row in csv.DictReader(fh, delimiter="\t"):
            acc = norm_acc(row.get("Assembly Accession"))
            if not acc:
                continue
            stem = stem_of(acc)
            rec = by_stem.setdefault(stem, {"canonical": acc})
            if acc.startswith("GCF_"):
                rec["canonical"] = acc
            # tolerate minor header variations (case/space-insensitive lookup)
            low = {k.strip().lower(): k for k in row if k}
            for src, dst in ASM_COLS.items():
                real = low.get(src.lower())
                v = (row.get(real) or "").strip() if real else ""
                if v:
                    rec[dst] = v
    return by_stem


def main():
    ap = argparse.ArgumentParser(description="Add assembly-quality columns to ABYSS metadata")
    ap.add_argument("--metadata", default=str(SCRIPT_DIR / "abyss_metadata.tsv"))
    ap.add_argument("--report",   default=str(SCRIPT_DIR / "ABYSS_60K_updated.tsv"))
    ap.add_argument("--out",      default=None, help="Default: overwrite --metadata (backup kept)")
    ap.add_argument("--add-missing", action="store_true",
                    help="Also append rows for report genomes missing from metadata (default: off)")
    args = ap.parse_args()

    meta_path = Path(args.metadata).resolve()
    report_path = Path(args.report).resolve()
    for p in (meta_path, report_path):
        if not p.is_file():
            sys.exit(f"❌ File not found: {p}")
    out_path = Path(args.out).resolve() if args.out else meta_path

    print("=" * 64)
    print("ABYSS STEP 1b · METADATA QUALITY ENRICHMENT (assembly report only)")
    print("=" * 64)

    asm_by_stem = load_report(report_path)
    print(f"Report genomes (twins collapsed): {len(asm_by_stem)}")

    with meta_path.open(encoding="utf-8-sig", newline="") as fh:
        sampled = None
        reader = csv.DictReader(fh, delimiter="\t")
        base_fields = list(reader.fieldnames or [])
        rows = list(reader)
    n_before = len(rows)
    print(f"Metadata rows: {n_before}")

    all_fields = base_fields + [c for c in NEW_COLS if c not in base_fields]
    hits = 0
    for row in rows:
        acc = norm_acc(row.get("accession", ""))
        if not acc:
            continue
        rec = asm_by_stem.get(stem_of(acc))
        if not rec:
            continue
        changed = False
        for dst in NEW_COLS:
            v = (rec.get(dst) or "").strip()
            if v and is_blank(row.get(dst)):
                row[dst] = v
                changed = True
        if changed:
            hits += 1

    added = 0
    if args.add_missing:
        known = {stem_of(a) for a in map(norm_acc,
                 (r.get("accession", "") for r in rows)) if a}
        for stem, rec in asm_by_stem.items():
            if stem in known:
                continue
            row = {f: "" for f in all_fields}
            row["accession"] = rec["canonical"]
            for dst in NEW_COLS:
                v = (rec.get(dst) or "").strip()
                if v:
                    row[dst] = v
            rows.append(row)
            known.add(stem)
            added += 1

    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=all_fields, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({f: r.get(f, "") if not is_blank(r.get(f, "")) else "" for f in all_fields})
    if out_path == meta_path:
        bak = meta_path.with_name(meta_path.name + f".bak-{stamp}")
        bak.write_text(meta_path.read_text(encoding="utf-8"), encoding="utf-8")
        print(f"Backup saved: {bak}")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(buf.getvalue(), encoding="utf-8")

    n = len(rows)
    print("\n" + "-" * 64)
    print("RESULTS")
    print("-" * 64)
    print(f"  Rows enriched    : {hits}")
    print(f"  Rows appended    : {added}"
          if args.add_missing else "  Rows appended    : 0 (--add-missing off)")
    print(f"  Total rows       : {n} (was {n_before})")
    print("\nCOLUMN COVERAGE")
    for c in NEW_COLS:
        k = sum(1 for r in rows if not is_blank(r.get(c)))
        print(f"  {c:<22}: {k}  ({k / n * 100:.1f}%)")
    print(f"\n✅ Written: {out_path}  ({out_path.stat().st_size / 1024 / 1024:.1f} MB)")
    print("🌊 ABYSS — Acinetobacter baumannii Unified Surveillance System")


if __name__ == "__main__":
    main()
