#!/usr/bin/env python3
"""
merge_plasmids.py — Merge PseudoScope PlasmidFinder results into PSEUDA TSVs (v2, incremental).

v2 INCREMENTAL BEHAVIOR (batches can be deleted after merging):
  1. If merged/plasmid_all.tsv already exists, all of its accessions are
     loaded first and marked as ALREADY TYPED (including their contigs).
  2. Batch parsing skips already-typed accessions entirely (no re-work,
     no double-counting, old rows are never modified).
  3. New accessions are merged into the old rows and all three outputs are
     rewritten from the union:
        merged/plasmid_all.tsv            = old rows + new rows (sorted, deduped)
        merged/plasmid_gene_freq.tsv      = recomputed over the union
        merged/plasmid_genome_summary.tsv = recomputed over the union
  4. Before any overwrite, the previous file is backed up as *.pre-merge.bak.

Workflow: type new genomes into batches/batch_N/, run this script, then
delete or archive those batches whenever you like. Run it again with no
new batches and it adds exactly 0 rows.

Use --rebuild to ignore existing TSVs and rebuild purely from batches.

Reads:   batches/batch_*/pseudo_plasmidfinder_abricate_summary.tsv
         merged/plasmid_all.tsv (existing, if present)
Writes:  merged/plasmid_all.tsv
         merged/plasmid_gene_freq.tsv
         merged/plasmid_genome_summary.tsv

Unlike AMR/virulence (merge_genes.py), ALL PlasmidFinder hits are kept —
no curated gene list. Replicon copies collapse to the group name
(IncQ2_1 → IncQ2). Cross-batch duplicates counted once.
"""

import csv
import re
import sys
import argparse
import shutil
from pathlib import Path
from collections import defaultdict, Counter

ROOT          = Path(__file__).resolve().parent.parent
BATCHES       = ROOT / "batches"
MERGED        = ROOT / "merged"
METADATA      = MERGED / "metadata.tsv"


# ═══════════════════════════════════════════════════════════════════════════
# SOURCES
# ═══════════════════════════════════════════════════════════════════════════
PLASMID_SOURCES = [
    {"filename": "pseudo_plasmidfinder_abricate_summary.tsv", "name": "PlasmidFinder"},
]


# ═══════════════════════════════════════════════════════════════════════════
# REPLICON NAME CLEANING
# ═══════════════════════════════════════════════════════════════════════════
def clean_replicon(raw):
    """
    Collapse PlasmidFinder naming layers to the replicon family:
      IncQ2_1                -> IncQ2        (copy/allele suffix)
      Col(pHAD28)_1          -> Col(pHAD28)
      rep13_3_rep(pWBG1773)  -> rep13        (<rep>_<allele>_<plasmid>)
      IncFII(K)_1_IncFII(K)  -> IncFII(K)
    """
    rep = raw.strip()
    rep = re.sub(r"_\d+$", "", rep)              # trailing copy/allele suffix
    m = re.match(r"^(.+?)_\d+_(\S+)$", rep)      # <replicon>_<digits>_<plasmid name>
    if m:
        rep = m.group(1)
    rep = re.sub(r"_+", "_", rep).strip("_")
    return rep

# ═══════════════════════════════════════════════════════════════════════════
# EXISTING-MERGED LOADER (the incremental core)
# ═══════════════════════════════════════════════════════════════════════════
def load_existing(path):
    """
    Seed the rows dict from an existing plasmid_all.tsv.

    Returns (rows, typed_accessions). Every accession in the existing file
    is treated as already typed: batch parsing will skip it entirely, so
    old batches can be deleted without losing anything and re-running a
    batch can never double-count.
    """
    rows = {}
    typed = set()
    if not path.exists():
        return rows, typed
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            family = (row.get("gene") or "").strip()
            if not acc or not family:
                continue
            typed.add(acc)
            entry = rows.setdefault((acc, family), {
                "raw_hits": set(),
                "max_identity": 0.0,
                "sources": set(),
                "contigs": set(),
            })
            entry["raw_hits"].update(
                v for v in (row.get("variants") or "").split(",") if v)
            entry["sources"].update(
                s for s in (row.get("sources") or "").split(",") if s)
            entry["contigs"].update(
                c for c in (row.get("contigs") or "").split(",") if c)
            try:
                entry["max_identity"] = max(
                    entry["max_identity"], float(row.get("max_identity") or 0))
            except (ValueError, TypeError):
                pass
    return rows, typed


# ═══════════════════════════════════════════════════════════════════════════
# MERGE
# ═══════════════════════════════════════════════════════════════════════════
def merge_batches(source_list, min_identity, typed):
    """
    Parse batches and add ONLY accessions not already typed.

    Returns (rows, per_source, n_new_acc, n_skipped_hits).
    rows = {(acc, family): {raw_hits, max_identity, sources, contigs}} — NEW rows only.
    """
    rows = defaultdict(lambda: {
        "raw_hits": set(),
        "max_identity": 0.0,
        "sources": set(),
        "contigs": set(),
    })
    seen = set()          # (acc, raw_hit, source_db) within this run
    per_source = Counter()
    new_accs = set()
    n_skipped = 0

    batch_dirs = sorted(BATCHES.glob("batch_*"))
    print(f"   Found {len(batch_dirs)} batch dirs")

    for batch_dir in batch_dirs:
        for source in source_list:
            path = batch_dir / source["filename"]
            if not path.exists():
                continue
            kept = 0
            with open(path, newline="", encoding="utf-8") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    acc = (row.get("genome") or "").strip()
                    raw = (row.get("gene") or "").strip()
                    contig = (row.get("sequence") or "").strip()
                    if not acc or not raw:
                        continue
                    if acc in typed:
                        n_skipped += 1
                        continue
                    family = clean_replicon(raw)
                    if not family:
                        continue
                    try:
                        identity = float(row.get("identity_percent") or 0)
                    except (ValueError, TypeError):
                        identity = 0.0
                    if identity < min_identity:
                        continue
                    key = (acc, raw, source["name"])
                    if key in seen:
                        continue
                    seen.add(key)
                    entry = rows[(acc, family)]
                    entry["raw_hits"].add(raw)
                    if identity > entry["max_identity"]:
                        entry["max_identity"] = identity
                    entry["sources"].add(source["name"])
                    if contig:
                        entry["contigs"].add(contig)
                    new_accs.add(acc)
                    kept += 1
            if kept:
                per_source[source["name"]] += kept

    return rows, per_source, len(new_accs), n_skipped


# ═══════════════════════════════════════════════════════════════════════════
# OUTPUT
# ═══════════════════════════════════════════════════════════════════════════
def count_metadata_accessions(path):
    n = 0
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if (row.get("accession") or "").strip():
                n += 1
    return n


def backup(path: Path):
    """Copy an existing output to *.pre-merge.bak before overwriting it."""
    if path.exists():
        bak = path.with_name(path.name + ".pre-merge.bak")
        shutil.copy2(path, bak)
        return bak
    return None


def write_all_tsv(rows, output_path):
    """Long format: accession | replicon | num_hits | max_identity | sources | variants | contigs."""
    with open(output_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["accession", "gene", "num_hits", "max_identity",
                         "sources", "variants", "contigs"])
        for (acc, family), entry in sorted(rows.items()):
            writer.writerow([
                acc,
                family,
                len(entry["raw_hits"]),
                f"{entry['max_identity']:.1f}",
                ",".join(sorted(entry["sources"])),
                ",".join(sorted(entry["raw_hits"])),
                ",".join(sorted(entry["contigs"])),
            ])


def write_freq_tsv(rows, total_accessions, output_path):
    """Frequency table over ALL observed replicon groups."""
    fam_genomes = defaultdict(set)
    fam_occurrences = Counter()
    for (acc, family), entry in rows.items():
        fam_genomes[family].add(acc)
        fam_occurrences[family] += len(entry["raw_hits"])

    with open(output_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["gene", "num_genomes", "prevalence_pct", "num_occurrences"])
        for family in sorted(fam_genomes, key=lambda fam: (-len(fam_genomes[fam]), fam)):
            n = len(fam_genomes[family])
            occ = fam_occurrences[family]
            pct = round(n / total_accessions * 100, 2) if total_accessions else 0
            writer.writerow([family, n, pct, occ])


def write_genome_summary(rows, output_path):
    """Per-genome plasmid profile: accession | num_replicons | replicons."""
    fam_by_acc = defaultdict(set)
    for (acc, family) in rows:
        fam_by_acc[acc].add(family)

    with open(output_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["accession", "num_replicons", "replicons"])
        for acc in sorted(fam_by_acc):
            reps = sorted(fam_by_acc[acc])
            writer.writerow([acc, len(reps), ",".join(reps)])
    return fam_by_acc


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════
def run_merge(total_accessions, min_identity, rebuild=False):
    print(f"\n▶ Merging PLASMIDS (PlasmidFinder — all hits kept)")
    if min_identity > 0:
        print(f"   Identity filter: ≥ {min_identity}%")

    all_tsv = MERGED / "plasmid_all.tsv"
    freq_tsv = MERGED / "plasmid_gene_freq.tsv"
    sum_tsv = MERGED / "plasmid_genome_summary.tsv"

    # ---- Incremental core: seed from the existing merged file ----
    if rebuild:
        print("   --rebuild: ignoring existing merged TSVs (fresh build from batches)")
        combined, typed = {}, set()
    else:
        combined, typed = load_existing(all_tsv)
        if typed:
            print(f"   Existing:          {len(typed):,} accessions already typed in {all_tsv.name}")
        else:
            print("   No existing merged TSV — building fresh")

    rows, per_source, n_new, n_skipped = merge_batches(PLASMID_SOURCES, min_identity, typed)
    combined.update(rows)   # new rows merge in; existing (acc, family) pairs win

    print(f"   New accessions:    {n_new:,}")
    print(f"   Skipped hits:      {n_skipped:,} (already-typed accessions)")
    print(f"   Aggregated:        {len(combined):,} (accession, replicon) pairs total")
    if per_source:
        print(f"   New hits per source:")
        for name, n in sorted(per_source.items(), key=lambda x: -x[1]):
            print(f"      {name:<26} {n:>8,}")

    # ---- Back up, then write the union ----
    for p in (all_tsv, freq_tsv, sum_tsv):
        bak = backup(p)
        if bak:
            print(f"   Backup:            {bak.name}")

    write_all_tsv(combined, all_tsv)
    write_freq_tsv(combined, total_accessions, freq_tsv)
    fam_by_acc = write_genome_summary(combined, sum_tsv)

    print(f"   ✅ {all_tsv.name}  ({all_tsv.stat().st_size / 1024:.0f} KB)")
    print(f"   ✅ {freq_tsv.name}  ({freq_tsv.stat().st_size / 1024:.0f} KB)")
    print(f"   ✅ {sum_tsv.name}  ({sum_tsv.stat().st_size / 1024:.0f} KB)")

    # Replicons-per-genome distribution
    if fam_by_acc:
        buckets = Counter()
        for reps in fam_by_acc.values():
            n = len(reps)
            buckets["0" if n == 0 else "1" if n == 1 else "2-3" if n <= 3 else "4+"] = buckets[
                "0" if n == 0 else "1" if n == 1 else "2-3" if n <= 3 else "4+"] + 1
        print(f"   Replicons per genome: " +
              "  ".join(f"{k}:{v:,}" for k, v in sorted(buckets.items())))

    # Preview top 10 by prevalence
    print(f"   Top 10 plasmid groups by prevalence:")
    with open(freq_tsv, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for i, row in enumerate(reader):
            if i >= 10:
                break
            print(f"      {row['gene']:<20} {row['num_genomes']:>7} genomes  ({row['prevalence_pct']}%)")


def main():
    ap = argparse.ArgumentParser(description="Merge PseudoScope PlasmidFinder results (v2, incremental)")
    ap.add_argument("--min-identity", type=float, default=0.0,
                    help="Drop hits below this identity %% (default: keep all)")
    ap.add_argument("--rebuild", action="store_true",
                    help="ignore existing merged TSVs and rebuild purely from batches")
    args = ap.parse_args()

    if not METADATA.exists():
        print(f"❌ {METADATA} not found — run merge_metadata.py first")
        sys.exit(1)
    if not BATCHES.exists():
        print(f"❌ {BATCHES} not found")
        sys.exit(1)

    MERGED.mkdir(exist_ok=True)
    total_accessions = count_metadata_accessions(METADATA)

    print("=" * 64)
    print("PSEUDOSCOPE PLASMID MERGER (v2 — incremental, batches deletable)")
    print("=" * 64)
    print(f"Batches:          {BATCHES}")
    print(f"Output:           {MERGED}")
    print(f"Total accessions: {total_accessions:,}")

    run_merge(total_accessions, args.min_identity, args.rebuild)

    print("\n" + "=" * 64)
    print("✅ Done")
    print("=" * 64)


if __name__ == "__main__":
    main()