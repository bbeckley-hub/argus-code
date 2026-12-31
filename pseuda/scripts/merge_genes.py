#!/usr/bin/env python3
"""
merge_genes.py — Merge PseudoScope gene results into SAURUS-style TSVs (v2, incremental).

v2 INCREMENTAL BEHAVIOR (batches can be deleted after merging):
  1. If merged/{key}_all.tsv already exists, all of its accessions are
     loaded first and marked as ALREADY TYPED.
  2. Batch parsing skips already-typed accessions entirely (no re-work,
     no double-counting, old rows are never modified).
  3. New accessions are merged into the old rows and both outputs are
     rewritten from the union:
        merged/{key}_all.tsv         = old rows + new rows (sorted, deduped)
        merged/{key}_gene_freq.tsv   = recomputed over the union
  4. Before any overwrite, the previous file is backed up as
     {key}_all.tsv.pre-merge.bak / {key}_gene_freq.tsv.pre-merge.bak.

Workflow: type new genomes into batches/batch_N/, run this script, then
delete or archive those batches whenever you like. The merged TSVs keep
everything. Run it again with no new batches and it adds exactly 0 rows.

Use --rebuild to ignore existing TSVs and rebuild purely from batches.

Reads:   batches/batch_*/pseudo_*_summary.tsv
         batches/batch_*/mutation_summary.tsv
         merged/{key}_all.tsv (existing, if present)
Writes:  merged/{key}_all.tsv
         merged/{key}_gene_freq.tsv

Only clinically relevant genes are kept. Variants collapse to family name
(blaPDC-5 → blaPDC). Cross-database duplicates counted once.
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
# CURATED CLINICAL GENE LISTS
# ═══════════════════════════════════════════════════════════════════════════
# Each entry: {"family": canonical_name, "patterns": [regex prefixes]}
# Patterns are matched case-insensitively as prefixes after sorting longest-first.

CLINICAL_AMR = [
    # === Carbapenemases (highest clinical priority) ===
    {"family": "blaVIM",       "patterns": [r"^blaVIM"]},
    {"family": "blaIMP",       "patterns": [r"^blaIMP"]},
    {"family": "blaNDM",       "patterns": [r"^blaNDM"]},
    {"family": "blaKPC",       "patterns": [r"^blaKPC"]},
    {"family": "blaSPM",       "patterns": [r"^blaSPM"]},
    {"family": "blaGIM",       "patterns": [r"^blaGIM"]},
    {"family": "blaSIM",       "patterns": [r"^blaSIM"]},
    {"family": "blaAIM",       "patterns": [r"^blaAIM"]},
    {"family": "blaDIM",       "patterns": [r"^blaDIM"]},
    {"family": "blaOXA-23",    "patterns": [r"^blaOXA-?23"]},
    {"family": "blaOXA-24",    "patterns": [r"^blaOXA-?24", r"^blaOXA-?40"]},
    {"family": "blaOXA-48",    "patterns": [r"^blaOXA-?48", r"^blaOXA-?181", r"^blaOXA-?232"]},
    {"family": "blaOXA-58",    "patterns": [r"^blaOXA-?58"]},
    # === Chromosomal / ESBL beta-lactamases ===
    {"family": "blaPDC",       "patterns": [r"^blaPDC", r"^PDC-"]},
    {"family": "blaOXA-50",    "patterns": [r"^blaOXA-?50", r"^blaOXA-?396", r"^blaOXA-?1018"]},
    {"family": "blaOXA-2",     "patterns": [r"^blaOXA-?2(?![0-9])"]},
    {"family": "blaOXA-10",    "patterns": [r"^blaOXA-?10(?![0-9])"]},
    {"family": "blaCTX-M",     "patterns": [r"^blaCTX-?M"]},
    {"family": "blaTEM",       "patterns": [r"^blaTEM"]},
    {"family": "blaSHV",       "patterns": [r"^blaSHV"]},
    {"family": "blaPER",       "patterns": [r"^blaPER"]},
    {"family": "blaVEB",       "patterns": [r"^blaVEB"]},
    {"family": "blaGES",       "patterns": [r"^blaGES"]},
    {"family": "blaBEL",       "patterns": [r"^blaBEL"]},
    {"family": "blaCARB",      "patterns": [r"^blaCARB"]},
    # === Aminoglycoside ===
    {"family": "aac(6')-Ib-cr","patterns": [r"^aac\(6'\)-Ib-cr"]},
    {"family": "aac(6')-Ib",   "patterns": [r"^aac\(6'\)-Ib"]},
    {"family": "aac(6')-II",   "patterns": [r"^aac\(6'\)-II"]},
    {"family": "aac(3)-Ia",    "patterns": [r"^aac\(3\)-Ia", r"^aac\(3\)-I"]},
    {"family": "aac(3)-II",    "patterns": [r"^aac\(3\)-II"]},
    {"family": "aac(3)-IV",    "patterns": [r"^aac\(3\)-IV"]},
    {"family": "aadA",         "patterns": [r"^aadA"]},
    {"family": "aadB",         "patterns": [r"^aadB"]},
    {"family": "aph(3')-IIb",  "patterns": [r"^aph\(3'\)-IIb", r"^aph\(3'\)-II"]},
    {"family": "aph(3')-VI",   "patterns": [r"^aph\(3'\)-VI"]},
    {"family": "ant(2'')-Ia",  "patterns": [r"^ant\(2''\)-Ia"]},
    {"family": "ant(3'')-Ia",  "patterns": [r"^ant\(3''\)-Ia"]},
    {"family": "armA",         "patterns": [r"^armA"]},
    {"family": "rmtB",         "patterns": [r"^rmtB"]},
    {"family": "rmtC",         "patterns": [r"^rmtC"]},
    {"family": "rmtD",         "patterns": [r"^rmtD"]},
    {"family": "rmtF",         "patterns": [r"^rmtF"]},
    # === Polymyxin ===
    {"family": "mcr-1",        "patterns": [r"^mcr-?1\.", r"^mcr-?1$"]},
    {"family": "mcr-2",        "patterns": [r"^mcr-?2"]},
    {"family": "mcr-3",        "patterns": [r"^mcr-?3"]},
    {"family": "mcr-4",        "patterns": [r"^mcr-?4"]},
    {"family": "mcr-5",        "patterns": [r"^mcr-?5"]},
    {"family": "mcr-8",        "patterns": [r"^mcr-?8"]},
    {"family": "mcr-9",        "patterns": [r"^mcr-?9"]},
    {"family": "mcr-10",       "patterns": [r"^mcr-?10"]},
    # === Other ===
    {"family": "fosA",         "patterns": [r"^fosA"]},
    {"family": "catB7",        "patterns": [r"^catB7"]},
    {"family": "cmrA",         "patterns": [r"^cmrA"]},
    {"family": "floR",         "patterns": [r"^floR"]},
    {"family": "sul1",         "patterns": [r"^sul1"]},
    {"family": "sul2",         "patterns": [r"^sul2"]},
    {"family": "sul3",         "patterns": [r"^sul3"]},
    {"family": "dfrA",         "patterns": [r"^dfrA"]},
    {"family": "dfrB",         "patterns": [r"^dfrB"]},
    {"family": "dfrG",         "patterns": [r"^dfrG"]},
    {"family": "tet(A)",       "patterns": [r"^tet\(A\)"]},
    {"family": "tet(B)",       "patterns": [r"^tet\(B\)"]},
    {"family": "tet(C)",       "patterns": [r"^tet\(C\)"]},
    {"family": "tet(D)",       "patterns": [r"^tet\(D\)"]},
    {"family": "tet(E)",       "patterns": [r"^tet\(E\)"]},
    {"family": "tet(G)",       "patterns": [r"^tet\(G\)"]},
    {"family": "tet(M)",       "patterns": [r"^tet\(M\)"]},
    {"family": "tet(X)",       "patterns": [r"^tet\(X\)"]},
    {"family": "mph(A)",       "patterns": [r"^mph\(A\)"]},
    {"family": "mph(E)",       "patterns": [r"^mph\(E\)"]},
    {"family": "erm(B)",       "patterns": [r"^erm\(B\)"]},
    {"family": "erm(C)",       "patterns": [r"^erm\(C\)"]},
    {"family": "msr(E)",       "patterns": [r"^msr\(E\)"]},
    {"family": "piuA",         "patterns": [r"^piuA"]},
    {"family": "pirA",         "patterns": [r"^pirA"]},
    # === Mutations (non-synonymous only) ===
    {"family": "gyrA_mut",     "patterns": [r"^gyrA_"]},
    {"family": "gyrB_mut",     "patterns": [r"^gyrB_"]},
    {"family": "parC_mut",     "patterns": [r"^parC_"]},
    {"family": "parE_mut",     "patterns": [r"^parE_"]},
    {"family": "pmrA_mut",     "patterns": [r"^pmrA_"]},
    {"family": "pmrB_mut",     "patterns": [r"^pmrB_"]},
    {"family": "phoP_mut",     "patterns": [r"^phoP_"]},
    {"family": "phoQ_mut",     "patterns": [r"^phoQ_"]},
    {"family": "mexR_mut",     "patterns": [r"^mexR_"]},
    {"family": "nalC_mut",     "patterns": [r"^nalC_"]},
    {"family": "nalD_mut",     "patterns": [r"^nalD_"]},
    {"family": "mexZ_mut",     "patterns": [r"^mexZ_"]},
    {"family": "mexT_mut",     "patterns": [r"^mexT_"]},
    {"family": "nfxB_mut",     "patterns": [r"^nfxB_"]},
    {"family": "ampR_mut",     "patterns": [r"^ampR_"]},
    {"family": "ampD_mut",     "patterns": [r"^ampD_"]},
    {"family": "dacB_mut",     "patterns": [r"^dacB_"]},
    {"family": "oprD_mut",     "patterns": [r"^oprD_"]},
]

CLINICAL_VIRULENCE = [
    # === T3SS (major virulence determinant) ===
    {"family": "exoS",         "patterns": [r"^exoS"]},
    {"family": "exoT",         "patterns": [r"^exoT"]},
    {"family": "exoU",         "patterns": [r"^exoU"]},
    {"family": "exoY",         "patterns": [r"^exoY"]},
    {"family": "popB",         "patterns": [r"^popB"]},
    {"family": "popD",         "patterns": [r"^popD"]},
    {"family": "pcrV",         "patterns": [r"^pcrV"]},
    # === T6SS ===
    {"family": "hcp1",         "patterns": [r"^hcp1"]},
    {"family": "hcp2",         "patterns": [r"^hcp2"]},
    {"family": "hcp3",         "patterns": [r"^hcp3"]},
    {"family": "vgrG",         "patterns": [r"^vgrG"]},
    {"family": "clpV",         "patterns": [r"^clpV"]},
    # === Toxins ===
    {"family": "toxA",         "patterns": [r"^toxA"]},
    {"family": "exlA",         "patterns": [r"^exlA"]},
    {"family": "exlB",         "patterns": [r"^exlB"]},
    {"family": "plcH",         "patterns": [r"^plcH"]},
    {"family": "plcN",         "patterns": [r"^plcN"]},
    # === Pyocyanin / phenazines ===
    {"family": "phzA",         "patterns": [r"^phzA"]},
    {"family": "phzB",         "patterns": [r"^phzB"]},
    {"family": "phzH",         "patterns": [r"^phzH"]},
    {"family": "phzM",         "patterns": [r"^phzM"]},
    {"family": "phzS",         "patterns": [r"^phzS"]},
    # === Siderophores ===
    {"family": "pvdA",         "patterns": [r"^pvdA"]},
    {"family": "pvdD",         "patterns": [r"^pvdD"]},
    {"family": "pvdS",         "patterns": [r"^pvdS"]},
    {"family": "fpvA",         "patterns": [r"^fpvA"]},
    {"family": "pchA",         "patterns": [r"^pchA"]},
    {"family": "pchE",         "patterns": [r"^pchE"]},
    {"family": "fptA",         "patterns": [r"^fptA"]},
    # === Pili / flagella ===
    {"family": "pilA",         "patterns": [r"^pilA"]},
    {"family": "pilB",         "patterns": [r"^pilB"]},
    {"family": "pilQ",         "patterns": [r"^pilQ"]},
    {"family": "pilY1",        "patterns": [r"^pilY1"]},
    {"family": "fliC",         "patterns": [r"^fliC"]},
    {"family": "fliA",         "patterns": [r"^fliA"]},
    # === Alginate / biofilm ===
    {"family": "algD",         "patterns": [r"^algD"]},
    {"family": "algU",         "patterns": [r"^algU"]},
    {"family": "mucA",         "patterns": [r"^mucA"]},
    {"family": "mucB",         "patterns": [r"^mucB"]},
    {"family": "pelA",         "patterns": [r"^pelA"]},
    {"family": "pslA",         "patterns": [r"^pslA"]},
    {"family": "cdrA",         "patterns": [r"^cdrA"]},
    # === Proteases ===
    {"family": "lasA",         "patterns": [r"^lasA"]},
    {"family": "lasB",         "patterns": [r"^lasB"]},
    {"family": "aprA",         "patterns": [r"^aprA"]},
    {"family": "prpL",         "patterns": [r"^prpL"]},
    # === Quorum sensing ===
    {"family": "lasI",         "patterns": [r"^lasI"]},
    {"family": "lasR",         "patterns": [r"^lasR"]},
    {"family": "rhlI",         "patterns": [r"^rhlI"]},
    {"family": "rhlR",         "patterns": [r"^rhlR"]},
    {"family": "pqsA",         "patterns": [r"^pqsA"]},
    {"family": "pqsR",         "patterns": [r"^pqsR"]},
]


# ═══════════════════════════════════════════════════════════════════════════
# SOURCES
# ═══════════════════════════════════════════════════════════════════════════
AMR_SOURCES = [
    {"filename": "pseudo_amrfinder_summary.tsv",          "kind": "amrfinder",  "name": "AMRFinderPlus"},
    {"filename": "pseudo_card_abricate_summary.tsv",      "kind": "abricate",   "name": "CARD"},
    {"filename": "pseudo_resfinder_abricate_summary.tsv", "kind": "abricate",   "name": "ResFinder"},
    {"filename": "pseudo_ncbi_abricate_summary.tsv",      "kind": "abricate",   "name": "NCBI_AMR"},
    {"filename": "pseudo_megares_abricate_summary.tsv",   "kind": "abricate",   "name": "MEGARes"},
    {"filename": "pseudo_argannot_abricate_summary.tsv",  "kind": "abricate",   "name": "ARG-ANNOT"},
    {"filename": "mutation_summary.tsv",                  "kind": "mutation",   "name": "AMRFinderPlus_mutations"},
]

VIR_SOURCES = [
    {"filename": "pseudo_vfdb_abricate_summary.tsv",      "kind": "abricate",   "name": "VFDB"},
]


# ═══════════════════════════════════════════════════════════════════════════
# PATTERN COMPILATION
# ═══════════════════════════════════════════════════════════════════════════
def compile_patterns(gene_list):
    """Return list of (compiled_regex, family) sorted longest-pattern-first."""
    out = []
    for g in gene_list:
        for p in g["patterns"]:
            out.append((re.compile(p, re.IGNORECASE), g["family"], len(p)))
    out.sort(key=lambda x: -x[2])  # longest first to avoid prefix shadowing
    return [(regex, family) for regex, family, _ in out]


def classify(raw_gene, patterns):
    for regex, family in patterns:
        if regex.match(raw_gene):
            return family
    return None


# ═══════════════════════════════════════════════════════════════════════════
# EXISTING-MERGED LOADER (the incremental core)
# ═══════════════════════════════════════════════════════════════════════════
def load_existing(path):
    """
    Seed the rows dict from an existing {key}_all.tsv.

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
                "raw_genes": set(),
                "max_identity": 0.0,
                "sources": set(),
            })
            entry["raw_genes"].update(
                v for v in (row.get("variants") or "").split(",") if v)
            entry["sources"].update(
                s for s in (row.get("sources") or "").split(",") if s)
            try:
                entry["max_identity"] = max(
                    entry["max_identity"], float(row.get("max_identity") or 0))
            except (ValueError, TypeError):
                pass
    return rows, typed


# ═══════════════════════════════════════════════════════════════════════════
# SOURCE PARSERS
# ═══════════════════════════════════════════════════════════════════════════
def parse_amrfinder(path, patterns, source_name):
    """Yield (accession, raw_gene, family, identity, source_db)."""
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            acc = (row.get("Genome") or "").strip()
            raw = (row.get("Element symbol") or "").strip()
            if not acc or not raw:
                continue
            family = classify(raw, patterns)
            if not family:
                continue
            try:
                identity = float(row.get("% Identity to reference") or 0)
            except (ValueError, TypeError):
                identity = 0.0
            yield (acc, raw, family, identity, source_name)


def parse_abricate(path, patterns, source_name):
    """Yield (accession, raw_gene, family, identity, source_db)."""
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            acc = (row.get("genome") or "").strip()
            raw = (row.get("gene") or "").strip()
            if not acc or not raw:
                continue
            # Strip ABRicate's _N suffix (e.g. catB7_1 → catB7)
            raw = re.sub(r"_\d+$", "", raw)
            family = classify(raw, patterns)
            if not family:
                continue
            try:
                identity = float(row.get("identity_percent") or 0)
            except (ValueError, TypeError):
                identity = 0.0
            yield (acc, raw, family, identity, source_name)


def parse_mutation(path, patterns, source_name):
    """Yield (accession, raw_gene, family, identity, source_db) — non-synonymous only."""
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            acc = (row.get("genome") or "").strip()
            raw = (row.get("gene_symbol") or "").strip()
            if not acc or not raw:
                continue
            # Skip synonymous: gyrA_D72D → AA_D72D has orig==new
            m = re.match(r"^([A-Za-z0-9]+)_([A-Z])(\d+)([A-Z])$", raw)
            if m and m.group(2) == m.group(4):
                continue
            family = classify(raw, patterns)
            if not family:
                continue
            # Mutations are binary presence; use 100 as identity
            yield (acc, raw, family, 100.0, source_name)


PARSERS = {
    "amrfinder": parse_amrfinder,
    "abricate":  parse_abricate,
    "mutation":  parse_mutation,
}


# ═══════════════════════════════════════════════════════════════════════════
# MERGE
# ═══════════════════════════════════════════════════════════════════════════
def merge_batches(source_list, patterns, typed):
    """
    Parse batches and add ONLY accessions not already typed.

    Returns (rows, per_source, n_new_acc, n_skipped_hits).
    rows = {(acc, family): {raw_genes, max_identity, sources}} — NEW rows only.
    """
    rows = defaultdict(lambda: {
        "raw_genes": set(),
        "max_identity": 0.0,
        "sources": set(),
    })
    seen = set()          # (acc, raw_gene, source_db) within this run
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
            parser = PARSERS[source["kind"]]
            kept = 0
            for acc, raw_gene, family, identity, source_db in parser(path, patterns, source["name"]):
                if acc in typed:
                    n_skipped += 1
                    continue
                key = (acc, raw_gene, source_db)
                if key in seen:
                    continue
                seen.add(key)
                rows[(acc, family)]["raw_genes"].add(raw_gene)
                if identity > rows[(acc, family)]["max_identity"]:
                    rows[(acc, family)]["max_identity"] = identity
                rows[(acc, family)]["sources"].add(source_db)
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
    """Write long-format matrix: accession | gene | num_hits | max_identity | sources | variants."""
    with open(output_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["accession", "gene", "num_hits", "max_identity", "sources", "variants"])
        for (acc, family), entry in sorted(rows.items()):
            writer.writerow([
                acc,
                family,
                len(entry["raw_genes"]),
                f"{entry['max_identity']:.1f}",
                ",".join(sorted(entry["sources"])),
                ",".join(sorted(entry["raw_genes"])),
            ])


def write_freq_tsv(rows, total_accessions, all_families, output_path):
    """Write frequency table with all curated families (0 if not found)."""
    # Aggregate per family
    fam_genomes = defaultdict(set)
    fam_occurrences = Counter()
    for (acc, family), entry in rows.items():
        fam_genomes[family].add(acc)
        fam_occurrences[family] += len(entry["raw_genes"])

    with open(output_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["gene", "num_genomes", "prevalence_pct", "num_occurrences"])
        sorted_families = sorted(
            all_families,
            key=lambda fam: (-len(fam_genomes.get(fam, set())), fam)
        )
        for family in sorted_families:
            n = len(fam_genomes.get(family, set()))
            occ = fam_occurrences.get(family, 0)
            pct = round(n / total_accessions * 100, 2) if total_accessions else 0
            writer.writerow([family, n, pct, occ])


def run_merge(source_list, gene_list, db_key, total_accessions, rebuild=False):
    print(f"\n▶ Merging {db_key.upper()}")
    patterns = compile_patterns(gene_list)
    print(f"   Compiled {len(patterns)} patterns → {len(gene_list)} families")

    all_tsv = MERGED / f"{db_key}_all.tsv"
    freq_tsv = MERGED / f"{db_key}_gene_freq.tsv"

    # ---- Incremental core: seed from the existing merged file ----
    if rebuild:
        print("   --rebuild: ignoring existing merged TSVs (fresh build from batches)")
        combined, typed = {}, set()
        n_existing = 0
    else:
        combined, typed = load_existing(all_tsv)
        n_existing = len(typed)
        if n_existing:
            print(f"   Existing:          {n_existing:,} accessions already typed in {all_tsv.name}")
        else:
            print("   No existing merged TSV — building fresh")

    rows, per_source, n_new, n_skipped = merge_batches(source_list, patterns, typed)
    combined.update(rows)   # new rows merge in; existing (acc, family) pairs win

    print(f"   New accessions:    {n_new:,}")
    print(f"   Skipped hits:      {n_skipped:,} (already-typed accessions)")
    print(f"   Aggregated:        {len(combined):,} (accession, family) pairs total")
    if per_source:
        print(f"   New hits per source:")
        for name, n in sorted(per_source.items(), key=lambda x: -x[1]):
            print(f"      {name:<26} {n:>8,}")

    # ---- Back up, then write the union ----
    bak_all = backup(all_tsv)
    bak_freq = backup(freq_tsv)
    if bak_all:
        print(f"   Backup:            {bak_all.name}")

    write_all_tsv(combined, all_tsv)
    write_freq_tsv(combined, total_accessions, [g["family"] for g in gene_list], freq_tsv)

    print(f"   ✅ {all_tsv.name}  ({all_tsv.stat().st_size / 1024:.0f} KB)")
    print(f"   ✅ {freq_tsv.name}  ({freq_tsv.stat().st_size / 1024:.0f} KB)")

    # Preview top 10 by prevalence
    print(f"   Top 10 {db_key.upper()} genes by prevalence:")
    with open(freq_tsv, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for i, row in enumerate(reader):
            if i >= 10:
                break
            print(f"      {row['gene']:<20} {row['num_genomes']:>7} genomes  ({row['prevalence_pct']}%)")


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════
def main():
    ap = argparse.ArgumentParser(description="Merge PseudoScope gene results (v2, incremental)")
    ap.add_argument("--db", choices=["amr", "vir", "all"], default="all")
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
    print("PSEUDOSCOPE GENE MERGER (v2 — incremental, batches deletable)")
    print("=" * 64)
    print(f"Batches:          {BATCHES}")
    print(f"Output:           {MERGED}")
    print(f"Total accessions: {total_accessions:,}")

    if args.db in ("amr", "all"):
        run_merge(AMR_SOURCES, CLINICAL_AMR, "amr", total_accessions, args.rebuild)
    if args.db in ("vir", "all"):
        run_merge(VIR_SOURCES, CLINICAL_VIRULENCE, "vir", total_accessions, args.rebuild)

    print("\n" + "=" * 64)
    print("✅ Done")
    print("=" * 64)


if __name__ == "__main__":
    main()