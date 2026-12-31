#!/usr/bin/env python3
"""
rebuild_vfdb_all.py -- rebuild merged/vfdb_all.tsv from docs/data/vfdb_index.json.

v1.1: the samples section uses the REAL gene-page shape:
      samples[acc] = {"g": [<0-based indices into genes[]>],
                      "c": country, "s": source, "y": year}
      v1.1 decodes g[] as indices into the genes[] array (v1.0 mistook
      the c/s/y field names for gene ids).

The original merged/vfdb_all.tsv (raw ABRicate VFDB output, 16 columns,
141,260 rows) was lost. The gene-page index vfdb_index.json still carries
the per-genome PRESENCE data for the 32 curated families across ~28.6k
genomes. This script reverse-engineers a presence-level vfdb_all.tsv:

  RESTORED      accession x gene (32 curated families) presence rows,
                one row per (genome, family) pair, deterministic order.
  NOT RESTORED  raw ABRicate gene names, sequence/start/end/strand,
                coverage / coverage_map / gaps, per-hit identity %, raw
                product strings (written as NA; product gets the curated
                label). Re-running the VFDB typing step (ABRicate --db
                vfdb) is the only way to restore those.

Safety:
  * dry-run by default (--write to actually write).
  * backs up any existing target to <target>.bak-rebuild first.
  * cross-checks every gene's rebuilt count against genes[].n in the
    JSON; mismatches abort unless --force.

Reads:   docs/data/vfdb_index.json   (default --json)
Writes:  merged/vfdb_all.tsv          (default --out, only with --write)

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import json
import shutil
import sys
from pathlib import Path

# Original vfdb_all.tsv column order (stale copy header, kept verbatim)
COLS = ["accession", "sequence", "start", "end", "strand", "gene",
        "coverage", "coverage_map", "gaps", "coverage_percent",
        "identity_percent", "database", "accession", "product",
        "resistance", "genome"]

META_KEYS = {"accession", "genome", "sample", "id", "sample_id", "name"}
WRAPPER_KEYS = ("genes", "gene_ids", "hits", "vfdb", "vfdb_genes", "families")

# Real observed shape (v1.1):
#   samples[acc] = {"g": [<0-based indices into genes[]>], "c": country,
#                   "s": source, "y": year}
GENE_IDS = []      # set in main: [g["id"] for g in genes] in array order
OOR = set()        # out-of-range indices seen (warned once)


# -----------------------------------------------------------------------
# Sample parsing (tolerant of several possible value shapes)
# -----------------------------------------------------------------------
def parse_sample(acc, val):
    """Return (gene_ids, details) for one sample.

    gene_ids: list of gene-family ids present.
    details:  {gene_id: dict} with any recovered per-gene fields
              (e.g. identity) or {} when the shape carries none.
    """
    details = {}

    if isinstance(val, list):
        ids = []
        for item in val:
            if isinstance(item, str):
                ids.append(item.strip())
            elif isinstance(item, dict):
                gid = item.get("id") or item.get("gene") or item.get("gene_id")
                if gid:
                    ids.append(str(gid).strip())
                    d = {k: v for k, v in item.items()
                         if k not in ("id", "gene", "gene_id")}
                    if d:
                        details[str(gid).strip()] = d
        return _clean(ids), details

    if isinstance(val, dict):
        # REAL shape: {"g": [ints = indices into genes[]], "c","s","y": metadata}
        if isinstance(val.get("g"), list):
            ids = []
            for item in val["g"]:
                if isinstance(item, bool):
                    continue
                if isinstance(item, int):
                    if 0 <= item < len(GENE_IDS):
                        ids.append(GENE_IDS[item])
                    else:
                        OOR.add(item)
                elif isinstance(item, str):
                    ids.append(item.strip())
            return _clean(ids), {}
        # wrapper shape: {"genes": [...], ...}
        for key in WRAPPER_KEYS:
            if key in val and isinstance(val[key], (list, dict)):
                ids, det = parse_sample(acc, val[key])
                extra = {k: v for k, v in val.items()
                         if k not in WRAPPER_KEYS and isinstance(v, dict)}
                for gid, d in extra.items():
                    det.setdefault(gid, d)
                return ids, det
        # plain mapping: gene id -> number | detail dict | string
        ids, det = [], {}
        for k, v in val.items():
            if k in META_KEYS:
                continue
            gid = str(k).strip()
            if gid == "" or not gid.replace("_", "").replace("-", "").isalnum():
                continue
            ids.append(gid)
            if isinstance(v, dict):
                det[gid] = v
            elif isinstance(v, (int, float)):
                det[gid] = {"num_hits": v}
        return _clean(ids), det

    return [], {}


def _clean(ids):
    out, seen = [], set()
    for i in ids:
        if i and i not in seen:
            seen.add(i)
            out.append(i)
    return out


def acc_pair(acc):
    """(col1 accession, col16 genome) from a sample key.

    The original file used '<acc>.fna' in column 1 and the bare accession
    in column 16 (e.g. GCA_964206195.1.fna / GCA_964206195.1).
    """
    acc = str(acc).strip()
    genome = acc[:-4] if acc.endswith(".fna") else acc
    col1 = acc if acc.endswith(".fna") else acc + ".fna"
    return col1, genome


# -----------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Rebuild merged/vfdb_all.tsv from the vfdb gene-page index JSON")
    ap.add_argument("--json", default="docs/data/vfdb_index.json",
                    help="vfdb_index.json (default: docs/data/vfdb_index.json)")
    ap.add_argument("--out", default="merged/vfdb_all.tsv",
                    help="output TSV (default: merged/vfdb_all.tsv)")
    ap.add_argument("--write", action="store_true",
                    help="actually write the output (default: dry run)")
    ap.add_argument("--force", action="store_true",
                    help="write even when cross-checks mismatch")
    args = ap.parse_args()

    jpath = Path(args.json)
    if not jpath.exists():
        sys.exit(f"ABORT: index JSON not found: {jpath}")
    opath = Path(args.out)

    print("=" * 64)
    print("REBUILD vfdb_all.tsv FROM vfdb_index.json (presence-level)")
    print("=" * 64)

    data = json.loads(jpath.read_text(encoding="utf-8"))
    genes = data.get("genes", []) if isinstance(data, dict) else data
    samples = data.get("samples", {}) if isinstance(data, dict) else {}
    if not samples:
        sys.exit("ABORT: no 'samples' section in the JSON -- nothing to rebuild from")

    GENE_IDS.extend(g.get("id") for g in genes if g.get("id"))
    labels = {g.get("id"): (g.get("label") or g.get("id")) for g in genes}
    json_n = {g.get("id"): int(g.get("n", 0)) for g in genes}
    print(f"   index: {len(genes)} curated gene families, "
          f"{len(samples):,} samples")

    # --- parse all samples ---
    rows = []
    per_gene = {}
    empty = 0
    first_shown = False
    for acc in sorted(samples):
        ids, det = parse_sample(acc, samples[acc])
        if not first_shown:
            print(f"   first sample: {acc!r} -> {ids[:6]}"
                  f"{' ...' if len(ids) > 6 else ''}")
            first_shown = True
        if not ids:
            empty += 1
            continue
        if OOR:
            print(f"   \u26a0\ufe0f  {len(OOR)} out-of-range g[] indices ignored: "
                  f"{sorted(OOR)[:10]}")
            OOR.clear()
        col1, genome = acc_pair(acc)
        for gid in sorted(ids):
            ident = "NA"
            d = det.get(gid) or {}
            if isinstance(d.get("identity"), (int, float)):
                ident = f"{d['identity']:.2f}"
            rows.append([
                col1, "NA", "NA", "NA", "NA", gid,
                "NA", "NA", "NA", "NA", ident,
                "vfdb", "NA", labels.get(gid, gid), "", genome,
            ])
            per_gene[gid] = per_gene.get(gid, 0) + 1

    rows.sort(key=lambda r: (r[15], r[5]))          # genome, then gene

    print(f"   parsed: {len(rows):,} rows over "
          f"{len(samples) - empty:,} genomes "
          f"({empty:,} samples with no VFDB families)")
    unknown = sorted(set(per_gene) - set(json_n))
    if unknown:
        print(f"   \u26a0\ufe0f  {len(unknown)} gene ids not in genes[]: "
              f"{unknown[:8]}{' ...' if len(unknown) > 8 else ''}")

    # --- cross-check vs genes[].n ---
    mism = []
    for gid in sorted(json_n):
        got = per_gene.get(gid, 0)
        if got != json_n[gid]:
            mism.append((gid, json_n[gid], got))
    if mism:
        print(f"   \u26a0\ufe0f  count mismatches vs genes[].n for "
              f"{len(mism)}/{len(json_n)} families:")
        for gid, want, got in mism[:10]:
            print(f"        {gid:<14} json={want:>7,}  rebuilt={got:>7,}")
        if len(mism) > 10:
            print(f"        ... and {len(mism) - 10} more")
    else:
        print("   \u2705 every family's rebuilt count matches genes[].n exactly")

    # --- preview ---
    print("\n   header: " + "\t".join(COLS))
    for r in rows[:5]:
        print("   row:    " + "\t".join(r))
    if len(rows) > 5:
        print(f"           ... ({len(rows):,} rows total)")

    if not args.write:
        print("\nDRY RUN -- nothing written. Re-run with --write to create "
              f"{opath}")
        return

    # --- write (backup first) ---
    if opath.exists():
        bak = opath.with_suffix(opath.suffix + ".bak-rebuild")
        shutil.copy2(opath, bak)
        print(f"\n   backup: {opath} -> {bak}")
    if mism and not args.force:
        sys.exit("ABORT: count mismatches above -- fix or pass --force to "
                 "write anyway")
    opath.parent.mkdir(parents=True, exist_ok=True)
    with open(opath, "w", encoding="utf-8", newline="") as f:
        f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    print(f"\n\u2705 Written: {opath}  "
          f"({len(rows):,} rows + header, {opath.stat().st_size / 1024 / 1024:.1f} MB)")
    print("Next: cd merged && python3 generate_downloads.py")


if __name__ == "__main__":
    main()