#!/usr/bin/env python3
"""
merge_abyss_typing.py — ABYSS v0.1 · Step 1: merge, clean & dedup typing outputs.

Reads (recursively under --batches):
    **/pasteur_mlst_summary.csv, **/oxford_mlst_summary.csv,
    **/Kaptive_summary.tsv (K + O rows per genome), **/table_summary.txt

Writes (under --out):
    mlst_all.tsv, kaptive_all.tsv, st_ic_oxa_lookup.tsv

Columns kept:
    Pasteur : ST, IC, OXA-variant (ST-majority lookup), Allele
    Oxford  : ST, Allele (no IC)
    Kaptive : per locus (KL / OCL): locus, type, confidence, coverage, identity

Dedup: accession-level blank-fill merge + GCF/GCA twins & version-drift
merge at the numeric-stem level (e.g. GCF_X.1 + GCA_X.1 -> one genome).

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import csv
import re
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent

ACC_RE = re.compile(r"GC[FA]_\d+\.\d+")
STEM_RE = re.compile(r"GC[FA]_(\d+)")

FIELDS = ("ST_pasteur", "IC", "OXA_variant", "Pasteur_allele",
          "ST_oxford", "Oxford_allele",
          "KL_locus", "KL_name", "KL_confidence", "KL_coverage", "KL_identity",
          "OCL_locus", "OCL_name", "OCL_confidence", "OCL_coverage", "OCL_identity")


# ---------------------------------------------------------------- helpers ---

def normalize_acc(raw: str) -> str:
    s = raw.strip()
    m = ACC_RE.search(s)
    if m:
        return m.group(0)
    return re.sub(r"\.(fna|fasta|fa|gz)$", "", s)


def acc_stem(acc: str) -> str:
    """'GCF_002762155.1' / 'GCA_002762155.2' -> '002762155'."""
    m = STEM_RE.search(acc)
    return m.group(1) if m else acc


def majority(counter: Counter) -> str:
    return counter.most_common(1)[0][0] if counter else ""


def is_blank(v: str) -> bool:
    return v is None or str(v).strip() in ("", "n/a", "-", "NaN", "None")


def find_files(batches: Path, pattern: str):
    return sorted(p for p in batches.rglob(pattern) if p.is_file())


# -------------------------------------------------------------- readers -----

def read_pasteur(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as fh:
        sampled = None
        for row in csv.DictReader(fh):
            acc = normalize_acc(row.get("Original_Filename") or row.get("Sample", ""))
            if not acc:
                continue
            yield acc, (row.get("ST") or "").strip(), \
                  (row.get("International_Clone") or "").strip(), \
                  (row.get("Allele_Profile") or "").strip()


def read_oxford(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as fh:
        sampled = None
        for row in csv.DictReader(fh):
            acc = normalize_acc(row.get("Original_Filename") or row.get("Sample", ""))
            if not acc:
                continue
            yield acc, (row.get("ST") or "").strip(), \
                  (row.get("Allele_Profile") or "").strip()


def read_table_summary(path: Path):
    """table_summary.txt: '#Assembly code  IC  MLST Pasteur ST
    OXA-51-like variant  KL type  OCL type' (tab-delimited)."""
    with path.open(encoding="utf-8-sig", newline="") as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip()]
    header, body = None, []
    for l in lines:
        if l.startswith("#"):
            header = [h.lstrip("#").strip() for h in l.split("\t")]
        else:
            body.append(l.split("\t"))
    if header is None:
        header = ["Assembly code", "IC", "MLST Pasteur ST",
                  "OXA-51-like variant", "KL type", "OCL type"]
    idx = {n: i for i, n in enumerate(header)}

    def col(*names, default=None):
        for n in names:
            if n in idx:
                return idx[n]
        return default

    i_acc = col("Assembly code", "Assembly", default=0)
    i_ic = col("IC", default=1)
    i_st = col("MLST Pasteur ST", "ST", default=2)
    i_oxa = col("OXA-51-like variant", "OXA", default=3)
    i_kl = col("KL type", "KL", default=4)
    i_ocl = col("OCL type", "OCL", default=5)
    for parts in body:
        if len(parts) <= max(x for x in (i_acc, i_st) if x is not None):
            continue
        acc = normalize_acc(parts[i_acc])
        if not acc:
            continue
        get = lambda i: parts[i].strip() if i is not None and i < len(parts) else ""
        yield acc, get(i_ic), get(i_st), get(i_oxa), get(i_kl), get(i_ocl)


KAPTIVE_KEEP = ["Genome", "Locus Type", "Best match locus", "Best match type",
                "Match confidence", "Coverage", "Identity"]


def read_kaptive(path: Path, with_genes: bool):
    with path.open(encoding="utf-8-sig", newline="") as fh:
        sampled = None
        for raw in csv.DictReader(fh, delimiter="\t"):
            get = lambda k: (raw.get(k) or "").strip()
            acc = normalize_acc(get("Genome"))
            if not acc:
                continue
            lt = get("Locus Type").upper()
            prefix = {"K": "KL", "O": "OCL"}.get(lt)
            if prefix is None:
                continue
            fields = {f"{prefix}_locus": get("Best match locus"),
                      f"{prefix}_name": get("Best match type"),
                      f"{prefix}_confidence": get("Match confidence"),
                      f"{prefix}_coverage": get("Coverage"),
                      f"{prefix}_identity": get("Identity")}
            if with_genes:
                fields[f"{prefix}_genes"] = \
                    (raw.get("Expected genes in locus, details") or "").strip()
            yield acc, fields


# ---------------------------------------------------------------- merge -----

def apply_fields(store: dict, acc: str, new: dict, source: str, dupes: Counter):
    """Blank-fill merge. A row counts as a duplicate ONLY if it contributes
    nothing new — so Kaptive's K and O rows for one genome are both kept."""
    row = store.setdefault(acc, {f: "" for f in FIELDS})
    contributed = False
    for f, v in new.items():
        v = (v or "").strip()
        if v and is_blank(row.get(f, "")):
            row[f] = v
            contributed = True
    if not contributed:
        dupes[source] += 1


def main():
    ap = argparse.ArgumentParser(description="Merge ABYSS MLST + Kaptive outputs")
    ap.add_argument("--batches", default=None,
                    help="Batches dir (default: ../batches next to this script)")
    ap.add_argument("--out", default=None,
                    help="Output dir (default: the script's own folder)")
    ap.add_argument("--kaptive-genes", action="store_true",
                    help="Also keep Kaptive gene-call columns")
    args = ap.parse_args()

    batches = Path(args.batches).resolve() if args.batches else PROJECT_DIR / "batches"
    out = Path(args.out).resolve() if args.out else SCRIPT_DIR
    if not batches.is_dir():
        sys.exit(f"❌ Batches directory not found: {batches}")
    out.mkdir(parents=True, exist_ok=True)

    print("=" * 64)
    print("ABYSS STEP 1 · MERGE / CLEAN / DEDUP  (MLST Pasteur+Oxford, Kaptive)")
    print("=" * 64)
    print(f"Scanning : {batches}")
    print(f"Output   : {out}")

    store = {}
    dupes = Counter()
    st_ic, st_oxa = {}, {}
    stats = Counter()

    # ---- 1. table_summary.txt — golden seed (IC + ST + OXA together) -------
    ts_files = find_files(batches, "table_summary.txt")
    print(f"\n[1/4] table_summary.txt files : {len(ts_files)}")
    ts_map = {}
    for path in ts_files:
        for acc, ic, st, oxa, kl, ocl in read_table_summary(path):
            ts_map.setdefault(acc, (ic, st, oxa))
            apply_fields(store, acc,
                         {"ST_pasteur": st, "IC": ic, "OXA_variant": oxa},
                         f"ts:{path.parent.name}", dupes)
            stats["table_summary_rows"] += 1
            if st and not st.startswith("UNKNOWN"):
                st_oxa.setdefault(st, Counter()).update([oxa] if oxa else [])
                if ic.startswith("IC"):
                    st_ic.setdefault(st, Counter()).update([ic])

    # ---- 2. Pasteur MLST ---------------------------------------------------
    pas_files = find_files(batches, "pasteur_mlst_summary.csv")
    print(f"[2/4] pasteur MLST files       : {len(pas_files)}")
    for path in pas_files:
        n = 0
        for acc, st, ic, allele in read_pasteur(path):
            n += 1
            apply_fields(store, acc,
                         {"ST_pasteur": st, "IC": ic, "Pasteur_allele": allele},
                         f"pasteur:{path.parent.name}", dupes)
            if st and not st.startswith("UNKNOWN") and ic.startswith("IC"):
                st_ic.setdefault(st, Counter()).update([ic])
        stats["pasteur_rows"] += n

    # ---- 3. Oxford MLST ----------------------------------------------------
    ox_files = find_files(batches, "oxford_mlst_summary.csv")
    print(f"[3/4] oxford MLST files        : {len(ox_files)}")
    for path in ox_files:
        n = 0
        for acc, st, allele in read_oxford(path):
            n += 1
            apply_fields(store, acc,
                         {"ST_oxford": st, "Oxford_allele": allele},
                         f"oxford:{path.parent.name}", dupes)
        stats["oxford_rows"] += n

    # ---- 4. Kaptive (K and O rows BOTH kept) --------------------------------
    kap_files = find_files(batches, "Kaptive_summary.tsv")
    print(f"[4/4] Kaptive TSVs             : {len(kap_files)}")
    for path in kap_files:
        n = 0
        for acc, fields in read_kaptive(path, args.kaptive_genes):
            n += 1
            apply_fields(store, acc, fields,
                         f"kaptive:{path.parent.name}", dupes)
        stats["kaptive_locus_rows"] += n

    # ---- GCF/GCA twins + version-drift merge (numeric-stem level) ----------
    by_stem = {}
    merged_twin = merged_drift = 0
    for acc, row in store.items():
        stem = acc_stem(acc)
        if stem not in by_stem:
            by_stem[stem] = [acc, row]
            continue
        cur_acc, cur_row = by_stem[stem]
        if acc[:4] == cur_acc[:4]:
            merged_drift += 1
        else:
            merged_twin += 1
        for f in FIELDS:
            if is_blank(cur_row[f]) and not is_blank(row[f]):
                cur_row[f] = row[f]
        if acc.startswith("GCF_") and not cur_acc.startswith("GCF_"):
            by_stem[stem][0] = acc
    store = {stem[0]: stem[1] for stem in by_stem.values()}

    # ---- majority lookup: Pasteur ST -> IC / OXA-variant --------------------
    lookup = []
    for st, cnt in sorted(st_ic.items(), key=lambda kv: (len(kv[0]), kv[0])):
        oxa_cnt = st_oxa.get(st, Counter())
        ic_maj, oxa_maj = majority(cnt), majority(oxa_cnt)
        lookup.append({"ST": st, "n": sum(cnt.values()),
                       "IC_majority": ic_maj,
                       "IC_votes": f"{ic_maj}={cnt.get(ic_maj, 0)}/{sum(cnt.values())}",
                       "OXA_majority": oxa_maj,
                       "OXA_votes": (f"{oxa_maj}={oxa_cnt.get(oxa_maj, 0)}/{sum(oxa_cnt.values())}"
                                     if oxa_cnt else "")})

    # ---- fill blanks via lookup ---------------------------------------------
    filled_ic = filled_oxa = 0
    for acc, row in store.items():
        st = row["ST_pasteur"]
        if st and not st.startswith("UNKNOWN"):
            if (is_blank(row["IC"]) or row["IC"].upper() == "NOIC") and st in st_ic:
                maj = majority(st_ic[st])
                if maj:
                    row["IC"] = maj
                    filled_ic += 1
            if is_blank(row["OXA_variant"]) and st in st_oxa:
                maj = majority(st_oxa[st])
                if maj:
                    row["OXA_variant"] = maj
                    filled_oxa += 1

    # ---- write mlst_all.tsv --------------------------------------------------
    accs = sorted(store)
    mlst_cols = ["Accession", "ST_pasteur", "IC", "OXA_variant",
                 "Pasteur_allele", "ST_oxford", "Oxford_allele"]
    mlst_path = out / "mlst_all.tsv"
    with mlst_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(mlst_cols)
        for acc in accs:
            r = store[acc]
            w.writerow([acc] + [r[f] for f in mlst_cols[1:]])

    # ---- write kaptive_all.tsv ----------------------------------------------
    kap_cols = [f for f in FIELDS if f.startswith(("KL_", "OCL_"))]
    if args.kaptive_genes:
        kap_cols += ["KL_genes", "OCL_genes"]
    kap_path = out / "kaptive_all.tsv"
    with kap_path.open("w", newline="", encoding="utf-8") as fh:
        sampled = None
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Accession"] + kap_cols)
        for acc in accs:
            r = store[acc]
            vals = [r[c] for c in kap_cols]
            if any(not is_blank(v) for v in vals):
                w.writerow([acc] + vals)

    # ---- write st_ic_oxa_lookup.tsv ------------------------------------------
    lk_path = out / "st_ic_oxa_lookup.tsv"
    with lk_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["ST", "n_seen", "IC_majority", "IC_vote",
                    "OXA_majority", "OXA_vote"])
        for e in lookup:
            w.writerow([e["ST"], e["n"], e["IC_majority"], e["IC_votes"],
                        e["OXA_majority"], e["OXA_votes"]])

    # ---- report ---------------------------------------------------------------
    mlst_typed = sum(1 for a in accs if store[a]["ST_pasteur"]
                     and not store[a]["ST_pasteur"].startswith("UNKNOWN"))
    oxford_typed = sum(1 for a in accs if store[a]["ST_oxford"]
                       and not store[a]["ST_oxford"].startswith("UNKNOWN"))
    kap_typed = sum(1 for a in accs
                    if not is_blank(store[a].get("KL_locus", ""))
                    or not is_blank(store[a].get("OCL_locus", "")))

    print("\n" + "-" * 64)
    print("INPUTS READ")
    print("-" * 64)
    print(f"  table_summary rows        : {stats['table_summary_rows']}")
    print(f"  Pasteur MLST rows         : {stats['pasteur_rows']}")
    print(f"  Oxford MLST rows          : {stats['oxford_rows']}")
    print(f"  Kaptive locus rows (K+O)  : {stats['kaptive_locus_rows']}")
    print(f"  Zero-info rows dropped    : {sum(dupes.values())}")

    print("\n" + "-" * 64)
    print("UNIQUE GENOMES (accession + twin merge)")
    print("-" * 64)
    print(f"  GCF/GCA twins merged      : {merged_twin}")
    print(f"  Version drift merged      : {merged_drift}")
    print(f"  Total unique genomes      : {len(accs)}")
    print(f"  Pasteur ST typed          : {mlst_typed}")
    print(f"  Oxford ST typed           : {oxford_typed}")
    print(f"  Kaptive KL or OCL typed   : {kap_typed}")
    print(f"  IC via ST-majority lookup : {filled_ic}")
    print(f"  OXA via ST-majority lookup: {filled_oxa}")
    print(f"  STs in lookup table       : {len(lookup)}")

    print("\n" + "-" * 64)
    print("WRITTEN")
    print("-" * 64)
    for p in (mlst_path, kap_path, lk_path):
        print(f"  {p}  ({p.stat().st_size / 1024:.0f} KB)")
    print(f"\nGenerated {datetime.now().strftime('%Y-%m-%d')} — "
          f"deduplicated, twins merged, no double genomes ✅")
    print("🌊 ABYSS — Acinetobacter baumannii Unified Surveillance System")


if __name__ == "__main__":
    main()
