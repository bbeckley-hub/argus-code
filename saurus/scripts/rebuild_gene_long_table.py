#!/usr/bin/env python3
"""
rebuild_gene_long_table.py -- rebuild a long-format gene table (+ freq table)
from the original Shelenkov wide per-genome table (sa_table_<db>.txt).

Wide input format (tab-separated):
  #Assembly code | NUM_FOUND | <gene columns...>
Cell values: "." = absent, otherwise hit identities joined by ";"
  ("100.00", "93.2", "97.60;98.99;100.00;100.00" style).

The wide table may contain fused columns (a lost tab separator between two
adjacent gene columns, e.g. header "cap8Dcap8E" and values "100.00100.00").
Fused header cells are repaired by splitting them against the gene vocabulary
extracted from the existing (clean) freq/long table; fused data cells are
split back by a constrained tokenizer and the result is cross-validated.

Output long format (identical conventions to the current bundle):
  accession | gene | num_hits | identities | database
  - accession normalized to bare GC[AF]_XXXXXXXX.N
  - one row per (accession, gene); num_hits = number of ';' identity groups
  - genes in wide-table column order, accessions in file order

Freq output (v1.0.0 conventions):
  gene | database | num_genomes | prevalence_pct | num_occurrences
  - denominator = total accessions in the wide table
  - num_occurrences = num_genomes

Validation:
  --check-freq OLD_FREQ   every gene's num_genomes must reproduce the old
                          (pre-truncation) freq table exactly, else exit 1.
"""
import argparse
import csv
import gzip
import io
import re
import sys
from collections import defaultdict

ACC_RE = re.compile(r"^((?:GC[AF])_\d+\.\d+)")
NUM_TOKEN_RE = re.compile(r"^(?:[1-9][0-9]*(?:\.[0-9]{1,2})?)$")


def open_any(path):
    if str(path).endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8")
    return open(path, encoding="utf-8")


def load_vocab(path):
    with open_any(path) as f:
        rows = list(csv.reader(f, delimiter="\t"))
    header = rows[0]
    if "gene" in header:
        idx = header.index("gene")
    else:
        sys.exit(f"error: no 'gene' column in vocab file {path}")
    vocab = {r[idx].strip() for r in rows[1:] if r and r[idx].strip()}
    if not vocab:
        sys.exit("error: empty vocabulary")
    return vocab


def split_needle(s, vocab, memo={}):
    """Split a possibly-fused header cell into consecutive vocabulary names."""
    if s in vocab:
        return [s]
    if s in memo:
        return memo[s]
    best = None
    for i in range(1, len(s)):
        left, right = s[:i], s[i:]
        if left in vocab:
            rest = split_needle(right, vocab, memo)
            if rest is not None:
                cand = [left] + rest
                if best is None or len(cand) < len(best):
                    best = cand
    memo[s] = best
    return best


def valid_token(t):
    if t == ".":
        return True
    for part in t.split(";"):
        m = NUM_TOKEN_RE.match(part)
        if not m or float(part) > 100.0:
            return False
    return True


def norm_ident(v):
    """Original melt convention: single-value cells float-normalized
    (100.00->100, 93.20->93.2); multi-hit strings kept raw."""
    if ";" in v or v == ".":
        return v
    f = float(v)
    return str(int(f)) if f.is_integer() else str(f)


def split_value(s, k):
    """Split a fused data cell into exactly k cell values ('.' or identities)."""
    if s == ".":
        return ["."] * k
    if k == 1:
        return [s] if valid_token(s) else None
    for i in range(1, len(s)):
        head, rest = s[:i], s[i:]
        if valid_token(head):
            tail = split_value(rest, k - 1)
            if tail is not None:
                return [head] + tail
    return None


def main():
    ap = argparse.ArgumentParser(
        description="Rebuild long gene table from Shelenkov wide table")
    ap.add_argument("--table", required=True,
                    help="wide table, e.g. merged/sa_table_vfdb.txt")
    ap.add_argument("--db", required=True,
                    help="database tag written to the rows (VFDB/AMR/plasmid)")
    ap.add_argument("--vocab", required=True,
                    help="clean gene-name source: existing freq or long table")
    ap.add_argument("--out", required=True,
                    help="output path for the long table (.tsv or .tsv.gz)")
    ap.add_argument("--freq-out",
                    help="optional path for a recomputed freq table")
    ap.add_argument("--freq", default="gene", help="freq-table gene column")
    ap.add_argument("--check-freq",
                    help="existing freq table to validate against "
                         "(num_genomes per gene must match exactly)")
    ap.add_argument("--write", action="store_true",
                    help="actually write outputs (default: dry run)")
    args = ap.parse_args()

    vocab = load_vocab(args.vocab)

    with open_any(args.table) as f:
        lines = [ln.rstrip("\n").rstrip("\r") for ln in f if ln.strip()]

    header = lines[0].split("\t")
    if not header[0].startswith("#"):
        sys.exit("error: first column of wide table must start with '#'")

    gene_cols = header[2:]
    fused = {}
    bad = []
    for i, cell in enumerate(gene_cols):
        if cell in vocab:
            continue
        parts = split_needle(cell, vocab)
        if parts is None:
            bad.append(cell)
        else:
            fused[2 + i] = parts
    if bad:
        sys.exit("error: header cells not in vocabulary and not splittable:\n  "
                 + "\n  ".join(bad))
    gaps = sum(len(v) for v in fused.values())
    print(f"header: {len(gene_cols)} cells, {gaps} lost tab(s) repaired at "
          f"{len(fused)} position(s):")
    for col in sorted(fused):
        print(f"  col {col - 2}: {'+'.join(fused[col])}")

    widths = [len(ln.split("\t")) for ln in lines[1:]]
    if len(set(widths)) != 1:
        counts = defaultdict(int)
        for w in widths:
            counts[w] += 1
        sys.exit(f"error: inconsistent column counts across data rows {dict(counts)}")
    expected = len(header)
    if widths[0] != expected:
        if widths[0] != expected - gaps:
            sys.exit(f"error: rows have {widths[0]} columns, header {expected}; "
                     f"repair map incompatible")
        print(f"rows have {widths[0]} columns vs header {expected}: "
              f"{gaps} fusion(s) applied consistently -> repairing")
        holes = sorted(fused)
    else:
        holes = []

    def fused_at(col):
        c = col
        for h in holes:
            if c >= h:
                c -= 1
        return c

    n_rows = 0
    n_out = 0
    accessions = set()
    warnings = 0
    per_gene_genomes = defaultdict(set)
    out_lines = []
    for ln in lines[1:]:
        cells = ln.split("\t")
        raw_acc = cells[0]
        m = ACC_RE.match(raw_acc)
        if not m:
            sys.exit(f"error: cannot normalize accession {raw_acc!r}")
        acc = m.group(1)
        n_rows += 1
        accessions.add(acc)

        values = {}
        for col, gnames in fused.items():
            pos = fused_at(col)
            cell = cells[pos]
            parts = split_value(cell, len(gnames))
            if parts is None:
                sys.exit(f"error: cannot split fused value {cell!r} at {acc} "
                         f"({'+'.join(gnames)})")
            if cell == ".":
                warnings += 1
            for g, v in zip(gnames, parts):
                values[g] = v

        for c in range(2, len(header)):
            if c in fused:
                continue
            values[header[c]] = cells[fused_at(c)]
        values.pop("NUM_FOUND", None)

        for g, v in values.items():
            if v == ".":
                continue
            per_gene_genomes[g].add(acc)
            out_lines.append(f"{acc}\t{g}\t{v.count(';') + 1}\t{norm_ident(v)}\t{args.db}")
            n_out += 1

    print(f"parsed {n_rows:,} rows -> {n_out:,} long rows, "
          f"{len(accessions):,} accessions, {len(per_gene_genomes)} genes "
          f"present, {warnings} fused-absent pair(s)")

    if args.check_freq:
        with open_any(args.check_freq) as f:
            rows = list(csv.reader(f, delimiter="\t"))
        gi = rows[0].index("gene")
        ni = rows[0].index("num_genomes")
        old = {r[gi].strip(): int(r[ni]) for r in rows[1:] if r and r[gi].strip()}
        mism = []
        for g, s in per_gene_genomes.items():
            if g not in old:
                mism.append(f"  {g}: melted={len(s)} NOT in old freq table")
            elif old[g] != len(s):
                mism.append(f"  {g}: melted={len(s)} vs freq={old[g]}")
        for g, n in old.items():
            if g not in per_gene_genomes and n > 0:
                mism.append(f"  {g}: freq={n} but 0 in melted data")
        if mism:
            print(f"VALIDATION FAILED: {len(mism)} gene count mismatch(es):")
            print("\n".join(mism[:40]))
            sys.exit(1)
        print(f"VALIDATION PASSED: all {len(old)} freq-table gene counts "
              f"reproduced exactly")

    if args.freq_out:
        total = len(accessions)
        flines = ["gene\tdatabase\tnum_genomes\tprevalence_pct\tnum_occurrences"]
        for c in gene_cols:
            for g in split_needle(c, vocab):
                n = len(per_gene_genomes.get(g, ()))
                if n == 0:
                    continue
                flines.append(f"{g}\t{args.db}\t{n}\t{round(n / total * 100, 2)}\t{n}")

    if args.write:
        opener = gzip.open if str(args.out).endswith(".gz") else open
        with opener(args.out, "wt", encoding="utf-8", newline="") as fo:
            fo.write("accession\tgene\tnum_hits\tidentities\tdatabase\n")
            fo.write("\n".join(out_lines) + "\n")
        if args.freq_out:
            with open(args.freq_out, "w", encoding="utf-8") as fo:
                fo.write("\n".join(flines) + "\n")
        print(f"wrote {args.out} ({n_out:,} rows)")
        if args.freq_out:
            print(f"wrote {args.freq_out}")
    else:
        print("dry run: nothing written (add --write)")


if __name__ == "__main__":
    main()
