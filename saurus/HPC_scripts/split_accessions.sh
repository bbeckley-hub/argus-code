#!/bin/bash
# split_accessions.sh — chunk an accession list for NCBI datasets downloads.
#
# Usage:
#   bash split_accessions.sh [chunk_size] [accessions_file]
#     chunk_size       accessions per batch   (default: 10000)
#     accessions_file  input list             (default: accessions.txt)
#
# Writes batch_<label>_accessions.txt to the CURRENT directory with
# cumulative labels matching the SAURUS batches/ convention
# (10K, 20K, ... 140K for 134,273 accessions at 10,000/chunk).
# Blank lines and # comments are removed before splitting.
set -euo pipefail

CHUNK="${1:-10000}"
IN="${2:-accessions.txt}"

[ -f "$IN" ] || { echo "ERROR: input not found: $IN" >&2; exit 1; }
case "$CHUNK" in ''|*[!0-9]*) echo "ERROR: chunk size must be a positive integer" >&2; exit 1;; esac

tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT

grep -v '^[[:space:]]*#' "$IN" | grep . > "$tmpdir/clean.txt" || true
total=$(wc -l < "$tmpdir/clean.txt")
[ "$total" -gt 0 ] || { echo "ERROR: no accessions in $IN" >&2; exit 1; }

echo "accessions: $total   chunk size: $CHUNK"

split -l "$CHUNK" -d -a 3 "$tmpdir/clean.txt" "$tmpdir/chunk_"

n=0
for f in "$tmpdir"/chunk_*; do
    n=$((n + 1))
    label="$(( (n * CHUNK + 999) / 1000 ))K"
    out="batch_${label}_accessions.txt"
    mv "$f" "$out"
    printf '  %s  (%s accessions)\n' "$out" "$(wc -l < "$out")"
done

echo "OK: $n batch accession file(s) written to $(pwd)"
