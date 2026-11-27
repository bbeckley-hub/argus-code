#!/bin/bash
# finalize_batch.sh — extract a harvested batch into ~/saurus/batches/<name>/
# and re-suffix accessions with .fna (REQUIRED: gca_drop.txt keys and
# 01_merge_modules.sh assume the .fna-suffixed batch convention).
# Idempotent; safe to re-run.
# Usage: bash finalize_batch.sh <archive.tar.gz> <batch_name>
set -euo pipefail
[ "$#" -eq 2 ] || { echo "usage: bash finalize_batch.sh <archive.tar.gz> <batch_name>" >&2; exit 1; }
ARCHIVE="$1"; BATCH="$2"
DEST="$HOME/saurus/batches/$BATCH"
mkdir -p "$DEST"
tar -xzf "$ARCHIVE" -C "$DEST"
for tsv in "$DEST"/*.tsv; do
    awk -F'\t' 'BEGIN{OFS="\t"}
        NR==1 { print; next }
        {
            if (match($1, /^GC[AF]_[0-9]+\.[0-9]+/))
                $1 = substr($1, 1, RLENGTH) ".fna"
            print
        }' "$tsv" > "$tsv.tmp" && mv "$tsv.tmp" "$tsv"
done
echo "OK $BATCH finalized:"
wc -l "$DEST"/*.tsv
