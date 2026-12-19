#!/bin/bash
# download_batch.sh — download the FASTA genomes for ONE batch with the
# NCBI datasets CLI, laid out as <batch>/fasta/<accession>.fna.
#
# Usage:
#   bash download_batch.sh <batch_name> <accessions_file>
#     e.g. bash download_batch.sh batch_10K batch_10K_accessions.txt
#
# Behaviour:
#   - skips if <batch>/fasta/ already holds exactly the expected number of
#     .fna files (resumable)
#   - datasets zip unpacked to a staging dir, *_genomic.fna renamed to
#     <accession>.fna, staging + zip removed on success
#   - writes <batch>/missing.txt for accessions with no genome; the batch
#     is NOT counted complete while any are missing — if accessions are
#     permanently unavailable, remove them from the accession file and rerun
#   - override the binary:  DATASETS_CMD=/full/path/datasets
set -euo pipefail

BATCH="${1:?usage: bash download_batch.sh <batch_name> <accessions_file>}"
ACC_FILE="${2:?usage: bash download_batch.sh <batch_name> <accessions_file>}"
DATASETS_CMD="${DATASETS_CMD:-datasets}"

[ -f "$ACC_FILE" ] || { echo "ERROR: accession file not found: $ACC_FILE" >&2; exit 1; }
command -v "$DATASETS_CMD" >/dev/null 2>&1 || {
    echo "ERROR: '$DATASETS_CMD' not on PATH (install the NCBI datasets CLI or set DATASETS_CMD)" >&2; exit 1; }
command -v unzip >/dev/null 2>&1 || { echo "ERROR: unzip not found" >&2; exit 1; }

expected=$(grep -c . "$ACC_FILE")
fasta_dir="$BATCH/fasta"

have=0
[ -d "$fasta_dir" ] && have=$(find "$fasta_dir" -maxdepth 1 -name '*.fna' | wc -l)
if [ "$expected" -gt 0 ] && [ "$have" -eq "$expected" ]; then
    echo "[$BATCH] already complete: $have/$expected genomes — skipping"
    exit 0
fi

echo "[$BATCH] downloading $expected genomes -> $fasta_dir/"
mkdir -p "$fasta_dir"

zip_file="${BATCH}_datasets.zip"
staging="${BATCH}_datasets_staging"
rm -f "$zip_file"
rm -rf "$staging"

"$DATASETS_CMD" download genome accession \
    --inputfile "$ACC_FILE" \
    --include genome \
    --filename "$zip_file"

mkdir -p "$staging"
unzip -q -o "$zip_file" -d "$staging"

while IFS= read -r f; do
    acc_dir=$(basename "$(dirname "$f")")
    dest="$fasta_dir/${acc_dir}.fna"
    [ -f "$dest" ] || cp "$f" "$dest"
done < <(find "$staging" -type f -name '*_genomic.fna')

rm -rf "$staging" "$zip_file"

have=$(find "$fasta_dir" -maxdepth 1 -name '*.fna' | wc -l)
ls "$fasta_dir" | sed 's/\.fna$//' | sort > "$fasta_dir/.have.txt"
sort "$ACC_FILE" > "$fasta_dir/.want.txt"
comm -23 "$fasta_dir/.want.txt" "$fasta_dir/.have.txt" > "$BATCH/missing.txt" || true
rm -f "$fasta_dir/.have.txt" "$fasta_dir/.want.txt"
missing=$(wc -l < "$BATCH/missing.txt")

if [ "$missing" -eq 0 ]; then
    echo "[$BATCH] complete: $have/$expected genomes"
    touch "$BATCH/.download_ok"
else
    echo "[$BATCH] INCOMPLETE: $have/$expected genomes, $missing missing (see $BATCH/missing.txt)" >&2
    exit 1
fi
