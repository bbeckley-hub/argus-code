#!/bin/bash
# download_all.sh — download every batch_*_accessions.txt chunk, in numeric
# order, from the CURRENT directory. Resumable: completed batches skip.
#
# Launch (nohup):
#   mkdir -p logs
#   nohup bash /path/to/HPC_scripts/download_all.sh > logs/download_all.log 2>&1 &
#   disown
#   sleep 5 && pgrep -af download_all && tail -15 logs/download_all.log
#
# Resume after an interruption by running the same command again.
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

mapfile -t batches < <(ls batch_*_accessions.txt 2>/dev/null | \
    sed 's/^batch_\([0-9]*\)K_accessions\.txt$/\1 \0/' | sort -n | awk '{print $2}')

if [ "${#batches[@]}" -eq 0 ]; then
    echo "ERROR: no batch_*_accessions.txt in $(pwd) — run split_accessions.sh first" >&2
    exit 1
fi

echo "=== SAURUS batch download: ${#batches[@]} batch(es) in $(pwd) ==="
failed=0
for acc_file in "${batches[@]}"; do
    batch="${acc_file%_accessions.txt}"
    echo ""
    echo "── $batch ($(date '+%F %T')) ─────────────────────────────"
    if ! bash "$SCRIPT_DIR/download_batch.sh" "$batch" "$acc_file"; then
        failed=$((failed + 1))
        echo "[$batch] FAILED — continuing with remaining batches" >&2
    fi
done

echo ""
echo "=== Download summary ($(date '+%F %T')) ==="
total_have=0
total_expect=0
for acc_file in "${batches[@]}"; do
    batch="${acc_file%_accessions.txt}"
    expect=$(grep -c . "$acc_file")
    have=0
    [ -d "$batch/fasta" ] && have=$(find "$batch/fasta" -maxdepth 1 -name '*.fna' | wc -l)
    state="OK"
    [ "$have" -eq "$expect" ] || state="INCOMPLETE"
    printf '  %-14s %6d / %6d  %s\n' "$batch" "$have" "$expect" "$state"
    total_have=$((total_have + have))
    total_expect=$((total_expect + expect))
done
printf '  %-14s %6d / %6d\n' "TOTAL" "$total_have" "$total_expect"
[ "$failed" -eq 0 ] || echo "NOTE: $failed batch(es) failed — rerun this script to resume."
