#!/bin/bash
# submit_all_batches.sh — qsub run_batch.pbs for every downloaded batch, in
# numeric order, with a concurrency cap. Resumable: batches already typed
# (results/Staphscope_final_report present) or not fully downloaded are
# skipped, so it is safe to rerun.
#
# Launch (nohup):
#   mkdir -p logs
#   nohup bash /path/to/HPC_scripts/submit_all_batches.sh > logs/submit_all.log 2>&1 &
#   disown
#
# Concurrency: MAX_RUNNING=3 bash submit_all_batches.sh   (default 2)
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKDIR="${WORKDIR:-/home/bbeckley/Brown/s_aureus_10k}"
PBS_SCRIPT="$SCRIPT_DIR/run_batch.pbs"
MAX_RUNNING="${MAX_RUNNING:-2}"

cd "$WORKDIR" || exit 1
mkdir -p logs
touch logs/.pbs_jobids

n_running() {
    qstat -u "$USER" 2>/dev/null | grep -Ec ' [QRH] ' || true
}

mapfile -t batches < <(ls batch_*_accessions.txt 2>/dev/null | \
    sed 's/^batch_\([0-9]*\)K_accessions\.txt$/\1 \0/' | sort -n | awk '{print $2}')

if [ "${#batches[@]}" -eq 0 ]; then
    echo "ERROR: no batch_*_accessions.txt in $WORKDIR — run split_accessions.sh first" >&2
    exit 1
fi

echo "=== SAURUS batch submission: ${#batches[@]} candidate(s), MAX_RUNNING=$MAX_RUNNING ==="

submitted=0
for acc_file in "${batches[@]}"; do
    batch="${acc_file%_accessions.txt}"

    expect=$(grep -c . "$acc_file")
    have=0
    [ -d "$batch/fasta" ] && have=$(find "$batch/fasta" -maxdepth 1 -name '*.fna' | wc -l)
    if [ "$have" -ne "$expect" ]; then
        printf '  %-14s SKIP (download incomplete: %d/%d)\n' "$batch" "$have" "$expect"
        continue
    fi
    if [ -d "$batch/results/Staphscope_final_report" ]; then
        printf '  %-14s SKIP (already typed)\n' "$batch"
        continue
    fi

    while [ "$(n_running)" -ge "$MAX_RUNNING" ]; do
        sleep 60
    done

    short="${batch#batch_}"
    jid=$(qsub -N "ss_${short}" -v BATCH="$batch" \
              -o "logs/${batch}.pbs.log" "$PBS_SCRIPT")
    echo "$jid" >> logs/.pbs_jobids
    printf '  %-14s SUBMITTED %s\n' "$batch" "$jid"
    submitted=$((submitted + 1))
    sleep 2
done

echo ""
echo "=== Summary ($(date '+%F %T')) ==="
echo "  submitted this run: $submitted"
echo "  job ids recorded in logs/.pbs_jobids"
echo "  monitor:  qstat -u $USER"
echo "  per-batch logs: $WORKDIR/logs/<batch>.pbs.log"
echo "  when a batch finishes: bash harvest_batch.sh <batch>/results <batch>"
