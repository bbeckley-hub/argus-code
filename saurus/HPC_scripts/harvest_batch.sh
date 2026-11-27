#!/bin/bash
# harvest_batch.sh — collect *summary*.tsv files from a StaphScope results
# tree into a tarball for transfer to the workstation.
# Usage: bash harvest_batch.sh <results_dir> <batch_name>
#   e.g. bash harvest_batch.sh results_100K batch_100K
set -euo pipefail
[ "$#" -eq 2 ] || { echo "usage: bash harvest_batch.sh <results_dir> <batch_name>" >&2; exit 1; }
RESULTS_DIR="$1"; BATCH="$2"
STAGE="${BATCH}_summaries"
rm -rf "$STAGE"; mkdir -p "$STAGE"
find "$RESULTS_DIR" -maxdepth 3 -type f -name "*summary*.tsv" -exec cp {} "$STAGE"/ \;
echo "Harvested into $STAGE:"
ls -lh "$STAGE"
tar -czf "${STAGE}.tar.gz" -C "$STAGE" .
echo "OK ${STAGE}.tar.gz"
echo "Transfer: scp -P 8222 ${STAGE}.tar.gz <workstation>:~/saurus/batches/"
echo "Then on the workstation: bash finalize_batch.sh ${STAGE}.tar.gz $BATCH"
