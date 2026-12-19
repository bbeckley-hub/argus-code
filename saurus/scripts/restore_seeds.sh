#!/bin/bash
cd "$(dirname "$0")/../merged" && gunzip -kf *.tsv.gz *.txt.gz
cd ../batches
for f in batch_*/*.tsv.gz; do gunzip -kf "$f"; done
echo "Seeds restored. Next: bash scripts/Regenerate_all.sh $PWD/../merged"
