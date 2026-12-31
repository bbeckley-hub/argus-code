#!/bin/bash
set -e
cd ~/eclipse/merged

gens=(
    generate_index
    generate_mlst
    generate_phylogroup
    generate_serotype
    generate_chtyper
    generate_master
    generate_gene_page
    generate_statistics
    generate_geography
    generate_lineages
    generate_downloads
    generate_about
)

for gen in "${gens[@]}"; do
    echo "▶ $gen"
    python3 "$gen.py" 2>&1 | tail -2
    echo
done

echo "✅ All pages regenerated"
