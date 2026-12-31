#!/bin/bash
set -euo pipefail

ROOT="$HOME/eclipse"
BATCH_DIR="$ROOT/batches"
OUT="$ROOT/merged"
mkdir -p "$OUT"

declare -A FILENAME=(
    [mlst]="mlst_summary.tsv"
    [phylogroup]="phylogrouping_results.tsv"
    [serotype]="serotype_analysis_report.tsv"
    [chtyper]="chtyper_results.tsv"
    [amrfinder]="ecoli_amrfinder_summary.tsv"
    [mutation]="mutation_summary.tsv"
    [vfdb]="ecoli_vfdb_abricate_summary.tsv"
    [plasmidfinder]="ecoli_plasmidfinder_abricate_summary.tsv"
)

declare -A SAMPLE_COL=(
    [mlst]="Sample"
    [phylogroup]="Sample_ID"
    [serotype]="Sample_ID"
    [chtyper]="Sample_ID"
    [amrfinder]="Genome"
    [mutation]="genome"
    [vfdb]="file"
    [plasmidfinder]="file"
)

for module in mlst phylogroup serotype chtyper amrfinder mutation vfdb plasmidfinder; do
    fname="${FILENAME[$module]}"
    scol="${SAMPLE_COL[$module]}"
    out="$OUT/${module}_all.tsv"
    echo "=== $module → $out ==="
    : > "$out"
    first=1
    for batch in "$BATCH_DIR"/batch_*/; do
        f="$batch/$fname"
        [ -f "$f" ] || continue
        if [ "$first" -eq 1 ]; then
            head -n 1 "$f" | awk -F'\t' -v OFS='\t' -v scol="$scol" '
                { NF = (NF>0 && $NF=="") ? NF-1 : NF
                  for (i=1;i<=NF;i++) if ($i==scol) $i="accession"
                  print }'
            first=0
        fi
        tail -n +2 "$f" | awk -F'\t' -v OFS='\t' -v scol="$scol" '
            { NF = (NF>0 && $NF=="") ? NF-1 : NF
              for (i=1;i<=NF;i++) if ($i==scol) gsub(/\.fna$/, "", $i)
              print }'
    done >> "$out"
    echo "  rows: $(wc -l < "$out")"
    echo
done
ls -lh "$OUT"/*_all.tsv
