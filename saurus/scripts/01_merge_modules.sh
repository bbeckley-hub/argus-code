#!/bin/bash
set -euo pipefail

ROOT="$HOME/saurus"
BATCH_DIR="$ROOT/batches"
OUT="$ROOT/merged"
DROP_LIST="$OUT/gca_drop.txt"
mkdir -p "$OUT"

declare -A FILENAME=(
    [mlst]="mlst_summary.tsv"
    [spa]="spa_summary.tsv"
    [sccmec_cge]="staphscope_sccmec_cge_summary.tsv"
    [sccmec_rpet]="staphscope_sccmec_rpet_summary.tsv"
    [capsule]="staphscope_capsule_summary.tsv"
    [agr]="agr_summary.tsv"
)
declare -A SAMPLE_COL=(
    [mlst]="Sample"
    [spa]="Sample"
    [sccmec_cge]="Sample_Name"
    [sccmec_rpet]="sample"
    [capsule]="sample"
    [agr]="Sample"
)

for module in mlst spa sccmec_cge sccmec_rpet capsule agr; do
    fname="${FILENAME[$module]}"
    scol="${SAMPLE_COL[$module]}"
    out="$OUT/${module}_all.tsv"

    echo "=== $module → $out ==="

    {
        first=1
        for batch in "$BATCH_DIR"/batch_*/; do
            f="$batch/$fname"
            [ -f "$f" ] || continue

            if [ "$first" -eq 1 ]; then
                head -n 1 "$f" | awk -F'\t' -v OFS='\t' -v scol="$scol" '
                    {
                        NF = (NF>0 && $NF=="") ? NF-1 : NF
                        for (i=1;i<=NF;i++) if ($i==scol) $i="accession"
                        print
                    }'
                first=0
            fi

            tail -n +2 "$f" | awk -F'\t' -v OFS='\t' -v scol="$scol" '
                {
                    NF = (NF>0 && $NF=="") ? NF-1 : NF
                    for (i=1;i<=NF;i++) {
                        if ($i==scol) gsub(/\.fna$/, "", $i)
                    }
                    print
                }'
        done
    } | awk -F'\t' -v OFS='\t' -v drop="$DROP_LIST" '
        # header -> print, remember for END reorder
        FNR==1 { header=$0; next }
        # load drop list (version drifts) on first data row
        drop_loaded==0 && drop != "" {
            while ((getline l < drop) > 0) d[l]=1
            close(drop)
            drop_loaded=1
        }
        {
            # drop list applies to .fna-suffixed keys
            if ($1 in d) next
            # cross-batch exact-string dedup
            if (seen[$1]++) next
            # buffer for cross-prefix pass
            line[NR]=$0
            acc=$1; sub(/\.fna$/,"",acc)
            split(acc,a,"_"); split(a[2],v,".")
            base=v[1]
            if (a[1]=="GCF") gcf_base[base]=1
            else if (a[1]=="GCA") gca_base[base]=1
        }
        END{
            print header
            for (i=2; i<=NR; i++) {
                if (!(i in line)) continue
                split(line[i], f, "\t"); acc=f[1]
                sub(/\.fna$/,"",acc)
                split(acc,a,"_"); split(a[2],v,"."); base=v[1]
                # drop GCA rows when the same base exists as GCF
                if (a[1]=="GCA" && (base in gcf_base)) continue
                print line[i]
            }
        }
    ' > "$out"

    rows=$(tail -n +2 "$out" | wc -l)
    uniq=$(tail -n +2 "$out" | cut -f1 | sort -u | wc -l)
    cross=$(awk -F'\t' '
        { acc=$1; sub(/\.fna$/,"",acc); split(acc,a,"_"); split(a[2],v,".")
          base=v[1]
          if (a[1]=="GCF") g[base]=1; else if (a[1]=="GCA") c[base]=1 }
        END{ n=0; for (b in g) if (b in c) n++; print n }' "$out")
    echo "  data rows:         $rows"
    echo "  unique accessions: $uniq"
    echo "  cross-prefix dups: $cross"
    echo
done

echo "Done. Files in $OUT:"
ls -lh "$OUT"/*_all.tsv
