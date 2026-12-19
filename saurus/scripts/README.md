# scripts/ — the pipeline, in order

Run everything from the repo root unless noted. Restore seeds first if
this is a fresh clone:

    bash scripts/restore_seeds.sh

## Main chain (locked order)

    1. 01_merge_modules.sh     batches/* -> merged/*_all.tsv
                               exact-string dedup, first-seen-wins in
                               glob-alphabetical batch order; GCF wins
                               over GCA after version-stripping;
                               gca_drop.txt keys are .fna-suffixed
                               (checkpoint: every module 134,160 rows)
    2. gen_all.sh              all site generators, then fix_nav.py
                               LAST (18-link nav) — nav fixer runs from
                               docs/, not the repo root
    3. Regenerate_gzipped.sh   merged/ TSVs -> docs/data/*.gz
    4. rebuild_bulk_zip.sh     docs/data/saurus_data_all.zip

One-call orchestrator: `Regenerate_all.sh <merged-dir>` (runs 2-4 with
set -euo pipefail).

## Gene chain (static inputs -> v1.1.0 tables)

    rebuild_gene_long_table.py   sa_table_*.txt -> *_all.tsv long format;
                                 fused-column repair; dry-run default;
                                 --check-freq gate exits 1 on mismatch
    curate_gene_tables.py        -> 174 AMR / 26 VFDB / 177 plasmid
                                 curated tables + freq; dry-run default;
                                 freq denominators are PRE-curation counts

## Metadata lane (separate from typing)

    scripts/fetch_biosample_meta.py    BioSample metadata -> raw dump
    merged/reparse_metadata.py         -> clean metadata.tsv
    merged/fetch_sra_accessions.py     --resume --rewrite-metadata
    (the phase 2/3 scripts live in merged/ in this repo; identical
    copies run on the HPC)

## Failure -> which generator to rerun

| Symptom | Fix |
|---|---|
| Wrong count on landing page | generate_index.py |
| A typing page stale | its generate_*.py, then fix_nav.py |
| Gene page chips incomplete | generate_gene_page.py --db all (vocabulary auto-derives from freq tables; zero unmatched expected) |
| Downloads page numbers stale | generate_downloads.py |
| Geography/trends/compare stale | their generators (metadata.tsv first) |
| Any nav link wrong | cd docs && python3 ../merged/fix_nav.py |

Legacy helpers (add_timestamp.py, finish_index.py, fix_mlst_export.py,
fix_nav_downloads.py, patch_mrsa*.py, run_fasta.sh) are NOT part of this
release.
