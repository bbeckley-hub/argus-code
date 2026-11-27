# merged/ — pipeline state and site generators

The working heart of SAURUS. Large files ship as `.gz` seeds plus the
Python generators; `scripts/restore_seeds.sh` decompresses the seeds
into the plain files the pipeline expects.

## 1. Restore first

    bash scripts/restore_seeds.sh

Plain forms are git-ignored; the `.gz` seeds are tracked. Re-running is safe.

## 2. Static inputs — never regenerate

| File | What it is |
|---|---|
| `sa_table_amr.txt.gz` / `sa_table_vfdb.txt.gz` / `sa_table_plasmid.txt.gz` | Shelenkov et al. (2025) wide per-genome gene tables, keyed by GCA accession. Static forever — the gene layer is rebuilt from these, never re-derived. |
| `sa_table_summary.txt.gz` | Shelenkov table summary. |
| `gca_drop.txt` | Accessions dropped during merging. Keys are `.fna`-suffixed — see scripts/README.md. |
| `cc.txt` | Shelenkov CC/ST reference (17,972 lines). |
| `staphscope_lineage_db.py` | 50-CC lineage reference database. |

## 3. Merged typing tables (regenerable from batches/)

| File | Data rows |
|---|---|
| `mrsa_all.tsv.gz` | 134,273 (134,160 typed + 113 metadata-only), 20 columns |
| `mlst_all.tsv.gz`, `spa_all.tsv.gz`, `sccmec_cge_all.tsv.gz`, `sccmec_rpet_all.tsv.gz`, `capsule_all.tsv.gz`, `agr_all.tsv.gz` | 134,160 each |

`mrsa_all.tsv` is the CLI master table: built by saurus-cli's
`build_master_tsv.py` (v0.4.0) and copied back here for packaging —
it is not produced inside this repo. All six typing modules have
134,160 unique accessions and zero cross-prefix duplicates.

## 4. Gene tables (v1.1.0 curated — built by scripts/curate_gene_tables.py)

| Table | Data rows | Genomes | Genes |
|---|---|---|---|
| `amr_all.tsv.gz` | 351,692 | 90,264 | 174 |
| `vfdb_all.tsv.gz` | 1,136,550 | 98,948 | 26 |
| `plasmid_all.tsv.gz` | 224,924 | 86,299 | 177 |

Freq tables (`*_gene_freq.tsv.gz`): 174/26/177 genes. Their denominators
are the PRE-curation module counts (98,948/90,264/86,299 annotated
genomes). Line-count checkpoints including header: 351,693 / 1,136,551 /
224,925 and 175/27/178.

## 5. Metadata

`metadata.tsv.gz` — 134,184 rows (superset of the typed set; 113
metadata-only accessions). Built by the metadata lane
(scripts/fetch_biosample_meta.py -> merged/reparse_metadata.py ->
merged/fetch_sra_accessions.py).

## 6. Site generators (run in this order via scripts/gen_all.sh)

Typing pages: generate_mlst, generate_spa, generate_sccmec,
generate_capsule, generate_agr, generate_mrsa.
Gene pages: generate_gene_page (--db all).
Supporting pages: generate_statistics, generate_geography,
generate_trends, generate_compare + build_compare_data,
generate_lineages + analyze_lineages, generate_downloads,
generate_manual, generate_about, generate_index.
fix_nav.py runs LAST (18-link authoritative nav) — from docs/, not merged/.

Support: saurus_common.py (shared loaders/constants),
install_mrsa.py, merge_ncbi_update.py, build_metadata_full.py.

## 7. Verified checkpoints

Landing page: 134,160 genomes; MRSA 80,220 (consensus) / 80,224
(SCCmec page); 2,738 STs; 4,873 spa types; gene chips 83 AMR / 36
virulence / 92 plasmid; gene-page samples indexed 90,264/98,948/86,299;
downloads 351,692/1,136,550/224,924; SRA 22,322 (16.6%).
