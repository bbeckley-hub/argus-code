# batches/ — raw StaphScope summary seeds

Fourteen checkpoint batches (batch_10K ... batch_140K, 10,000 accessions
each, last one partial) covering the 134,160 typed genomes. Shipped as
`.tsv.gz`; `scripts/restore_seeds.sh` decompresses them for re-merging.

## Contract

Each batch directory holds the StaphScope 2.1.0 per-module summaries
produced by one HPC run:

    agr_summary.tsv
    mlst_summary.tsv
    spa_summary.tsv
    staphscope_capsule_summary.tsv
    staphscope_sccmec_cge_summary.tsv
    staphscope_sccmec_rpet_summary.tsv

Accessions in column 1 are `.fna`-suffixed (e.g. GCF_014061235.1.fna) —
this is mandatory: `scripts/01_merge_modules.sh` strips the suffix while
merging, and its `gca_drop.txt` keys must match the suffixed form.
batch_140K ships no spa_summary.tsv; its spa calls were recovered in a
separate post-run retry and spa_all.tsv is still complete at 134,160 rows.

## Never commit

Raw fastas, result trees, tarballs (*.tar.gz), retry directories, docx.
Only the six summary TSVs per batch (here as .tsv.gz) belong here.

## Re-merge

Merging needs ALL batches (dedup is exact-string, first-seen-wins in
glob-alphabetical batch order; GCF wins over GCA after version-stripping):

    bash scripts/restore_seeds.sh
    bash scripts/01_merge_modules.sh

Verified totals after merge: 134,160 / 134,160 unique / 0 cross-prefix
duplicates for every module.
