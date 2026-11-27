# batches/ — raw StaphScope batch summaries (NOT published)

This directory is **documentation-only** in the source release. None of its
data files are published: everything here is regenerated from NCBI + HPC
runs, and the release must not contain submission materials.

## What a working batches/ directory contains

One directory per 10K chunk of the accession manifest:

    batch_10K/ ... batch_140K/      (14 batches for the 134,273-accession manifest)

Each batch directory holds the six StaphScope module summaries consumed by
`scripts/01_merge_modules.sh` (exact filenames required):

    mlst_summary.tsv
    spa_summary.tsv
    staphscope_sccmec_cge_summary.tsv
    staphscope_sccmec_rpet_summary.tsv
    staphscope_capsule_summary.tsv
    agr_summary.tsv

plus optional `.html`/`.json` siblings and `staphscope_run.log`.
Accessions in column 1 are `.fna`-suffixed (`GC[AF]_XXXXXXXX.N.fna`) —
`HPC_scripts/finalize_batch.sh` enforces this; `01_merge_modules.sh` strips
the suffix and relies on it for `gca_drop.txt` matching.

## How this directory is populated

1. HPC: `HPC_scripts/split_accessions.sh` → `download_all.sh` →
   `submit_all_batches.sh` (see `../HPC_scripts/README.md`)
2. HPC: `harvest_batch.sh <batch>/results <batch>` → tarball
3. Workstation: `finalize_batch.sh <tarball> <batch>` (extract + `.fna`
   re-suffix + verify)

## What must NEVER be committed here

- submission/review materials (`*.docx`, cover letters, point-by-point
  responses, manuscript drafts)
- result archives and retry trees (`results_*.tar.gz`, `results_*/`,
  `*_mlst_only.tar.gz`, `merged_clean_*.tar.gz`)
- stray partial batches (e.g. a lone `spa_summary.tsv` from an aborted run)
- anything without one of the six summary filenames above

## Known-correct totals after a full merge

Across all 14 batches, `01_merge_modules.sh` must yield **134,160 rows,
134,160 unique accessions, 0 cross-prefix duplicates** for each of the six
modules. Any other number means a batch is missing, partial, or skipped the
`.fna` re-suffix.
