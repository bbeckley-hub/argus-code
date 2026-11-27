# scripts/ — SAURUS local pipeline

Everything between "batch summaries arrived from the HPC" and "the website
and bulk zip are rebuilt". Run from the repository root unless a command
says otherwise. Generators themselves live in `merged/` (the runtime
directory — see `../merged/README.md`); this directory holds the pipeline
drivers and the gene-table rebuild chain.

---

## Contents

| File | Ships? | Role |
|---|---|---|
| `01_merge_modules.sh` | yes | batches/ → `merged/*_all.tsv` (six typing modules) |
| `gen_all.sh` | yes | one-line wrapper → `Regenerate_all.sh ~/saurus/merged` |
| `Regenerate_all.sh` | yes | full site regeneration orchestrator (see step order below) |
| `Regenerate_gzipped.sh` | yes | `merged/*.tsv` → `docs/data/*.gz` (the shipped-data boundary) |
| `rebuild_bulk_zip.sh` | yes | `generate_downloads.py` → `docs/downloads.html` + `saurus_data_all.zip` |
| `rebuild_gene_long_table.py` | yes | Shelenkov wide tables → long gene tables (fused-column repair) |
| `curate_gene_tables.py` | yes | peer-review curation → the 174/26/177 gene panels (shared with saurus-cli) |
| `fetch_biosample_meta.py` | yes | metadata lane phase 1: NCBI BioSample cache (jsonl, resumable) |
| `reparse_metadata.py` | yes | metadata lane phase 2: cache → `metadata.tsv` |
| `fetch_sra_accessions.py` | yes | metadata lane phase 3: BioProject-batched SRA runs → `sra_run`/`sra_experiment` |
| `fix_nav.py` | yes | canonical 18-link nav rewriter (runs LAST, post-render) |
| `run_fasta.sh` | review | internal; retained for reference only |

Legacy helpers (`cname.txt`, `git_m.sh`, `gzip.sh`, `mv.sh`,
`patch_mrsa.py`, `patch_mrsa_fix.py`, `fix_nav.py.broken.v01`,
`__pycache__/`) are retained for reference; prune before release.

---

## The pipeline, in order

### 0. Prerequisites

- `python3` (generators use only the standard library except
  `curate_gene_tables.py`, which needs pandas)
- `bash` with awk
- `merged/` populated with the seed inputs listed in `../merged/README.md`
- `batches/batch_10K/ ... batch_140K/` finalized per `../batches/README.md`

### 1. Merge the batch summaries

    bash scripts/01_merge_modules.sh

**Verified checkpoint — for EACH of the six modules:**

    data rows:         134160
    unique accessions: 134160
    cross-prefix dups: 0

The script renames the six different sample columns to `accession`, strips
`.fna`, dedups exact strings cross-batch (first-seen wins, batches visited
in glob-alphabetical order), drops rows whose `.fna`-suffixed accession is
in `merged/gca_drop.txt` (version drift), and enforces GCF-over-GCA by
version-stripped base accession.

### 2. Regenerate the entire site

    bash scripts/gen_all.sh

`Regenerate_all.sh` step order (any failure aborts everything):

    required-TSV gate → metadata.tsv.gz refresh → analyze_lineages.py
    → 6 typing pages → gene pages → statistics → geography → trends
    → compare → index/about/lineages/downloads/manual → fix_nav.py (LAST)

`fix_nav.py` also has a standalone check mode:
`python3 scripts/fix_nav.py ~/saurus/docs --check`

### 3. Publish the data boundary

    bash scripts/Regenerate_gzipped.sh

Copies 14 files from `merged/` to `docs/data/*.gz`. These gzips are what
the website and the CLI serve — this step is the merged→shipped boundary.

### 4. Rebuild the downloads page and bulk zip

    bash scripts/rebuild_bulk_zip.sh

**Verified checkpoint on `docs/downloads.html`:**

    mrsa_all.tsv        134,273 rows    (packaging seed from saurus-cli)
    mlst/spa/sccmec×2/capsule/agr   134,160 rows each
    metadata.tsv        134,184 rows
    amr_all.tsv         351,692 rows    amr_gene_freq.tsv    174 rows
    vfdb_all.tsv      1,136,551 rows    vfdb_gene_freq.tsv    26 rows
    plasmid_all.tsv     224,924 rows    plasmid_gene_freq.tsv 177 rows
    16 files, saurus_data_all.zip rebuilt

Gene pages must index **98,948 (VFDB) / 90,264 (AMR) / 86,299 (plasmid)**
samples. If you ever see `vfdb_all.tsv 1,048,575 rows` (the Excel
1,048,576-line cap) or `13,978 / 90,202 / 83,921` sample indexes, the
stale pre-v1.1.0 gene tables have crept back — see the next section.

---

## The gene layer: rebuild chain

The gene tables are the only part of the pipeline with an external
ancestor. They are reproducible from static inputs:

    merged/sa_table_amr.txt      Shelenkov et al. (2025) wide AMR table
    merged/sa_table_vfdb.txt     Shelenkov et al. (2025) wide VFDB table
    merged/sa_table_plasmid.txt  Shelenkov et al. (2025) wide plasmid table

These are **static forever** — never regenerate or edit them.

Rebuild (dry run first; `--check-freq` is the QA gate — it exits 1 unless
every gene's genome count reproduces the reference freq table exactly):

    cd ~/saurus/merged
    python3 ../scripts/rebuild_gene_long_table.py \
        --table sa_table_amr.txt --db AMR \
        --vocab amr_gene_freq.tsv --check-freq amr_gene_freq.tsv \
        --out amr_all.tsv --freq-out amr_gene_freq.tsv --write
    # repeat with --table sa_table_vfdb.txt --db VFDB ...
    # repeat with --table sa_table_plasmid.txt --db Plasmid ...

Then curate (peer-review decisions; denominators in the freq tables are the
PRE-curation module-annotated genome counts):

    python3 ../scripts/curate_gene_tables.py --data-dir ~/saurus-cli/data \
        --out ~/saurus/merged --write

Correct v1.1.0 results: **vfdb 1,136,551 rows / 98,948 genomes / 26 genes ·
amr 351,692 / 90,264 / 174 · plasmid 224,924 / 86,299 / 177.** After any
gene rebuild, always rerun steps 2–4.

---

## The metadata lane (usually only when the genome set changes)

Runs on the HPC from the scripts shipped in `HPC_scripts/`-adjacent copies
(see `../HPC_scripts/README.md` for the typing lane; these three are the
metadata lane):

    python3 fetch_biosample_meta.py          # BioSample JSONL cache, resumable
    python3 reparse_metadata.py              # cache → 15-col metadata.tsv
    python3 fetch_sra_accessions.py --resume --rewrite-metadata
                                             # SRA runs per BioProject →
                                             # sra_run + sra_experiment columns

Output `metadata.tsv` feeds every generator (`saurus_common.py` loads it)
and the geography/trends pages.

---

## When something breaks — which generator to fix

| Symptom | Cause | Fix |
|---|---|---|
| merge counts ≠ 134,160/134,160/0 | batch missing/partial, or `.fna` re-suffix skipped | `batches/` audit; rerun `HPC_scripts/finalize_batch.sh` on that batch |
| a page's nav is wrong/outdated | `fix_nav.py` didn't run last, or NAV changed | update `NAV` in `fix_nav.py` (18 links, authoritative); rerun it |
| typing page numbers stale | upstream `merged/*_all.tsv` stale | rerun steps 1–2 |
| gene page indexes 13,978/90,202/83,921 | stale pre-v1.1.0 gene tables | gene rebuild chain above, then steps 2–4 |
| downloads page shows 1,048,575 vfdb rows | Excel-truncated artifact resurfaced | same as above — never accept this number |
| geography/trends wrong countries | `reparse_metadata.py` normalization map | extend `COUNTRY_NORM` / classifier there |
| `cc_analysis.json` says "19-entry fallback" | lineage DB not found by `analyze_lineages.py` | harmless for the merge; check `staphscope_lineage_db.py` presence in `merged/` |

## Determinism note

All page content is deterministic except the `generated` timestamps baked
into JSON/HTML (`datetime.now()`). Numeric content is reproducible to the
verified checkpoints above.
