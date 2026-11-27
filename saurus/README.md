# SAURUS

**Staphylococcus aureus Unified Resource for Universal Surveillance** — a
browsable database of 134,160 typed *S. aureus* genomes (MLST, spa, SCCmec,
capsule, agr) with gene content (AMR, VFDB, plasmid replicons), metadata,
geography, and lineages, served at the SAURUS website and bundled for the
`saurus-cli` command-line tool.

- Data release: **v1.1.0** — https://doi.org/10.5281/zenodo.24568725
- CLI: **saurus-cli v0.4.0** (`saurus://master`, checksum-enforced install)
- Typing pipeline: StaphScope 2.1.0 (Beckley & Amarh, BMC Genomics 2026)

This repository is the **source code** for the website and its complete
generation pipeline. Everything published is regenerable from this repo;
where an input cannot be published, the relevant README says so explicitly
and documents how the data was produced.

---

## Repository map — start here

| Directory | Read | Status |
|---|---|---|
| **`HPC_scripts/`** | **`HPC_scripts/README.md`** ← **START HERE** | genome acquisition + HPC typing lane; all scripts ship and run as-is |
| `batches/` | `batches/README.md` | documentation-only — landing zone for HPC results; data files are never committed |
| `scripts/` | `scripts/README.md` | local pipeline: merge → site regen → gzip → bulk zip, plus the gene-table rebuild chain |
| `merged/` | `merged/README.md` | runtime directory: generators, seed TSVs, static Shelenkov inputs |
| `docs/` | `docs/README.md` | the generated website (GitHub Pages) |

---

## The two lanes, in one picture

    HPC LANE (HPC_scripts/)                      LOCAL LANE (scripts/)
    ─────────────────────────                    ─────────────────────────
    accessions.txt                                 batches/batch_10K..140K/
      │ split_accessions.sh                              │
      ▼                                                  ▼
    batch_NK_accessions.txt                    01_merge_modules.sh
      │ download_all.sh (nohup)                        │  merged/*_all.tsv
      ▼                                                ▼
    batch_NK/fasta/*.fna                       gen_all.sh ──▶ docs/ (site)
      │ submit_all_batches.sh (qsub)                   │
      ▼                                                ▼
    StaphScope 2.1.0 per batch                 Regenerate_gzipped.sh
      │ harvest_batch.sh                               ▼
      ▼                                          rebuild_bulk_zip.sh
    *_summaries.tar.gz ──scp──▶  finalize_batch.sh ──▶ downloads.html + zip
                                 (extract + .fna re-suffix)

Gene content (AMR/VFDB/plasmid) does **not** come from the HPC: it is
rebuilt from the static Shelenkov et al. (2025) tables in `merged/` via the
chain documented in `scripts/README.md` — `rebuild_gene_long_table.py` →
`curate_gene_tables.py` — with a validation gate that refuses wrong
rebuilds. Those static inputs never change.

---

## Quick path for co-maintainers

1. **Read `HPC_scripts/README.md`** and copy that directory to the HPC.
2. On the HPC: `split_accessions.sh` → `download_all.sh` (nohup) →
   `submit_all_batches.sh` (nohup) → `harvest_batch.sh` per finished batch.
3. Copy each `*_summaries.tar.gz` back and run
   `HPC_scripts/finalize_batch.sh <tarball> <batch>` — this extracts into
   `batches/batch_NK/` and applies the mandatory `.fna` re-suffix.
4. **Read `scripts/README.md`** and run, in order:
   `01_merge_modules.sh` → `gen_all.sh` → `Regenerate_gzipped.sh` →
   `rebuild_bulk_zip.sh`.
5. Verify the checkpoints printed in each README (merge must report
   134,160 / 134,160 / 0 per module; downloads must report the v1.1.0 gene
   rows; the docs/data tripwire in `docs/README.md` catches stale tables).
6. Test locally: `cd docs && python3 -m http.server 8000`.

Only when the genome set itself changes do you need the metadata lane
(`fetch_biosample_meta.py` → `reparse_metadata.py` →
`fetch_sra_accessions.py --resume --rewrite-metadata`) and the gene rebuild
chain — both documented in `scripts/README.md`.

---

## When something breaks

Each README ends with a troubleshooting table. The two most common:

- merge counts ≠ 134,160/134,160/0 → a batch is partial or skipped the
  `.fna` re-suffix → rerun `finalize_batch.sh` on that batch
  (`batches/README.md`).
- gene pages show 13,978 / 90,202 / 83,921 or downloads shows
  1,048,575 VFDB rows → stale pre-v1.1.0 gene tables → gene rebuild chain
  (`scripts/README.md`). Never accept the Excel-capped 1,048,575.

A page's numbers are stale but the data is fine → rerun `gen_all.sh`; a
nav looks wrong → `fix_nav.py` (it is the authoritative 18-link rewriter
and must run last).

## Honest-reproducibility notes

- The Shelenkov gene-annotation tables are static inputs, keyed by GCA;
  they are never regenerated. Typing queries prefer GCF, then GCA.
- `mrsa_all.tsv` (the 134,273-row master) is built by
  `build_master_tsv.py` in the saurus-cli repository and copied here as a
  packaging seed; the MRSA *page* merges the six modules in memory.
- Exported accession lists from the website cannot be validated against
  the published studies they derive from; they are exactly the filtered
  rows shown.
- Some batch-handling helpers used during the original build are retained
  for reference and pruned at release time (listed in `merged/README.md`
  §8 and `scripts/README.md`).

## Citation, license, contact

Data: Beckley, B. (2026). SAURUS data release v1.1.0 [Dataset]. Zenodo.
https://doi.org/10.5281/zenodo.24568725 · Software: saurus-cli v0.4.0 ·
Typing: StaphScope (doi:10.1186/s12864-026-12609-x) · MIT License ·
Brown Beckley, University of Ghana Medical School ·
brownbeckley94@gmail.com
