# HPC_scripts — SAURUS genome acquisition and typing lane

This directory contains everything needed to go from a raw list of NCBI
assembly accessions to the per-batch typing summaries that feed the SAURUS
website. It is designed to be copied to an HPC login node and run as-is,
with no edits.

**Provenance:** the typing tables in SAURUS data release v1.1.0 were
generated with **StaphScope 2.1.0** (`staphscope_2.1.0.sif`) under
Singularity 3.6.4 on a PBS/Torque cluster.

**Scope note (important):** StaphScope on the HPC produces the six TYPING
modules only (MLST, spa, SCCmec CGE, SCCmec RPet, capsule, agr). Gene
content (AMR / VFDB / plasmid) is **not** typed on the HPC — it comes from
the static Shelenkov et al. (2025) annotation tables processed in
`scripts/` (see `../scripts/README.md`).

---

## Contents

| File | Role |
|---|---|
| `accessions.txt` | master manifest: one `GC[AF]_XXXXXXXX.N` accession per line |
| `split_accessions.sh` | chunk the manifest into `batch_<N>K_accessions.txt` files |
| `download_batch.sh` | download one batch's FASTAs via the NCBI datasets CLI |
| `download_all.sh` | nohup driver over all batches (resumable) |
| `run_batch.pbs` | PBS job: StaphScope 2.1.0 on one batch |
| `submit_all_batches.sh` | nohup driver over all batch jobs (capped concurrency, resumable) |
| `harvest_batch.sh` | collect a batch's `*summary*.tsv` files into a tarball |
| `finalize_batch.sh` | (workstation) extract a tarball into `batches/` + mandatory `.fna` re-suffix |

---

## Prerequisites (HPC)

- PBS/Torque scheduler (`qsub`, `qstat`)
- `module load containers/singularity/3.6.4`
- `staphscope_2.1.0.sif` in `~/Brown/` (first-time setup inside the
  container: `--update-amr-db`, `--pull-mlst-db` — see StaphScope --help)
- NCBI **datasets** CLI on PATH (or `export DATASETS_CMD=/full/path/datasets`)
- `unzip`
- ~100 GB quota is sufficient for one 10K-genome batch at a time

## Prerequisites (workstation)

- `scp`, `tar` — nothing else; `finalize_batch.sh` needs only bash + awk

---

## The pipeline, in order

### Step 0 — copy this directory to the HPC

    scp -P 8222 -r ~/saurus/HPC_scripts <user>@<hpc-host>:~/Brown/

### Step 1 — chunk the accession manifest

    cd ~/Brown/s_aureus_10k
    bash ~/Brown/HPC_scripts/split_accessions.sh 10000 ~/Brown/HPC_scripts/accessions.txt

Writes `batch_10K_accessions.txt`, `batch_20K_accessions.txt`, ... with
cumulative labels matching the `batches/` convention (134,273 accessions
at 10,000/chunk → 14 files, `batch_10K` ... `batch_140K`).

### Step 2 — download all batches (nohup, resumable)

    mkdir -p logs
    nohup bash ~/Brown/HPC_scripts/download_all.sh > logs/download_all.log 2>&1 &
    disown
    sleep 5 && pgrep -af download_all && tail -15 logs/download_all.log

Layout created per batch: `batch_10K/fasta/<accession>.fna`.

Retry semantics:
- completed batches (fasta count == accession count) are **skipped**, never
  redownloaded;
- files already present in `fasta/` are never overwritten;
- after an interruption, rerun the same command — only incomplete batches
  re-attempt;
- per-batch gaps are listed in `batch_NK/missing.txt`; if accessions are
  permanently unavailable (suppressed/withdrawn), remove them from the
  batch's accession file and rerun;
- limitation: within one *incomplete* batch the datasets CLI re-fetches
  that batch's whole zip — the 10K chunking caps the worst case.

### Step 3 — submit typing jobs (nohup, resumable, concurrency-capped)

    nohup bash ~/Brown/HPC_scripts/submit_all_batches.sh > logs/submit_all.log 2>&1 &
    disown
    qstat -u $USER

- only batches with complete downloads are submitted;
- batches already typed (`results/Staphscope_final_report/` exists) are skipped;
- default `MAX_RUNNING=2` (2 × 32 cores); override: `MAX_RUNNING=3 bash ...`;
- per-batch PBS logs: `logs/<batch>.pbs.log`; job ids in `logs/.pbs_jobids`.

Each job runs StaphScope 2.1.0 with:

    -i "/data/<batch>/fasta/*.fna" -o /data/<batch>/results \
    --report-level summary --skip-amr --skip-abricate --skip-mge --skip-visualization

### Step 4 — harvest a finished batch (HPC side)

    bash ~/Brown/HPC_scripts/harvest_batch.sh batch_10K/results batch_10K

Produces `batch_10K_summaries.tar.gz`.

### Step 5 — transfer and finalize (workstation)

    scp -P 8222 <user>@<hpc-host>:~/Brown/s_aureus_10k/batch_10K_summaries.tar.gz ~/saurus/batches/
    bash ~/saurus/HPC_scripts/finalize_batch.sh ~/saurus/batches/batch_10K_summaries.tar.gz batch_10K

`finalize_batch.sh` extracts into `batches/batch_10K/` and re-suffixes every
accession with `.fna`. **This re-suffix step is mandatory** — `gca_drop.txt`
keys and `01_merge_modules.sh` assume the `.fna`-suffixed batch convention.
It is idempotent and safe to rerun.

### Step 6 — hand off to the local pipeline

Once all batches are finalized, continue with `../scripts/README.md`
(`01_merge_modules.sh` → `gen_all.sh` → `Regenerate_gzipped.sh` →
`rebuild_bulk_zip.sh`).

---

## Batch summary contract

`01_merge_modules.sh` requires these six TSVs per batch (names exact):

    mlst_summary.tsv
    spa_summary.tsv
    staphscope_sccmec_cge_summary.tsv
    staphscope_sccmec_rpet_summary.tsv
    staphscope_capsule_summary.tsv
    agr_summary.tsv

`.html`/`.json` siblings are optional. Accessions must be `.fna`-suffixed
(`finalize_batch.sh` guarantees this).

## Troubleshooting

| Symptom | Fix |
|---|---|
| `datasets: command not found` | install the CLI or `export DATASETS_CMD=...` |
| Batch stuck INCOMPLETE | check `batch_NK/missing.txt`; trim dead accessions, rerun |
| Quota exceeded | remove finished `<batch>_datasets.zip` (auto-deleted), old `results_*/` retry trees |
| Job dies mid-run | rerun `submit_all_batches.sh` — typed batches skip, the rest resubmit |
| Merge dedup counts look wrong | a batch skipped the `.fna` re-suffix; rerun `finalize_batch.sh` on that batch |
