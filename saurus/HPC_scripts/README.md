# HPC_scripts/ — typing lane (download + StaphScope on PBS/Torque)

Everything needed to type new genomes exactly as the shipped batches
were typed. Copy this whole directory to your HPC workdir; the scripts
assume a flat workdir with `accessions.txt` and per-batch fasta/ and
results/ directories (see run_batch.pbs bind mount /data).

Environment: PBS/Torque (NOT SLURM), Singularity 3.6.4
(`module load containers/singularity/3.6.4`), image
`staphscope_2.1.0.sif` — this is the exact provenance of the shipped
v1.1.0 tables. Typing flags: `--report-level summary --skip-amr
--skip-abricate --skip-mge --skip-visualization`.

## Order

    1. split_accessions.sh    chunk accessions.txt into 10K files
                              (batch_10K_accessions.txt, ...)
    2. download_all.sh        nohup driver over download_batch.sh;
                              NCBI datasets CLI, --include genome;
                              count-based skip = never redownloads a
                              complete batch; failures go to missing.txt
                              and later batches continue; per-batch
                              summary printed at the end. Override the
                              binary with DATASETS_CMD if needed.
    3. submit_all_batches.sh  qsub -v BATCH=batch_NK run_batch.pbs,
                              MAX_RUNNING=2 (resumable: skips batches
                              whose download is incomplete or whose
                              results/Staphscope_final_report exists)
    4. harvest_batch.sh       tar the *summary*.tsv files (maxdepth 3)
    5. scp back               to local batches/ staging
    6. finalize_batch.sh      extract + MANDATORY .fna re-suffix of
                              column 1 (verify loop included) + place
                              into batches/batch_NK/

## Notes

- run_batch.pbs: ppn=32, mem=100gb, walltime 240:00:00; logs under logs/.
- Retries: rerun download_all.sh — completed batches are skipped, only
  missing accessions are fetched. Rerun submit_all_batches.sh after any
  failed/incomplete job; it picks up where it left off.
- After finalize, new batch dirs go into ../batches/ and the pipeline in
  scripts/README.md takes over (merge -> generate -> gzip -> bulk zip).
- Provenance of shipped data: StaphScope 2.1.0 (Beckley B, Amarh V.
  BMC Genomics. 2026;27:261).
