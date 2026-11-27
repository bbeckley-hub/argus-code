#!/usr/bin/env python3
"""
fetch_sra_accessions.py — Resolve SAURUS BioSamples to NCBI SRA accessions.

NCBI-only. No API key required. Batches by BioProject (not BioSample),
so ~6-16k requests instead of 268k.

Outputs (per project, cached):
    sra_accessions.tsv.projects/<PRJ>.tsv   biosample <t> srr <t> srx <t> srs <t> srp
    sra_accessions.tsv                      aggregated: biosample <t> srr <t> srx <t> srs <t> srp
    metadata.tsv                            +sra_run +sra_experiment (with --rewrite-metadata)

Commands:
    # smoke test on 5 projects
    python fetch_sra_accessions.py --limit-projects 5

    # full run (resumable)
    python fetch_sra_accessions.py --resume

    # final merge into metadata.tsv
    python fetch_sra_accessions.py --resume --rewrite-metadata

No key: Biopython is throttled here to 3 req/s via --sleep 0.34.
With key (optional): export NCBI_API_KEY=... and use --sleep 0.11.
"""

import argparse
import csv
import os
import sys
import time
from pathlib import Path
from collections import defaultdict

try:
    from Bio import Entrez
except ImportError:
    sys.exit("pip install biopython")

NA = "NA"
DEFAULT_EMAIL = "brownbeckley94@gmail.com"


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--metadata", default="metadata.tsv")
    p.add_argument("--output", default="sra_accessions.tsv")
    p.add_argument("--email", default=os.environ.get("NCBI_EMAIL", DEFAULT_EMAIL))
    p.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY", ""))
    p.add_argument("--limit-projects", type=int, default=0, help="0 = all")
    p.add_argument("--resume", action="store_true",
                   help="skip projects already cached")
    p.add_argument("--rewrite-metadata", action="store_true",
                   help="merge sra_run + sra_experiment into metadata.tsv at the end")
    p.add_argument("--merge-only", action="store_true",
                   help="skip fetching; aggregate existing per-project caches only")
    p.add_argument("--sleep", type=float, default=None,
                   help="delay between requests (default 0.34 no key, 0.11 with key)")
    p.add_argument("--page-size", type=int, default=5000,
                   help="efetch page size for large projects (default 5000)")
    return p.parse_args()


def load_samples_and_projects(metadata_path):
    """Return (set of biosamples, dict bioproject -> set of biosamples)."""
    samples = set()
    by_project = defaultdict(set)
    no_project = set()
    with open(metadata_path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            bs = (row.get("biosample") or "").strip()
            pr = (row.get("bioproject") or "").strip()
            if not bs or bs in ("NA", "missing", "-"):
                continue
            samples.add(bs)
            if pr and pr not in ("NA", "missing", "-"):
                by_project[pr].add(bs)
            else:
                no_project.add(bs)
    return samples, by_project, no_project


def project_cache_dir(output_path):
    d = Path(str(output_path) + ".projects")
    d.mkdir(exist_ok=True)
    return d


def project_cache_file(output_path, project):
    return project_cache_dir(output_path) / f"{project}.tsv"


def fetch_by_project(project, page_size=5000):
    """Return list of (biosample, run, experiment, sra_sample, study) for a project."""
    rec = None
    for tag in ("bioproject", "study"):
        try:
            h = Entrez.esearch(db="sra", term=f"{project}[{tag}]",
                               usehistory="y", retmax=0)
            r = Entrez.read(h); h.close()
        except Exception as e:
            print(f"    WARN esearch {project}[{tag}]: {e}", file=sys.stderr)
            continue
        if int(r.get("Count", 0)) > 0:
            rec = r
            break
    if rec is None:
        return []

    count = int(rec.get("Count", 0))
    webenv = rec["WebEnv"]
    qk = rec["QueryKey"]
    out = []

    for start in range(0, count, page_size):
        try:
            h = Entrez.efetch(db="sra", rettype="runinfo", retmode="text",
                              retstart=start, retmax=page_size,
                              webenv=webenv, query_key=qk)
            text = h.read(); h.close()
        except Exception as e:
            print(f"    WARN efetch {project} @{start}: {e}", file=sys.stderr)
            continue
        lines = text.strip().splitlines()
        if len(lines) < 2:
            continue
        header = lines[0].split(",")
        idx = {n: i for i, n in enumerate(header)}
        def get(parts, col):
            i = idx.get(col)
            return parts[i].strip() if i is not None and i < len(parts) else ""
        for line in lines[1:]:
            parts = line.split(",")
            bs = get(parts, "BioSample")
            rr = get(parts, "Run")
            if bs and rr:
                out.append((bs, rr, get(parts, "Experiment"),
                            get(parts, "Sample"), get(parts, "Study")))
        time.sleep(0.1)  # small breathing room between pages

    return out


def write_project_cache(cache_file, rows):
    """rows: list of (biosample, srr, srx, srs, srp) already deduped per run."""
    with open(cache_file, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["biosample", "srr", "srx", "srs", "srp"])
        for r in rows:
            w.writerow(r)


def aggregate_all(output_path, wanted_samples):
    """Aggregate all per-project caches into a single mapping."""
    mapping = defaultdict(lambda: {"srr": set(), "srx": set(),
                                   "srs": set(), "srp": set()})
    cache_dir = project_cache_dir(output_path)
    n_files = 0
    for pf in sorted(cache_dir.glob("*.tsv")):
        n_files += 1
        with open(pf, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                bs = row["biosample"]
                if bs not in wanted_samples:
                    continue
                if row["srr"] and row["srr"] != NA:
                    mapping[bs]["srr"].add(row["srr"])
                if row["srx"] and row["srx"] != NA:
                    mapping[bs]["srx"].add(row["srx"])
                if row["srs"] and row["srs"] != NA:
                    mapping[bs]["srs"].add(row["srs"])
                if row["srp"] and row["srp"] != NA:
                    mapping[bs]["srp"].add(row["srp"])
    return mapping, n_files


def write_aggregate(output_path, mapping, wanted_samples):
    with open(output_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["biosample", "srr", "srx", "srs", "srp"])
        for bs in sorted(wanted_samples):
            m = mapping.get(bs, {"srr": set(), "srx": set(),
                                 "srs": set(), "srp": set()})
            w.writerow([
                bs,
                ",".join(sorted(m["srr"])) if m["srr"] else NA,
                ",".join(sorted(m["srx"])) if m["srx"] else NA,
                ",".join(sorted(m["srs"])) if m["srs"] else NA,
                ",".join(sorted(m["srp"])) if m["srp"] else NA,
            ])


def rewrite_metadata(metadata_path, mapping_path):
    mapping = {}
    with open(mapping_path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            mapping[row["biosample"]] = row
    tmp = Path(str(metadata_path) + ".tmp")
    with open(metadata_path, newline="", encoding="utf-8") as fin, \
         open(tmp, "w", newline="", encoding="utf-8") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        fields = list(reader.fieldnames)
        for col in ("sra_run", "sra_experiment"):
            if col not in fields:
                fields.append(col)
        writer = csv.DictWriter(fout, fieldnames=fields, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in reader:
            bs = (row.get("biosample") or "").strip()
            hit = mapping.get(bs)
            row["sra_run"]        = (hit.get("srr") if hit else NA) or NA
            row["sra_experiment"] = (hit.get("srx") if hit else NA) or NA
            writer.writerow(row)
    tmp.replace(metadata_path)


def main():
    args = parse_args()
    Entrez.email = args.email
    if args.api_key:
        Entrez.api_key = args.api_key
        delay = args.sleep if args.sleep is not None else 0.11
    else:
        delay = args.sleep if args.sleep is not None else 0.34

    samples, by_project, no_project = load_samples_and_projects(args.metadata)
    projects = sorted(by_project.keys())
    print(f"BioSamples usable:          {len(samples):,}")
    print(f"Unique BioProjects:         {len(projects):,}")
    print(f"BioSamples with no project: {len(no_project):,}  (will be NA)")

    if args.merge_only:
        mapping, n = aggregate_all(args.output, samples)
        write_aggregate(args.output, mapping, samples)
        with_runs = sum(1 for bs in samples if mapping.get(bs, {}).get("srr"))
        print(f"Aggregated {n} project caches → {args.output}")
        print(f"{with_runs:,} / {len(samples):,} BioSamples have SRR")
        if args.rewrite_metadata:
            rewrite_metadata(args.metadata, args.output)
            print(f"✅  {args.metadata} rewritten")
        return

    cache_dir = project_cache_dir(args.output)
    done = {p.stem for p in cache_dir.glob("*.tsv")} if args.resume else set()
    todo = [p for p in projects if p not in done]

    if args.limit_projects:
        todo = todo[:args.limit_projects]

    print(f"Cached projects:            {len(done):,}")
    print(f"To fetch this run:          {len(todo):,}")
    if not args.api_key:
        print("ℹ️  No NCBI_API_KEY — ~3 req/s. Batched by project, should still be <2 h.", flush=True)

    t0 = time.time()
    total_runs = 0
    total_kept = 0
    for i, pr in enumerate(todo, 1):
        recs = fetch_by_project(pr, page_size=args.page_size)
        wanted = by_project.get(pr, set())
        kept = [(bs, rr, ex, s, st) for (bs, rr, ex, s, st) in recs if bs in wanted]

        # Collapse multiple runs per BioSample in this project
        per_bs = defaultdict(lambda: {"srr": set(), "srx": set(),
                                      "srs": set(), "srp": set()})
        for bs, rr, ex, s, st in kept:
            per_bs[bs]["srr"].add(rr)
            if ex: per_bs[bs]["srx"].add(ex)
            if s:  per_bs[bs]["srs"].add(s)
            if st: per_bs[bs]["srp"].add(st)

        rows = [(bs, ",".join(sorted(m["srr"])) or NA,
                     ",".join(sorted(m["srx"])) or NA,
                     ",".join(sorted(m["srs"])) or NA,
                     ",".join(sorted(m["srp"])) or NA)
                for bs, m in per_bs.items()]
        write_project_cache(project_cache_file(args.output, pr), rows)

        total_runs += len(recs)
        total_kept += len(kept)

        if i % 20 == 0 or i == len(todo):
            elapsed = time.time() - t0
            rate = i / elapsed if elapsed else 0
            eta = (len(todo) - i) / rate / 60 if rate else 0
            print(f"  [{i}/{len(todo)}] {pr}: {len(recs)} runs in project, "
                  f"{len(kept)} matched SAURUS | "
                  f"{rate:.2f} proj/s, ETA {eta:.0f}m", flush=True)

        time.sleep(delay)

    print(f"\nFetch complete. Runs seen: {total_runs:,}, matched SAURUS: {total_kept:,}")
    print("Aggregating project caches → final output ...")
    mapping, n = aggregate_all(args.output, samples)
    write_aggregate(args.output, mapping, samples)
    with_runs = sum(1 for bs in samples if mapping.get(bs, {}).get("srr"))
    print(f"✅  {args.output}")
    print(f"    {with_runs:,} / {len(samples):,} BioSamples have SRR  "
          f"({100*with_runs/max(1,len(samples)):.1f}%)")
    print(f"    Aggregated from {n} project caches")

    if args.rewrite_metadata:
        rewrite_metadata(args.metadata, args.output)
        print(f"✅  {args.metadata} rewritten with sra_run + sra_experiment")


if __name__ == "__main__":
    main()
