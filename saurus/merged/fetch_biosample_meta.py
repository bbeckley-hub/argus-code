#!/usr/bin/env python3
"""
fetch_biosample_meta.py — SAURUS metadata acquisition, phase 1: FETCH.

Downloads raw BioSample + assembly metadata from NCBI and caches it as
one .jsonl file per batch. No parsing. No TSV output. That's phase 2.

Pair with:
    reparse_metadata.py      (reads cache → writes metadata.tsv)

Usage:
    # fetch with defaults (accessions.txt → biosample_batches/)
    python3 fetch_biosample_meta.py

    # fetch a different accession list into a fresh cache
    python3 fetch_biosample_meta.py \\
        --accessions gca_accessions.txt \\
        --cache biosample_batches_gca/

    # force re-fetch, ignoring existing cache
    python3 fetch_biosample_meta.py --force

    # if `datasets` isn't on PATH
    python3 fetch_biosample_meta.py --datasets ~/bin/datasets

Resumable: batches with a non-empty .jsonl in the cache are skipped.

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import subprocess
import sys
import time
from pathlib import Path


def load_accessions(path):
    """Read one accession per line; skip blanks and comment lines."""
    p = Path(path)
    if not p.exists():
        print(f"❌ Accession list not found: {p}", file=sys.stderr)
        sys.exit(1)
    accs = []
    with open(p, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            accs.append(line)
    return accs


def chunk(items, n):
    """Yield successive n-sized chunks from items."""
    for i in range(0, len(items), n):
        yield items[i:i + n]


def fetch_batch(accessions, cache_file, tmp_file, datasets_cmd, timeout):
    """Run `datasets summary` for one batch and write stdout to cache_file.

    Returns (status, message):
        status = 'ok' | 'empty' | 'timeout' | 'failed'
    """
    tmp_file.write_text("\n".join(accessions), encoding="utf-8")

    cmd = [
        datasets_cmd, "summary", "genome", "accession",
        "--inputfile", str(tmp_file),
        "--as-json-lines",
    ]

    try:
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        return "timeout", ""
    except FileNotFoundError:
        print(f"\n❌ '{datasets_cmd}' not found. Install the NCBI datasets CLI,")
        print(f"   or pass --datasets /full/path/to/datasets")
        sys.exit(1)

    if result.returncode != 0:
        err = (result.stderr or "").strip()[:300]
        return "failed", err

    out = result.stdout or ""
    if not out.strip():
        return "empty", ""

    cache_file.write_text(out, encoding="utf-8")
    return "ok", ""


def main():
    ap = argparse.ArgumentParser(
        description="Fetch BioSample metadata from NCBI into a local cache."
    )
    ap.add_argument("--accessions", default="accessions.txt",
                    help="File with one accession per line (default: accessions.txt)")
    ap.add_argument("--cache", default="biosample_batches",
                    help="Cache directory (default: biosample_batches)")
    ap.add_argument("--batch-size", type=int, default=200,
                    help="Accessions per batch (default: 200)")
    ap.add_argument("--datasets", default="datasets",
                    help="Path to the datasets CLI (default: 'datasets')")
    ap.add_argument("--timeout", type=int, default=1800,
                    help="Timeout per batch in seconds (default: 1800 = 30 min)")
    ap.add_argument("--force", action="store_true",
                    help="Re-fetch even if a cache file already exists")
    ap.add_argument("--sleep", type=float, default=1.0,
                    help="Seconds to sleep between batches (default: 1.0)")
    args = ap.parse_args()

    cache_dir = Path(args.cache)
    cache_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 64)
    print("SAURUS METADATA FETCH (phase 1: download + cache)")
    print("=" * 64)

    accessions = load_accessions(args.accessions)
    batches = list(chunk(accessions, args.batch_size))
    print(f"📖 Loaded {len(accessions):,} accessions from {args.accessions}")
    print(f"📦 {len(batches)} batches of {args.batch_size}")
    print(f"📁 Cache: {cache_dir.resolve()}")
    print(f"🚀 Command: {args.datasets}")
    print(f"⏱  Timeout: {args.timeout}s per batch")
    if args.force:
        print("⚠️  --force: existing cache will be overwritten")
    print()

    results = {"cached": 0, "ok": 0, "empty": 0, "timeout": 0, "failed": 0}
    failures = []
    t_start = time.time()

    for i, batch in enumerate(batches, 1):
        name = f"batch_{i:03d}"
        cache_file = cache_dir / f"{name}.jsonl"
        tmp_file = cache_dir / f"{name}.acc.txt"

        # Skip if we already have a non-empty cache file
        if (not args.force
                and cache_file.exists()
                and cache_file.stat().st_size > 0):
            size_kb = cache_file.stat().st_size / 1024
            print(f"  [{i:>3}/{len(batches)}] {name}  cached ({size_kb:.0f} KB)")
            results["cached"] += 1
            continue

        elapsed = time.time() - t_start
        print(f"  [{i:>3}/{len(batches)}] {name}  "
              f"({len(batch)} accessions, elapsed {elapsed/60:.1f}m) ... ",
              end="", flush=True)

        t0 = time.time()
        status, msg = fetch_batch(
            batch, cache_file, tmp_file, args.datasets, args.timeout
        )
        dt = time.time() - t0

        if status == "ok":
            size_kb = cache_file.stat().st_size / 1024
            print(f"✓ {dt:.1f}s  ({size_kb:.0f} KB)")
            results["ok"] += 1
        elif status == "empty":
            print(f"⚠️  empty ({dt:.1f}s)")
            results["empty"] += 1
            failures.append((name, "empty"))
        elif status == "timeout":
            print(f"⚠️  timeout after {args.timeout}s")
            results["timeout"] += 1
            failures.append((name, "timeout"))
        else:
            print(f"❌ rc != 0: {msg}")
            results["failed"] += 1
            failures.append((name, msg))

        if tmp_file.exists():
            tmp_file.unlink()

        # Be nice to NCBI
        if i < len(batches):
            time.sleep(args.sleep)

    # Summary
    total_time = time.time() - t_start
    print()
    print("─" * 64)
    print(f"✓ Fetched:     {results['ok']:>4} new batches")
    print(f"· Cached:      {results['cached']:>4} (skipped)")
    if results["empty"]:
        print(f"⚠️  Empty:      {results['empty']:>4} batches")
    if results["timeout"]:
        print(f"⚠️  Timeout:    {results['timeout']:>4} batches")
    if results["failed"]:
        print(f"❌ Failed:     {results['failed']:>4} batches")
    print(f"⏱  Total time: {total_time/60:.1f} min")
    print(f"📁 Cache dir:  {cache_dir.resolve()}")
    print("─" * 64)

    if failures:
        print("\n⚠️  Failed/timeout batches — just rerun this script to retry:")
        for name, msg in failures[:10]:
            print(f"     {name}  ({msg})")
        if len(failures) > 10:
            print(f"     ... and {len(failures) - 10} more")

    print()
    print("Next step (phase 2 — parse the cache):")
    print(f"    python3 reparse_metadata.py")
    if args.cache != "biosample_batches":
        print(f"    # (or with a custom cache: cd into that dir, or symlink)")


if __name__ == "__main__":
    main()
