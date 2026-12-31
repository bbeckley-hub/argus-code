#!/usr/bin/env python3
"""
build_all.py — ECLIPSE master site builder.                    v0.4.0 LIVE

Runs every page generator in ~/eclipse/merged/ sequentially, in dependency
order, from a single command:

    cd ~/eclipse/merged && python3 build_all.py

Design (house style):
  * fail loudly — stops at the first generator that exits non-zero
    (use --keep-going to run everything despite failures)
  * streams each generator's own output live, so every banner/assert
    message stays visible
  * prints a per-step timing table + a docs/ inventory at the end
  * exit code 0 only when every generator succeeded (CI-friendly)

Handy flags:
    --list                 show the step list and exit
    --only  index,about    run just these steps (comma-separated names)
    --skip  downloads      run everything except these steps
    --keep-going           don't stop on the first failure
"""

import argparse
import subprocess
import sys
import time
from pathlib import Path

SITE_VERSION = "0.4.0"
SITE_STATUS  = "LIVE"

# --------------------------------------------------------------------------
# Build order.  Each entry: (step name, generator script, extra args).
#   1. downloads   — refreshes the data bundle + downloads.html from the TSVs
#   2-6. typing    — the per-scheme module pages
#   7. master      — all typings, one view
#   8-12. analysis — geography, statistics, trends, compare, lineages
#   13. manual     — docs/cli.html (eclipse CLI reference)
#   14. about      — the project page
#   15. index      — the landing page LAST: always carries the final numbers
# --------------------------------------------------------------------------
STEPS = [
    ("downloads",   "generate_downloads.py",   []),
    ("mlst",        "generate_mlst.py",        []),
    ("phylogroups", "generate_phylogroups.py", []),
    ("serotype",    "generate_serotype.py",    []),
    ("chtyper",     "generate_chtyper.py",     []),
    ("gene-page",   "generate_gene_page.py",   []),
    ("master",      "generate_master.py",      []),
    ("geography",   "generate_geography.py",   []),
    ("statistics",  "generate_statistics.py",  []),
    ("trends",      "generate_trends.py",      []),
    ("compare",     "generate_compare.py",     []),
    ("lineages",    "generate_lineages.py",    []),
    ("manual",      "generate_manual.py",      []),
    ("about",       "generate_about.py",       []),
    ("index",       "generate_index.py",       []),
]


def parse_names(raw):
    return {s.strip().lower() for s in raw.split(",") if s.strip()}


def docs_inventory(merged_dir):
    docs = Path(merged_dir).parent / "docs"
    if not docs.is_dir():
        return None
    rows = []
    total = 0
    for p in sorted(docs.rglob("*")):
        if p.is_file():
            size = p.stat().st_size
            rows.append((p.relative_to(docs).as_posix(), size))
            total += size
    return rows, total


def main():
    ap = argparse.ArgumentParser(description="Run all ECLIPSE page generators in order")
    ap.add_argument("--only", default="", help="comma-separated step names to run")
    ap.add_argument("--skip", default="", help="comma-separated step names to skip")
    ap.add_argument("--keep-going", action="store_true",
                    help="continue past failing generators instead of stopping")
    ap.add_argument("--list", action="store_true", help="list steps and exit")
    args = ap.parse_args()

    here = Path(__file__).resolve().parent

    only = parse_names(args.only)
    skip = parse_names(args.skip)
    unknown_only = only - {name for name, _s, _a in STEPS}
    if unknown_only:
        ap.error("unknown step name(s): " + ", ".join(sorted(unknown_only)))

    steps = [(n, s, a) for n, s, a in STEPS
             if (not only or n in only) and n not in skip]

    if args.list:
        print(f"ECLIPSE BUILD ORDER \u2014 v{SITE_VERSION} {SITE_STATUS}")
        for i, (name, script, _a) in enumerate(steps, 1):
            print(f"  {i:>2}. {name:<12} {script}")
        return 0

    if not steps:
        print("nothing to do (every step filtered out)")
        return 0

    print("=" * 64)
    print(f"ECLIPSE MASTER SITE BUILDER \u2014 v{SITE_VERSION} {SITE_STATUS}")
    print("=" * 64)
    print(f"   steps: {len(steps)}   mode: "
          + ("keep-going" if args.keep_going else "stop-on-first-failure"))
    print(f"   dir:   {here}")
    print()

    results = []
    t_start = time.monotonic()
    failed = False

    for i, (name, script, extra) in enumerate(steps, 1):
        script_path = here / script
        print("-" * 64)
        print(f"[{i}/{len(steps)}] {name}  \u2192  {script}")
        print("-" * 64)
        if not script_path.exists():
            print(f"\u274C MISSING: {script} \u2014 skipping step '{name}'")
            results.append((name, script, -1, 0.0))
            failed = True
            if not args.keep_going:
                break
            continue

        t0 = time.monotonic()
        proc = subprocess.run(
            [sys.executable, str(script_path)] + extra,
            cwd=str(here),
        )
        elapsed = time.monotonic() - t0
        ok = proc.returncode == 0
        results.append((name, script, proc.returncode, elapsed))
        status = "\u2705 OK" if ok else f"\u274C FAILED (exit {proc.returncode})"
        print(f"--> {name}: {status}  ({elapsed:.1f}s)")
        print()
        if not ok and not args.keep_going:
            failed = True
            print("=" * 64)
            print(f"BUILD STOPPED at step '{name}' ({script}).")
            print("Fix the error above, then re-run:  python3 build_all.py")
            print("(or use --keep-going to build the remaining pages anyway)")
            print("=" * 64)
            break

    total_elapsed = time.monotonic() - t_start

    print("=" * 64)
    print("SUMMARY")
    print("=" * 64)
    ok_count = 0
    for name, script, rc, elapsed in results:
        mark = "\u2705" if rc == 0 else "\u274C"
        ok_count += rc == 0
        print(f"  {mark} {name:<12} {script:<28} {elapsed:>6.1f}s"
              + ("" if rc == 0 else f"   exit {rc}"))
    skipped = len(STEPS) - len(results)
    if skipped > 0:
        print(f"  \u23F8  {skipped} step(s) not run (stopped early or filtered)")
    print()
    print(f"   {ok_count}/{len(results)} generators succeeded "
          f"in {total_elapsed:.1f}s total")

    inv = docs_inventory(here)
    if inv:
        rows, total = inv
        print()
        print(f"   docs/ inventory ({len(rows)} files, {total / 1024:.0f} KB total):")
        for rel, size in rows:
            print(f"      {rel:<32} {size / 1024:>7.0f} KB")

    if failed:
        print()
        print("\u26A0\uFE0F  SITE BUILD INCOMPLETE \u2014 see the FAILED step(s) above.")
        return 1
    print()
    print(f"\U0001F311 ECLIPSE v{SITE_VERSION} {SITE_STATUS} \u2014 site build complete.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
