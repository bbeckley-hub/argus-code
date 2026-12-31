#!/usr/bin/env python3
"""
build_all.py -- Run every PSEUDA site generator, in dependency order.

Place this script in ~/pseuda/merged/ (next to the generate_*.py files)
and run it from there:

    python3 build_all.py             # build the whole site (one pass)
    python3 build_all.py --check     # build TWICE and md5-compare every
                                     # page (the determinism gate)

What it does
------------
  1. build_compare_data.py   (data feed for the Compare page)
  2. generate_index.py       -> index.html
  3. generate_mlst.py        -> pages/mlst.html
  4. generate_past.py        -> pages/past.html
  5. generate_master.py      -> pages/master.html
  6. generate_gene_page.py   -> pages/amr.html, vir.html, plasmid.html
  7. generate_trends.py      -> trends.html
  8. generate_compare.py     -> compare.html
  9. generate_geography.py   -> geography.html
 10. generate_statistics.py  -> statistics.html
 11. generate_lineages.py    -> lineages.html
 12. generate_downloads.py   -> downloads.html
 13. generate_manual.py      -> manual.html
 14. generate_about.py       -> about.html

Every generator's own output is streamed so you see the numbers it
prints. Each step is timed and marked PASS / FAILED. A missing script
is reported and skipped. The final exit code is 0 only when every step
passed (and, with --check, every page md5 was identical across the two
passes).

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import hashlib
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent          # .../pseuda/merged
ROOT = HERE.parent                               # .../pseuda
DOCS = ROOT / "docs"

STEPS = [
    ("build_compare_data.py", [], "compare data feed (docs/data/)"),
    ("generate_index.py", [], "index.html"),
    ("generate_mlst.py", [], "pages/mlst.html"),
    ("generate_past.py", [], "pages/past.html"),
    ("generate_master.py", [], "pages/master.html"),
    ("generate_gene_page.py", ["--db", "all"],
     "pages/amr.html + pages/vir.html + pages/plasmid.html"),
    ("generate_trends.py", [], "trends.html"),
    ("generate_compare.py", [], "compare.html"),
    ("generate_geography.py", [], "geography.html"),
    ("generate_statistics.py", [], "statistics.html"),
    ("generate_lineages.py", [], "lineages.html"),
    ("generate_downloads.py", [], "downloads.html"),
    ("generate_manual.py", [], "manual.html"),
    ("generate_about.py", [], "about.html"),
]

PAGES = [
    "index.html",
    "pages/mlst.html", "pages/past.html", "pages/master.html",
    "pages/amr.html", "pages/vir.html", "pages/plasmid.html",
    "trends.html", "compare.html", "geography.html", "statistics.html",
    "lineages.html", "downloads.html", "manual.html", "about.html",
]

RULE = "=" * 62


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_step(script, extra_args):
    """Run one generator from HERE, streaming its output. Returns
    (returncode, seconds)."""
    cmd = [sys.executable, script] + extra_args
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=str(HERE))
    return proc.returncode, time.time() - t0


def run_all(pass_label):
    """Run every step once. Returns list of (script, ok, seconds)."""
    results = []
    print(RULE)
    print("PSEUDA SITE BUILD %s -- %d steps" % (pass_label, len(STEPS)))
    print(RULE)
    for i, (script, extra, label) in enumerate(STEPS, 1):
        print()
        print("[%2d/%d] %s  ->  %s" % (i, len(STEPS), script, label))
        if not (HERE / script).exists():
            print("    FAILED -- script not found in %s" % HERE)
            results.append((script, False, 0.0))
            continue
        rc, secs = run_step(script, extra)
        if rc == 0:
            print("    PASS  (%.1fs)" % secs)
            results.append((script, True, secs))
        else:
            print("    FAILED -- exit code %d  (%.1fs)" % (rc, secs))
            results.append((script, False, secs))
    return results


def snapshot_pages():
    """md5 for every known page that exists. Returns {relpath: md5}."""
    out = {}
    for rel in PAGES:
        p = DOCS / rel
        if p.exists():
            out[rel] = md5_of(p)
    return out


def report(results, check_rows):
    print()
    print(RULE)
    print("SUMMARY")
    print(RULE)
    failed = 0
    for script, ok, secs in results:
        mark = "PASS  " if ok else "FAILED"
        if not ok:
            failed += 1
        print("  %s  %-26s (%.1fs)" % (mark, script, secs))
    mismatches = 0
    if check_rows is not None:
        print()
        print("Determinism (pass 1 md5 vs pass 2 md5):")
        for rel, ok in check_rows:
            if not ok:
                mismatches += 1
            print("  %s  %s" % ("SAME  " if ok else "DIFF  ", rel))
        if not check_rows:
            print("  (no pages found to compare)")
    print()
    if failed == 0 and mismatches == 0:
        print("ALL GOOD -- site is built%s." % (
            " and deterministic" if check_rows is not None else ""))
        return 0
    print("PROBLEMS: %d step(s) failed, %d page(s) non-deterministic."
          % (failed, mismatches))
    return 1


def main():
    ap = argparse.ArgumentParser(
        description="Build the whole PSEUDA site (optionally with a "
                    "determinism check)")
    ap.add_argument("--check", action="store_true",
                    help="run every generator TWICE and md5-compare all "
                         "pages (determinism gate)")
    args = ap.parse_args()

    print("Site root : %s" % ROOT)
    print("Docs dir  : %s" % DOCS)
    print("Merged dir: %s" % HERE)

    results = run_all("(pass 1 of 2)" if args.check else "")

    check_rows = None
    if args.check:
        before = snapshot_pages()
        print()
        print(RULE)
        print("DETERMINISM CHECK -- running every generator again")
        print(RULE)
        results2 = run_all("(pass 2 of 2)")
        # merge failures from both passes
        merged = {}
        for script, ok, secs in results + results2:
            merged[script] = merged.get(script, True) and ok
        results = [(s, ok, 0.0) for s, ok in merged.items()]
        after = snapshot_pages()
        check_rows = [(rel, before.get(rel) == after.get(rel))
                      for rel in PAGES
                      if rel in before or rel in after]
        missing = [rel for rel in PAGES
                   if rel not in before and rel not in after]
        for rel in missing:
            check_rows.append((rel + " (missing)", False))

    sys.exit(report(results, check_rows))


if __name__ == "__main__":
    main()
