#!/usr/bin/env python3
"""
fix_nav.py — Rewrite the nav .links block in every SAURUS HTML page.

Handles both root-level pages (docs/*.html) and nested pages (docs/pages/*.html).
Marks the current page as .active.

Usage:
    python3 fix_nav.py                # patches current dir as root
    python3 fix_nav.py ../docs        # explicit site root
    python3 fix_nav.py --check ../docs  # dry-run: report without modifying
"""

import argparse
import re
import sys
from pathlib import Path

# =========================================================================
# CANONICAL NAVIGATION
# =========================================================================
# Order matters — this is the order shown across every page.
# 15 links: Home · 9 modules · Statistics · Geography · Lineages · Downloads · About
NAV = [
    ("Home",        "index.html"),
    ("MLST",        "pages/mlst.html"),
    ("spa",         "pages/spa.html"),
    ("SCCmec",      "pages/sccmec.html"),
    ("Capsule",     "pages/capsule.html"),
    ("agr",         "pages/agr.html"),
    ("MRSA",        "pages/mrsa.html"),
    ("AMR",         "pages/amr.html"),
    ("Virulence",   "pages/vfdb.html"),
    ("Plasmid",     "pages/plasmid.html"),
    ("Statistics",  "statistics.html"),
    ("Geography",   "geography.html"),
    ("Lineages",    "lineages.html"),
    ("Downloads",   "downloads.html"),
    ("About",       "about.html"),
]

# Match the whole <div class="links"> ... </div> block
NAV_BLOCK_RE = re.compile(
    r'(<div\s+class="links"\s*>)(.*?)(</div>)',
    re.DOTALL | re.IGNORECASE,
)


def rel_path_for(current_file: Path, target: str) -> str:
    """Compute relative path to a target given the file's location."""
    if current_file.parent.name == "pages":
        return "../" + target
    return target


def is_active(current_file: Path, target: str) -> bool:
    """Is this target the current page?"""
    return current_file.name == Path(target).name


def build_nav_inner(current_file: Path) -> str:
    """Return the inner HTML (anchor tags) for the nav."""
    lines = []
    for label, target in NAV:
        href = rel_path_for(current_file, target)
        cls = ' class="active"' if is_active(current_file, target) else ""
        lines.append(f'        <a href="{href}"{cls}>{label}</a>')
    return "\n".join(lines)


def patch_file(path: Path, root: Path, check_only: bool = False) -> str:
    try:
        html = path.read_text(encoding="utf-8")
    except Exception as e:
        print(f"  ⚠️  read error on {path.name}: {e}")
        return "error"

    if '<div class="links">' not in html:
        print(f"  ⚠️  no nav block in {path.name}")
        return "no-nav"

    expected_block = f'<div class="links">\n{build_nav_inner(path)}\n    </div>'
    if expected_block in html:
        print(f"  · {path.relative_to(root)} (already correct)")
        return "already"

    if check_only:
        print(f"  ✗ {path.relative_to(root)} — needs patching")
        return "patched"

    replacement = f'<div class="links">\n{build_nav_inner(path)}\n    </div>'
    new_html, n = NAV_BLOCK_RE.subn(replacement, html, count=1)

    if n == 0:
        print(f"  ⚠️  regex did not match in {path.name}")
        return "error"

    path.write_text(new_html, encoding="utf-8")
    print(f"  ✓ {path.relative_to(root)}")
    return "patched"


def main():
    ap = argparse.ArgumentParser(description="Fix the nav across all SAURUS HTML pages")
    ap.add_argument("root", nargs="?", default=None,
                    help="Site root (folder containing index.html). Default: current dir.")
    ap.add_argument("--check", action="store_true",
                    help="Dry-run: report what would change without modifying files.")
    args = ap.parse_args()

    root = Path(args.root).resolve() if args.root else Path.cwd().resolve()

    print("=" * 64)
    print(f"SAURUS NAV FIXER  →  {root}")
    print(f"Mode: {'CHECK ONLY' if args.check else 'PATCH'}")
    print(f"Target nav: {len(NAV)} links")
    print("=" * 64)

    if not (root / "index.html").exists():
        print(f"❌ Not a site root (no index.html): {root}")
        print(f"   Run with: python3 fix_nav.py /path/to/docs")
        sys.exit(1)

    targets = sorted(
        list(root.glob("*.html")) + list((root / "pages").glob("*.html"))
    )

    if not targets:
        print("❌ No HTML files found")
        sys.exit(1)

    counts = {"patched": 0, "already": 0, "no-nav": 0, "error": 0}
    for f in targets:
        result = patch_file(f, root, check_only=args.check)
        counts[result] += 1

    print()
    print("─" * 64)
    print(f"  Patched:  {counts['patched']}")
    print(f"  Already:  {counts['already']}")
    print(f"  No nav:   {counts['no-nav']}")
    print(f"  Errors:   {counts['error']}")
    print(f"  Total:    {len(targets)}")
    print("─" * 64)

    if counts["error"] or counts["no-nav"]:
        sys.exit(2)


if __name__ == "__main__":
    main()
