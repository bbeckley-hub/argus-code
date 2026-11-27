
#!/usr/bin/env python3
"""install_mrsa.py -- Install canonical generate_mrsa.py (SAURUS MRSA v2 page).

This is a fully self-contained installer for the rewritten v2 MRSA page
generator. It replaces (or creates) generate_mrsa.py in one shot.

Why an installer instead of a raw paste: the v2 generator is ~87 KB, and
multi-part chat pastes of that size can drift. This script embeds the
canonical file as gzip+base64 and verifies it against an internal sha256
BEFORE touching anything, so paste corruption fails loudly and leaves your
file untouched.

What the v2 MRSA page adds over v0.2.x:
  - chunked JSON loading (pages/data/mrsa_genomes.001.json + aggregates),
    progressive render after chunk 1 -- no more multi-MB single HTML file;
  - Collection Year range filter (from/to) + Continent field;
  - full NCBI QC block (CheckM completeness/contamination, genome size,
    N50, coverage, assembly level, ...) merged from metadata.tsv;
  - Columns panel v2 with Show all / Reset + saved state
    (storage key: saurus_mrsa_cols_v2);
  - datalist filters (MLST / CC / spa / source: type-to-search with an
    exact-match guard so partial text never silently filters);
  - MRSA Breakdown cross-tabs shipped inside the aggregates JSON
    (stats["cross_tabs"]) so they render from chunk-1 data;
  - dual MRSA status logic preserved: CGE SCCmecFinder preferred,
    SCCmec (rPET) fallback;
  - 7 export formats on the visible columns.

It is safe to run repeatedly:
  - verifies the embedded payload against an internal sha256 before
    touching anything (paste corruption => loud failure, file untouched);
  - backs up your current file to generate_mrsa.py.bak (never overwrites
    an existing backup);
  - compiles the installed file before declaring success;
  - runs 14 structural checks on the result;
  - if the file already IS the canonical version, says so and exits 0.

Usage (from ~/saurus/merged):
    python3 install_mrsa.py            # install / repair
    python3 install_mrsa.py --check    # check payload + current state only
    python3 install_mrsa.py generate_mrsa.py   # different target path

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import sys
import hashlib
import gzip
import base64
import shutil
from pathlib import Path

CANON_SIZE = 86825
CANON_SHA = "7e39fcc3c6195a7371fba41cdd96a170d286500c09ef1e61ba208b14a0fcc8a9"

# gzip + base64 of the full canonical generate_mrsa.py (86,825 bytes)
B64 = (
    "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"
    "LFqEMuXP1Nm155LrYUuJW10tRm1zrxwH85UebiJ8r5bAiw90DFjjm2RskybSK8Ri2b1vkyaVKkcVz0l6VohTEWGnU56ODOJY"
    "ar7z3OXFfv53/3bDcEttW4lYguiPWm7qVcD8+/9dh9ldoS8UYeItWVVA/58HA5WLB/Jrk2Xk/s5GRrLG4dyNYrPHjL1TakGA"
    "Iv1TcW+3oFJaFg3F8zB6wFJuKJsCxtIhJ2KAeRNWm1Mr3OaM5o/s5VEoGraiXjVIW7R3n4169MZXy5vSQ21KA+S23nbehZG3"
    "9XjrcRlK+iAo28PdrfFjYaMiBq15EJa1miCiyAOhBylabxdsSotgXRkzJ6Q9iUfeOE31pV9BvtKawlTNCA8o2WqOhr479vOa"
    "Xf9Rxx1rNeV9S+v2hZV9ZLPxK0KuYAgeTM/OSnrep28VQrpCKJsRvP0X7DSO4o0m/nG9GG+AjGISgULb8D5pl/yR/0Tv0uPR"
    "1u7oySfvUuTe1/tpXWDbAO3TjnR37Po7dkflJyOLvKb50w54BwSpNuCd7cdP3K6lZ48reoaoupPkTyK4PoCqiOpJOdisaoSZ"
    "qnPCHiTbeJ0T28K17X2lSdKtR52Or9X5lj1I+mKds8P10nPtnCpKz7bnzlt4c+bORxzVjzap1Lolsdz9VFiuMqcehCWM0i+T"
    "cXRJ0McWBvfqwsPm2Yq4bd6FE8YeNplkvYdOXFXvhD1oIsp637KHTUZR71tb/8bbYJWMtZV1uNV1d816tv553ng47mp06e74"
    "O08K9Wz98/yvxtsanuPu1napnkVAjf3RSKPnExeMyi2j3u+s/SsInEdf7ew8NttDOfUL5wB/QeqTrogVBPika73s1y+VEfg0"
    "XGsK6Olguju7ne1R1YYgVZmB1aRXGT7a2e48WVkljG/MKnx7r6IK9rfFLyi3nlxbSaGKsyQFTiNCjoLZA/bRa+1h4rvXeKtx"
    "C88VGF7nDzpuQMd45HEDcUpHbcjnjVUdLlgfH3av2K6St+xBnrICmtPtcnjyI+NwQsmRvSIWcJ0L2XJUpGLm3cfnv+7on727"
    "bfK4tobuaOJbfXbSw1TkQINIWyvlTiHGZ8fuiDbxszsvdzr2XRcbyyl/pt25VSqeOy6L20GWPtCWiXVNsIG2OY/yTXLlHhA7"
    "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"
)
def canon_bytes() -> bytes:
    """Decode + verify the embedded canonical file. Fail loudly on corruption."""
    raw = "".join(B64).strip().replace("\n", "")
    if not raw:
        print("\u274c Embedded payload is empty -- the install script was cut off.")
        print("   Re-copy the missing part(s) and re-run.", file=sys.stderr)
        sys.exit(2)
    try:
        data = gzip.decompress(base64.b64decode(raw, validate=True))
    except Exception as e:
        print("\u274c Embedded payload is corrupt (%s)." % e, file=sys.stderr)
        print("   The install script itself was damaged in transit \u2014 re-copy it.", file=sys.stderr)
        sys.exit(2)
    if len(data) != CANON_SIZE:
        print("\u274c Embedded payload size mismatch: %d (expected %d)" % (len(data), CANON_SIZE), file=sys.stderr)
        sys.exit(2)
    got = hashlib.sha256(data).hexdigest()
    if got != CANON_SHA:
        print("\u274c Embedded payload sha mismatch: %s" % got, file=sys.stderr)
        print("   expected:                              %s" % CANON_SHA, file=sys.stderr)
        sys.exit(2)
    return data


def py_compile(path: Path):
    import py_compile, tempfile
    with tempfile.TemporaryDirectory() as td:
        py_compile.compile(str(path), cfile=str(Path(td) / "x.pyc"), doraise=True)


CHECKS = [
    ("build_html defined exactly once",   lambda t: t.count("def build_html(") == 1),
    ("module config defined once",        lambda t: t.count('MODULE_KEY      = "mrsa"') == 1),
    ("chunk size 12800",                  lambda t: "CHUNK_SIZE      = 12800" in t),
    ("master merge (six inputs) wired",   lambda t: "def merge_all(" in t and "def load_mlst(" in t),
    ("ST->CC majority-vote lookup",       lambda t: "def load_st_to_cc(" in t),
    ("cross-tabs computed",               lambda t: "def compute_cross_tabs(" in t),
    ("cross-tabs shipped in aggregates",  lambda t: 'stats["cross_tabs"] = cross_tabs' in t),
    ("dual SCCmec callers (CGE + rPET)",  lambda t: "sccmec_cge_all.tsv" in t and "sccmec_rpet_all.tsv" in t),
    ("columns panel key saurus_mrsa_cols_v2", lambda t: "saurus_mrsa_cols_v2" in t),
    ("CGE SCCmecFinder credit present",   lambda t: "cge.food.dtu.dk/services/SCCmecFinder" in t),
    ("year range filter wired",           lambda t: "year-from" in t and "year-to" in t),
    ("chunked genomes naming",            lambda t: 'f"{MODULE_KEY}_genomes.{i + 1:03d}.json"' in t),
    ("page JS init present",              lambda t: "async function init()" in t),
    ("single main guard",                 lambda t: t.count('if __name__ == "__main__":') == 1),
]


def run_checks(text: str, payload: bytes):
    ok = 0
    for name, fn in CHECKS:
        if fn(text):
            print("   \u2705 %s" % name)
            ok += 1
        else:
            print("   \u274c %s" % name)
    if ok != len(CHECKS):
        print("\u274c Post-install checks failed (%d/%d)." % (ok, len(CHECKS)), file=sys.stderr)
        bak = Path("generate_mrsa.py.bak")
        if bak.exists():
            shutil.copy2(bak, "generate_mrsa.py")
            print("   previous file restored from generate_mrsa.py.bak", file=sys.stderr)
        sys.exit(3)
    if hashlib.sha256(payload).hexdigest() != CANON_SHA:
        print("\u274c written file does not hash to canonical", file=sys.stderr)
        sys.exit(3)


def main():
    check_only = "--check" in sys.argv
    pos = [a for a in sys.argv[1:] if a != "--check"]
    target = Path(pos[0]) if pos else Path("generate_mrsa.py")

    data = canon_bytes()
    print("\U0001f4e6 canonical payload: %s bytes, sha256 %s\u2026" % (f"{len(data):,}", CANON_SHA[:12]))

    if check_only:
        print("\u2705 payload OK. Embedded canonical generator is intact.")
        if target.exists() and hashlib.sha256(target.read_bytes()).hexdigest() == CANON_SHA:
            print("\u2705 %s is already installed and canonical." % target)
        return

    if target.exists():
        cur = target.read_bytes()
        if hashlib.sha256(cur).hexdigest() == CANON_SHA:
            print("\u2705 %s is already the canonical version \u2014 nothing to do." % target)
            return

    bak = target.with_suffix(target.suffix + ".bak")
    if target.exists() and not bak.exists():
        shutil.copy2(target, bak)
        print("\U0001f4be backup: %s" % bak)

    print("\U0001f527 installing canonical v2 generator to %s" % target)
    target.write_bytes(data)

    print("\U0001f9ee compiling\u2026")
    try:
        py_compile(target)
    except Exception as e:
        bak = target.with_suffix(target.suffix + ".bak")
        if bak.exists():
            shutil.copy2(bak, target)
            print("   previous file restored from %s" % bak, file=sys.stderr)
        print("\u274c installed generator failed to compile: %s" % e, file=sys.stderr)
        sys.exit(3)
    print("   \u2705 compiles cleanly")

    text = target.read_text(encoding="utf-8")
    run_checks(text, target.read_bytes())

    print("\u2705 %s installed, compiled, verified." % target)
    print("   Now run: python generate_mrsa.py   (from ~/saurus/merged)")


if __name__ == "__main__":
    main()
