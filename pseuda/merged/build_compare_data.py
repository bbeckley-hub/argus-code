#!/usr/bin/env python3
"""
build_compare_data.py — PSEUDA comparison data builder (pre-compute JSON).

Reads:   merged/{metadata,mlst_all,past_all,amr_all,vir_all,plasmid_all}.tsv
Writes:  docs/data/compare_data.json

Reuses the verbatim cleaners and headline maps from generate_trends.py and
generate_gene_page.py (both live in the same directory) so every page agrees
on token rules (THE BETTER WAY) and family labels.

Compare modes: ST (Pasteur) · O-antigen (PAST) · Country · Source · Year.
Each profile carries: n, carbapenemase rate, exoU/exoS T3SS split, year range,
top ST/O/AMR families/virulence genes/replicons/countries/sources.

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import sys
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter

GENERATED_AT = datetime.now().strftime('%Y-%m-%d %H:%M')

HERE   = Path(__file__).resolve().parent
ROOT   = HERE.parent
MERGED = ROOT / "merged"
DOCS   = ROOT / "docs"

METADATA = MERGED / "metadata.tsv"
MLST     = MERGED / "mlst_all.tsv"
PAST     = MERGED / "past_all.tsv"
AMR      = MERGED / "amr_all.tsv"
VIR      = MERGED / "vir_all.tsv"
PLASMID  = MERGED / "plasmid_all.tsv"

TOP_N      = 8      # entries per share list in each profile
MODE_ST    = 60     # values offered per dropdown
MODE_OS    = 60
MODE_CTRY  = 60
MODE_SRC   = 40


# ---------------------------------------------------------------------------
# Verbatim rule sources — import from sibling generators
# ---------------------------------------------------------------------------
def _load_module(name, path):
    import importlib.util
    if not path.exists():
        raise SystemExit(f"❌ {path.name} not found — it must sit next to "
                         f"{Path(__file__).name} in merged/")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


_gt  = _load_module("pseuda_trends", HERE / "generate_trends.py")
_ggp = _load_module("pseuda_gene_page", HERE / "generate_gene_page.py")

HEADLINE_VIR     = _ggp.HEADLINE_GENES["vir"]
HEADLINE_PLASMID = _ggp.HEADLINE_GENES["plasmid"]


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------
def clean_country(raw):
    c = (raw or "").strip()
    if c.lower() in _gt.NA_TOKENS:
        return ""
    return _gt.COUNTRY_FIXES.get(c.lower(), c)


def clean_source(raw):
    s = (raw or "").strip()
    return "" if s.lower() in _gt.NA_TOKENS else s


def load_metadata(path):
    meta = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found")
        return meta
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = _gt.norm_acc(row.get("accession"))
            if not acc:
                continue
            meta[acc] = {
                "country": clean_country(row.get("country")),
                "source":  clean_source(row.get("source")),
                "year":    (row.get("year") or "").strip(),
            }
    return meta


def compile_headline(headline):
    """(len, regex, label) triples, longest-first — same trick as trends."""
    compiled = []
    for g in headline:
        for p in g["patterns"]:
            import re
            compiled.append((len(p), re.compile("^" + re.escape(p), re.I),
                             g["label"]))
    compiled.sort(key=lambda x: -x[0])
    return compiled


def load_named(path, headline):
    """acc -> set of headline labels (prefix match, longest first)."""
    out = {}
    if not path.exists():
        print(f"⚠️  {path.name} not found — layer skipped")
        return out
    compiled = compile_headline(headline)
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = _gt.norm_acc(row.get("accession"))
            gene = (row.get("gene") or "").strip()
            if not acc or not gene:
                continue
            for _, rx, label in compiled:
                if rx.match(gene):
                    out.setdefault(acc, set()).add(label)
                    break
    return out


# ---------------------------------------------------------------------------
# Row join + profiles
# ---------------------------------------------------------------------------
def build_rows(meta, st_map, o_map, fams, carba, virs, plas):
    """One row per accession in the typing base set (mlst ∪ past)."""
    base = set(st_map) | set(o_map)
    rows = []
    for acc in base:
        m = meta.get(acc, {})
        vset = virs.get(acc, set())
        rows.append({
            "country": m.get("country", ""),
            "source":  m.get("source", ""),
            "year":    m.get("year", ""),
            "st":      st_map.get(acc, "") or "",
            "o":       o_map.get(acc, "") or "",
            "carba":   1 if carba.get(acc) else 0,
            "exou":    1 if "exoU" in vset else 0,
            "exos":    1 if "exoS" in vset else 0,
            "fams":    sorted(fams.get(acc, ())),
            "virs":    sorted(vset),
            "plas":    sorted(plas.get(acc, ())),
        })
    return rows


def shares(counter, n=TOP_N):
    """[{value, count, pct}] for top N — pct within the counter.
    Deterministic: ties broken alphabetically (set iteration order is
    hash-randomized, so plain most_common() could flip tied members)."""
    total = sum(counter.values())
    if not total:
        return []
    ranked = sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))
    return [{"value": k, "count": v, "pct": round(v / total * 100, 1)}
            for k, v in ranked[:n] if k]


def profile(rows):
    n = len(rows)
    if n == 0:
        return {"n": 0}

    carba_n = sum(r["carba"] for r in rows)
    exou_n  = sum(r["exou"] for r in rows)
    exos_n  = sum(r["exos"] for r in rows)
    t3ss    = exou_n + exos_n

    years = [int(r["year"]) for r in rows if r["year"].isdigit()]

    c_st, c_o = Counter(), Counter()
    c_ctry, c_src = Counter(), Counter()
    c_fam, c_vir, c_plas = Counter(), Counter(), Counter()
    for r in rows:
        if r["st"]:          c_st.update([r["st"]])
        if r["o"]:           c_o.update([r["o"]])
        if r["country"]:     c_ctry.update([r["country"]])
        if r["source"]:      c_src.update([r["source"]])
        if r["fams"]:        c_fam.update(r["fams"])
        if r["virs"]:        c_vir.update(r["virs"])
        if r["plas"]:        c_plas.update(r["plas"])

    return {
        "n": n,
        "carba_n": carba_n,
        "carba_pct": round(carba_n / n * 100, 1) if n else 0,
        "exou_n": exou_n,
        "exos_n": exos_n,
        "exou_pct": round(exou_n / t3ss * 100, 1) if t3ss else 0,
        "year_min": min(years) if years else None,
        "year_max": max(years) if years else None,
        "top_st":      shares(c_st),
        "top_o":       shares(c_o),
        "top_fam":     shares(c_fam),
        "top_vir":     shares(c_vir),
        "top_plasmid": shares(c_plas),
        "top_country": shares(c_ctry),
        "top_source":  shares(c_src),
    }


# ---------------------------------------------------------------------------
# JSON assembly
# ---------------------------------------------------------------------------
def top_values(counter, n):
    ranked = sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))
    return [k for k, _ in ranked[:n] if k]


def build_json(rows):
    print(f"   {len(rows):,} rows in comparison base set")

    c_st    = Counter(r["st"] for r in rows if r["st"])
    c_o     = Counter(r["o"] for r in rows if r["o"])
    c_ctry  = Counter(r["country"] for r in rows if r["country"])
    c_src   = Counter(r["source"] for r in rows if r["source"])
    years   = sorted({int(r["year"]) for r in rows if r["year"].isdigit()},
                     reverse=True)

    modes = {
        "st":      {"label": "Sequence Type (Pasteur)", "values": top_values(c_st, MODE_ST)},
        "o":       {"label": "O-antigen (PAST)",        "values": top_values(c_o, MODE_OS)},
        "country": {"label": "Country",                 "values": top_values(c_ctry, MODE_CTRY)},
        "source":  {"label": "Intake Source",           "values": top_values(c_src, MODE_SRC)},
        "year":    {"label": "Collection Year",         "values": [str(y) for y in years]},
    }

    profiles = {}
    for mode, m in modes.items():
        profiles[mode] = {}
        for v in m["values"]:
            subset = [r for r in rows if r[mode] == v]
            profiles[mode][v] = profile(subset)
        print(f"   mode {mode}: {len(m['values'])} values profiled")

    return {
        "generated_at": GENERATED_AT,
        "modes": modes,
        "profiles": profiles,
        "total_rows": len(rows),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Build PSEUDA compare data JSON")
    ap.add_argument("--outdir", default=str(DOCS / "data"),
                    help=f"Output directory (default: {DOCS / 'data'})")
    args = ap.parse_args()
    out_dir = Path(args.outdir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "compare_data.json"

    print("=" * 60)
    print("PSEUDA COMPARE DATA BUILDER")
    print("=" * 60)

    print("📖 Loading metadata...")
    meta = load_metadata(METADATA)
    print(f"   {len(meta):,} accessions")

    print("📖 Loading typing lookups (verbatim trends cleaners)...")
    st_map, o_map = _gt.load_typing(MLST, PAST)
    n_st = sum(1 for v in st_map.values() if v)
    n_o = sum(1 for v in o_map.values() if v)
    print(f"   ST (Pasteur): {n_st:,} typed · O (PAST): {n_o:,} typed")

    print("📖 Loading AMR families + carbapenemases (verbatim trends loader)...")
    fams, carba = _gt.load_amr(AMR)
    print(f"   {len(fams):,} genomes with AMR hits · "
          f"{sum(1 for v in carba.values() if v):,} with carbapenemases")

    print("📖 Loading virulence + plasmid headline layers...")
    virs = load_named(VIR, HEADLINE_VIR)
    print(f"   {len(virs):,} genomes with headline virulence genes")
    plas = load_named(PLASMID, HEADLINE_PLASMID)
    print(f"   {len(plas):,} genomes with headline replicons")

    print("🔗 Joining rows...")
    rows = build_rows(meta, st_map, o_map, fams, carba, virs, plas)

    print("📊 Building comparison profiles...")
    data = build_json(rows)

    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, separators=(",", ":"))
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
