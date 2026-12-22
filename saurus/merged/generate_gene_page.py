#!/usr/bin/env python3
"""
generate_gene_page.py — Build a genome-retrieval page for SAURUS gene databases.

Primary use case: user picks up to 5 genes, gets back the list of genomes
that carry them, and exports the accessions.

Reads:
  <db>_all.tsv        (long format: accession | gene | num_hits | identities | db)
  <db>_gene_freq.tsv  (frequency table)

Writes:
  <db>.html           (interactive page — HTML + freq table inline)
  <db>_samples.json   (sample → gene index, lazy-loaded via fetch)

Databases: --db {amr, vfdb, plasmid}

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import csv
import json
import re
import sys
import argparse
import saurus_common
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

_GENERATED_AT = datetime.now().strftime('%Y-%m-%d %H:%M')

# =========================================================================
# DATABASE CONFIG
# =========================================================================
DB_CONFIG = {
    "amr": {
        "key":          "amr",
        "title":        "Antimicrobial Resistance Genes",
        "subtitle":     "Search & retrieve genomes by resistance determinants",
        "accent":       "#dc2626",
        "freq_tsv":     "amr_gene_freq.tsv",
        "raw_tsv":      "amr_all.tsv",
        "index_json":   "amr_samples.json",
        "out_html":     "amr.html",
        "short_name":   "AMR",
        "icon":         "💊",
    },
    "vfdb": {
        "key":          "vfdb",
        "title":        "Virulence Factors",
        "subtitle":     "Search & retrieve genomes by virulence determinants",
        "accent":       "#e11d48",
        "freq_tsv":     "vfdb_gene_freq.tsv",
        "raw_tsv":      "vfdb_all.tsv",
        "index_json":   "vfdb_samples.json",
        "out_html":     "vfdb.html",
        "short_name":   "Virulence",
        "icon":         "🦠",
    },
    "plasmid": {
        "key":          "plasmid",
        "title":        "Plasmid Replicons",
        "subtitle":     "Search & retrieve genomes by plasmid replicon content",
        "accent":       "#673ab7",
        "freq_tsv":     "plasmid_gene_freq.tsv",
        "raw_tsv":      "plasmid_all.tsv",
        "index_json":   "plasmid_samples.json",
        "out_html":     "plasmid.html",
        "short_name":   "Plasmid",
        "icon":         "🔌",
    },
}


# ---------------------------------------------------------------------------
# Headline genes — the curated set that appears as chips in the UI
# Each entry: {"id": stable key, "label": shown to user, "patterns": [gene prefixes]}
# ---------------------------------------------------------------------------
HEADLINE_GENES = {
    "amr": [
        {"id": "meca",      "label": "mecA",        "patterns": ["mecA"]},
        {"id": "mecc",      "label": "mecC",        "patterns": ["mecC"]},
        {"id": "blaz",      "label": "blaZ",        "patterns": ["blaZ"]},
        {"id": "ctxm",      "label": "blaCTX-M",    "patterns": ["blaCTX-M"]},
        {"id": "kpc",       "label": "blaKPC",      "patterns": ["blaKPC"]},
        {"id": "oxa",       "label": "blaOXA",      "patterns": ["blaOXA"]},
        {"id": "shv",       "label": "blaSHV",      "patterns": ["blaSHV"]},
        {"id": "tem",       "label": "blaTEM",      "patterns": ["blaTEM"]},
        {"id": "vana",      "label": "vanA",        "patterns": ["vanA"]},
        {"id": "vanb",      "label": "vanB",        "patterns": ["vanB"]},
        {"id": "erma",      "label": "erm(A)",      "patterns": ["erm(A)"]},
        {"id": "ermb",      "label": "erm(B)",      "patterns": ["erm(B)"]},
        {"id": "ermc",      "label": "erm(C)",      "patterns": ["erm(C)"]},
        {"id": "ermt",      "label": "erm(T)",      "patterns": ["erm(T)"]},
        {"id": "ermx",      "label": "erm(X)",      "patterns": ["erm(X)"]},
        {"id": "msra",      "label": "msr(A)",      "patterns": ["msr(A)"]},
        {"id": "mphc",      "label": "mph(C)",      "patterns": ["mph(C)"]},
        {"id": "lnua",      "label": "lnu(A)",      "patterns": ["lnu(A)"]},
        {"id": "tetk",      "label": "tet(K)",      "patterns": ["tet(K)"]},
        {"id": "tetl",      "label": "tet(L)",      "patterns": ["tet(L)"]},
        {"id": "tetm",      "label": "tet(M)",      "patterns": ["tet(M)"]},
        {"id": "teto",      "label": "tet(O)",      "patterns": ["tet(O)"]},
        {"id": "tets",      "label": "tet(S)",      "patterns": ["tet(S)"]},
        {"id": "tetw",      "label": "tet(W)",      "patterns": ["tet(W)"]},
        {"id": "aac6aph2",  "label": "aac(6')-aph(2'')", "patterns": ["aac(6')-aph(2'')"]},
        {"id": "aadd",      "label": "aadD",        "patterns": ["aadD"]},
        {"id": "ant9",      "label": "ant(9)-Ia",   "patterns": ["ant(9)-Ia"]},
        {"id": "aph3",      "label": "aph(3')-III", "patterns": ["aph(3')-III"]},
        {"id": "dfra",      "label": "dfrA",        "patterns": ["dfrA"]},
        {"id": "dfrg",      "label": "dfrG",        "patterns": ["dfrG"]},
        {"id": "cat",       "label": "cat",         "patterns": ["cat"]},
        {"id": "cfr",       "label": "cfr",         "patterns": ["cfr"]},
        {"id": "fosb",      "label": "fosB",        "patterns": ["fosB"]},
        {"id": "sul1",      "label": "sul1",        "patterns": ["sul1"]},
        {"id": "sul2",      "label": "sul2",        "patterns": ["sul2"]},
        {"id": "mupa",      "label": "mupA",        "patterns": ["mupA"]},
        {"id": "optra",     "label": "optrA",       "patterns": ["optrA"]},
        {"id": "poxta",     "label": "poxtA",       "patterns": ["poxtA"]},
        {"id": "fusb",      "label": "fusB",        "patterns": ["fusB"]},
        {"id": "fusc",      "label": "fusC",        "patterns": ["fusC"]},
        {"id": "fexa",      "label": "fexA",        "patterns": ["fexA"]},
        {"id": "fexb",      "label": "fexB",        "patterns": ["fexB"]},
        {"id": "vgaa",      "label": "vga(A)",      "patterns": ["vga(A)"]},
        {"id": "lsaa",      "label": "lsa(A)",      "patterns": ["lsa(A)"]},
        {"id": "qnr",       "label": "qnr",         "patterns": ["qnrB", "qnrD", "qnrS"]},
    ],
    "vfdb": [
        {"id": "pvl",       "label": "PVL",         "patterns": ["lukS-PV", "lukF-PV"],
         "desc": "Panton-Valentine leukocidin"},
        {"id": "tsst",      "label": "TSST-1",      "patterns": ["tsst"],
         "desc": "Toxic shock syndrome toxin 1"},
        {"id": "ent",       "label": "Enterotoxin", "patterns": [
            "sea","seb","sec","sed","see","seg","seh","sei","sej","sek",
            "sel","sem","sen","seo","sep","seq","ser","seu"],
         "desc": "Any staphylococcal enterotoxin"},
        {"id": "eta",       "label": "eta",         "patterns": ["eta"],
         "desc": "Exfoliative toxin A"},
        {"id": "etb",       "label": "etb",         "patterns": ["etb"],
         "desc": "Exfoliative toxin B"},
        {"id": "hla",       "label": "hla",         "patterns": ["hla", "hly/hla"],
         "desc": "Alpha-hemolysin"},
        {"id": "hlb",       "label": "hlb",         "patterns": ["hlb"],
         "desc": "Beta-hemolysin"},
        {"id": "hld",       "label": "hld",         "patterns": ["hld"],
         "desc": "Delta-hemolysin"},
        {"id": "hlg",       "label": "hlg (A/B/C)", "patterns": ["hlgA", "hlgB", "hlgC"],
         "desc": "Gamma-hemolysin"},
        {"id": "icaa",      "label": "icaA",        "patterns": ["icaA"]},
        {"id": "icab",      "label": "icaB",        "patterns": ["icaB"]},
        {"id": "icac",      "label": "icaC",        "patterns": ["icaC"]},
        {"id": "icad",      "label": "icaD",        "patterns": ["icaD"]},
        {"id": "cap8",      "label": "cap8",        "patterns": [
            "cap8B","cap8C","cap8D","cap8E","cap8F","cap8G","cap8H","cap8I",
            "cap8J","cap8K","cap8L","cap8M","cap8O","cap8P"]},
        {"id": "scn",       "label": "scn",         "patterns": ["scn"],
         "desc": "Staphylokinase complement inhibitor"},
        {"id": "sak",       "label": "sak",         "patterns": ["sak"],
         "desc": "Staphylokinase"},
        {"id": "clfa",      "label": "clfA",        "patterns": ["clfA"]},
        {"id": "clfb",      "label": "clfB",        "patterns": ["clfB"]},
        {"id": "fnba",      "label": "fnbA",        "patterns": ["fnbA"]},
        {"id": "fnbb",      "label": "fnbB",        "patterns": ["fnbB"]},
        {"id": "sdrc",      "label": "sdrC",        "patterns": ["sdrC"]},
        {"id": "sdrd",      "label": "sdrD",        "patterns": ["sdrD"]},
        {"id": "sdre",      "label": "sdrE",        "patterns": ["sdrE"]},
        {"id": "cna",       "label": "cna",         "patterns": ["cna"]},
        {"id": "adsa",      "label": "adsA",        "patterns": ["adsA"]},
        {"id": "aur",       "label": "aur",         "patterns": ["aur"]},
        {"id": "sbi",       "label": "sbi",         "patterns": ["sbi"]},
        {"id": "isd",       "label": "isd (iron uptake)",
         "patterns": ["isdA","isdB","isdC","isdD","isdE","isdF","isdG","isdI"]},
    ],
    "plasmid": [
        {"id": "rep7c",     "label": "rep7c",       "patterns": ["rep7c"]},
        {"id": "rep7a",     "label": "rep7a",       "patterns": ["rep7a"]},
        {"id": "rep7b",     "label": "rep7b",       "patterns": ["rep7b"]},
        {"id": "rep7de",    "label": "rep7de",      "patterns": ["rep7de"]},
        {"id": "rep5a",     "label": "rep5a",       "patterns": ["rep5a"]},
        {"id": "rep5b",     "label": "rep5b",       "patterns": ["rep5b"]},
        {"id": "rep5c",     "label": "rep5c",       "patterns": ["rep5c"]},
        {"id": "rep5d",     "label": "rep5d",       "patterns": ["rep5d"]},
        {"id": "rep5e",     "label": "rep5e",       "patterns": ["rep5e"]},
        {"id": "rep10",     "label": "rep10",       "patterns": ["rep10"]},
        {"id": "rep16",     "label": "rep16",       "patterns": ["rep16"]},
        {"id": "rep19",     "label": "rep19",       "patterns": ["rep19"]},
        {"id": "rep20",     "label": "rep20",       "patterns": ["rep20"]},
        {"id": "rep21",     "label": "rep21",       "patterns": ["rep21"]},
        {"id": "rep22",     "label": "rep22",       "patterns": ["rep22"]},
        {"id": "rep24",     "label": "rep24",       "patterns": ["rep24"]},
        {"id": "repUS43",   "label": "repUS43",     "patterns": ["repUS43"]},
        {"id": "repUS12",   "label": "repUS12",     "patterns": ["repUS12"]},
        {"id": "repUS10",   "label": "repUS10",     "patterns": ["repUS10"]},
        {"id": "repUS16",   "label": "repUS16",     "patterns": ["repUS16"]},
        {"id": "pusa01",    "label": "pUSA01",      "patterns": ["pUSA01"]},
        {"id": "pusa02",    "label": "pUSA02",      "patterns": ["pUSA02"]},
        {"id": "pn315",     "label": "pN315",       "patterns": ["pN315"]},
        {"id": "ptw20",     "label": "pTW20",       "patterns": ["pTW20"]},
        {"id": "ps0385",    "label": "pS0385",      "patterns": ["pS0385"]},
        {"id": "incfii",    "label": "IncFII",      "patterns": ["IncFII"]},
        {"id": "incfib",    "label": "IncFIB",      "patterns": ["IncFIB"]},
        {"id": "incx1",     "label": "IncX1",       "patterns": ["IncX1"]},
    ],
}


# ---------------------------------------------------------------------------
# Building the sample index
# ---------------------------------------------------------------------------
ALLELE_SUFFIX_RE = re.compile(r"_\d+$")

def load_vocab(freq_path):
    """Curated gene vocabulary straight from the freq table."""
    return [r["gene"] for r in load_freq(freq_path)]


def expand_headline(headline, vocab_genes):
    """Add one chip per curated gene not covered by a headline pattern,
    so the search index spans the full curated set (174/26/177)."""
    compiled = []
    for g in headline:
        for pat in g["patterns"]:
            compiled.append((len(pat), re.compile(
                r"^" + re.escape(pat) + r"(?:\d+)?(?:_\d+|$|\()",
                re.IGNORECASE)))
    covered = set()
    for v in vocab_genes:
        for _, rx in compiled:
            if rx.match(v):
                covered.add(v)
                break
    extras = [{"id": "g_" + re.sub(r"[^A-Za-z0-9]+", "_", v).strip("_"),
               "label": v, "patterns": [v]}
              for v in sorted(set(vocab_genes) - covered)]
    print(f"   chips: {len(headline)} curated + {len(extras)} auto-added "
          f"from freq table")
    return headline + extras


_NA_TOKENS = {"", "na", "n/a", "none", "nan", "-", "missing",
              "not collected", "not provided", "unknown"}

def _clean_meta(v):
    """Metadata cells like 'NA' / 'missing' count as absent."""
    v = (v or "").strip()
    return "" if v.lower() in _NA_TOKENS else v

# GCA_/GCF_ accession -> numeric part ("GCF_000009585.1" -> "000009585")
_ACC_NUM_RE = re.compile(r"GC[AF]_(\d+)")

def build_sample_index(all_tsv_path, headline_genes, meta=None):
    """Return (gene_meta, samples_dict)."""
    # Compile one regex per headline pattern; longest patterns first
    compiled = []
    for idx, g in enumerate(headline_genes):
        for p in g["patterns"]:
            regex = re.compile(
                r"^" + re.escape(p) + r"(?:\d+)?(?:_\d+|$|\()",
                re.IGNORECASE,
            )
            compiled.append((len(p), regex, idx))
    compiled.sort(key=lambda x: -x[0])

    samples_sets = defaultdict(set)
    gene_counts = Counter()
    unmatched = Counter()

    print(f"   Reading {all_tsv_path.name}...")
    with open(all_tsv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        n = 0
        for row in reader:
            n += 1
            if n % 1_000_000 == 0:
                print(f"      ... {n:,} rows")
            raw = (row.get("gene") or "").strip()
            if not raw:
                continue
            acc = (row.get("accession") or "").strip()
            if not acc:
                continue
            matched = None
            for _, regex, idx in compiled:
                if regex.match(raw):
                    matched = idx
                    break
            if matched is None:
                unmatched[raw] += 1
                continue
            samples_sets[acc].add(matched)
            gene_counts[matched] += 1

    if unmatched:
        print(f"   Top unmatched genes ({len(unmatched)} unique):")
        for g, c in unmatched.most_common(5):
            print(f"      {g}: {c:,}")

    # Numeric-part lookup: gene TSVs only carry accessions, so the metadata
    # join is accession-level. A GCA_x.y key resolves to GCF_x.z metadata
    # (and vice versa) via the shared numeric part, regardless of version.
    meta_by_num = {}
    for k in (meta or {}):
        m = _ACC_NUM_RE.match(k)
        if m:
            meta_by_num.setdefault(m.group(1), k)

    samples = {}
    gcf_fallback = 0
    for acc, idxs in samples_sets.items():
        info = (meta or {}).get(acc, {}) or {}
        if not info:
            m = _ACC_NUM_RE.match(acc)
            alt_key = meta_by_num.get(m.group(1)) if m else None
            if alt_key and alt_key != acc:
                info = (meta or {}).get(alt_key) or {}
                if info:
                    gcf_fallback += 1
        samples[acc] = {
            "g": sorted(list(idxs)),
            "c": _clean_meta(info.get("country")) or "—",
            "s": _clean_meta(info.get("source"))  or "—",
            "y": _clean_meta(info.get("year"))    or "—",
            "r": _clean_meta(info.get("sra_run")),
        }
    if gcf_fallback:
        print(f"   GCA→GCF metadata fallback: {gcf_fallback:,} sample(s) "
              f"matched via their GCF accession")
    total_samples = len(samples)
    genes_out = []
    for idx, g in enumerate(headline_genes):
        count = gene_counts[idx]
        prev = round(count / total_samples * 100, 2) if total_samples else 0
        genes_out.append({
            "id":          g["id"],
            "label":       g["label"],
            "patterns":    g["patterns"],
            "desc":        g.get("desc", ""),
            "num_genomes": count,
            "prev_pct":    prev,
        })
    return genes_out, samples


# ---------------------------------------------------------------------------
# Frequency table loading (for Tab 2)
# ---------------------------------------------------------------------------
FAMILY_PATTERNS = [
    (re.compile(r"^(blaZ)_", re.I),         lambda m: "blaZ"),
    (re.compile(r"^(bla[A-Z]+-\d+)_", re.I), lambda m: m.group(1).upper()),
    (re.compile(r"^(mec[A-Z])_\d+", re.I),  lambda m: m.group(1)),
    (re.compile(r"^(mec[A-Z])$", re.I),     lambda m: m.group(1)),
    (re.compile(r"^(erm\([A-Z0-9]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(tet\([A-Z]\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(aac\([^)]+\)-[a-z]+\([^)]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(aad[A-Z])_\d+", re.I),  lambda m: m.group(1)),
    (re.compile(r"^(ant\([^)]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(aph\([^)]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(dfr[A-Z])_\d+", re.I),  lambda m: m.group(1)),
    (re.compile(r"^(dfr[A-Z])$", re.I),     lambda m: m.group(1)),
    (re.compile(r"^(cat[A-Z]?)_\d+", re.I), lambda m: m.group(1)),
    (re.compile(r"^(fos[A-Z0-9]?)_\d+", re.I), lambda m: m.group(1)),
    (re.compile(r"^(qnr[A-Z0-9]+)_\d+", re.I), lambda m: m.group(1)),
    (re.compile(r"^(sul\d)_\d+", re.I),     lambda m: m.group(1)),
    (re.compile(r"^(lnu\([A-Z]\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(vga\([A-Z]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(msr\([A-Z]\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(mph\([A-Z]\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(lsa\([A-Z]\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(mup[A-Z])_\d+", re.I),  lambda m: m.group(1)),
    (re.compile(r"^(cfr)_\d+", re.I),       lambda m: m.group(1)),
    (re.compile(r"^(optrA)_\d+", re.I),     lambda m: m.group(1)),
    (re.compile(r"^(poxtA)_\d+", re.I),     lambda m: m.group(1)),
    (re.compile(r"^(fus[A-Z])_\d+", re.I),  lambda m: m.group(1)),
    (re.compile(r"^(cap\d[A-Z])$", re.I),   lambda m: m.group(1)),
    (re.compile(r"^(hlg[A-Z])$", re.I),     lambda m: m.group(1)),
    (re.compile(r"^(luk[FS]-PV)$", re.I),   lambda m: m.group(1)),
    (re.compile(r"^(isd[A-Z])$", re.I),     lambda m: "isd"),
    (re.compile(r"^(sdr[A-Z])$", re.I),     lambda m: "sdr"),
    (re.compile(r"^(clf[A-Z])$", re.I),     lambda m: "clf"),
    (re.compile(r"^(fnb[A-Z])$", re.I),     lambda m: "fnb"),
    (re.compile(r"^(ica[A-Z])$", re.I),     lambda m: "ica"),
    (re.compile(r"^(ssp[A-Z])$", re.I),     lambda m: "ssp"),
    (re.compile(r"^(rep\d+[a-z]?)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(repUS\d+)_", re.I),     lambda m: m.group(1)),
    (re.compile(r"^(Inc[A-Z0-9]+)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(Col[^_]+)_", re.I),     lambda m: m.group(1)),
]


def extract_family(gene):
    for pattern, formatter in FAMILY_PATTERNS:
        m = pattern.match(gene)
        if m:
            return formatter(m)
    parts = gene.rsplit("_", 1)
    if len(parts) == 2 and parts[1].isdigit():
        return parts[0]
    return gene


def load_freq(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            gene = (row.get("gene") or "").strip()
            if not gene:
                continue
            try:
                ng = int(row.get("num_genomes", 0) or 0)
            except ValueError:
                ng = 0
            try:
                prev = float(row.get("prevalence_pct", 0) or 0)
            except ValueError:
                prev = 0.0
            try:
                occ = int(row.get("num_occurrences", 0) or 0)
            except ValueError:
                occ = 0
            rows.append({
                "gene": gene,
                "family": extract_family(gene),
                "num_genomes": ng,
                "prevalence": prev,
                "occurrences": occ,
            })
    return rows


# ---------------------------------------------------------------------------
# CSS
# ---------------------------------------------------------------------------
CSS = """
:root {
    --gold: #d4af37;
    --navy: #0a1628;
    --accent: __ACCENT__;
    --bg: #f8fafc;
    --card: #ffffff;
    --text: #1e293b;
    --muted: #64748b;
    --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
body {
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.5;
}

/* Nav */
.saurus-nav {
    background: var(--navy); color: white;
    padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.1);
    position: sticky; top: 0; z-index: 100;
}
.saurus-nav .brand { display: flex; align-items: center; gap: 20px; text-decoration: none; flex-shrink: 0; }
.saurus-nav .brand-emoji { font-size: 5.6em; line-height: 1; flex-shrink: 0; }
.saurus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.saurus-nav .brand-name { font-weight: 800; font-size: 3.45em; letter-spacing: 1px; color: var(--gold); line-height: 1; }
.saurus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.saurus-nav .links { display: flex; gap: 2px; align-items: center; flex-wrap: wrap; }
.saurus-nav .links a {
    color: #cbd5e1; text-decoration: none; padding: 6px 10px;
    border-radius: 6px; font-size: 0.85em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap;
}
.saurus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.saurus-nav .links a.active { background: var(--gold); color: var(--navy); font-weight: 600; }

/* Header */
.page-header {
    background: linear-gradient(135deg, var(--navy) 0%, #1e293b 100%);
    color: white; padding: 40px 32px 32px;
}
.page-header h1 { font-size: 2.2em; margin-bottom: 6px; font-weight: 700; }
.page-header .subtitle { color: #94a3b8; font-size: 1.05em; margin-bottom: 24px; }

main { max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }

/* Tabs */
.tab-strip {
    display: flex; gap: 6px; margin-bottom: 20px;
    background: var(--card); padding: 8px;
    border-radius: 12px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    width: fit-content;
}
.tab-btn {
    padding: 10px 22px; border: none; border-radius: 8px;
    background: transparent; color: var(--muted);
    font-size: 0.92em; font-weight: 700;
    cursor: pointer; transition: all 0.15s;
    font-family: inherit;
}
.tab-btn:hover { background: #f1f5f9; color: var(--text); }
.tab-btn.active { background: var(--accent); color: white; box-shadow: 0 3px 10px __ACCENT__55; }
.tab-panel { display: none; }
.tab-panel.active { display: block; }

/* Gene picker */
.gene-picker {
    background: var(--card); border-radius: 12px;
    border: 1px solid var(--border);
    padding: 20px; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    margin-bottom: 18px;
}
.meta-filters {
    display: flex; gap: 12px; align-items: flex-end;
    padding-bottom: 14px; margin-bottom: 14px;
    border-bottom: 1px solid var(--border);
    flex-wrap: wrap;
}
.mf-label {
    display: flex; flex-direction: column; gap: 4px;
    font-size: 0.72em; font-weight: 700; color: var(--muted);
    text-transform: uppercase; letter-spacing: 0.4px;
}
.mf-select {
    padding: 8px 12px; border: 2px solid var(--border);
    border-radius: 8px; background: white; font-size: 1.15em;
    font-family: inherit; color: var(--text);
    min-width: 180px; cursor: pointer; outline: none;
    transition: border 0.15s; text-transform: none;
    letter-spacing: 0;
    font-weight: 600;
}
.mf-select:focus { border-color: var(--accent); }
.mf-clear {
    padding: 9px 14px; border: 2px solid var(--border);
    border-radius: 8px; background: white;
    font-family: inherit; font-size: 0.82em;
    font-weight: 700; color: var(--muted);
    cursor: pointer; transition: all 0.15s;
    text-transform: uppercase; letter-spacing: 0.4px;
}
.mf-clear:hover { border-color: #ef4444; color: #991b1b; }
.mf-clear:disabled { opacity: 0.4; cursor: not-allowed; }
.picker-label {
    font-size: 0.82em; color: var(--muted);
    font-weight: 700; text-transform: uppercase;
    letter-spacing: 0.5px; margin-bottom: 10px;
    display: block;
}
.chip-row {
    display: flex; flex-wrap: wrap; gap: 6px; margin-bottom: 16px;
}
.gene-chip {
    padding: 6px 14px; border-radius: 16px;
    border: 2px solid var(--border); background: white;
    color: var(--text); font-size: 0.85em;
    font-weight: 700; cursor: pointer;
    transition: all 0.15s; font-family: 'SF Mono', Monaco, monospace;
}
.gene-chip:hover { border-color: var(--accent); color: var(--accent); }
.gene-chip.selected {
    background: var(--accent); border-color: var(--accent);
    color: white; box-shadow: 0 3px 8px __ACCENT__55;
}
.gene-chip.disabled {
    opacity: 0.4; cursor: not-allowed;
    background: #f1f5f9;
}

/* Selected row */
.selected-bar {
    display: flex; align-items: center; gap: 10px;
    padding: 12px 16px; border-radius: 10px;
    background: #f8fafc; border: 1px solid var(--border);
    margin-bottom: 14px;
    min-height: 54px; flex-wrap: wrap;
}
.selected-bar .label {
    font-size: 0.82em; color: var(--muted);
    font-weight: 700; text-transform: uppercase;
    letter-spacing: 0.5px;
}
.selected-gene {
    display: inline-flex; align-items: center; gap: 6px;
    padding: 6px 12px; border-radius: 16px;
    background: var(--accent); color: white;
    font-size: 0.85em; font-weight: 700;
    font-family: 'SF Mono', Monaco, monospace;
}
.selected-gene .remove {
    cursor: pointer; font-weight: 900;
    padding: 0 4px; opacity: 0.8;
}
.selected-gene .remove:hover { opacity: 1; }
.selected-empty {
    color: var(--muted); font-style: italic; font-size: 0.9em;
}
.mode-toggle {
    display: flex; gap: 2px; background: #f1f5f9;
    padding: 4px; border-radius: 8px; margin-left: auto;
}
.mode-btn {
    padding: 6px 16px; border: none; border-radius: 6px;
    background: transparent; cursor: pointer;
    font-size: 0.85em; font-weight: 700;
    color: var(--muted); font-family: inherit;
    transition: all 0.15s;
}
.mode-btn.active { background: white; color: var(--accent); box-shadow: 0 1px 3px rgba(0,0,0,0.08); }

/* Result bar */
.result-bar {
    display: flex; align-items: center; justify-content: space-between;
    gap: 12px; margin-bottom: 14px; flex-wrap: wrap;
}
.result-count {
    font-size: 1.05em; font-weight: 700; color: var(--text);
}
.result-count strong { color: var(--accent); font-size: 1.15em; }
.result-hint { color: var(--muted); font-size: 0.92em; }
.export-bar { display: flex; gap: 8px; align-items: center; flex-wrap: wrap; }
.export-btn {
    padding: 9px 16px; border: none; border-radius: 8px;
    font-size: 0.88em; font-weight: 600; cursor: pointer;
    transition: all 0.15s; color: white; background: var(--accent); font-family: inherit;
}
.export-btn:hover:not(:disabled) { transform: translateY(-1px); box-shadow: 0 4px 12px __ACCENT__55; }
.export-btn:disabled { opacity: 0.4; cursor: not-allowed; }
.export-btn.secondary { background: #64748b; }

/* Table */
.table-wrap {
    background: var(--card); border-radius: 12px;
    border: 1px solid var(--border);
    overflow: hidden; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
}
.table-scroll { max-height: 68vh; overflow: auto; }
table { width: 100%; border-collapse: collapse; font-size: 0.9em; }
thead th {
    background: #f1f5f9; padding: 12px 14px; text-align: left;
    font-weight: 700; color: #334155; font-size: 0.85em;
    text-transform: uppercase; letter-spacing: 0.3px;
    position: sticky; top: 0; z-index: 5;
    cursor: pointer; user-select: none;
    border-bottom: 2px solid var(--border); white-space: nowrap;
}
thead th:hover { background: #e2e8f0; }
thead th.sortable::after { content: ' ⇅'; opacity: 0.35; font-size: 0.85em; }
thead th.sorted-asc::after { content: ' ▲'; opacity: 1; color: var(--accent); }
thead th.sorted-desc::after { content: ' ▼'; opacity: 1; color: var(--accent); }
tbody td { padding: 11px 14px; border-bottom: 1px solid #f1f5f9; vertical-align: middle; }
tbody tr:hover td { background: #f8fafc; }
.accession-cell {
    font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; color: var(--text); font-size: 0.88em;
}
.acc-link {
    color: var(--navy); text-decoration: none;
    border-bottom: 1px dotted #94a3b8; font-weight: 700;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.9em;
}
.acc-link:hover { color: var(--accent); border-bottom-color: var(--accent); }
.ext-link {
    color: #1e40af; text-decoration: none;
    border-bottom: 1px dotted #94a3b8;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.88em;
}
.ext-link:hover { color: var(--accent); border-bottom-color: var(--accent); }
.meta-cell { font-size: 0.85em; color: #475569; }
.match-yes { color: #059669; font-weight: 800; font-size: 1.1em; text-align: center; }
.match-no  { color: #cbd5e1; text-align: center; }
.copy-btn {
    padding: 4px 10px; font-size: 0.78em; font-weight: 700;
    border-radius: 6px; border: 1px solid var(--border);
    background: white; cursor: pointer; font-family: inherit;
    color: var(--muted); transition: all 0.15s;
}
.copy-btn:hover { border-color: var(--accent); color: var(--accent); }

/* Frequency table */
.freq-controls {
    display: flex; gap: 12px; margin-bottom: 14px; flex-wrap: wrap;
    background: var(--card); padding: 14px 18px;
    border-radius: 12px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
}
.freq-controls input, .freq-controls select {
    padding: 9px 12px; border: 2px solid var(--border);
    border-radius: 8px; font-size: 0.9em; font-family: inherit;
    color: var(--text); outline: none;
}
.freq-controls input { flex: 1; min-width: 200px; }
.freq-controls input:focus, .freq-controls select:focus { border-color: var(--accent); }
.prev-bar-track { flex: 1; height: 10px; background: #f1f5f9; border-radius: 5px; overflow: hidden; }
.prev-bar-fill { height: 100%; background: linear-gradient(90deg, var(--accent) 0%, #7f1d1d 100%); border-radius: 5px; }
.prev-cell { display: flex; align-items: center; gap: 10px; min-width: 180px; }
.prev-value { font-weight: 700; font-size: 0.88em; min-width: 52px; text-align: right; }
.num-cell { font-family: 'SF Mono', Monaco, monospace; font-weight: 700; color: #334155; text-align: right; }
.gene-name { font-family: 'SF Mono', Monaco, monospace; font-weight: 700; color: var(--text); }
.family-pill {
    display: inline-block; padding: 3px 10px; border-radius: 12px;
    background: #f1f5f9; color: #475569;
    font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; font-size: 0.78em;
}

/* Pagination */
.pagination {
    display: flex; gap: 12px; align-items: center; justify-content: center;
    padding: 14px 18px; background: #f8fafc;
    border-top: 1px solid var(--border); font-size: 0.88em; flex-wrap: wrap;
}
.pagination button {
    padding: 7px 14px; border: 1px solid var(--border); background: white;
    border-radius: 6px; cursor: pointer; font-weight: 600;
    color: var(--text); font-family: inherit;
}
.pagination button:hover:not(:disabled) { background: var(--accent); color: white; border-color: var(--accent); }
.pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.pagination .page-info { color: var(--muted); font-weight: 600; }
.page-size-label { display: flex; align-items: center; gap: 6px; font-size: 0.85em; color: var(--muted); font-weight: 600; margin-left: auto; white-space: nowrap; }
.page-size-label select { padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px; background: white; font-family: inherit; font-size: 1em; cursor: pointer; font-weight: 700; color: var(--text); }

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted); }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }

/* About tab */
.about-content {
    background: var(--card); border-radius: 12px;
    padding: 30px 36px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    max-width: 900px;
}
.about-content h2 { color: var(--navy); margin-bottom: 14px; font-size: 1.5em; border-bottom: 3px solid var(--accent); padding-bottom: 10px; display: inline-block; }
.about-content h3 { color: #334155; margin: 24px 0 10px; font-size: 1.1em; }
.about-content p { margin-bottom: 12px; color: #475569; }
.about-content ul { padding-left: 24px; margin-bottom: 14px; }
.about-content li { margin-bottom: 6px; color: #475569; }
.about-content code { background: #f1f5f9; padding: 2px 6px; border-radius: 4px; font-size: 0.9em; font-family: 'SF Mono', Monaco, monospace; }
.about-content a { color: var(--accent); text-decoration: none; font-weight: 600; }

/* Footer */
.saurus-footer {
    background: var(--navy); color: #94a3b8; padding: 32px;
    text-align: center; font-size: 0.88em; margin-top: 60px;
}
.saurus-footer a { color: var(--gold); text-decoration: none; }
.saurus-footer .footer-line { margin: 6px 0; }
.saurus-footer .full-name { color: #cbd5e1; font-size: 0.95em; letter-spacing: 0.2px; }

@media (max-width: 900px) {
    .saurus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .saurus-nav .brand-tagline { max-width: 100%; }
    .saurus-nav .brand-emoji { font-size: 3.6em; }
    .saurus-nav .brand-name { font-size: 2.2em; }
}
@media (max-width: 700px) {
    .page-header { padding: 28px 20px 24px; }
    main { padding: 20px 16px 40px; }
    .saurus-nav { padding: 14px 16px; }
    .tab-strip { width: 100%; }
    .mode-toggle { margin-left: 0; }
}
"""


# ---------------------------------------------------------------------------
# JS
# ---------------------------------------------------------------------------
JS = """
const GENE_META = __GENE_META__;
const SAMPLE_INDEX_URL = "__INDEX_URL__";
const ACCENT = "__ACCENT__";
const DB_KEY = "__DB_KEY__";
const MAX_GENES = 5;

const NCBI_URLS = {
    accession:  'https://www.ncbi.nlm.nih.gov/datasets/genome/',
    biosample:  'https://www.ncbi.nlm.nih.gov/biosample/',
    bioproject: 'https://www.ncbi.nlm.nih.gov/bioproject/',
    sra:        'https://www.ncbi.nlm.nih.gov/sra/',
    wgs:        'https://www.ncbi.nlm.nih.gov/nuccore/'
};

// ---------- state ----------
let sampleIndex = null;    // { genes: [...], samples: {...} }
let indexLoaded = false;
let indexLoading = false;
let selected = [];          // array of gene ids
let matchMode = 'ANY';
let results = [];           // array of {accession, presentSet}
let currentPage = 1;
let pageSize = 100;

// ---------- DOM ----------
const tbody = document.getElementById('table-body');
const thead = document.getElementById('table-head');
const resultCount = document.getElementById('result-count');
const paginationEl = document.getElementById('pagination');
const selectedBar = document.getElementById('selected-bar');
const geneSearch = document.getElementById('gene-search');
const suggestions = document.getElementById('suggestions');
const chipRow = document.getElementById('chip-row');
const loadStatus = document.getElementById('load-status');

// ---------- helpers ----------
function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}
function download(filename, content, mime) {
    const blob = new Blob([content], { type: mime + ';charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    URL.revokeObjectURL(url);
}

// ---------- load index lazily ----------
async function ensureIndex() {
    if (indexLoaded || indexLoading) return;
    indexLoading = true;
    loadStatus.textContent = 'Loading sample index…';
    loadStatus.style.display = 'inline-block';
    try {
        const resp = await fetch(SAMPLE_INDEX_URL);
        if (!resp.ok) throw new Error('HTTP ' + resp.status);
        sampleIndex = await resp.json();
        indexLoaded = true;
        loadStatus.textContent = '✓ Index loaded (' +
            Object.keys(sampleIndex.samples).length.toLocaleString() + ' samples)';
        populateMetaFilters();
        setTimeout(() => { loadStatus.style.display = 'none'; }, 2000);
        } catch (e) {
            loadStatus.textContent = '⚠️ Could not load index';
            loadStatus.style.color = '#dc2626';
            const parent = loadStatus.closest('.gene-picker');
            if (parent && !parent.querySelector('.file-help')) {
                const help = document.createElement('div');
                help.className = 'file-help';
                help.style.cssText = 'margin-top:12px;padding:12px 14px;background:#fef3c7;border-left:4px solid #f59e0b;border-radius:6px;color:#78350f;font-size:0.88em;line-height:1.5;';
                help.innerHTML =
                    '<strong>⚠️ Browser blocked the data fetch</strong><br>' +
                    'Serve the folder over HTTP, not <code>file://</code>:<br>' +
                    '<code style="display:inline-block;margin-top:6px;padding:3px 8px;background:#fff;border-radius:3px;font-family:monospace;">cd ~/saurus/docs &amp;&amp; python3 -m http.server 8000</code><br>' +
                    'Then open <code>http://localhost:8000/pages/amr.html</code>';
                parent.appendChild(help);
            }
        } finally {
        indexLoading = false;
    }
}

// ---------- metadata filters ----------
function populateMetaFilters() {
    const countries = new Map();
    const sources = new Map();
    for (const rec of Object.values(sampleIndex.samples)) {
        if (Array.isArray(rec)) continue;
        const c = rec.c; const s = rec.s;
        if (c && c !== "—") countries.set(c, (countries.get(c)||0) + 1);
        if (s && s !== "—") sources.set(s,  (sources.get(s)||0)  + 1);
    }
    const sortByCount = (a, b) => b[1] - a[1];
    const cOpts = [...countries.entries()].sort(sortByCount)
        .map(([k, n]) => `<option value="${esc(k)}">${esc(k)} (${n})</option>`).join("");
    const sOpts = [...sources.entries()].sort(sortByCount)
        .map(([k, n]) => `<option value="${esc(k)}">${esc(k)} (${n})</option>`).join("");
    const cSel = document.getElementById("flt-country");
    const sSel = document.getElementById("flt-source");
    cSel.innerHTML = '<option value="">All countries</option>' + cOpts;
    sSel.innerHTML = '<option value="">All sources</option>' + sOpts;
    cSel.addEventListener("change", runSearch);
    sSel.addEventListener("change", runSearch);
    const clr = document.getElementById("flt-clear");
    clr.addEventListener("click", () => {
        cSel.value = ""; sSel.value = ""; runSearch();
    });
}

// ---------- render gene chips ----------
function renderChips() {
    chipRow.innerHTML = GENE_META.map(g => {
        const isSel = selected.includes(g.id);
        const isDisabled = !isSel && selected.length >= MAX_GENES;
        const cls = 'gene-chip' + (isSel ? ' selected' : '') + (isDisabled ? ' disabled' : '');
        const desc = g.desc ? ' — ' + g.desc : '';
        return '<button class="' + cls + '" data-gene="' + g.id + '" ' +
            'title="' + esc(g.label + desc + ' (' + g.prev_pct + '%)') + '">' +
            esc(g.label) + '</button>';
    }).join('');
    chipRow.querySelectorAll('.gene-chip').forEach(btn => {
        btn.addEventListener('click', () => {
            const id = btn.dataset.gene;
            if (selected.includes(id)) {
                selected = selected.filter(x => x !== id);
                renderSelectedBar();
                renderChips();
                runSearch();
            } else if (selected.length < MAX_GENES) {
                selected.push(id);
                ensureIndex().then(() => {
                    renderSelectedBar();
                    renderChips();
                    runSearch();
                });
            }
        });
    });
}

// ---------- render selected bar ----------
function renderSelectedBar() {
    if (selected.length === 0) {
        selectedBar.innerHTML =
            '<span class="label">Selected genes</span>' +
            '<span class="selected-empty">Pick up to ' + MAX_GENES + ' genes from the chips above</span>';
        return;
    }
    const chips = selected.map(id => {
        const g = GENE_META.find(x => x.id === id);
        return '<span class="selected-gene">' + esc(g.label) +
            '<span class="remove" data-id="' + id + '">×</span></span>';
    }).join('');
    selectedBar.innerHTML =
        '<span class="label">Selected genes</span>' +
        chips +
        '<div class="mode-toggle">' +
            '<button class="mode-btn ' + (matchMode === 'ANY' ? 'active' : '') + '" data-mode="ANY">Match ANY</button>' +
            '<button class="mode-btn ' + (matchMode === 'ALL' ? 'active' : '') + '" data-mode="ALL">Match ALL</button>' +
        '</div>';
    selectedBar.querySelectorAll('.remove').forEach(el => {
        el.addEventListener('click', () => {
            selected = selected.filter(x => x !== el.dataset.id);
            renderSelectedBar();
            renderChips();
            runSearch();
        });
    });
    selectedBar.querySelectorAll('.mode-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            matchMode = btn.dataset.mode;
            renderSelectedBar();
            runSearch();
        });
    });
}

// ---------- run search ----------
function runSearch() {
    if (selected.length === 0) {
        results = [];
        renderResults();
        return;
    }
    if (!indexLoaded) {
        // not yet loaded; nothing to filter
        results = [];
        renderResults();
        return;
    }
    const selIdxs = selected.map(id => sampleIndex.genes.findIndex(g => g.id === id));
    const cSel = document.getElementById("flt-country");
    const sSel = document.getElementById("flt-source");
    const countryFilter = cSel ? cSel.value : "";
    const sourceFilter  = sSel ? sSel.value  : "";
    const matches = [];
    for (const [acc, rec] of Object.entries(sampleIndex.samples)) {
        if (countryFilter && (!rec.c || rec.c !== countryFilter)) continue;
        if (sourceFilter  && (!rec.s || rec.s !== sourceFilter))  continue;
        const geneArr = Array.isArray(rec) ? rec : (rec.g || []);
        const presentSet = new Set(geneArr);
        const okFlags = selIdxs.map(i => presentSet.has(i));
        const ok = matchMode === 'ANY' ? okFlags.some(x => x) : okFlags.every(x => x);
        if (ok) {
            matches.push({
                accession: acc,
                okFlags,
                country: Array.isArray(rec) ? '—' : (rec.c || '—'),
                source:  Array.isArray(rec) ? '—' : (rec.s || '—'),
                year:    Array.isArray(rec) ? '—' : (rec.y || '—'),
                sra:     Array.isArray(rec) ? '' : (rec.r || ''),
            });
        }
    }
    results = matches;
    currentPage = 1;
    renderResults();
    updateClearButton();
}

// ---------- render results ----------
function renderHead() {
    const cols = ['Accession'];
    for (const id of selected) {
        const g = GENE_META.find(x => x.id === id);
        cols.push(g.label);
    }
    cols.push('Country', 'Source', 'Year', 'Copy');
    let html = '<tr>';
    for (const c of cols) html += '<th>' + esc(c) + '</th>';
    html += '</tr>';
    thead.innerHTML = html;
}

function renderResults() {
    renderHead();

    if (selected.length === 0) {
        tbody.innerHTML = '<tr><td colspan="99"><div class="empty-state">' +
            '<div class="icon">🧬</div>' +
            '<div>Pick one or more genes above to retrieve matching genomes</div>' +
            '</div></td></tr>';
        resultCount.innerHTML = '<span class="result-hint">No genes selected</span>';
        paginationEl.innerHTML = '';
        updateExportButtons();
        return;
    }

    if (!indexLoaded) {
        tbody.innerHTML = '<tr><td colspan="99"><div class="empty-state">' +
            '<div class="icon">⏳</div>' +
            '<div>Loading sample index…</div>' +
            '</div></td></tr>';
        resultCount.innerHTML = '<span class="result-hint">Waiting for index…</span>';
        paginationEl.innerHTML = '';
        updateExportButtons();
        return;
    }

    resultCount.innerHTML = '<strong>' + results.length.toLocaleString() + '</strong> sample' +
        (results.length === 1 ? '' : 's') + ' match';

    if (results.length === 0) {
        tbody.innerHTML = '<tr><td colspan="99"><div class="empty-state">' +
            '<div class="icon">🔍</div>' +
            '<div>No samples match your criteria</div>' +
            '</div></td></tr>';
        paginationEl.innerHTML = '';
        updateExportButtons();
        return;
    }

    const totalPages = Math.max(1, Math.ceil(results.length / pageSize));
    if (currentPage > totalPages) currentPage = totalPages;
    const start = (currentPage - 1) * pageSize;
    const slice = results.slice(start, start + pageSize);

    const rowsHtml = slice.map(r => {
        let cells = '<td class="accession-cell"><a class="acc-link" target="_blank" rel="noopener" href="'
            + NCBI_URLS.accession + encodeURIComponent(r.accession) + '">' + esc(r.accession) + '</a></td>';
        for (const ok of r.okFlags) {
            cells += '<td class="' + (ok ? 'match-yes' : 'match-no') + '">' +
                (ok ? '✓' : '·') + '</td>';
        }
        cells += '<td class="meta-cell">' + esc(r.country || '—') + '</td>';
        cells += '<td class="meta-cell">' + esc(r.source  || '—') + '</td>';
        cells += '<td class="meta-cell">' + esc(r.year    || '—') + '</td>';
        cells += '<td><button class="copy-btn" data-acc="' + esc(r.accession) + '">📋</button></td>';
        return '<tr>' + cells + '</tr>';
    }).join('');
    tbody.innerHTML = rowsHtml;

    tbody.querySelectorAll('.copy-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            navigator.clipboard.writeText(btn.dataset.acc);
            const old = btn.textContent;
            btn.textContent = '✓';
            setTimeout(() => { btn.textContent = old; }, 1200);
        });
    });

    paginationEl.innerHTML =
        '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>← Prev</button>' +
        '<span class="page-info">Page ' + currentPage + ' / ' + totalPages + ' · ' +
        results.length.toLocaleString() + ' matches</span>' +
        '<button id="next-page"' + (currentPage === totalPages ? ' disabled' : '') + '>Next →</button>' +
        '<label class="page-size-label">Show <select id="page-size">' +
        '<option value="50"' + (pageSize === 50 ? ' selected' : '') + '>50</option>' +
        '<option value="100"' + (pageSize === 100 ? ' selected' : '') + '>100</option>' +
        '<option value="500"' + (pageSize === 500 ? ' selected' : '') + '>500</option>' +
        '</select> per page</label>';

    document.getElementById('prev-page').addEventListener('click', () => {
        if (currentPage > 1) { currentPage--; renderResults(); }
    });
    document.getElementById('next-page').addEventListener('click', () => {
        if (currentPage < totalPages) { currentPage++; renderResults(); }
    });
    document.getElementById('page-size').addEventListener('change', e => {
        pageSize = parseInt(e.target.value);
        currentPage = 1;
        renderResults();
    });

    updateExportButtons();
}

function updateClearButton() {
    const cSel = document.getElementById("flt-country");
    const sSel = document.getElementById("flt-source");
    const clr  = document.getElementById("flt-clear");
    if (!clr) return;
    const active = (cSel && cSel.value) || (sSel && sSel.value);
    clr.disabled = !active;
}

function updateExportButtons() {
    document.querySelectorAll('.export-btn').forEach(b => {
        b.disabled = selected.length === 0 || results.length === 0;
    });
}

// ---------- export ----------
document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        if (selected.length === 0 || results.length === 0) return;
        const fmt = btn.dataset.fmt;
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'saurus_' + DB_KEY + '_' + selected.join('_') + '_' + stamp;

        if (fmt === 'accessions') {
            const txt = results.map(r => r.accession).join('\\n');
            download(base + '_accessions.txt', txt, 'text/plain');
            return;
        }
        if (fmt === 'sra') {
            const runs = [...new Set(results.flatMap(r =>
                String(r.sra || '').split(/[;,\\s]+/).map(s => s.trim())
                    .filter(s => s && s !== 'NA')))].sort();
            download(base + '_sra_runs.txt', runs.join('\\n') + '\\n', 'text/plain');
            return;
        }

        const geneLabels = selected.map(id => GENE_META.find(x => x.id === id).label);
        const header = ['Accession', ...geneLabels, 'Country', 'Source', 'Year'];

        if (fmt === 'tsv' || fmt === 'csv') {
            const sep = fmt === 'tsv' ? '\\t' : ',';
            const quote = fmt === 'csv';
            const hdrLine = header.map(h => quote ? '"' + h + '"' : h).join(sep);
            const lines = [hdrLine];
            for (const r of results) {
                const vals = [r.accession, ...r.okFlags.map(ok => ok ? '1' : '0'),
                              r.country || '—', r.source || '—', r.year || '—'];
                lines.push(vals.map(v => {
                    const s = String(v);
                    if (quote) return '"' + s.replace(/"/g, '""') + '"';
                    return s;
                }).join(sep));
            }
            download(base + '.' + fmt, lines.join('\\n'),
                fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
        } else if (fmt === 'json') {
            const out = results.map(r => {
                const o = { accession: r.accession };
                selected.forEach((id, i) => {
                    o[GENE_META.find(x => x.id === id).label] = r.okFlags[i];
                });
                o.country = r.country || '—';
                o.source  = r.source  || '—';
                o.year    = r.year    || '—';
                return o;
            });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        }
    });
});

// ---------- frequency table (tab 2) ----------
let freqSortKey = 'prevalence';
let freqSortAsc = false;

function freqApplySort() {
    FREQ_DATA.sort((a, b) => {
        const av = a[freqSortKey], bv = b[freqSortKey];
        if (typeof av === 'number' && typeof bv === 'number') {
            return freqSortAsc ? av - bv : bv - av;
        }
        return freqSortAsc
            ? String(av).localeCompare(String(bv))
            : String(bv).localeCompare(String(av));
    });
}

function freqRender() {
    const term = (document.getElementById('freq-search').value || '').toLowerCase();
    const family = document.getElementById('freq-family').value;
    const minPrev = parseFloat(document.getElementById('freq-min-prev').value) || 0;

    const rows = FREQ_DATA.filter(r => {
        if (term && !(r.gene.toLowerCase().includes(term) || r.family.toLowerCase().includes(term))) return false;
        if (family && r.family !== family) return false;
        if (r.prevalence < minPrev) return false;
        return true;
    });

    freqSortKey = freqSortKey || 'prevalence';
    freqApplySort();

    const tbody2 = document.getElementById('freq-body');
    const thead2 = document.getElementById('freq-head');

    const cols = [
        { key: 'gene', label: 'Gene' },
        { key: 'family', label: 'Family' },
        { key: 'num_genomes', label: 'Genomes' },
        { key: 'prevalence', label: 'Prevalence' },
        { key: 'occurrences', label: 'Occurrences' },
    ];
    thead2.innerHTML = '<tr>' + cols.map(c => {
        const cls = freqSortKey === c.key ? (freqSortAsc ? 'sorted-asc' : 'sorted-desc') : '';
        return '<th class="sortable ' + cls + '" data-fkey="' + c.key + '">' + c.label + '</th>';
    }).join('') + '</tr>';
    thead2.querySelectorAll('th.sortable').forEach(th => {
        th.addEventListener('click', () => {
            const k = th.dataset.fkey;
            if (freqSortKey === k) freqSortAsc = !freqSortAsc;
            else { freqSortKey = k; freqSortAsc = false; }
            freqRender();
        });
    });

    if (rows.length === 0) {
        tbody2.innerHTML = '<tr><td colspan="5"><div class="empty-state"><div class="icon">🔍</div><div>No genes match</div></div></td></tr>';
        return;
    }

    tbody2.innerHTML = rows.slice(0, 1000).map(r => {
        const barWidth = Math.max(1, Math.min(100, r.prevalence));
        const cls = r.prevalence >= 50 ? 'prev-high' : (r.prevalence >= 10 ? 'prev-med' : 'prev-low');
        const color = cls === 'prev-high' ? '#991b1b' : (cls === 'prev-med' ? '#b45309' : '#64748b');
        return '<tr>' +
            '<td><span class="gene-name">' + esc(r.gene) + '</span></td>' +
            '<td><span class="family-pill">' + esc(r.family) + '</span></td>' +
            '<td class="num-cell">' + r.num_genomes.toLocaleString() + '</td>' +
            '<td><div class="prev-cell">' +
                '<div class="prev-bar-track"><div class="prev-bar-fill" style="width:' + barWidth + '%;"></div></div>' +
                '<span class="prev-value" style="color:' + color + '">' + r.prevalence.toFixed(1) + '%</span>' +
            '</div></td>' +
            '<td class="num-cell">' + r.occurrences.toLocaleString() + '</td>' +
            '</tr>';
    }).join('');
}

// ---------- tabs ----------
document.querySelectorAll('.tab-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
        document.querySelectorAll('.tab-panel').forEach(p => p.classList.remove('active'));
        btn.classList.add('active');
        document.getElementById('tab-' + btn.dataset.tab).classList.add('active');
        if (btn.dataset.tab === 'freq') freqRender();
    });
});

// ---------- frequency table wiring ----------
['freq-search', 'freq-family', 'freq-min-prev'].forEach(id => {
    const el = document.getElementById(id);
    if (!el) return;
    el.addEventListener('input', () => {
        clearTimeout(window._ft);
        window._ft = setTimeout(freqRender, 200);
    });
    el.addEventListener('change', freqRender);
});

// ---------- init ----------
const FREQ_DATA = __FREQ_DATA__;
renderChips();
renderSelectedBar();
renderResults();
freqRender();

// Pre-load index on first interaction with any chip
document.getElementById('chip-row').addEventListener('click', ensureIndex, { once: true });
"""


# ---------------------------------------------------------------------------
# HTML builder
# ---------------------------------------------------------------------------
def build_html(cfg, gene_meta, freq_rows):
    # Stat cards
    total_samples = max((g["num_genomes"] for g in gene_meta), default=0)
    top = max(gene_meta, key=lambda g: g["prev_pct"]) if gene_meta else {"label": "—", "prev_pct": 0}

    # Family list for frequency table filter
    families = sorted(set(r["family"] for r in freq_rows))

    # Prepare JSON blobs
    gene_meta_json = json.dumps(gene_meta, ensure_ascii=False)
    freq_data_json = json.dumps(freq_rows, ensure_ascii=False)

    css = CSS.replace("__ACCENT__", cfg["accent"])
    js = (JS.replace("__GENE_META__", gene_meta_json)
            .replace("__FREQ_DATA__", freq_data_json)
            .replace("__INDEX_URL__", "data/" + cfg["index_json"])
            .replace("__ACCENT__", cfg["accent"])
            .replace("__DB_KEY__", cfg["key"]))

    nav_links = [
        ("../index.html", "Home", False),
        ("mlst.html", "MLST", False),
        ("spa.html", "spa", False),
        ("sccmec.html", "SCCmec", False),
        ("capsule.html", "Capsule", False),
        ("agr.html", "agr", False),
        ("mrsa.html", "MRSA", False),
        ("amr.html", "AMR", cfg["key"] == "amr"),
        ("vfdb.html", "Virulence", cfg["key"] == "vfdb"),
        ("plasmid.html", "Plasmid", cfg["key"] == "plasmid"),
        ("../about.html", "About", False),
    ]
    nav_html = "".join(
        f'<a href="{href}"{" class=\'active\'" if active else ""}>{label}</a>'
        for href, label, active in nav_links
    )

    family_options = "".join(f'<option value="{f}">{f}</option>' for f in families)

    amr_active = ' class="active"' if cfg["key"] == "amr" else ""
    vfdb_active = ' class="active"' if cfg["key"] == "vfdb" else ""
    plasmid_active = ' class="active"' if cfg["key"] == "plasmid" else ""
    return f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{cfg["title"]} — SAURUS</title>
<style>
{css}
</style>
</head>
<body>

<nav class="saurus-nav">
    <a class="brand" href="../index.html">
        <span class="brand-emoji">🦖</span>
        <span class="brand-text">
            <span class="brand-name">SAURUS</span>
            <span class="brand-tagline">Staphylococcus aureus Unified Resource for Universal Surveillance</span>
        </span>
    </a>
    <div class="links">
        <a href="../index.html">Home</a>
        <a href="../pages/mlst.html">MLST</a>
        <a href="../pages/spa.html">spa</a>
        <a href="../pages/sccmec.html">SCCmec</a>
        <a href="../pages/capsule.html">Capsule</a>
        <a href="../pages/agr.html">agr</a>
        <a href="../pages/mrsa.html">MRSA</a>
        <a href="../pages/amr.html"{amr_active}>AMR</a>
        <a href="../pages/vfdb.html"{vfdb_active}>Virulence</a>
        <a href="../pages/plasmid.html"{plasmid_active}>Plasmid</a>
        <a href="../statistics.html">Statistics</a>
        <a href="../trends.html">Trends</a>
        <a href="../compare.html">Compare</a>
        <a href="../geography.html">Geography</a>
        <a href="../lineages.html">Lineages</a>
        <a href="../downloads.html">Downloads</a>
        <a href="../manual.html">CLI Manual</a>
        <a href="../about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <h1>{cfg["icon"]} {cfg["title"]}</h1>
    <div class="subtitle">{cfg["subtitle"]}</div>
</header>

<main>
    <div class="tab-strip">
        <button class="tab-btn active" data-tab="search">🔎 Gene Search</button>
        <button class="tab-btn" data-tab="freq">📊 All Genes</button>
        <button class="tab-btn" data-tab="about">ℹ️ About</button>
    </div>

    <!-- ============ TAB 1: GENE SEARCH ============ -->
    <div class="tab-panel active" id="tab-search">
        <div class="gene-picker">
            <div class="meta-filters">
                <label class="mf-label">
                    <span>Country</span>
                    <select id="flt-country" class="mf-select">
                        <option value="">All countries</option>
                    </select>
                </label>
                <label class="mf-label">
                    <span>Source</span>
                    <select id="flt-source" class="mf-select">
                        <option value="">All sources</option>
                    </select>
                </label>
                <button id="flt-clear" class="mf-clear" title="Clear filters">✕ Clear</button>
            </div>
            <span class="picker-label">Quick pick — click genes to filter samples</span>
            <div class="chip-row" id="chip-row"></div>
            <div style="display:flex;justify-content:space-between;align-items:center;">
                <span style="font-size:0.82em;color:#94a3b8;">
                    Tip: pick up to 5 genes. Match ALL = samples must carry every selected gene.
                </span>
                <span id="load-status" style="display:none;font-size:0.82em;color:#059669;font-weight:600;"></span>
            </div>
        </div>

        <div class="selected-bar" id="selected-bar"></div>

        <div class="result-bar">
            <div class="result-count" id="result-count"><span class="result-hint">No genes selected</span></div>
            <div class="export-bar">
                <button class="export-btn" data-fmt="tsv" disabled>⬇ TSV</button>
                <button class="export-btn" data-fmt="csv" disabled>⬇ CSV</button>
                <button class="export-btn" data-fmt="json" disabled>⬇ JSON</button>
                <button class="export-btn secondary" data-fmt="accessions" disabled>🧬 Accessions</button>
                <button class="export-btn secondary" data-fmt="sra" disabled>📥 SRA Runs</button>
            </div>
        </div>

        <div class="table-wrap">
            <div class="table-scroll">
                <table>
                    <thead id="table-head"></thead>
                    <tbody id="table-body"></tbody>
                </table>
            </div>
            <div class="pagination" id="pagination"></div>
        </div>
    </div>

    <!-- ============ TAB 2: ALL GENES ============ -->
    <div class="tab-panel" id="tab-freq">
        <div class="freq-controls">
            <input type="text" id="freq-search" placeholder="🔍 Search gene name or family...">
            <select id="freq-family">
                <option value="">All families</option>
                {family_options}
            </select>
            <input type="number" id="freq-min-prev" value="0" min="0" max="100" step="1"
                   style="width:130px;" placeholder="Min prevalence %">
        </div>
        <div class="table-wrap">
            <div class="table-scroll">
                <table>
                    <thead id="freq-head"></thead>
                    <tbody id="freq-body"></tbody>
                </table>
            </div>
        </div>
    </div>

    <!-- ============ TAB 3: ABOUT ============ -->
    <div class="tab-panel" id="tab-about">
        <div class="about-content">
            <h2>About this dataset</h2>
            <p>
                This page lets you retrieve genomes by <strong>{cfg["short_name"]}</strong> gene content.
                Pick up to 5 genes, choose whether samples must match
                <strong>any</strong> or <strong>all</strong> of them, and download the
                accession list — perfect for re-downloading genomes for downstream analysis.
            </p>

            <h3>Source</h3>
            <p>
                Gene presence/absence is derived from the
                <strong>Shelenkov et al. (2025)</strong> dataset:
            </p>
            <p style="font-size:0.92em;padding:12px;background:#f8fafc;border-left:4px solid {cfg["accent"]};border-radius:4px;font-family:'SF Mono',Monaco,monospace;">
                Shelenkov A, Mikhailova Y. <em>Genomic Typing, Antimicrobial Resistance Gene,
                Virulence Factor and Plasmid Replicon Dataset for the Important Pathogenic
                Bacteria Staphylococcus aureus.</em> BMC Genomic Data (2025).
            </p>

            <h3>How to use it</h3>
            <ol style="padding-left:24px;margin-bottom:14px;color:#475569;">
                <li>Click a quick-pick gene chip (or use the search filter in Tab 2)</li>
                <li>Optionally add up to 4 more genes — the table updates instantly</li>
                <li>Switch between <strong>Match ANY</strong> (union) and <strong>Match ALL</strong> (intersection)</li>
                <li>Click <strong>🧬 Accessions</strong> to download the accession list as plain text</li>
                <li>Use the TSV/CSV/JSON exports to get per-gene presence flags for each accession</li>
            </ol>

            <h3>Why accession retrieval matters</h3>
            <p>
                Genome retrieval is the most common use case for a surveillance resource:
                you want all genomes that carry <code>mecA</code>, or all PVL-positive isolates,
                or all samples with both <code>tet(M)</code> and <code>erm(B)</code>.
                SAURUS gives you the accession list directly — paste it into
                <code>datasets download genome accession --inputfile list.txt</code>
                and you have the genomes.
            </p>

            <h3>Downloading genomes &amp; raw reads</h3>
            <ul style="padding-left:24px;margin-bottom:14px;color:#475569;">
                <li><strong>Genomes (bioinformaticians):</strong> export the accession list with
                    <strong>🧬 Accessions</strong>, then run
                    <code>datasets download genome accession --inputfile accessions.txt</code>
                    from the NCBI Datasets command-line tools — or just click any accession
                    in the results table to open its NCBI record.</li>
                <li><strong>Raw reads — no tools to install:</strong>
                    (1) export <strong>📥 SRA Runs</strong>;
                    (2) open <a href="https://sra-explorer.info/" target="_blank" rel="noopener">SRA Explorer</a>
                    and paste the run accession(s) (SRR…) into the search box, then
                    <em>Add to collection</em>;
                    (3) click <em>Bash script for downloading FastQ</em> and copy it;
                    (4) paste into your terminal — <code>curl</code>/<code>wget</code> saves each
                    <code>.fastq.gz</code> directly. Prefer retries and logging? Use
                    <code>fastq-dl</code> instead, one run per line:
                    <code>while read acc; do fastq-dl --accession "$acc" --provider SRA --outdir fastqs; done &lt; saurus_{cfg["key"]}_sra_runs.txt</code></li>
            </ul>

            <h3>Full data download</h3>
            <p>
                For the complete per-genome presence matrix in long format
                (<code>accession | gene | num_hits | identities</code>):
                <a href="../data/{cfg["raw_tsv"]}.gz" download>{cfg["raw_tsv"]}.gz</a>
            </p>

            <h3>Cite</h3>
            <ul>
                <li>Beckley B, Amarh V. <em>StaphScope</em>. BMC Genomics. 2026;27:261.
                    <a href="https://doi.org/10.1186/s12864-026-12609-x" target="_blank">DOI</a></li>
                <li>Shelenkov A, Mikhailova Y. <em>S. aureus genomic typing dataset</em>.
                    BMC Genomic Data (2025).</li>
            </ul>
        </div>
    </div>
</main>

<style>

.saurus-footer{{background:var(--navy);color:#94a3b8;margin-top:40px;padding:0;text-align:left;font-size:0.88em;line-height:1.6;}}
.sf-wrap{{max-width:1180px;margin:0 auto;padding:0 32px;}}
.sf-grid{{display:grid;grid-template-columns:1.35fr 1fr 1.1fr 1fr;gap:32px;padding:46px 0 38px;}}
.sf-logo{{font-size:1.55em;font-weight:900;color:var(--gold);letter-spacing:1.5px;margin-bottom:10px;}}
.sf-fullname{{color:#cbd5e1;font-weight:600;line-height:1.5;margin-bottom:12px;}}
.sf-mission{{color:#94a3b8;margin-bottom:12px;}}
.sf-affil{{color:#64748b;font-size:0.92em;margin-bottom:14px;}}
.sf-star{{display:inline-block;background:rgba(212,175,55,0.12);border:1px solid rgba(212,175,55,0.35);color:var(--gold);padding:7px 14px;border-radius:8px;text-decoration:none;font-weight:700;font-size:0.9em;transition:background 0.15s;}}
.sf-star:hover{{background:rgba(212,175,55,0.25);}}
.sf-head{{color:var(--gold);font-weight:800;font-size:0.78em;text-transform:uppercase;letter-spacing:1.2px;margin-bottom:13px;padding-bottom:8px;border-bottom:1px solid rgba(212,175,55,0.2);}}
.sf-col ul{{list-style:none;margin:0;padding:0;}}
.sf-col li{{margin-bottom:9px;}}
.sf-col a{{color:#cbd5e1;text-decoration:none;font-weight:500;border-bottom:1px dotted rgba(203,213,225,0.3);transition:color 0.15s;}}
.sf-col a:hover{{color:var(--gold);border-bottom-color:var(--gold);}}
.sf-emoji{{display:inline-block;width:1.6em;text-align:center;}}
.sf-note{{color:#64748b;font-size:0.88em;margin-top:10px;}}
.sf-band{{background:rgba(255,255,255,0.03);border-top:1px solid rgba(212,175,55,0.12);padding:15px 0;}}
.sf-band strong{{color:var(--gold);font-weight:800;}}
.sf-band a{{color:var(--gold);text-decoration:none;font-weight:600;}}
.sf-band a:hover{{text-decoration:underline;}}
.sf-bottom{{border-top:1px solid rgba(212,175,55,0.15);margin-top:2px;padding:18px 0 26px;display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px 20px;align-items:baseline;}}
.sf-legal{{color:#64748b;font-size:0.9em;}}
.sf-legal a{{color:#94a3b8;text-decoration:none;}}
.sf-legal a:hover{{color:var(--gold);}}
@media (max-width: 900px){{.sf-grid{{grid-template-columns:1fr 1fr;}}}}
@media (max-width: 600px){{.sf-grid{{grid-template-columns:1fr;}}.sf-bottom{{flex-direction:column;text-align:center;}}}}

</style>
<footer class="saurus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">SAURUS</div>
        <div class="sf-fullname">Staphylococcus aureus Unified Resource for Universal Surveillance</div>
        <p class="sf-mission">Over 134,000 publicly sequenced <em>S. aureus</em> genomes — every major typing scheme and a curated gene-annotation layer, queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley · University of Ghana Medical School<br>Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/saurus">⭐ Star the SAURUS repo</a>
      </div>
      <div class="sf-col">
        <div class="sf-head">Tools &amp; Pipelines</div>
        <ul>
          <li><a href="https://saurus-db.org/">SAURUS web resource</a></li>
          <li><a href="https://github.com/bbeckley-hub/saurus-cli">saurus-cli</a> — the command-line interface</li>
          <li><a href="https://github.com/bbeckley-hub/staphscope-typing-tool">StaphScope</a> — HPC typing pipeline</li>
          <li><a href="https://github.com/bbeckley-hub/argus-cli">ARGUS-CLI</a> — ESKAPEE-wide accessions</li>
          <li><a href="https://github.com/bbeckley-hub/EcoliTyper">EcoliTyper</a> · <a href="https://github.com/bbeckley-hub/acinetoscope">AcinetoScope</a></li>
          <li><a href="https://github.com/bbeckley-hub/saurus-fsspec">saurus-fsspec</a> — stream the SAURUS database into pandas</li>
          <li><a href="https://github.com/bbeckley-hub/Kleboscope">Kleboscope</a> — <em>K. pneumoniae</em> · <a href="https://github.com/bbeckley-hub/pseudoscope">PseudoScope</a> — <em>P. aeruginosa</em></li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Data Sources &amp; Schema</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/argus-data">argus-data</a> — data bundle v1.1.0</li>
          <li><a href="https://github.com/bbeckley-hub/argus-code">argus-code</a> — pipeline &amp; site generators</li>
          <li><a href="https://pubmlst.org/organisms/staphylococcus-aureus">PubMLST</a> — MLST &amp; clonal complexes</li>
          <li><a href="https://spa.ridom.de/">SpaServer (Ridom)</a> — spa types</li>
          <li><a href="https://cge.food.dtu.dk/services/SCCmecFinder/">CGE SCCmecFinder</a> · <a href="https://github.com/rpetit3/sccmec">RPet</a> — SCCmec</li>
          <li><a href="https://github.com/VishnuRaghuram94/AgrVATE">AgrVATE</a> — agr typing</li>
          <li>Gene annotations: Shelenkov et al. (2025)</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Cite &amp; Contact</div>
        <ul>
          <li><a href="https://doi.org/10.5281/zenodo.24599839">saurus-cli on Zenodo</a></li>
          <li><a href="https://doi.org/10.5281/zenodo.24568725">Data bundle v1.1.0 on Zenodo</a></li>
          <li><a href="mailto:brownbeckley94@gmail.com">brownbeckley94@gmail.com</a></li>
          <li><a href="https://github.com/bbeckley-hub/saurus/issues">Report an issue</a></li>
          <li><a href="../manual.html">CLI manual</a> · <a href="../about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> — The authors wish to acknowledge the University of Ghana for providing the computing resource for this work. Typing was performed on the <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> — SAURUS is an independent, unfunded project, developed and maintained by a single author.</div>
    <div class="sf-bottom">
      <span class="sf-legal">© 2026 Brown Beckley · <a href="https://github.com/bbeckley-hub/saurus/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Data bundle v1.1.0 · Updated {_GENERATED_AT}</span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script>
{js}
</script>
</body>
</html>'''


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def build_one(cfg, in_dir, out_dir, data_dir):
    freq_path = in_dir / cfg["freq_tsv"]
    all_path = in_dir / cfg["raw_tsv"]

    if not freq_path.exists() or not all_path.exists():
        print(f"⚠️  Missing {freq_path.name} or {all_path.name} — skipping {cfg['key']}")
        return

    print(f"\n▶ {cfg['short_name']}")

    headline = expand_headline(HEADLINE_GENES.get(cfg["key"], []),
                               load_vocab(freq_path))
    meta = saurus_common.load_metadata("metadata.tsv")
    print(f"   Loaded metadata for {len(meta):,} accessions")
    print(f"   Building sample index from {all_path.name}...")
    gene_meta, samples = build_sample_index(all_path, headline, meta=meta)
    print(f"   {len(gene_meta)} headline genes")
    print(f"   {len(samples):,} samples indexed")

    # Write sample index JSON
    index_data = {"genes": gene_meta, "samples": samples}
    index_path = data_dir / cfg["index_json"]
    data_dir.mkdir(parents=True, exist_ok=True)
    with open(index_path, "w", encoding="utf-8") as f:
        json.dump(index_data, f, ensure_ascii=False, separators=(',', ':'))
    size_kb = index_path.stat().st_size / 1024
    print(f"   ✓ Wrote {index_path.name} ({size_kb:.0f} KB)")

    # Load frequency table for Tab 2
    print(f"   Loading frequency table from {freq_path.name}...")
    freq_rows = load_freq(freq_path)
    print(f"   {len(freq_rows)} genes")

    # Build HTML
    html = build_html(cfg, gene_meta, freq_rows)
    out_path = out_dir / cfg["out_html"]
    out_path.write_text(html, encoding="utf-8")
    print(f"   ✓ Wrote {out_path.name} ({out_path.stat().st_size / 1024:.0f} KB)")


def main():
    ap = argparse.ArgumentParser(
        description="Generate SAURUS gene retrieval pages"
    )
    ap.add_argument("--db", "-d", default="all",
                    choices=["all", "amr", "vfdb", "plasmid"])
    ap.add_argument("--dir", default=".", help="Input dir (merged TSVs)")
    ap.add_argument("--outdir", "-o", default="../docs/pages",
                    help="Output dir for HTML")
    ap.add_argument("--datadir", default="data",
                    help="Output dir for JSON index")
    args = ap.parse_args()

    in_dir = Path(args.dir).resolve()
    out_dir = Path(args.outdir).resolve()
    data_dir = (out_dir / args.datadir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    data_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("SAURUS GENE RETRIEVAL PAGE GENERATOR (v2.1.2)")
    print("=" * 60)

    keys = list(DB_CONFIG.keys()) if args.db == "all" else [args.db]
    for k in keys:
        build_one(DB_CONFIG[k], in_dir, out_dir, data_dir)

    print("\n" + "=" * 60)
    print("✅ Done")
    print("=" * 60)
    print(f"\nHTML written to: {out_dir}")
    print(f"JSON written to: {data_dir}")


if __name__ == "__main__":
    main()
