#!/usr/bin/env python3
"""
generate_gene_page.py — ABYSS gene retrieval pages (AMR · VFDB · Plasmid) v2.

Reads:   <db>_all.tsv           long format: accession | gene | num_hits | identities | database
         <db>_gene_freq.tsv     frequency table
         abyss_metadata.tsv     epidemiological metadata (GCF-preferred)
         AB_59160.tsv           NCBI manifest (GCA↔GCF translation; also probed in parent dir)

Writes:  <outdir>/pages/<db>.html        interactive page
         <outdir>/pages/data/<db>_samples.json  per-accession gene index (lazy-loaded)

v2 highlights (upgrades over v1):
  • ARGUS-consistent v2 shell — same eyebrow badge, stat-row, note-block,
    footer and navy/teal identity as Statistics & Lineages
  • Bullet-proof GCA↔GCF reconciliation: AB_59160.tsv manifest, plus a
    numeric-sibling fallback (GCA_0098139.3 ↔ GCF_0098139.3 share the number)
    so every sample key is canonicalised to the metadata side (GCF-preferred).
    Exports now match the rest of ABYSS accession-for-accession.
  • Header-case tolerant loaders everywhere ('accession' vs 'Accession')
  • Header stat-row per database (genomes indexed, chips, top gene, reconciled)
  • STATIC-DATA notice in the About tab: this page is frozen (GitHub Pages 1 GB
    budget is reserved for the high-value pages) and users are pointed to
    ABRicate for their own up-to-date typing instead of relying on our calls.

Run:    python3 generate_gene_page.py --db all
        python3 generate_gene_page.py --db amr --dir . --outdir ../docs
"""

import csv
import json
import re
import sys
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# ═══════════════════════════════════════════════════════════════════════════
# CONFIG
# ═══════════════════════════════════════════════════════════════════════════
DB_CONFIG = {
    "amr": {
        "key":          "amr",
        "title":        "AMR Genes",
        "subtitle":     "Antimicrobial resistance · carbapenemase-aware",
        "accent":       "#dc2626",
        "icon":         "💊",
        "short_name":   "AMR",
        "freq_tsv":     "amr_gene_freq.tsv",
        "raw_tsv":      "amr_all.tsv",
        "index_json":   "amr_samples.json",
        "out_html":     "amr.html",
        "credit":       "Resfinder/NCBI AMRFinderPlus gene calls via the Shelenkov et al. pipeline",
    },
    "vfdb": {
        "key":          "vfdb",
        "title":        "Virulence Factors",
        "subtitle":     "VFDB gene catalogue · biofilm, iron uptake, T6SS",
        "accent":       "#e11d48",
        "icon":         "🦠",
        "short_name":   "Virulence",
        "freq_tsv":     "vfdb_gene_freq.tsv",
        "raw_tsv":      "vfdb_all.tsv",
        "index_json":   "vfdb_samples.json",
        "out_html":     "vfdb.html",
        "credit":       "VFDB — virulence factor database",
    },
    "plasmid": {
        "key":          "plasmid",
        "title":        "Plasmid Replicons",
        "subtitle":     "PlasmidFinder + APT · IncF/IncX/IncN + Acinetobacter-specific rep",
        "accent":       "#7c3aed",
        "icon":         "🔌",
        "short_name":   "Plasmid",
        "freq_tsv":     "plasmid_gene_freq.tsv",
        "raw_tsv":      "plasmid_all.tsv",
        "index_json":   "plasmid_samples.json",
        "out_html":     "plasmid.html",
        "credit":       "PlasmidFinder (CGE) + APT — Acinetobacter plasmid typing",
    },
}

METADATA_FILE     = "abyss_metadata.tsv"
MANIFEST_NAME     = "AB_59160.tsv"
NA                = "—"
STATIC_NOTICE_GEN = True   # About-tab static-data notice


# ═══════════════════════════════════════════════════════════════════════════
# HEADLINE GENES — ABYSS-specific, clinical priority
# ═══════════════════════════════════════════════════════════════════════════
HEADLINE_GENES = {
    "amr": [
        {"id": "oxa23",  "label": "blaOXA-23",     "regex": r"^blaOXA-23(?:_\d+)?$",
         "desc": "The dominant carbapenemase worldwide"},
        {"id": "oxa24",  "label": "blaOXA-24/40",  "regex": r"^blaOXA-(?:24|40)(?:_\d+)?$"},
        {"id": "oxa58",  "label": "blaOXA-58",     "regex": r"^blaOXA-58(?:_\d+)?$"},
        {"id": "oxa143", "label": "blaOXA-143",    "regex": r"^blaOXA-143(?:_\d+)?$"},
        {"id": "oxa235", "label": "blaOXA-235",    "regex": r"^blaOXA-235(?:_\d+)?$"},
        {"id": "oxa51",  "label": "blaOXA-51-like","regex": r"^blaOXA-(?:51|64|65|66|67|68|69|70|71|72|73|75|76|78|79|80|82|83|84|86|88|89|90|91|92|93|94|95|96|97|98|99|100)(?:_\d+)?$",
         "desc": "Intrinsic chromosomal — species marker"},
        {"id": "ndm",    "label": "blaNDM",        "regex": r"^blaNDM-\d+(?:_\d+)?$"},
        {"id": "kpc",    "label": "blaKPC",        "regex": r"^blaKPC-\d+(?:_\d+)?$"},
        {"id": "vim",    "label": "blaVIM",        "regex": r"^blaVIM-\d+(?:_\d+)?$"},
        {"id": "imp",    "label": "blaIMP",        "regex": r"^blaIMP-\d+(?:_\d+)?$"},
        {"id": "ges",    "label": "blaGES",        "regex": r"^blaGES-\d+(?:_\d+)?$"},
        {"id": "ctxm15", "label": "blaCTX-M-15",   "regex": r"^blaCTX-M-15(?:_\d+)?$"},
        {"id": "ctxm",   "label": "blaCTX-M (any)","regex": r"^blaCTX-M-\d+(?:_\d+)?$"},
        {"id": "shv12",  "label": "blaSHV-12",     "regex": r"^blaSHV-12(?:_\d+)?$"},
        {"id": "shv",    "label": "blaSHV (any)",  "regex": r"^blaSHV-\d+[A-Z]?(?:_\d+)?$"},
        {"id": "tem",    "label": "blaTEM (any)",  "regex": r"^blaTEM-\d+[A-Z]?(?:_\d+)?$"},
        {"id": "veb",    "label": "blaVEB",        "regex": r"^blaVEB-\d+(?:_\d+)?$"},
        {"id": "per",    "label": "blaPER",        "regex": r"^blaPER-\d+(?:_\d+)?$"},
        {"id": "adc",    "label": "blaADC",        "regex": r"^blaADC-\d+(?:_\d+)?$",
         "desc": "Intrinsic A. baumannii AmpC"},
        {"id": "cmy",    "label": "blaCMY",        "regex": r"^blaCMY-\d+(?:_\d+)?$"},
        {"id": "mcr1",   "label": "mcr-1",         "regex": r"^mcr-1(?:\.\d+)?(?:_\d+)?$"},
        {"id": "mcr",    "label": "mcr (any)",     "regex": r"^mcr-\d+(?:\.\d+)?(?:_\d+)?$"},
        {"id": "aac3iia","label": "aac(3)-IIa",    "regex": r"^aac\(3\)-IIa(?:_\d+)?$"},
        {"id": "aac6ibcr","label":"aac(6')-Ib-cr", "regex": r"^aac\(6'\)-Ib-cr(?:_\d+)?$"},
        {"id": "arma",   "label": "armA",          "regex": r"^armA(?:_\d+)?$"},
        {"id": "rmtb",   "label": "rmtB",          "regex": r"^rmtB(?:_\d+)?$"},
        {"id": "qnrs",   "label": "qnrS",          "regex": r"^qnrS\d+(?:_\d+)?$"},
        {"id": "qnrb",   "label": "qnrB",          "regex": r"^qnrB\d+(?:_\d+)?$"},
        {"id": "teta",   "label": "tet(A)",        "regex": r"^tet\(A\)(?:_\d+)?$"},
        {"id": "tetb",   "label": "tet(B)",        "regex": r"^tet\(B\)(?:_\d+)?$"},
        {"id": "sul1",   "label": "sul1",          "regex": r"^sul1(?:_\d+)?$"},
        {"id": "sul2",   "label": "sul2",          "regex": r"^sul2(?:_\d+)?$"},
        {"id": "dfra",   "label": "dfrA (any)",    "regex": r"^dfrA\d+(?:_\d+)?$"},
        {"id": "cata1",  "label": "catA1",         "regex": r"^catA1(?:_\d+)?$"},
        {"id": "flor",   "label": "floR",          "regex": r"^FloR(?:_\d+)?$"},
        {"id": "fosa",   "label": "fosA",          "regex": r"^fosA\d*(?:_\d+)?$"},
    ],
    "vfdb": [
        # ── Biofilm & colonization ──
        {"id": "bap",  "label": "bap",        "regex": r"^bap(?:_\d+)?$",
         "desc": "Biofilm-associated protein — key biofilm/colonization factor"},
        {"id": "pga",  "label": "pga (A-D)",  "regex": r"^pga[ABCD](?:_\d+)?$",
         "desc": "PNAG biofilm polysaccharide locus"},
        {"id": "csu",  "label": "csu (A-E)",  "regex": r"^csu[ABCDE](?:/B)?(?:_\d+)?$",
         "desc": "Csu pili — surface colonization"},
        {"id": "aba",  "label": "abaI / abaR", "regex": r"^aba[IR](?:_\d+)?$",
         "desc": "Quorum sensing — biofilm regulation"},

        # ── Iron acquisition ──
        {"id": "bas",  "label": "acinetobactin (bas)", "regex": r"^bas[A-J](?:_\d+)?$",
         "desc": "Acinetobactin siderophore — primary iron-uptake virulence system"},
        {"id": "bau",  "label": "baumanoferrin (bau)", "regex": r"^bau[ABCDEF](?:_\d+)?$",
         "desc": "Baumanoferrin siderophore"},

        # ── Type VI secretion (interbacterial competition) ──
        {"id": "tss",  "label": "T6SS (tssA-M)", "regex": r"^tss[ABCDEFGHIJKLM](?:_\d+)?$",
         "desc": "T6SS core — interbacterial killing"},
        {"id": "hcp",  "label": "hcp (T6SS)",    "regex": r"^hcp\d?[A-Z]?(?:_\d+)?$",
         "desc": "T6SS secreted effector marker"},
        {"id": "vgrG", "label": "vgrG (T6SS)",   "regex": r"^vgrG\d*[a-z]?(?:/tssI)?(?:_\d+)?$",
         "desc": "T6SS spike protein"},

        # ── Outer membrane / immune evasion ──
        {"id": "ompa", "label": "ompA", "regex": r"^ompA(?:_\d+)?$",
         "desc": "Outer membrane protein A — adhesion, immune evasion"},
        {"id": "caro", "label": "carO", "regex": r"^carO(?:_\d+)?$",
         "desc": "Carbapenem-associated OMP"},

        # ── LPS / colistin axis ──
        {"id": "lpx",  "label": "lpx (A-D)", "regex": r"^lpx[ABCD](?:_\d+)?$",
         "desc": "Lipid A biosynthesis — colistin target"},
    ],

    "plasmid": [
        {"id": "incf",   "label": "IncF family",       "regex": r"^IncF(?:IA|IB|IC|II)(?:\([^)]+\))?(?:_\d+)?$"},
        {"id": "incx",   "label": "IncX family",       "regex": r"^IncX\d+(?:_\d+)?$"},
        {"id": "incn",   "label": "IncN family",       "regex": r"^IncN\d*(?:_\d+)?$"},
        {"id": "incc",   "label": "IncC",              "regex": r"^IncC(?:_\d+)?$"},
        {"id": "incr",   "label": "IncR",              "regex": r"^IncR(?:_\d+)?$"},
        {"id": "incp1",  "label": "IncP1",             "regex": r"^IncP1(?:_\d+)?$"},
        {"id": "inclm",  "label": "IncL / IncM",       "regex": r"^Inc[LM]\d*(?:_\d+)?$"},
        {"id": "incu",   "label": "IncU",              "regex": r"^IncU(?:_\d+)?$"},
        {"id": "incw",   "label": "IncW",              "regex": r"^IncW(?:_\d+)?$"},
        {"id": "incy",   "label": "IncY",              "regex": r"^IncY(?:_\d+)?$"},
        {"id": "incq1",  "label": "IncQ1",             "regex": r"^IncQ1(?:_\d+)?$"},
        {"id": "rep",    "label": "Acinetobacter rep", "regex": r"^rep\d+[a-z]?_\d+_.*$"},
        {"id": "col",    "label": "Col family",        "regex": r"^Col"},
        {"id": "pkpc",   "label": "pKPC plasmids",     "regex": r"^pKPC-CAV\d+_\d+$"},
    ],
}


# ═══════════════════════════════════════════════════════════════════════════
# HELPERS
# ═══════════════════════════════════════════════════════════════════════════
def normalize_acc(raw):
    """Strip assembly filename extensions, keep GC[AF]_xxx.y."""
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa", ".gz"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    m = re.match(r"^(GC[AF]_\d+\.\d+)", s)
    return m.group(1) if m else s


def acc_suffix(acc):
    """'GCA_0098139.3' → '0098139.3' (GCA/GCF pairs share this number)."""
    return acc.split("_", 1)[1] if "_" in acc else ""


def load_gca_gcf_map(paths):
    """Build bidirectional GCA↔GCF map from the NCBI manifest (first existing)."""
    gca2gcf, gcf2gca = {}, {}
    manifest_path = None
    for p in paths:
        if p.exists():
            manifest_path = p
            break
    if manifest_path is None:
        print("   ⚠️  AB_59160.tsv not found — falling back to numeric-sibling matching")
        return gca2gcf, gcf2gca, None
    with open(manifest_path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            a  = (row.get("Assembly Accession") or "").strip()
            pa = (row.get("Assembly Paired Assembly Accession") or "").strip()
            if a.startswith("GCA_") and pa.startswith("GCF_"):
                gca2gcf[a] = pa
            elif a.startswith("GCF_") and pa.startswith("GCA_"):
                gcf2gca[a] = pa
    print(f"   GCA→GCF pairs: {len(gca2gcf):,} · GCF→GCA: {len(gcf2gca):,}  (from {manifest_path.name})")
    return gca2gcf, gcf2gca, manifest_path


def load_metadata(path):
    out = {}
    if not path.exists():
        print(f"   ⚠️  {path.name} not found — metadata columns empty")
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = (r.get("accession") or r.get("Accession") or "").strip()
            if not acc:
                continue
            out[acc] = {
                "country": (r.get("country") or "").strip() or NA,
                "source":  (r.get("source")  or "").strip() or NA,
                "year":    (r.get("year")    or "").strip() or NA,
                "host":    (r.get("host")    or "").strip() or NA,
            }
    return out


def build_pref_index(meta):
    """
    suffix → metadata-side accession (GCF preferred).
    This is the numeric-sibling fallback: GCA_0098139.3 and GCF_0098139.3 are
    the same assembly pair and share the number after the prefix.
    """
    pref = {}
    for acc in meta:
        suf = acc_suffix(acc)
        if not suf:
            continue
        cur = pref.get(suf)
        if cur is None or (acc.startswith("GCF_") and not cur.startswith("GCF_")):
            pref[suf] = acc
    return pref


def canonical_acc(acc, meta, gca2gcf, gcf2gca, pref):
    """
    Map any accession to the ABYSS-canonical form (metadata side, GCF preferred).
    1. exact hit in metadata
    2. manifest translation (GCA↔GCF)
    3. numeric-sibling fallback (same number, other prefix)
    4. unchanged
    """
    if acc in meta:
        return acc
    alt = gca2gcf.get(acc) or gcf2gca.get(acc)
    if alt and alt in meta:
        return alt
    suf = acc_suffix(acc)
    if suf and suf in pref:
        return pref[suf]
    return acc


# ═══════════════════════════════════════════════════════════════════════════
# SAMPLE INDEX BUILDER — canonical GCF keys
# ═══════════════════════════════════════════════════════════════════════════
def build_sample_index(all_tsv, chips, meta, gca2gcf, gcf2gca, pref, min_genomes=2):
    """Read the long-format gene table; collapse to per-accession bitmask."""
    print(f"   Compiling {len(chips)} chip regexes…")
    compiled = []
    for idx, chip in enumerate(chips):
        try:
            compiled.append((idx, re.compile(chip["regex"], re.IGNORECASE)))
        except re.error as e:
            print(f"   ❌ regex {chip['id']!r} failed: {e}")
            sys.exit(1)

    samples_genes = defaultdict(set)   # canonical acc → set of chip indices
    gene_counts   = Counter()          # chip idx → number of accessions
    total_rows = 0
    matched_rows = 0
    n_reconciled = 0

    print(f"   Reading {all_tsv.name}…")
    with open(all_tsv, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            total_rows += 1
            if total_rows % 500_000 == 0:
                print(f"      … {total_rows:,} rows")
            acc = normalize_acc(row.get("accession") or row.get("Accession") or "")
            gene = (row.get("gene") or "").strip()
            if not acc or not gene:
                continue
            canon = canonical_acc(acc, meta, gca2gcf, gcf2gca, pref)
            if canon != acc:
                n_reconciled += 1
            for idx, regex in compiled:
                if regex.match(gene):
                    samples_genes[canon].add(idx)
                    gene_counts[idx] += 1
                    matched_rows += 1
                    break   # first match wins — chips are mutually exclusive

    total_samples = len(samples_genes)
    print(f"   {total_rows:,} rows scanned · {matched_rows:,} chip matches · "
          f"{total_samples:,} accessions · {n_reconciled:,} GCA→GCF reconciled")

    # v2b fix: prevalence counts UNIQUE GENOMES, not table rows. Multi-gene
    # chips (e.g. the acinetobactin basA-J operon) matched one row per gene,
    # so row-counting produced prevalences like 893.7%.
    uniq_counts = Counter()
    for _acc, _idxs in samples_genes.items():
        for _i in _idxs:
            uniq_counts[_i] += 1

    genes_out, idx_remap = [], {}
    for idx, chip in enumerate(chips):
        n = uniq_counts[idx]
        if n < min_genomes:
            continue
        idx_remap[idx] = len(genes_out)
        genes_out.append({
            "id":    chip["id"],
            "label": chip["label"],
            "desc":  chip.get("desc", ""),
            "n":     n,
            "pct":   round(n / total_samples * 100, 2) if total_samples else 0.0,
        })

    samples_out = {}
    for acc, old_idxs in samples_genes.items():
        new_idxs = [idx_remap[i] for i in old_idxs if i in idx_remap]
        if not new_idxs:
            continue
        m = meta.get(acc, {})
        samples_out[acc] = {
            "g": sorted(new_idxs),
            "c": m.get("country") or NA,
            "s": m.get("source")  or NA,
            "y": m.get("year")    or NA,
        }

    print(f"   {len(genes_out)} chips retained (of {len(chips)}) · "
          f"{len(samples_out):,} samples in index")
    return genes_out, samples_out, n_reconciled


# ═══════════════════════════════════════════════════════════════════════════
# FREQUENCY TABLE
# ═══════════════════════════════════════════════════════════════════════════
def load_freq(path):
    rows = []
    if not path.exists():
        return rows
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gene = (r.get("gene") or "").strip()
            if not gene:
                continue
            try:
                n = int(r.get("num_genomes", 0) or 0)
                pct = float(r.get("prevalence_pct", 0) or 0)
                occ = int(r.get("num_occurrences", 0) or 0)
            except ValueError:
                continue
            rows.append({"gene": gene, "n": n, "pct": pct, "occ": occ})
    return rows


# ─── NAV (ARGUS v2 order — pages/ relative) ────────────────────────────
def nav_links_for(key):
    return [
        ("../index.html",      "Home",       False),
        ("mlst.html",          "MLST",       False),
        ("capsule.html",       "Capsule",    False),
        ("../master.html",     "Master",     False),
        ("amr.html",           "AMR",        key == "amr"),
        ("vfdb.html",          "Virulence",  key == "vfdb"),
        ("plasmid.html",       "Plasmid",    key == "plasmid"),
        ("../statistics.html", "Statistics", False),
        ("../geography.html",  "Geography",  False),
        ("../trends.html",     "Trends",     False),
        ("../compare.html",    "Compare",    False),
        ("../lineages.html",   "Lineages",   False),
        ("../downloads.html",  "Downloads",  False),
        ("../manual.html",     "CLI Manual", False),
        ("../about.html",      "About",      False),
    ]


BRAND_NAME_HTML = (
    '<span style="color:#0d9488">A</span>'
    '<span style="color:#14b8a6">B</span>'
    '<span style="color:#06b6d4">Y</span>'
    '<span style="color:#0891b2">S</span>'
    '<span style="color:#155e75">S</span>'
)
# ═══════════════════════════════════════════════════════════════════════════
# CSS — ARGUS v2 shell (accent injected per database)
# ═══════════════════════════════════════════════════════════════════════════
CSS = r"""
:root {
    --gold:#d4af37; --navy:#0a1628;
    --accent:__ACCENT__; --accent-dark:__ACCENT__;
    --bg:#f8fafc; --card:#ffffff; --text:#1e293b;
    --muted:#64748b; --border:#e2e8f0;
}
* { margin:0; padding:0; box-sizing:border-box; }
html { scroll-behavior:smooth; }
body { font-family:'Inter',-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;
       background:var(--bg); color:var(--text); line-height:1.55;
       -webkit-font-smoothing:antialiased; }

.argus-nav { background:var(--navy); color:white; padding:20px 32px;
    display:flex; align-items:center; justify-content:space-between; gap:24px;
    box-shadow:0 2px 12px rgba(0,0,0,0.15); position:sticky; top:0; z-index:100;
    border-bottom:2px solid __ACCENT__44; }
.argus-nav .brand { display:flex; align-items:center; gap:20px; text-decoration:none; flex-shrink:0; }
.argus-nav .brand-emoji { font-size:5.6em; line-height:1;
    filter:drop-shadow(0 0 14px __ACCENT__aa); flex-shrink:0; }
.argus-nav .brand-text { display:flex; flex-direction:column; gap:3px; }
.argus-nav .brand-name { font-weight:900; font-size:3.45em; letter-spacing:2px;
    color:var(--gold); line-height:1; }
.argus-nav .brand-tagline { font-size:1em; font-weight:400; color:#94a3b8;
    line-height:1.15; max-width:520px; }
.argus-nav .links { display:flex; gap:3px; align-items:center; flex-wrap:wrap; }
.argus-nav .links a { color:#cbd5e1; text-decoration:none;
    padding:7px 12px; border-radius:6px; font-size:0.84em; font-weight:500;
    transition:all 0.15s; white-space:nowrap; }
.argus-nav .links a:hover { background:rgba(255,255,255,0.08); color:white; }
.argus-nav .links a.active { background:__ACCENT__; color:white; font-weight:700;
    box-shadow:0 3px 10px __ACCENT__66; }

.page-header {
    background:
        radial-gradient(circle at 20% 30%, __ACCENT__26 0%, transparent 55%),
        radial-gradient(circle at 80% 70%, #06b6d41a 0%, transparent 45%),
        linear-gradient(135deg, #0a1628 0%, #042f2e 55%, #134e4a 100%);
    color:white; padding:44px 32px 36px;
    position:relative; overflow:hidden; }
.page-header::before { content:''; position:absolute; inset:0;
    background-image:radial-gradient(circle,rgba(255,255,255,0.08) 1px,transparent 1px);
    background-size:36px 36px; opacity:0.6; pointer-events:none; }
.page-header .inner { position:relative; z-index:1; max-width:1500px; }
.page-header .eyebrow { display:inline-flex; align-items:center; gap:8px;
    font-size:0.78em; font-weight:800; letter-spacing:1.5px;
    text-transform:uppercase; color:#fca5a5;
    padding:5px 14px; border-radius:20px;
    background:__ACCENT__22; border:1px solid __ACCENT__44; margin-bottom:12px; }
.page-header h1 { font-size:2.6em; margin-bottom:6px; font-weight:900;
    letter-spacing:-0.5px; line-height:1.1; }
.page-header .subtitle { color:#cbd5e1; font-size:1.05em; margin-bottom:26px;
    max-width:900px; }
.stat-row { display:grid;
    grid-template-columns:repeat(auto-fit,minmax(150px,1fr));
    gap:12px; max-width:1500px; }
.stat-card { background:rgba(255,255,255,0.055);
    border:1px solid rgba(255,255,255,0.1);
    border-radius:10px; padding:14px 16px;
    backdrop-filter:blur(8px); }
.stat-card .value { font-size:1.65em; font-weight:900; color:white;
    line-height:1.1; letter-spacing:-0.5px; }
.stat-card .label { font-size:0.74em; color:#cbd5e1;
    text-transform:uppercase; letter-spacing:0.6px;
    margin-top:4px; font-weight:600; }

main { max-width:1500px; margin:0 auto; padding:24px 32px 60px; }

/* ── Tabs ── */
.tab-strip { display:flex; gap:6px; margin-bottom:20px;
    background:var(--card); padding:8px; border-radius:12px;
    border:1px solid var(--border); box-shadow:0 2px 8px rgba(0,0,0,0.04);
    width:fit-content; max-width:100%; flex-wrap:wrap; }
.tab-btn { padding:10px 22px; border:none; border-radius:8px;
    background:transparent; color:var(--muted); font-size:0.92em;
    font-weight:700; cursor:pointer; transition:all 0.15s; font-family:inherit; }
.tab-btn:hover { background:#f1f5f9; color:var(--text); }
.tab-btn.active { background:var(--accent); color:white;
    box-shadow:0 3px 10px __ACCENT__55; }
.tab-panel { display:none; }
.tab-panel.active { display:block; }

/* ── Gene picker ── */
.gene-picker { background:var(--card); border-radius:12px;
    border:1px solid var(--border); padding:20px;
    box-shadow:0 2px 8px rgba(0,0,0,0.04); margin-bottom:18px; }
.picker-label { font-size:0.82em; color:var(--muted);
    font-weight:700; text-transform:uppercase; letter-spacing:0.5px;
    margin-bottom:10px; display:block; }
.chip-row { display:flex; flex-wrap:wrap; gap:6px; margin-bottom:16px; }
.gene-chip { padding:6px 14px; border-radius:16px;
    border:2px solid var(--border); background:white; color:var(--text);
    font-size:0.85em; font-weight:700; cursor:pointer;
    transition:all 0.15s; font-family:'SF Mono',Monaco,monospace; }
.gene-chip:hover { border-color:var(--accent); color:var(--accent); }
.gene-chip.selected { background:var(--accent); border-color:var(--accent);
    color:white; box-shadow:0 3px 8px __ACCENT__55; }
.gene-chip.disabled { opacity:0.4; cursor:not-allowed; background:#f1f5f9; }
.gene-chip .prevalence { font-size:0.85em; opacity:0.7;
    margin-left:4px; font-weight:600; }

.selected-bar { display:flex; align-items:center; gap:10px;
    padding:12px 16px; border-radius:10px; background:#f8fafc;
    border:1px solid var(--border); margin-bottom:14px;
    min-height:54px; flex-wrap:wrap; }
.selected-bar .label { font-size:0.82em; color:var(--muted);
    font-weight:700; text-transform:uppercase; letter-spacing:0.5px; }
.selected-gene { display:inline-flex; align-items:center; gap:6px;
    padding:6px 12px; border-radius:16px; background:var(--accent);
    color:white; font-size:0.85em; font-weight:700;
    font-family:'SF Mono',Monaco,monospace; }
.selected-gene .remove { cursor:pointer; font-weight:900;
    padding:0 4px; opacity:0.85; }
.selected-empty { color:var(--muted); font-style:italic; font-size:0.9em; }
.mode-toggle { display:flex; gap:4px; background:#f1f5f9;
    padding:4px; border-radius:8px; margin-left:auto; }
.mode-btn { padding:6px 16px; border:none; border-radius:6px;
    background:transparent; cursor:pointer; font-size:0.85em;
    font-weight:700; color:var(--muted); font-family:inherit; }
.mode-btn.active { background:white; color:var(--accent);
    box-shadow:0 1px 3px rgba(0,0,0,0.08); }

/* ── Results ── */
.result-bar { display:flex; align-items:center; justify-content:space-between;
    gap:12px; margin-bottom:14px; flex-wrap:wrap; }
.result-count { font-size:1.05em; font-weight:700; color:var(--text); }
.result-count strong { color:var(--accent); font-size:1.15em; }
.result-hint { color:var(--muted); font-size:0.92em; }
.export-bar { display:flex; gap:8px; align-items:center; flex-wrap:wrap; }
.export-btn { padding:9px 16px; border:none; border-radius:8px;
    font-size:0.88em; font-weight:700; cursor:pointer;
    transition:all 0.15s; color:white; background:var(--accent);
    font-family:inherit; }
.export-btn:hover:not(:disabled) { transform:translateY(-1px);
    box-shadow:0 4px 12px __ACCENT__55; }
.export-btn:disabled { opacity:0.4; cursor:not-allowed; }
.export-btn.secondary { background:#64748b; }

.table-wrap { background:var(--card); border-radius:12px;
    border:1px solid var(--border); overflow:hidden;
    box-shadow:0 2px 8px rgba(0,0,0,0.04); }
.table-scroll { max-height:68vh; overflow:auto; }
table { width:100%; border-collapse:collapse; font-size:0.88em; }
thead th { background:#f1f5f9; padding:11px 13px; text-align:left;
    font-weight:800; color:#334155; font-size:0.78em;
    text-transform:uppercase; letter-spacing:0.5px;
    position:sticky; top:0; z-index:5;
    cursor:pointer; user-select:none;
    border-bottom:2px solid var(--border); white-space:nowrap; }
thead th:hover { background:#e2e8f0; }
tbody td { padding:10px 13px; border-bottom:1px solid #f1f5f9;
    vertical-align:middle; }
tbody tr:hover td { background:#fafbfc; }
.accession-cell { font-family:'SF Mono',Monaco,monospace;
    font-weight:700; color:var(--navy); font-size:0.85em; }
.meta-cell { font-size:0.85em; color:#475569; }
.match-yes { color:#059669; font-weight:900; font-size:1.1em; text-align:center; }
.match-no  { color:#e2e8f0; text-align:center; }
.copy-btn { padding:4px 10px; font-size:0.78em; font-weight:700;
    border-radius:6px; border:1px solid var(--border);
    background:white; cursor:pointer; font-family:inherit;
    color:var(--muted); transition:all 0.15s; }
.copy-btn:hover { border-color:var(--accent); color:var(--accent); }

/* ── Frequency table ── */
.freq-controls { display:flex; gap:12px; margin-bottom:14px;
    flex-wrap:wrap; background:var(--card); padding:14px 18px;
    border-radius:12px; border:1px solid var(--border);
    box-shadow:0 2px 8px rgba(0,0,0,0.04); align-items:center; }
.freq-controls input, .freq-controls select {
    padding:9px 12px; border:2px solid var(--border);
    border-radius:8px; font-size:0.9em; font-family:inherit;
    color:var(--text); outline:none; }
.freq-controls input { flex:1; min-width:200px; }
.freq-controls input:focus, .freq-controls select:focus { border-color:var(--accent); }
.prev-bar-track { flex:1; height:10px; background:#f1f5f9;
    border-radius:5px; overflow:hidden; }
.prev-bar-fill { height:100%; border-radius:5px;
    background:linear-gradient(90deg,var(--accent) 0%,#0f766e 100%); }
.prev-cell { display:flex; align-items:center; gap:10px; min-width:200px; }
.prev-value { font-weight:700; font-size:0.88em; min-width:52px; text-align:right; }
.num-cell { font-family:'SF Mono',Monaco,monospace;
    font-weight:700; color:#334155; text-align:right; }
.gene-name { font-family:'SF Mono',Monaco,monospace;
    font-weight:700; color:var(--text); }
th.sorted-asc::after  { content:' ▲'; opacity:0.7; }
th.sorted-desc::after { content:' ▼'; opacity:0.7; }

/* ── Pagination ── */
.pagination { display:flex; gap:12px; align-items:center;
    justify-content:center; padding:14px 18px; background:#f8fafc;
    border-top:1px solid var(--border); font-size:0.88em; flex-wrap:wrap; }
.pagination button { padding:7px 14px; border:1px solid var(--border);
    background:white; border-radius:6px; cursor:pointer;
    font-weight:600; color:var(--text); font-family:inherit; }
.pagination button:hover:not(:disabled) { background:var(--accent); color:white; border-color:var(--accent); }
.pagination button:disabled { opacity:0.4; cursor:not-allowed; }
.pagination .page-info { color:var(--muted); font-weight:600; }
.page-size-label { display:flex; align-items:center; gap:6px;
    font-size:0.85em; color:var(--muted); font-weight:700;
    margin-left:auto; white-space:nowrap; }
.page-size-label select { padding:5px 8px; border:1px solid var(--border);
    border-radius:6px; background:white; font-family:inherit;
    font-size:1em; cursor:pointer; font-weight:700; color:var(--text); }
.empty-state { text-align:center; padding:60px 20px; color:var(--muted); }
.empty-state .icon { font-size:3em; opacity:0.4; margin-bottom:12px; }

/* ── About ── */
.about-content { background:var(--card); border-radius:12px;
    padding:30px 36px; border:1px solid var(--border);
    box-shadow:0 2px 8px rgba(0,0,0,0.04); max-width:900px; }
.about-content h2 { color:var(--navy); margin-bottom:14px;
    font-size:1.5em; border-bottom:3px solid var(--accent);
    padding-bottom:10px; display:inline-block; }
.about-content h3 { color:#334155; margin:24px 0 10px; font-size:1.1em; }
.about-content p { margin-bottom:12px; color:#475569; }
.about-content ul, .about-content ol { padding-left:24px; margin-bottom:14px; }
.about-content li { margin-bottom:6px; color:#475569; }
.about-content code { background:#f1f5f9; padding:2px 6px;
    border-radius:4px; font-size:0.9em; font-family:'SF Mono',Monaco,monospace; }
.about-content a { color:var(--accent); text-decoration:none; font-weight:700; }
.static-notice { background:#fffbeb; border:1px solid #fcd34d;
    border-radius:12px; padding:18px 22px; margin:18px 0; color:#78350f; }
.static-notice h3 { margin:0 0 8px; color:#92400e; }
.static-notice p { margin:6px 0; color:#78350f; }

/* ── Note block (credits) ── */
.note-block { background:#f0fdfa; border:1px solid #99f6e4;
    border-radius:12px; padding:18px 22px; margin-top:26px;
    font-size:0.9em; color:#134e4a; }
.note-block h3 { font-size:1em; margin-bottom:8px; color:#0f766e; }
.note-block p { margin:6px 0; }
.note-block code { background:#ccfbf1; padding:1px 6px; border-radius:4px;
    font-family:'SF Mono',Monaco,monospace; font-size:0.88em; }
.note-block a { color:#0f766e; font-weight:700; }

.argus-footer { background:var(--navy); color:#94a3b8; padding:32px;
    text-align:center; font-size:0.86em; margin-top:60px;
    border-top:2px solid __ACCENT__33; }
.argus-footer a { color:var(--gold); text-decoration:none; }
.argus-footer a:hover { text-decoration:underline; }
.argus-footer .footer-line { margin:6px 0; }
.argus-footer .full-name { color:#cbd5e1; font-size:0.95em;
    letter-spacing:0.2px; font-weight:600; }
.argus-footer .full-name strong { color:var(--gold); }

@media (max-width:900px) {
    .argus-nav { flex-direction:column; align-items:flex-start; gap:12px; }
    .argus-nav .brand-emoji { font-size:3.6em; }
    .argus-nav .brand-name { font-size:2.2em; }
    .mode-toggle { margin-left:0; }
}
@media (max-width:700px) {
    .page-header { padding:28px 20px 24px; }
    .page-header h1 { font-size:1.8em; }
    main { padding:20px 16px 40px; }
    .argus-nav { padding:14px 16px; }
    .tab-strip { width:100%; }
}
"""
# ═══════════════════════════════════════════════════════════════════════════
# JS — lazy-loaded sample index, chip picker, ANY/ALL search, exports, freq
# ═══════════════════════════════════════════════════════════════════════════
JS = r"""
const GENE_META = __GENE_META__;
const SAMPLE_INDEX_URL = "__INDEX_URL__";
const DB_KEY = "__DB_KEY__";
const MAX_GENES = 5;

let sampleIndex = null;
let indexLoaded = false;
let indexLoading = false;
let selected = [];
let matchMode = 'ANY';
let results = [];
let currentPage = 1;
let pageSize = 100;

const tbody = document.getElementById('table-body');
const thead = document.getElementById('table-head');
const resultCount = document.getElementById('result-count');
const paginationEl = document.getElementById('pagination');
const selectedBar = document.getElementById('selected-bar');
const chipRow = document.getElementById('chip-row');
const loadStatus = document.getElementById('load-status');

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
        setTimeout(() => { loadStatus.style.display = 'none'; }, 2000);
        runSearch();
    } catch (e) {
        loadStatus.textContent = '⚠️ Could not load index: ' + e.message;
        loadStatus.style.color = '#dc2626';
    } finally {
        indexLoading = false;
    }
}

function renderChips() {
    chipRow.innerHTML = GENE_META.map((g, i) => {
        const isSel = selected.includes(i);
        const isDisabled = !isSel && selected.length >= MAX_GENES;
        const cls = 'gene-chip' + (isSel ? ' selected' : '') + (isDisabled ? ' disabled' : '');
        return '<button class="' + cls + '" data-idx="' + i + '" title="' +
            esc(g.desc || g.label) + '">' + esc(g.label) +
            '<span class="prevalence">' + g.pct.toFixed(1) + '%</span></button>';
    }).join('');
    chipRow.querySelectorAll('.gene-chip').forEach(b => {
        b.addEventListener('click', () => {
            const i = parseInt(b.dataset.idx);
            if (selected.includes(i)) selected = selected.filter(x => x !== i);
            else if (selected.length < MAX_GENES) selected.push(i);
            ensureIndex().then(() => { renderSelectedBar(); renderChips(); runSearch(); });
            renderSelectedBar(); renderChips();
        });
    });
}

function renderSelectedBar() {
    if (selected.length === 0) {
        selectedBar.innerHTML = '<span class="label">Selected genes</span>' +
            '<span class="selected-empty">Pick up to ' + MAX_GENES + ' genes from the chips above</span>';
        return;
    }
    const chips = selected.map(i =>
        '<span class="selected-gene">' + esc(GENE_META[i].label) +
        '<span class="remove" data-idx="' + i + '">×</span></span>').join('');
    selectedBar.innerHTML = '<span class="label">Selected (' + selected.length + '/' + MAX_GENES + ')</span>' +
        chips +
        '<div class="mode-toggle">' +
            '<button class="mode-btn ' + (matchMode === 'ANY' ? 'active' : '') + '" data-mode="ANY">Match ANY</button>' +
            '<button class="mode-btn ' + (matchMode === 'ALL' ? 'active' : '') + '" data-mode="ALL">Match ALL</button>' +
        '</div>';
    selectedBar.querySelectorAll('.remove').forEach(el => {
        el.addEventListener('click', () => {
            selected = selected.filter(x => x !== parseInt(el.dataset.idx));
            renderSelectedBar(); renderChips(); runSearch();
        });
    });
    selectedBar.querySelectorAll('.mode-btn').forEach(b => {
        b.addEventListener('click', () => {
            matchMode = b.dataset.mode; renderSelectedBar(); runSearch();
        });
    });
}

function runSearch() {
    if (!indexLoaded || selected.length === 0) {
        results = []; renderResults(); return;
    }
    const matches = [];
    for (const [acc, rec] of Object.entries(sampleIndex.samples)) {
        const present = new Set(rec.g || []);
        const okFlags = selected.map(i => present.has(i));
        const ok = matchMode === 'ANY' ? okFlags.some(x => x) : okFlags.every(x => x);
        if (ok) matches.push({
            accession: acc, okFlags,
            country: rec.c || '—', source: rec.s || '—', year: rec.y || '—'
        });
    }
    results = matches;
    currentPage = 1;
    renderResults();
}

function renderHead() {
    let html = '<tr><th>Accession</th>';
    for (const i of selected) html += '<th style="text-align:center;">' + esc(GENE_META[i].label) + '</th>';
    html += '<th>Country</th><th>Source</th><th>Year</th><th>Copy</th></tr>';
    thead.innerHTML = html;
}

function renderResults() {
    renderHead();
    if (selected.length === 0) {
        resultCount.innerHTML = '<span class="result-hint">No genes selected</span>';
        tbody.innerHTML = '<tr><td colspan="99"><div class="empty-state"><div class="icon">🧬</div><div>Pick one or more genes above to retrieve matching genomes</div></div></td></tr>';
        paginationEl.innerHTML = '';
        updateExportButtons(); return;
    }
    if (!indexLoaded) {
        resultCount.innerHTML = '<span class="result-hint">Waiting for index…</span>';
        tbody.innerHTML = '<tr><td colspan="99"><div class="empty-state"><div class="icon">⏳</div><div>Loading sample index…</div></div></td></tr>';
        paginationEl.innerHTML = '';
        updateExportButtons(); return;
    }
    resultCount.innerHTML = '<strong>' + results.length.toLocaleString() + '</strong> genome' +
        (results.length === 1 ? '' : 's') + ' match';
    if (results.length === 0) {
        tbody.innerHTML = '<tr><td colspan="99"><div class="empty-state"><div class="icon">🔍</div><div>No genomes match your selection</div></div></td></tr>';
        paginationEl.innerHTML = '';
        updateExportButtons(); return;
    }
    const totalPages = Math.max(1, Math.ceil(results.length / pageSize));
    if (currentPage > totalPages) currentPage = totalPages;
    const start = (currentPage - 1) * pageSize;
    const slice = results.slice(start, start + pageSize);

    tbody.innerHTML = slice.map(r => {
        let cells = '<td class="accession-cell">' + esc(r.accession) + '</td>';
        for (const ok of r.okFlags) cells += '<td class="' + (ok ? 'match-yes' : 'match-no') + '">' + (ok ? '✓' : '·') + '</td>';
        cells += '<td class="meta-cell">' + esc(r.country) + '</td>';
        cells += '<td class="meta-cell">' + esc(r.source) + '</td>';
        cells += '<td class="meta-cell">' + esc(r.year) + '</td>';
        cells += '<td><button class="copy-btn" data-acc="' + esc(r.accession) + '">📋</button></td>';
        return '<tr>' + cells + '</tr>';
    }).join('');

    tbody.querySelectorAll('.copy-btn').forEach(b => {
        b.addEventListener('click', () => {
            navigator.clipboard.writeText(b.dataset.acc);
            const o = b.textContent; b.textContent = '✓';
            setTimeout(() => b.textContent = o, 1200);
        });
    });

    paginationEl.innerHTML =
        '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>← Prev</button>' +
        '<span class="page-info">Page ' + currentPage + ' / ' + totalPages + ' · ' + results.length.toLocaleString() + ' matches</span>' +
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
        pageSize = parseInt(e.target.value); currentPage = 1; renderResults();
    });
    updateExportButtons();
}

function updateExportButtons() {
    document.querySelectorAll('.export-btn').forEach(b => {
        b.disabled = selected.length === 0 || results.length === 0;
    });
}

document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        if (selected.length === 0 || results.length === 0) return;
        const fmt = btn.dataset.fmt;
        const stamp = new Date().toISOString().slice(0, 10);
        const ids = selected.map(i => GENE_META[i].id).join('_');
        const base = 'abyss_' + DB_KEY + '_' + ids + '_' + stamp;

        if (fmt === 'accessions') {
            download(base + '_accessions.txt', results.map(r => r.accession).join('\n'), 'text/plain');
            return;
        }
        const geneLabels = selected.map(i => GENE_META[i].label);
        const headers = ['Accession', ...geneLabels, 'Country', 'Source', 'Year'];

        if (fmt === 'tsv' || fmt === 'csv') {
            const sep = fmt === 'tsv' ? '\t' : ',';
            const q = fmt === 'csv';
            const lines = [headers.map(h => q ? '"' + h + '"' : h).join(sep)];
            for (const r of results) {
                const vals = [r.accession, ...r.okFlags.map(ok => ok ? '1' : '0'),
                              r.country, r.source, r.year];
                lines.push(vals.map(v => {
                    const s = String(v == null ? '' : v);
                    if (q) return '"' + s.replace(/"/g, '""') + '"';
                    return s.replace(/\t/g, ' ');
                }).join(sep));
            }
            download(base + '.' + fmt, lines.join('\n'),
                fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
        } else if (fmt === 'json') {
            const out = results.map(r => {
                const o = { accession: r.accession };
                selected.forEach((i, k) => { o[GENE_META[i].label] = r.okFlags[k]; });
                o.country = r.country; o.source = r.source; o.year = r.year;
                return o;
            });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        }
    });
});

// ── Frequency table (All Genes tab) ──
const FREQ_DATA = __FREQ_DATA__;
let freqSortKey = 'pct', freqSortAsc = false;

function freqRender() {
    const term = (document.getElementById('freq-search').value || '').toLowerCase();
    const minPct = parseFloat(document.getElementById('freq-min-pct').value) || 0;
    const rows = FREQ_DATA.filter(r => {
        if (term && r.gene.toLowerCase().indexOf(term) === -1) return false;
        if (r.pct < minPct) return false;
        return true;
    }).sort((a, b) => {
        const av = a[freqSortKey], bv = b[freqSortKey];
        if (typeof av === 'number') return freqSortAsc ? av - bv : bv - av;
        return freqSortAsc ? String(av).localeCompare(String(bv)) : String(bv).localeCompare(String(av));
    });

    const thead2 = document.getElementById('freq-head');
    const tbody2 = document.getElementById('freq-body');
    const cols = [
        { key: 'gene', label: 'Gene' },
        { key: 'n',    label: 'Genomes', right: true },
        { key: 'pct',  label: 'Prevalence' },
        { key: 'occ',  label: 'Occurrences', right: true },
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
        tbody2.innerHTML = '<tr><td colspan="4"><div class="empty-state"><div class="icon">🔍</div><div>No genes match</div></div></td></tr>';
        return;
    }
    tbody2.innerHTML = rows.slice(0, 2000).map(r => {
        const w = Math.max(1, Math.min(100, r.pct));
        const color = r.pct >= 50 ? '#991b1b' : (r.pct >= 10 ? '#b45309' : '#64748b');
        return '<tr>' +
            '<td><span class="gene-name">' + esc(r.gene) + '</span></td>' +
            '<td class="num-cell">' + r.n.toLocaleString() + '</td>' +
            '<td><div class="prev-cell"><div class="prev-bar-track"><div class="prev-bar-fill" style="width:' + w + '%;"></div></div>' +
            '<span class="prev-value" style="color:' + color + '">' + r.pct.toFixed(2) + '%</span></div></td>' +
            '<td class="num-cell">' + r.occ.toLocaleString() + '</td>' +
            '</tr>';
    }).join('');
}

document.querySelectorAll('.tab-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
        document.querySelectorAll('.tab-panel').forEach(p => p.classList.remove('active'));
        btn.classList.add('active');
        document.getElementById('tab-' + btn.dataset.tab).classList.add('active');
        if (btn.dataset.tab === 'freq') freqRender();
    });
});
['freq-search', 'freq-min-pct'].forEach(id => {
    const el = document.getElementById(id);
    if (!el) return;
    el.addEventListener('input', () => {
        clearTimeout(window._ft);
        window._ft = setTimeout(freqRender, 200);
    });
});

renderChips();
renderSelectedBar();
renderResults();
freqRender();
document.getElementById('chip-row').addEventListener('click', ensureIndex, { once: true });
"""
# ═══════════════════════════════════════════════════════════════════════════
# HTML TEMPLATE — ARGUS v2 shell
# ═══════════════════════════════════════════════════════════════════════════
HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>__TITLE__ — ABYSS</title>
<meta name="description" content="Interactive __SHORT__ gene retrieval for Acinetobacter baumannii — pick genes, match ANY/ALL, export accessions with country, source and year.">
<style>__CSS__</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="../index.html">
        <span class="brand-emoji">🌊</span>
        <span class="brand-text">
            <span class="brand-name">__BRAND__</span>
            <span class="brand-tagline">Acinetobacter baumannii Yielding Surveillance System</span>
        </span>
    </a>
    <div class="links">__NAV__</div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="eyebrow">__ICON__ GENE MODULE · __KEYUC__ · STATIC EDITION</div>
        <h1>__TITLE__</h1>
        <div class="subtitle">
            __SUBTITLE__ Pick up to five genes, switch between
            <strong>Match ANY</strong> and <strong>Match ALL</strong>, and export the
            accession list — every sample key is reconciled to the ABYSS
            <strong style="color:#fcd34d;">GCF-canonical</strong> accessions.
        </div>
    </div>
</header>

<main>
    <div class="tab-strip">
        <button class="tab-btn active" data-tab="search">🔎 Gene Search</button>
        <button class="tab-btn" data-tab="freq">📊 All Genes</button>
        <button class="tab-btn" data-tab="about">ℹ️ About</button>
    </div>

    <div class="tab-panel active" id="tab-search">
        <div class="gene-picker">
            <span class="picker-label">Quick pick — __NCHIPS__ clinically-prioritised __SHORT__ genes</span>
            <div class="chip-row" id="chip-row"></div>
            <div style="display:flex;justify-content:space-between;align-items:center;font-size:0.82em;color:#94a3b8;gap:12px;flex-wrap:wrap;">
                <span>Pick up to 5 genes. Match ALL = samples must carry every selected gene.</span>
                <span id="load-status" style="display:none;font-weight:600;color:#059669;"></span>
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

    <div class="tab-panel" id="tab-freq">
        <div class="freq-controls">
            <input type="text" id="freq-search" placeholder="🔍 Search gene name...">
            <input type="number" id="freq-min-pct" value="0" min="0" max="100" step="1"
                   style="width:140px;" placeholder="Min prevalence %">
        </div>
        <div class="table-wrap">
            <div class="table-scroll">
                <table>
                    <thead id="freq-head"></thead>
                    <tbody id="freq-body"></tbody>
                </table>
            </div>
        </div>
        <p style="margin-top:14px;font-size:0.86em;color:#94a3b8;">
            Showing up to 2,000 rows. Full table available in
            <a href="../downloads.html" style="color:__ACCENT__;font-weight:700;">Downloads</a>.
        </p>
    </div>

    <div class="tab-panel" id="tab-about">
        <div class="about-content">
            <h2>About this module</h2>

            <div class="static-notice">
                <h3>⚠️ Static data — this page will not be updated</h3>
                <p>The gene calls and the sample index on this page were generated on
                <strong>__GENERATED__</strong> and are <strong>frozen</strong>. Data here will
                <strong>not</strong> be added or upgraded: GitHub Pages hosting is capped at
                <strong>1 GB</strong>, and that budget is reserved for the highest-value
                ABYSS pages.</p>
                <p>Need fresh, custom or on-demand typing? <strong>Don't rely on our calls —</strong>
                run <a href="https://github.com/tseemann/abricate" target="_blank" rel="noopener">ABRicate</a>
                on your own genomes (databases: <code>ncbi</code>, <code>resfinder</code>,
                <code>vfdb</code>, <code>plasmidfinder</code>). The full suggested workflow is on the
                main <a href="../about.html">About page</a>.</p>
            </div>

            <h3>How to use it</h3>
            <ol>
                <li>Click a chip or use <strong>All Genes</strong> to find a specific gene</li>
                <li>Add up to 5 genes</li>
                <li>Switch between <strong>Match ANY</strong> and <strong>Match ALL</strong></li>
                <li>Click <strong>🧬 Accessions</strong> to download</li>
                <li>TSV / CSV / JSON exports include country, source, and year per genome</li>
            </ol>

            <h3>Accession reconciliation (GCA ↔ GCF)</h3>
            <p>NCBI hosts the same assembly as a <code>GCA_</code> (GenBank) and a
            <code>GCF_</code> (RefSeq) accession, and different ABYSS tables use different
            sides. Before indexing, every sample key is canonicalised:
            <strong>1)</strong> exact metadata hit, <strong>2)</strong> manifest translation via
            <code>AB_59160.tsv</code>, <strong>3)</strong> numeric-sibling fallback — because
            <code>GCA_0098139.3</code> and <code>GCF_0098139.3</code> share the number after the
            prefix. On this page <strong>__RECON__</strong> gene-table rows were remapped to the
            metadata-side accession, so exports match the rest of ABYSS
            accession-for-accession.</p>

            <h3>Source</h3>
            <p>
                Gene presence/absence derived from
                <strong>Shelenkov, Mikhaylova &amp; Akimkin</strong> (<em>Data</em>, 2024).
                __CREDIT__.
            </p>

            <h3>Data coverage</h3>
            <ul>
                <li><strong>__NSAMPLES__</strong> genomes carry at least one curated gene</li>
                <li><strong>__NCHIPS__</strong> curated __SHORT__ genes (chips below 2 genomes hidden)</li>
                <li><strong>__NRECON__</strong> gene-table rows remapped GCA→GCF (canonical ABYSS IDs)</li>
            </ul>

            <h3>Full data download</h3>
            <p>
                Complete presence matrix:
                <a href="../downloads.html">__RAWTsv__.gz</a>
                (via Downloads).
            </p>

            <h3>Cite</h3>
            <ul>
                <li>Beckley B, Amarh V, Lopes BS, et al. <em>AcinetoScope</em>.
                    <em>Sci Rep</em>. 2026.
                    <a href="https://doi.org/10.1038/s41598-026-70189-y" target="_blank">DOI</a></li>
                <li>Shelenkov A, Mikhaylova Y, Akimkin V. <em>Genomic Epidemiology
                    Dataset for the Important Nosocomial Pathogenic Bacterium
                    Acinetobacter baumannii</em>. <em>Data</em>. 2024;9(2):22.
                    <a href="https://doi.org/10.3390/data9020022" target="_blank">DOI</a></li>
                <li>Seemann T. <em>ABRicate — mass screening of contigs for antimicrobial
                    resistance, virulence and plasmid genes</em>.
                    <a href="https://github.com/tseemann/abricate" target="_blank">github.com/tseemann/abricate</a></li>
            </ul>
        </div>
    </div>

    <div class="note-block">
        <h3>Credits &amp; sources</h3>
        <p>__SHORT__ gene calls: __CREDIT__. Interactive pages by
        <strong>ABYSS</strong> — part of the ARGUS family.</p>
        <p>VFDB: <a href="http://www.mgc.ac.cn/VFs/" target="_blank" rel="noopener">mgc.ac.cn/VFs</a> ·
        PlasmidFinder: <a href="https://cge.food.dtu.dk/services/PlasmidFinder/" target="_blank" rel="noopener">CGE PlasmidFinder</a> ·
        ABRicate: <a href="https://github.com/tseemann/abricate" target="_blank" rel="noopener">github.com/tseemann/abricate</a> ·
        Pasteur MLST: <a href="https://pubmlst.org/organisms/acinetobacter-baumannii" target="_blank" rel="noopener">PubMLST</a> ·
        Capsule typing: <a href="https://github.com/klebgenomics/Kaptive" target="_blank" rel="noopener">Kaptive</a>.</p>
    </div>
</main>

<style>
/* ── Comprehensive footer v1 (SAURUS layout, teal/white) ── */
.argus-footer{background:linear-gradient(160deg,#042f2e 0%,#0a1628 100%);color:#a7f3d0;margin-top:40px;padding:0;text-align:left;font-size:0.88em;line-height:1.6;}
.argus-footer a{color:#cbd5e1;text-decoration:none;}
.argus-footer .sf-star{display:inline-block;background:rgba(13,148,136,0.15);border:1px solid rgba(94,234,212,0.35);color:#5eead4;padding:7px 14px;border-radius:8px;text-decoration:none;font-weight:700;font-size:0.9em;transition:background 0.15s;}
.argus-footer .sf-star:hover{background:rgba(13,148,136,0.3);}
.sf-wrap{max-width:1180px;margin:0 auto;padding:0 32px;}
.sf-grid{display:grid;grid-template-columns:1.35fr 1fr 1.1fr 1fr;gap:32px;padding:46px 0 38px;}
.sf-logo{font-size:1.55em;font-weight:900;color:#5eead4;letter-spacing:1.5px;margin-bottom:10px;}
.sf-fullname{color:#e2e8f0;font-weight:600;line-height:1.5;margin-bottom:12px;}
.sf-mission{color:#94a3b8;margin-bottom:12px;}
.sf-mission em{color:#cbd5e1;font-style:italic;}
.sf-affil{color:#64748b;font-size:0.92em;margin-bottom:14px;}
.sf-head{color:#5eead4;font-weight:800;font-size:0.78em;text-transform:uppercase;letter-spacing:1.2px;margin-bottom:13px;padding-bottom:8px;border-bottom:1px solid rgba(94,234,212,0.2);}
.sf-col ul{list-style:none;margin:0;padding:0;}
.sf-col li{margin-bottom:9px;}
.sf-col a{color:#cbd5e1;text-decoration:none;font-weight:500;border-bottom:1px dotted rgba(203,213,225,0.3);transition:color 0.15s;}
.sf-col a:hover{color:#5eead4;border-bottom-color:#5eead4;}
.sf-band{background:rgba(255,255,255,0.03);border-top:1px solid rgba(94,234,212,0.12);padding:15px 0;}
.sf-band strong{color:#5eead4;font-weight:800;}
.sf-band a{color:#5eead4;text-decoration:none;font-weight:600;}
.sf-band a:hover{text-decoration:underline;}
.sf-bottom{border-top:1px solid rgba(94,234,212,0.15);margin-top:2px;padding:18px 0 26px;display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px 20px;align-items:baseline;}
.sf-legal{color:#64748b;font-size:0.9em;}
.sf-legal a{color:#94a3b8;text-decoration:none;}
.sf-legal a:hover{color:#5eead4;}
.sf-argus{color:var(--gold);font-weight:800;}
@media (max-width:900px){.sf-grid{grid-template-columns:1fr 1fr;}}
@media (max-width:600px){.sf-grid{grid-template-columns:1fr;}.sf-bottom{flex-direction:column;text-align:center;}}
</style>
<footer class="argus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">ABYSS</div>
        <div class="sf-fullname">Acinetobacter baumannii Yielding Surveillance System</div>
        <p class="sf-mission">Over 59,000 publicly sequenced <em>A. baumannii</em> genomes —
        Pasteur MLST, Kaptive&nbsp;3 K-locus/OCL capsule typing, and a curated AMR gene layer,
        queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley · University of Ghana Medical School<br>Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/abyss">⭐ Star the ABYSS repo</a>
      </div>
      <div class="sf-col">
        <div class="sf-head">🛠️ Tools &amp; Pipelines</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/argus-cli">ARGUS-CLI</a> — ESKAPEE-wide accession access</li>
          <li><a href="https://github.com/bbeckley-hub/argus-fsspec">ARGUS-fsspec</a> — stream data bundles from anywhere</li>
          <li><a href="https://github.com/bbeckley-hub/acinetoscope">AcinetoScope</a> — HPC typing pipeline</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">📚 Data Sources &amp; Schema</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/argus-data">argus-data</a> — data bundle</li>
          <li><a href="https://pubmlst.org/organisms/acinetobacter-baumannii">PubMLST</a> — Pasteur &amp; Oxford MLST</li>
          <li><a href="https://github.com/klebgenomics/Kaptive">Kaptive 3</a> — KL/OCL · <em>Microb Genom</em> 2025;11(6):001428</li>
          <li><a href="https://www.mgc.ac.cn/cgi-bin/VFs/v5main.cgi">VFDB</a> — virulence factors</li>
          <li><a href="https://cge.food.dtu.dk/services/PlasmidFinder/">PlasmidFinder (CGE)</a> — plasmid replicons</li>
          <li>Gene annotations: Shelenkov et al. (2024)</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">✉️ Cite &amp; Contact</div>
        <ul>
          <li><a href="mailto:brownbeckley94@gmail.com">brownbeckley94@gmail.com</a></li>
          <li><a href="https://github.com/bbeckley-hub/abyss/issues">Report an issue</a></li>
          <li><a href="manual.html">CLI manual</a> · <a href="about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> — The authors wish to acknowledge the University of Ghana for providing the computing resource for this work. Typing was performed on the <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> — ABYSS is an independent, unfunded project, developed and maintained by a single author. Part of the <span class="sf-argus">ARGUS</span> family.</div>
    <div class="sf-bottom">
      <span class="sf-legal">© 2026 Brown Beckley · <a href="https://github.com/bbeckley-hub/abyss/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Data updated 2026-12-04</span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script>__JS__</script>
</body>
</html>
"""


# ═══════════════════════════════════════════════════════════════════════════
# BUILD
# ═══════════════════════════════════════════════════════════════════════════
def build_html(cfg, gene_meta, freq_rows, n_samples, n_recon, generated):
    css = (CSS
           .replace("__ACCENT_DARK__", cfg["accent"])
           .replace("__ACCENT__",      cfg["accent"]))

    js = (JS
          .replace("__GENE_META__", json.dumps(gene_meta, ensure_ascii=False).replace("</", "<\\/"))
          .replace("__FREQ_DATA__", json.dumps(freq_rows, ensure_ascii=False).replace("</", "<\\/"))
          .replace("__INDEX_URL__", "data/" + cfg["index_json"])
          .replace("__DB_KEY__",    cfg["key"]))

    nav_html = "\n".join(
        f'<a href="{href}"' + (' class="active"' if active else '') + f'>{label}</a>'
        for href, label, active in nav_links_for(cfg["key"])
    )

    # v2c: header stat cards removed — coverage details live in the About tab

    html = (HTML_TEMPLATE
            .replace("__CSS__",       css)
            .replace("__JS__",        js)
            .replace("__BRAND__",     BRAND_NAME_HTML)
            .replace("__NAV__",       nav_html)
            .replace("__ICON__",      cfg["icon"])
            .replace("__KEYUC__",     cfg["key"].upper())
            .replace("__TITLE__",     cfg["title"])
            .replace("__SUBTITLE__",  cfg["subtitle"])
            .replace("__SHORT__",     cfg["short_name"])
            .replace("__ACCENT__",    cfg["accent"])
            .replace("__NCHIPS__",    str(len(gene_meta)))
            .replace("__NSAMPLES__",  f"{n_samples:,}")
            .replace("__NRECON__",    f"{n_recon:,}")
            .replace("__RECON__",     f"{n_recon:,}")
            .replace("__RAWTsv__",    cfg["raw_tsv"])
            .replace("__RAWTSV__",    cfg["raw_tsv"])
            .replace("__CREDIT__",    cfg["credit"])
            .replace("__GENERATED__", generated))
    return html


def esc_html(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════
def build_one(cfg, in_dir, out_dir, data_dir):
    all_path  = in_dir / cfg["raw_tsv"]
    freq_path = in_dir / cfg["freq_tsv"]

    if not all_path.exists():
        print(f"⚠️  {all_path.name} missing — skipping {cfg['key']}")
        return

    print(f"\n▶ {cfg['title']}")

    print(f"   Loading GCA↔GCF map…")
    gca2gcf, gcf2gca, _ = load_gca_gcf_map(
        [in_dir / MANIFEST_NAME, in_dir.parent / MANIFEST_NAME])
    print(f"   Loading metadata from {METADATA_FILE}")
    meta = load_metadata(in_dir / METADATA_FILE)
    print(f"   {len(meta):,} metadata records")
    pref = build_pref_index(meta)
    print(f"   {len(pref):,} numeric-sibling keys available for fallback matching")

    chips = HEADLINE_GENES.get(cfg["key"], [])
    genes, samples, n_recon = build_sample_index(
        all_path, chips, meta, gca2gcf, gcf2gca, pref, min_genomes=2)

    data_dir.mkdir(parents=True, exist_ok=True)
    index_path = data_dir / cfg["index_json"]
    with open(index_path, "w", encoding="utf-8") as f:
        json.dump({"genes": genes, "samples": samples}, f,
                  ensure_ascii=False, separators=(",", ":"))
    print(f"   ✓ {index_path.name} ({index_path.stat().st_size / 1024:.0f} KB)")

    freq_rows = load_freq(freq_path)
    print(f"   Frequency table: {len(freq_rows):,} genes")

    generated = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    html = build_html(cfg, genes, freq_rows, len(samples), n_recon, generated)

    out_path = out_dir / "pages" / cfg["out_html"]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    print(f"   ✓ pages/{out_path.name} ({out_path.stat().st_size / 1024:.0f} KB)")


def main():
    ap = argparse.ArgumentParser(description="Generate ABYSS gene retrieval pages (v2)")
    ap.add_argument("--db", "-d", default="all",
                    choices=["all", "amr", "vfdb", "plasmid"])
    ap.add_argument("--dir", default=".", help="Input dir (merged TSVs)")
    ap.add_argument("--outdir", "-o", default="../docs", help="Output root")
    args = ap.parse_args()

    in_dir   = Path(args.dir).resolve()
    out_dir  = Path(args.outdir).resolve()
    data_dir = out_dir / "pages" / "data"

    print("=" * 64)
    print("ABYSS GENE RETRIEVAL PAGE GENERATOR (v2 — static edition)")
    print("=" * 64)

    keys = list(DB_CONFIG.keys()) if args.db == "all" else [args.db]
    for k in keys:
        build_one(DB_CONFIG[k], in_dir, out_dir, data_dir)

    print("\n" + "=" * 64)
    print("✅ Done")
    print("=" * 64)


if __name__ == "__main__":
    main()
    