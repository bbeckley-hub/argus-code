#!/usr/bin/env python3
"""
generate_gene_page.py — PSEUDA gene retrieval pages (AMR + Virulence).

Reads:   merged/{amr,vir}_all.tsv
         merged/{amr,vir}_gene_freq.tsv
         merged/metadata.tsv
Writes:  docs/{amr,vir}.html
         docs/data/{amr,vir}_samples.json
"""

import csv
import json
import re
import sys
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

GENERATED_AT = datetime.now().strftime('%Y-%m-%d %H:%M')
ROOT         = Path(__file__).resolve().parent.parent
MERGED       = ROOT / "merged"
DOCS         = ROOT / "docs"
DATA_DIR     = DOCS / "pages" / "data"
METADATA     = MERGED / "metadata.tsv"


# ═══════════════════════════════════════════════════════════════════════════
# DB CONFIG — PSEUDA uses amr + vir (no plasmid yet)
# ═══════════════════════════════════════════════════════════════════════════
DB_CONFIG = {
    "amr": {
        "key":         "amr",
        "title":       "Antimicrobial Resistance Genes",
        "subtitle":    "Search & retrieve P. aeruginosa genomes by resistance determinants",
        "accent":      "#dc2626",
        "freq_tsv":    "amr_gene_freq.tsv",
        "raw_tsv":     "amr_all.tsv",
        "index_json":  "amr_samples.json",
        "out_html":    "amr.html",
        "short_name":  "AMR",
        "icon":        "💊",
        "noun":        "gene",
        "noun_pl":     "genes",
        "data_sources": [
            "<strong>AMRFinderPlus</strong> (NCBI)",
            "<strong>ABRicate</strong> against CARD, ResFinder, NCBI_AMR, MEGARes, ARG-ANNOT",
            "<strong>Point mutation detection</strong> for chromosomal resistance genes",
        ],
        "filter_note": ("Only ~{n} clinically meaningful gene families are shown here, not the "
                        "full raw output. Variants collapse to family (e.g. <code>blaPDC-5</code> → "
                        "<code>blaPDC</code>), and cross-database duplicates are counted once."),
    },
    "vir": {
        "key":         "vir",
        "title":       "Virulence Factors",
        "subtitle":    "Search & retrieve P. aeruginosa genomes by virulence determinants",
        "accent":      "#06b6d4",
        "freq_tsv":    "vir_gene_freq.tsv",
        "raw_tsv":     "vir_all.tsv",
        "index_json":  "vir_samples.json",
        "out_html":    "vir.html",
        "short_name":  "Virulence",
        "icon":        "🦠",
        "noun":        "gene",
        "noun_pl":     "genes",
        "data_sources": [
            "<strong>ABRicate</strong> against <strong>VFDB</strong>",
        ],
        "filter_note": ("Only ~{n} clinically meaningful virulence gene families are shown here, "
                        "not the full raw output. Variants collapse to family, and "
                        "cross-database duplicates are counted once."),
    },
    "plasmid": {
        "key":         "plasmid",
        "title":       "Plasmid Replicons",
        "subtitle":    "Search & retrieve P. aeruginosa genomes by plasmid replicon content",
        "accent":      "#8b5cf6",
        "freq_tsv":    "plasmid_gene_freq.tsv",
        "raw_tsv":     "plasmid_all.tsv",
        "index_json":  "plasmid_samples.json",
        "out_html":    "plasmid.html",
        "short_name":  "Plasmid",
        "icon":        "🧫",
        "noun":        "replicon",
        "noun_pl":     "replicons",
        "data_sources": [
            "<strong>ABRicate</strong> against <strong>PlasmidFinder</strong>",
        ],
        "filter_note": ("All PlasmidFinder hits are kept — no curated filter. Replicon copies "
                        "collapse to the group name (e.g. <code>IncQ2_1</code> → <code>IncQ2</code>, "
                        "<code>rep13_3_rep(pWBG1773)</code> → <code>rep13</code>), and cross-batch "
                        "duplicates are counted once."),
    },
}


# ═══════════════════════════════════════════════════════════════════════════
# HEADLINE GENES — P. aeruginosa clinical set
# ═══════════════════════════════════════════════════════════════════════════
HEADLINE_GENES = {
    "amr": [
        # Chromosomal beta-lactamases (always present — sanity anchors)
        {"id": "blapdc",    "label": "blaPDC",      "patterns": ["blaPDC"]},
        {"id": "blaoxa50",  "label": "blaOXA-50",   "patterns": ["blaOXA-50"]},
        # Acquired carbapenemases (MDR markers)
        {"id": "blavim",    "label": "blaVIM",      "patterns": ["blaVIM"]},
        {"id": "blaimp",    "label": "blaIMP",      "patterns": ["blaIMP"]},
        {"id": "blandm",    "label": "blaNDM",      "patterns": ["blaNDM"]},
        {"id": "blakpc",    "label": "blaKPC",      "patterns": ["blaKPC"]},
        {"id": "blaspm",    "label": "blaSPM",      "patterns": ["blaSPM"]},
        {"id": "blages",    "label": "blaGES",      "patterns": ["blaGES"]},
        {"id": "blaoxa23",  "label": "blaOXA-23",   "patterns": ["blaOXA-23"]},
        {"id": "blaoxa24",  "label": "blaOXA-24/40","patterns": ["blaOXA-24", "blaOXA-40"]},
        {"id": "blaoxa48",  "label": "blaOXA-48",   "patterns": ["blaOXA-48"]},
        {"id": "blaoxa58",  "label": "blaOXA-58",   "patterns": ["blaOXA-58"]},
        # Aminoglycoside
        {"id": "aac6ib",    "label": "aac(6')-Ib",  "patterns": ["aac(6')-Ib"]},
        {"id": "aac6ibcr",  "label": "aac(6')-Ib-cr","patterns": ["aac(6')-Ib-cr"]},
        {"id": "aada",      "label": "aadA",        "patterns": ["aadA"]},
        {"id": "arma",      "label": "armA",        "patterns": ["armA"]},
        {"id": "rmtb",      "label": "rmtB",        "patterns": ["rmtB"]},
        # Polymyxin
        {"id": "mcr1",      "label": "mcr-1",       "patterns": ["mcr-1"]},
        {"id": "mcr9",      "label": "mcr-9",       "patterns": ["mcr-9"]},
        # Other acquired
        {"id": "fosa",      "label": "fosA",        "patterns": ["fosA"]},
        {"id": "catb7",     "label": "catB7",       "patterns": ["catB7"]},
        {"id": "cmra",      "label": "cmrA",        "patterns": ["cmrA"]},
        {"id": "sul1",      "label": "sul1",        "patterns": ["sul1"]},
        {"id": "dfra",      "label": "dfrA",        "patterns": ["dfrA"]},
        {"id": "teta",      "label": "tet(A)",      "patterns": ["tet(A)"]},
        {"id": "tetm",      "label": "tet(M)",      "patterns": ["tet(M)"]},
        {"id": "ermb",      "label": "erm(B)",      "patterns": ["erm(B)"]},
        {"id": "mpha",      "label": "mph(A)",      "patterns": ["mph(A)"]},
        # Resistance mutations
        {"id": "gyra_mut",  "label": "gyrA mut.",   "patterns": ["gyrA_mut"]},
        {"id": "parc_mut",  "label": "parC mut.",   "patterns": ["parC_mut"]},
        {"id": "pmrb_mut",  "label": "pmrB mut.",   "patterns": ["pmrB_mut"]},
        {"id": "mexr_mut",  "label": "mexR mut.",   "patterns": ["mexR_mut"]},
        {"id": "oprd_mut",  "label": "oprD mut.",   "patterns": ["oprD_mut"]},
    ],
    "vir": [
        # T3SS
        {"id": "exos",   "label": "exoS",  "patterns": ["exoS"], "desc": "T3SS effector"},
        {"id": "exot",   "label": "exoT",  "patterns": ["exoT"], "desc": "T3SS effector"},
        {"id": "exou",   "label": "exoU",  "patterns": ["exoU"], "desc": "T3SS phospholipase"},
        {"id": "exoy",   "label": "exoY",  "patterns": ["exoY"], "desc": "T3SS adenylate cyclase"},
        {"id": "pcrv",   "label": "pcrV",  "patterns": ["pcrV"], "desc": "T3SS translocon"},
        # T6SS
        {"id": "hcp1",   "label": "hcp1",  "patterns": ["hcp1"], "desc": "T6SS effector"},
        {"id": "hcp2",   "label": "hcp2",  "patterns": ["hcp2"]},
        {"id": "hcp3",   "label": "hcp3",  "patterns": ["hcp3"]},
        {"id": "vgrg",   "label": "vgrG",  "patterns": ["vgrG"], "desc": "T6SS spike"},
        {"id": "clpv",   "label": "clpV",  "patterns": ["clpV"]},
        # Toxins
        {"id": "toxa",   "label": "toxA",  "patterns": ["toxA"], "desc": "Exotoxin A"},
        {"id": "exla",   "label": "exlA",  "patterns": ["exlA"], "desc": "Exolysin"},
        {"id": "plch",   "label": "plcH",  "patterns": ["plcH"], "desc": "Hemolytic PLC"},
        {"id": "plcn",   "label": "plcN",  "patterns": ["plcN"]},
        # Phenazines
        {"id": "phza",   "label": "phzA",  "patterns": ["phzA"], "desc": "Pyocyanin biosynthesis"},
        {"id": "phzm",   "label": "phzM",  "patterns": ["phzM"]},
        {"id": "phzs",   "label": "phzS",  "patterns": ["phzS"]},
        # Siderophores
        {"id": "pvda",   "label": "pvdA",  "patterns": ["pvdA"], "desc": "Pyoverdine"},
        {"id": "pvds",   "label": "pvdS",  "patterns": ["pvdS"]},
        {"id": "fpva",   "label": "fpvA",  "patterns": ["fpvA"]},
        {"id": "pcha",   "label": "pchA",  "patterns": ["pchA"], "desc": "Pyochelin"},
        {"id": "pche",   "label": "pchE",  "patterns": ["pchE"]},
        # Pili / flagella
        {"id": "pila",   "label": "pilA",  "patterns": ["pilA"], "desc": "Type IV pili"},
        {"id": "pilb",   "label": "pilB",  "patterns": ["pilB"]},
        {"id": "pilq",   "label": "pilQ",  "patterns": ["pilQ"]},
        {"id": "flic",   "label": "fliC",  "patterns": ["fliC"], "desc": "Flagellin"},
        # Alginate / biofilm
        {"id": "algd",   "label": "algD",  "patterns": ["algD"], "desc": "Alginate"},
        {"id": "algu",   "label": "algU",  "patterns": ["algU"]},
        {"id": "muca",   "label": "mucA",  "patterns": ["mucA"], "desc": "Mucoid phenotype"},
        {"id": "pela",   "label": "pelA",  "patterns": ["pelA"], "desc": "PEL polysaccharide"},
        {"id": "psla",   "label": "pslA",  "patterns": ["pslA"], "desc": "PSL polysaccharide"},
        {"id": "cdra",   "label": "cdrA",  "patterns": ["cdrA"]},
        # Proteases
        {"id": "lasa",   "label": "lasA",  "patterns": ["lasA"], "desc": "LasA protease"},
        {"id": "lasb",   "label": "lasB",  "patterns": ["lasB"], "desc": "Elastase LasB"},
        {"id": "apra",   "label": "aprA",  "patterns": ["aprA"], "desc": "Alkaline protease"},
        # Quorum sensing
        {"id": "lasi",   "label": "lasI",  "patterns": ["lasI"], "desc": "Las QS"},
        {"id": "lasr",   "label": "lasR",  "patterns": ["lasR"]},
        {"id": "rhli",   "label": "rhlI",  "patterns": ["rhlI"], "desc": "Rhl QS"},
        {"id": "rhlr",   "label": "rhlR",  "patterns": ["rhlR"]},
        {"id": "pqsa",   "label": "pqsA",  "patterns": ["pqsA"], "desc": "PQS QS"},
        {"id": "pqsr",   "label": "pqsR",  "patterns": ["pqsR"]},
    ],
    "plasmid": [
        # IncP — broad-host-range (RP4-like); PlasmidFinder writes IncP1 and IncP-1 styles
        {"id": "incp1",  "label": "IncP-1",  "patterns": ["IncP1", "IncP-1"], "desc": "Broad-host-range (RP4-like)"},
        {"id": "incp2",  "label": "IncP-2",  "patterns": ["IncP2", "IncP-2"], "desc": "P. aeruginosa group"},
        {"id": "incp4",  "label": "IncP-4",  "patterns": ["IncP4", "IncP-4"]},
        {"id": "incp6",  "label": "IncP-6",  "patterns": ["IncP6", "IncP-6"], "desc": "Carbapenemase carrier"},
        {"id": "incp7",  "label": "IncP-7",  "patterns": ["IncP7", "IncP-7"], "desc": "P. aeruginosa-associated"},
        # IncQ — small broad-host-range
        {"id": "incq1",  "label": "IncQ1",   "patterns": ["IncQ1", "IncQ-1"]},
        {"id": "incq2",  "label": "IncQ2",   "patterns": ["IncQ2", "IncQ-2"], "desc": "Broad-host-range"},
        {"id": "incq3",  "label": "IncQ3",   "patterns": ["IncQ3", "IncQ-3"]},
        # Other groups seen in P. aeruginosa
        {"id": "incu",   "label": "IncU",    "patterns": ["IncU"], "desc": "P. aeruginosa-associated"},
        {"id": "incc",   "label": "IncC",    "patterns": ["IncC"], "desc": "IncA/C-like"},
        {"id": "incn",   "label": "IncN",    "patterns": ["IncN"], "desc": "incl. IncN5"},
        {"id": "incx",   "label": "IncX",    "patterns": ["IncX"]},
        {"id": "inci",   "label": "IncI",    "patterns": ["IncI"]},
        {"id": "incf",   "label": "IncF",    "patterns": ["IncF"]},
        {"id": "inch",   "label": "IncH",    "patterns": ["IncH"]},
        # Col-like small plasmids (top hits in this dataset)
        {"id": "colphad","label": "Col(pHAD28)", "patterns": ["Col(pHAD28)"]},
        {"id": "col440", "label": "Col440II",    "patterns": ["Col440"]},
        {"id": "colmg",  "label": "Col(MG828)",  "patterns": ["Col(MG828)"]},
        {"id": "colbs512","label": "Col(BS512)", "patterns": ["Col(BS512)", "ColBS512"]},
        {"id": "colpvc", "label": "ColpVC",     "patterns": ["ColpVC"]},
        {"id": "colrnai","label": "ColRNAI",    "patterns": ["ColRNAI"]},
        # Generic fallbacks
        {"id": "col",    "label": "Col (other)", "patterns": ["Col"]},
        {"id": "rep",    "label": "rep (untyped)", "patterns": ["rep"]},
    ],
}


# ═══════════════════════════════════════════════════════════════════════════
# METADATA LOADING (inlined — no saurus_common)
# ═══════════════════════════════════════════════════════════════════════════
def load_metadata(path):
    meta = {}
    if not path.exists():
        return meta
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            if not acc:
                continue
            meta[acc] = {
                "country": (row.get("country") or "").strip(),
                "source":  (row.get("source")  or "").strip(),
                "year":    (row.get("year")    or "").strip(),
            }
    return meta


# ═══════════════════════════════════════════════════════════════════════════
# SAMPLE INDEX BUILDER
# ═══════════════════════════════════════════════════════════════════════════
def build_sample_index(all_tsv_path, headline_genes, meta):
    # Build pattern → idx map. Match either:
    #   exact equal (amr_all.tsv already has family names like "ampR_mut")
    #   OR prefix (in case gene names have suffixes like "blaPDC-5")
    compiled = []
    for idx, g in enumerate(headline_genes):
        for p in g["patterns"]:
            regex = re.compile(r"^" + re.escape(p), re.IGNORECASE)
            compiled.append((len(p), regex, idx))
    compiled.sort(key=lambda x: -x[0])

    samples_sets = defaultdict(set)
    gene_counts = Counter()
    unmatched = Counter()

    with open(all_tsv_path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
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

    samples = {}
    for acc, idxs in samples_sets.items():
        info = meta.get(acc, {})
        samples[acc] = {
            "g": sorted(list(idxs)),
            "c": info.get("country") or "—",
            "s": info.get("source")  or "—",
            "y": info.get("year")    or "—",
        }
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
    return genes_out, samples, unmatched


# ═══════════════════════════════════════════════════════════════════════════
# FREQUENCY TABLE
# ═══════════════════════════════════════════════════════════════════════════
FAMILY_PATTERNS = [
    (re.compile(r"^(bla[A-Z0-9-]+)_", re.I), lambda m: m.group(1).upper()),
    (re.compile(r"^(aac\([^)]+\)[-a-zA-Z]*)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(aad[A-Z])_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(ant\([^)]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(aph\([^)]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(dfr[A-Z])_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(erm\([A-Z]+\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(tet\([A-Z]\))_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(sul\d)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(cat[A-Z0-9]?)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(fos[A-Z0-9]?)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(qnr[A-Z0-9]+)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^(mcr-\d+)_", re.I), lambda m: m.group(1)),
    (re.compile(r"^([a-z]+_mut)$", re.I), lambda m: m.group(1)),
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
        for row in csv.DictReader(f, delimiter="\t"):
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


# ═══════════════════════════════════════════════════════════════════════════
# CSS — PSEUDA cyan brand
# ═══════════════════════════════════════════════════════════════════════════
CSS = """
:root{--gold:#d4af37;--navy:#0a1628;--accent:__ACCENT__;--bg:#f8fafc;--card:#fff;--text:#1e293b;--muted:#64748b;--border:#e2e8f0;}
*{margin:0;padding:0;box-sizing:border-box;}
body{font-family:'Inter',-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;background:var(--bg);color:var(--text);line-height:1.5;}
.argus-nav{background:var(--navy);color:#fff;padding:20px 32px;display:flex;align-items:center;justify-content:space-between;gap:24px;box-shadow:0 2px 12px rgba(0,0,0,.15);position:sticky;top:0;z-index:100;border-bottom:2px solid #06b6d444;}
.argus-nav .brand{display:flex;align-items:center;gap:20px;text-decoration:none;flex-shrink:0;}
.argus-nav .brand-emoji{font-size:5.6em;line-height:1;filter:drop-shadow(0 0 14px #06b6d4aa);flex-shrink:0;}
.argus-nav .brand-text{display:flex;flex-direction:column;gap:3px;}
.argus-nav .brand-name{font-weight:900;font-size:3.45em;letter-spacing:2px;color:var(--gold);line-height:1;}
.argus-nav .brand-tagline{font-size:1em;font-weight:400;color:#94a3b8;line-height:1.15;max-width:520px;}
.argus-nav .links{display:flex;gap:3px;align-items:center;flex-wrap:wrap;}
.argus-nav .links a{color:#cbd5e1;text-decoration:none;padding:7px 12px;border-radius:6px;font-size:.84em;font-weight:500;transition:all .15s;white-space:nowrap;}
.argus-nav .links a:hover{background:rgba(255,255,255,.08);color:#fff;}
.argus-nav .links a.active{background:#dc2626;color:#0a1628;font-weight:700;box-shadow:0 3px 10px rgba(220,38,38,0.5);}
/* fix_navs.py canonical nav (matches generate_about.py) */
.argus-nav { background: #0a1628; color: white; padding: 20px 32px; display: flex; align-items: center; justify-content: space-between; gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15); position: sticky; top: 0; z-index: 100; border-bottom: 2px solid rgba(6,182,212,0.3); }
.argus-nav .brand { display: flex; align-items: center; gap: 20px; text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji { font-size: 5.6em; line-height: 1; filter: drop-shadow(0 0 14px #06b6d4aa); flex-shrink: 0; }
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name { font-weight: 900; font-size: 3.45em; letter-spacing: 2px; color: #d4af37; line-height: 1; }
.argus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a { color: #cbd5e1; text-decoration: none; padding: 7px 12px; border-radius: 6px; font-size: 0.84em; font-weight: 500; transition: all 0.15s; white-space: nowrap; }
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active { background: #dc2626; color: #0a1628; font-weight: 700; box-shadow: 0 3px 10px rgba(220,38,38,0.5); }
@media (max-width: 900px) { .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; } .argus-nav .brand-tagline { max-width: 100%; } .argus-nav .brand-emoji { font-size: 3.6em; } .argus-nav .brand-name { font-size: 2.2em; } }
@media (max-width: 700px) { .argus-nav { padding: 14px 16px; } }

.page-header{background:radial-gradient(circle at 20% 25%,rgba(6,182,212,.15) 0%,transparent 55%),radial-gradient(circle at 80% 75%,rgba(8,145,178,.1) 0%,transparent 50%),linear-gradient(135deg,var(--navy) 0%,#0c4a6e 55%,#155e75 100%);color:#fff;padding:40px 32px 32px;}
.page-header h1{font-size:2.2em;margin-bottom:6px;font-weight:900;}
.page-header .subtitle{color:#a5f3fc;font-size:1.05em;margin-bottom:24px;}
main{max-width:1400px;margin:0 auto;padding:28px 32px 60px;}
.tab-strip{display:flex;gap:6px;margin-bottom:20px;background:var(--card);padding:8px;border-radius:12px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);width:fit-content;}
.tab-btn{padding:10px 22px;border:none;border-radius:8px;background:transparent;color:var(--muted);font-size:.92em;font-weight:700;cursor:pointer;transition:all .15s;font-family:inherit;}
.tab-btn:hover{background:#f1f5f9;color:var(--text);}
.tab-btn.active{background:var(--accent);color:#fff;box-shadow:0 3px 10px __ACCENT__55;}
.tab-panel{display:none;}
.tab-panel.active{display:block;}
.gene-picker{background:var(--card);border-radius:12px;border:1px solid var(--border);padding:20px;box-shadow:0 2px 8px rgba(0,0,0,.04);margin-bottom:18px;}
.meta-filters{display:flex;gap:12px;align-items:flex-end;padding-bottom:14px;margin-bottom:14px;border-bottom:1px solid var(--border);flex-wrap:wrap;}
.mf-label{display:flex;flex-direction:column;gap:4px;font-size:.72em;font-weight:700;color:var(--muted);text-transform:uppercase;letter-spacing:.4px;}
.mf-select{padding:8px 12px;border:2px solid var(--border);border-radius:8px;background:#fff;font-size:.95em;font-family:inherit;color:var(--text);min-width:180px;cursor:pointer;outline:none;font-weight:600;}
.mf-select:focus{border-color:var(--accent);}
.mf-clear{padding:9px 14px;border:2px solid var(--border);border-radius:8px;background:#fff;font-family:inherit;font-size:.82em;font-weight:700;color:var(--muted);cursor:pointer;transition:all .15s;text-transform:uppercase;letter-spacing:.4px;}
.mf-clear:hover{border-color:#ef4444;color:#991b1b;}
.mf-clear:disabled{opacity:.4;cursor:not-allowed;}
.picker-label{font-size:.82em;color:var(--muted);font-weight:700;text-transform:uppercase;letter-spacing:.5px;margin-bottom:10px;display:block;}
.chip-row{display:flex;flex-wrap:wrap;gap:6px;margin-bottom:16px;}
.gene-chip{padding:6px 14px;border-radius:16px;border:2px solid var(--border);background:#fff;color:var(--text);font-size:.85em;font-weight:700;cursor:pointer;transition:all .15s;font-family:'SF Mono',Monaco,monospace;}
.gene-chip:hover{border-color:var(--accent);color:var(--accent);}
.gene-chip.selected{background:var(--accent);border-color:var(--accent);color:#fff;box-shadow:0 3px 8px __ACCENT__55;}
.gene-chip.disabled{opacity:.4;cursor:not-allowed;background:#f1f5f9;}
.selected-bar{display:flex;align-items:center;gap:10px;padding:12px 16px;border-radius:10px;background:#f8fafc;border:1px solid var(--border);margin-bottom:14px;min-height:54px;flex-wrap:wrap;}
.selected-bar .label{font-size:.82em;color:var(--muted);font-weight:700;text-transform:uppercase;letter-spacing:.5px;}
.selected-gene{display:inline-flex;align-items:center;gap:6px;padding:6px 12px;border-radius:16px;background:var(--accent);color:#fff;font-size:.85em;font-weight:700;font-family:'SF Mono',Monaco,monospace;}
.selected-gene .remove{cursor:pointer;font-weight:900;padding:0 4px;opacity:.8;}
.selected-gene .remove:hover{opacity:1;}
.selected-empty{color:var(--muted);font-style:italic;font-size:.9em;}
.mode-toggle{display:flex;gap:2px;background:#f1f5f9;padding:4px;border-radius:8px;margin-left:auto;}
.mode-btn{padding:6px 16px;border:none;border-radius:6px;background:transparent;cursor:pointer;font-size:.85em;font-weight:700;color:var(--muted);font-family:inherit;transition:all .15s;}
.mode-btn.active{background:#fff;color:var(--accent);box-shadow:0 1px 3px rgba(0,0,0,.08);}
.result-bar{display:flex;align-items:center;justify-content:space-between;gap:12px;margin-bottom:14px;flex-wrap:wrap;}
.result-count{font-size:1.05em;font-weight:700;color:var(--text);}
.result-count strong{color:var(--accent);font-size:1.15em;}
.result-hint{color:var(--muted);font-size:.92em;}
.export-bar{display:flex;gap:8px;align-items:center;flex-wrap:wrap;}
.export-btn{padding:9px 16px;border:none;border-radius:8px;font-size:.88em;font-weight:600;cursor:pointer;transition:all .15s;color:#fff;background:var(--accent);font-family:inherit;}
.export-btn:hover:not(:disabled){transform:translateY(-1px);box-shadow:0 4px 12px __ACCENT__55;}
.export-btn:disabled{opacity:.4;cursor:not-allowed;}
.export-btn.secondary{background:#64748b;}
.table-wrap{background:var(--card);border-radius:12px;border:1px solid var(--border);overflow:hidden;box-shadow:0 2px 8px rgba(0,0,0,.04);}
.table-scroll{max-height:68vh;overflow:auto;}
table{width:100%;border-collapse:collapse;font-size:.9em;}
thead th{background:#f1f5f9;padding:12px 14px;text-align:left;font-weight:700;color:#334155;font-size:.85em;text-transform:uppercase;letter-spacing:.3px;position:sticky;top:0;z-index:5;cursor:pointer;user-select:none;border-bottom:2px solid var(--border);white-space:nowrap;}
thead th:hover{background:#e2e8f0;}
thead th.sortable::after{content:' ⇅';opacity:.35;font-size:.85em;}
thead th.sorted-asc::after{content:' ▲';opacity:1;color:var(--accent);}
thead th.sorted-desc::after{content:' ▼';opacity:1;color:var(--accent);}
tbody td{padding:11px 14px;border-bottom:1px solid #f1f5f9;vertical-align:middle;}
tbody tr:hover td{background:#f8fafc;}
.accession-cell{font-family:'SF Mono',Monaco,monospace;font-weight:700;color:var(--text);font-size:.88em;}
.meta-cell{font-size:.85em;color:#475569;}
.match-yes{color:#059669;font-weight:800;font-size:1.1em;text-align:center;}
.match-no{color:#cbd5e1;text-align:center;}
.copy-btn{padding:4px 10px;font-size:.78em;font-weight:700;border-radius:6px;border:1px solid var(--border);background:#fff;cursor:pointer;font-family:inherit;color:var(--muted);transition:all .15s;}
.copy-btn:hover{border-color:var(--accent);color:var(--accent);}
.freq-controls{display:flex;gap:12px;margin-bottom:14px;flex-wrap:wrap;background:var(--card);padding:14px 18px;border-radius:12px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);}
.freq-controls input,.freq-controls select{padding:9px 12px;border:2px solid var(--border);border-radius:8px;font-size:.9em;font-family:inherit;color:var(--text);outline:none;}
.freq-controls input{flex:1;min-width:200px;}
.freq-controls input:focus,.freq-controls select:focus{border-color:var(--accent);}
.prev-bar-track{flex:1;height:10px;background:#f1f5f9;border-radius:5px;overflow:hidden;}
.prev-bar-fill{height:100%;background:linear-gradient(90deg,var(--accent) 0%,#7f1d1d 100%);border-radius:5px;}
.prev-cell{display:flex;align-items:center;gap:10px;min-width:180px;}
.prev-value{font-weight:700;font-size:.88em;min-width:52px;text-align:right;}
.num-cell{font-family:'SF Mono',Monaco,monospace;font-weight:700;color:#334155;text-align:right;}
.gene-name{font-family:'SF Mono',Monaco,monospace;font-weight:700;color:var(--text);}
.family-pill{display:inline-block;padding:3px 10px;border-radius:12px;background:#f1f5f9;color:#475569;font-family:'SF Mono',Monaco,monospace;font-weight:700;font-size:.78em;}
.pagination{display:flex;gap:12px;align-items:center;justify-content:center;padding:14px 18px;background:#f8fafc;border-top:1px solid var(--border);font-size:.88em;flex-wrap:wrap;}
.pagination button{padding:7px 14px;border:1px solid var(--border);background:#fff;border-radius:6px;cursor:pointer;font-weight:600;color:var(--text);font-family:inherit;}
.pagination button:hover:not(:disabled){background:var(--accent);color:#fff;border-color:var(--accent);}
.pagination button:disabled{opacity:.4;cursor:not-allowed;}
.pagination .page-info{color:var(--muted);font-weight:600;}
.page-size-label{display:flex;align-items:center;gap:6px;font-size:.85em;color:var(--muted);font-weight:600;margin-left:auto;white-space:nowrap;}
.page-size-label select{padding:5px 8px;border:1px solid var(--border);border-radius:6px;background:#fff;font-family:inherit;font-size:1em;cursor:pointer;font-weight:700;color:var(--text);}
.empty-state{text-align:center;padding:60px 20px;color:var(--muted);}
.empty-state .icon{font-size:3em;opacity:.4;margin-bottom:12px;}
.about-content{background:var(--card);border-radius:12px;padding:30px 36px;border:1px solid var(--border);box-shadow:0 2px 8px rgba(0,0,0,.04);max-width:900px;}
.about-content h2{color:var(--navy);margin-bottom:14px;font-size:1.5em;border-bottom:3px solid var(--accent);padding-bottom:10px;display:inline-block;}
.about-content h3{color:#334155;margin:24px 0 10px;font-size:1.1em;}
.about-content p{margin-bottom:12px;color:#475569;}
.about-content ul{padding-left:24px;margin-bottom:14px;}
.about-content li{margin-bottom:6px;color:#475569;}
.about-content code{background:#f1f5f9;padding:2px 6px;border-radius:4px;font-size:.9em;font-family:'SF Mono',Monaco,monospace;}
.about-content a{color:var(--accent);text-decoration:none;font-weight:600;}
.argus-footer{background:var(--navy);color:#94a3b8;padding:32px;text-align:center;font-size:.88em;margin-top:60px;border-top:2px solid #06b6d433;}
.argus-footer a{color:var(--gold);text-decoration:none;}
.argus-footer .footer-line{margin:6px 0;}
.argus-footer .full-name{color:#cbd5e1;font-size:.95em;letter-spacing:.2px;}
.argus-footer .full-name strong{color:var(--gold);}
@media (max-width:900px){.argus-nav{flex-direction:column;align-items:flex-start;gap:12px;}.argus-nav .brand-tagline{max-width:100%;}.argus-nav .brand-emoji{font-size:3.6em;}.argus-nav .brand-name{font-size:2.2em;}}
@media (max-width:700px){.page-header{padding:28px 20px 24px;}main{padding:20px 16px 40px;}.argus-nav{padding:14px 16px;}.tab-strip{width:100%;}.mode-toggle{margin-left:0;}}
"""


# ═══════════════════════════════════════════════════════════════════════════
# JS
# ═══════════════════════════════════════════════════════════════════════════
JS = r"""
const GENE_META = __GENE_META__;
const FREQ_DATA = __FREQ_DATA__;
const SAMPLE_INDEX_URL = "__INDEX_URL__";
const ACCENT = "__ACCENT__";
const DB_KEY = "__DB_KEY__";
const NOUN_PL = "__NOUN_PL__";
const MAX_GENES = 5;

let sampleIndex = null, indexLoaded = false, indexLoading = false;
let selected = [];
let matchMode = 'ANY';
let results = [];
let currentPage = 1, pageSize = 100;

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
        populateMetaFilters();
        setTimeout(() => { loadStatus.style.display = 'none'; }, 2000);
    } catch (e) {
        loadStatus.textContent = '⚠️ ' + e.message;
        loadStatus.style.color = '#dc2626';
    } finally {
        indexLoading = false;
    }
}

function populateMetaFilters() {
    const countries = new Map(), sources = new Map();
    for (const rec of Object.values(sampleIndex.samples)) {
        const c = rec.c, s = rec.s;
        if (c && c !== "—") countries.set(c, (countries.get(c)||0) + 1);
        if (s && s !== "—") sources.set(s,  (sources.get(s)||0)  + 1);
    }
    const sortByCount = (a, b) => b[1] - a[1];
    const cOpts = [...countries.entries()].sort(sortByCount)
        .map(([k, n]) => '<option value="' + esc(k) + '">' + esc(k) + ' (' + n + ')</option>').join("");
    const sOpts = [...sources.entries()].sort(sortByCount)
        .map(([k, n]) => '<option value="' + esc(k) + '">' + esc(k) + ' (' + n + ')</option>').join("");
    const cSel = document.getElementById("flt-country");
    const sSel = document.getElementById("flt-source");
    cSel.innerHTML = '<option value="">All countries</option>' + cOpts;
    sSel.innerHTML = '<option value="">All sources</option>' + sOpts;
    cSel.addEventListener("change", runSearch);
    sSel.addEventListener("change", runSearch);
    document.getElementById("flt-clear").addEventListener("click", () => {
        cSel.value = ""; sSel.value = ""; runSearch();
    });
}

function renderChips() {
    chipRow.innerHTML = GENE_META.map(g => {
        const isSel = selected.includes(g.id);
        const isDisabled = !isSel && selected.length >= MAX_GENES;
        const cls = 'gene-chip' + (isSel ? ' selected' : '') + (isDisabled ? ' disabled' : '');
        const desc = g.desc ? ' — ' + g.desc : '';
        return '<button class="' + cls + '" data-gene="' + g.id + '" title="' +
            esc(g.label + desc + ' (' + g.prev_pct + '%)') + '">' + esc(g.label) + '</button>';
    }).join('');
    chipRow.querySelectorAll('.gene-chip').forEach(btn => {
        btn.addEventListener('click', () => {
            const id = btn.dataset.gene;
            if (selected.includes(id)) {
                selected = selected.filter(x => x !== id);
                renderSelectedBar(); renderChips(); runSearch();
            } else if (selected.length < MAX_GENES) {
                selected.push(id);
                ensureIndex().then(() => {
                    renderSelectedBar(); renderChips(); runSearch();
                });
            }
        });
    });
}

function renderSelectedBar() {
    if (selected.length === 0) {
        selectedBar.innerHTML = '<span class="label">Selected genes</span>' +
            '<span class="selected-empty">Pick up to ' + MAX_GENES + ' ' + NOUN_PL + ' from the chips above</span>';
        return;
    }
    const chips = selected.map(id => {
        const g = GENE_META.find(x => x.id === id);
        return '<span class="selected-gene">' + esc(g.label) +
            '<span class="remove" data-id="' + id + '">×</span></span>';
    }).join('');
    selectedBar.innerHTML = '<span class="label">Selected genes</span>' + chips +
        '<div class="mode-toggle">' +
        '<button class="mode-btn ' + (matchMode === 'ANY' ? 'active' : '') + '" data-mode="ANY">Match ANY</button>' +
        '<button class="mode-btn ' + (matchMode === 'ALL' ? 'active' : '') + '" data-mode="ALL">Match ALL</button>' +
        '</div>';
    selectedBar.querySelectorAll('.remove').forEach(el => {
        el.addEventListener('click', () => {
            selected = selected.filter(x => x !== el.dataset.id);
            renderSelectedBar(); renderChips(); runSearch();
        });
    });
    selectedBar.querySelectorAll('.mode-btn').forEach(btn => {
        btn.addEventListener('click', () => {
            matchMode = btn.dataset.mode;
            renderSelectedBar(); runSearch();
        });
    });
}

function runSearch() {
    if (selected.length === 0 || !indexLoaded) {
        results = []; renderResults(); return;
    }
    const selIdxs = selected.map(id => sampleIndex.genes.findIndex(g => g.id === id));
    const cSel = document.getElementById("flt-country");
    const sSel = document.getElementById("flt-source");
    const cf = cSel ? cSel.value : "";
    const sf = sSel ? sSel.value : "";
    const matches = [];
    for (const [acc, rec] of Object.entries(sampleIndex.samples)) {
        if (cf && rec.c !== cf) continue;
        if (sf && rec.s !== sf) continue;
        const geneArr = rec.g || [];
        const presentSet = new Set(geneArr);
        const flags = selIdxs.map(i => presentSet.has(i));
        const ok = matchMode === 'ANY' ? flags.some(x => x) : flags.every(x => x);
        if (ok) {
            matches.push({
                accession: acc, okFlags: flags,
                country: rec.c || '—', source: rec.s || '—', year: rec.y || '—',
            });
        }
    }
    results = matches;
    currentPage = 1;
    renderResults();
    const clr = document.getElementById("flt-clear");
    if (clr) clr.disabled = !(cf || sf);
}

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
        tbody.innerHTML = '<tr><td colspan="99"><div class="empty-state"><div class="icon">🧬</div>' +
            '<div>Pick one or more ' + NOUN_PL + ' above to retrieve matching genomes</div></div></td></tr>';
        resultCount.innerHTML = '<span class="result-hint">No genes selected</span>';
        paginationEl.innerHTML = '';
        document.querySelectorAll('.export-btn').forEach(b => b.disabled = true);
        return;
    }
    if (!indexLoaded) {
        tbody.innerHTML = '<tr><td colspan="99"><div class="empty-state"><div class="icon">⏳</div>' +
            '<div>Loading sample index…</div></div></td></tr>';
        resultCount.innerHTML = '<span class="result-hint">Waiting for index…</span>';
        paginationEl.innerHTML = '';
        return;
    }
    resultCount.innerHTML = '<strong>' + results.length.toLocaleString() + '</strong> sample' +
        (results.length === 1 ? '' : 's') + ' match';
    if (results.length === 0) {
        tbody.innerHTML = '<tr><td colspan="99"><div class="empty-state"><div class="icon">🔍</div>' +
            '<div>No samples match your criteria</div></div></td></tr>';
        paginationEl.innerHTML = '';
        document.querySelectorAll('.export-btn').forEach(b => b.disabled = true);
        return;
    }
    const totalPages = Math.max(1, Math.ceil(results.length / pageSize));
    if (currentPage > totalPages) currentPage = totalPages;
    const start = (currentPage - 1) * pageSize;
    const slice = results.slice(start, start + pageSize);
    tbody.innerHTML = slice.map(r => {
        let cells = '<td class="accession-cell">' + esc(r.accession) + '</td>';
        for (const ok of r.okFlags) {
            cells += '<td class="' + (ok ? 'match-yes' : 'match-no') + '">' + (ok ? '✓' : '·') + '</td>';
        }
        cells += '<td class="meta-cell">' + esc(r.country || '—') + '</td>';
        cells += '<td class="meta-cell">' + esc(r.source  || '—') + '</td>';
        cells += '<td class="meta-cell">' + esc(r.year    || '—') + '</td>';
        cells += '<td><button class="copy-btn" data-acc="' + esc(r.accession) + '">📋</button></td>';
        return '<tr>' + cells + '</tr>';
    }).join('');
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
        pageSize = parseInt(e.target.value); currentPage = 1; renderResults();
    });
    document.querySelectorAll('.export-btn').forEach(b => b.disabled = false);
}

document.querySelectorAll('.export-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        if (selected.length === 0 || results.length === 0) return;
        const fmt = btn.dataset.fmt;
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'pseuda_' + DB_KEY + '_' + selected.join('_') + '_' + stamp;

        if (fmt === 'accessions') {
            download(base + '_accessions.txt',
                results.map(r => r.accession).join('\n'), 'text/plain');
            return;
        }
        const geneLabels = selected.map(id => GENE_META.find(x => x.id === id).label);
        const header = ['Accession', ...geneLabels, 'Country', 'Source', 'Year'];
        if (fmt === 'tsv' || fmt === 'csv') {
            const sep = fmt === 'tsv' ? '\t' : ',';
            const q = fmt === 'csv';
            const hdr = header.map(h => q ? '"' + h + '"' : h).join(sep);
            const lines = [hdr];
            for (const r of results) {
                const vals = [r.accession, ...r.okFlags.map(ok => ok ? '1' : '0'),
                              r.country, r.source, r.year];
                lines.push(vals.map(v => {
                    const s = String(v);
                    if (q) return '"' + s.replace(/"/g, '""') + '"';
                    return s;
                }).join(sep));
            }
            download(base + '.' + fmt, lines.join('\n'),
                fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
        } else if (fmt === 'json') {
            const out = results.map(r => {
                const o = { accession: r.accession };
                selected.forEach((id, i) => {
                    o[GENE_META.find(x => x.id === id).label] = r.okFlags[i];
                });
                o.country = r.country; o.source = r.source; o.year = r.year;
                return o;
            });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        }
    });
});

// Frequency table
let freqSortKey = 'prevalence', freqSortAsc = false;
function freqApplySort() {
    FREQ_DATA.sort((a, b) => {
        const av = a[freqSortKey], bv = b[freqSortKey];
        if (typeof av === 'number' && typeof bv === 'number') {
            return freqSortAsc ? av - bv : bv - av;
        }
        return freqSortAsc ? String(av).localeCompare(String(bv)) : String(bv).localeCompare(String(av));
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
        tbody2.innerHTML = '<tr><td colspan="5"><div class="empty-state"><div class="icon">🔍</div><div>No ' + NOUN_PL + ' match</div></div></td></tr>';
        return;
    }
    tbody2.innerHTML = rows.slice(0, 1000).map(r => {
        const barWidth = Math.max(1, Math.min(100, r.prevalence));
        const color = r.prevalence >= 50 ? '#991b1b' : (r.prevalence >= 10 ? '#b45309' : '#64748b');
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

document.querySelectorAll('.tab-btn').forEach(btn => {
    btn.addEventListener('click', () => {
        document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
        document.querySelectorAll('.tab-panel').forEach(p => p.classList.remove('active'));
        btn.classList.add('active');
        document.getElementById('tab-' + btn.dataset.tab).classList.add('active');
        if (btn.dataset.tab === 'freq') freqRender();
    });
});

['freq-search', 'freq-family', 'freq-min-prev'].forEach(id => {
    const el = document.getElementById(id);
    if (!el) return;
    el.addEventListener('input', () => { clearTimeout(window._ft); window._ft = setTimeout(freqRender, 200); });
    el.addEventListener('change', freqRender);
});

renderChips();
renderSelectedBar();
renderResults();
freqRender();
document.getElementById('chip-row').addEventListener('click', ensureIndex, { once: true });
"""


# ═══════════════════════════════════════════════════════════════════════════
# HTML BUILDER
# ═══════════════════════════════════════════════════════════════════════════
def build_html(cfg, gene_meta, freq_rows):
    active_amr = ' class="active"' if cfg["key"] == "amr" else ""
    active_vir = ' class="active"' if cfg["key"] == "vir" else ""
    active_plasmid = ' class="active"' if cfg["key"] == "plasmid" else ""
    data_source_lis = "".join(f"<li>{s}</li>" for s in cfg["data_sources"])
    about_filter = cfg["filter_note"].replace("{n}", str(len(gene_meta)))
    families = sorted(set(r["family"] for r in freq_rows))
    gene_meta_json = json.dumps(gene_meta, ensure_ascii=False)
    freq_data_json = json.dumps(freq_rows, ensure_ascii=False)

    css = CSS.replace("__ACCENT__", cfg["accent"])
    js = (JS
        .replace("__GENE_META__", gene_meta_json)
        .replace("__FREQ_DATA__", freq_data_json)
        .replace("__INDEX_URL__", "data/" + cfg["index_json"])
        .replace("__ACCENT__", cfg["accent"])
        .replace("__NOUN_PL__", cfg["noun_pl"])
        .replace("__DB_KEY__", cfg["key"]))

    family_options = "".join(f'<option value="{f}">{f}</option>' for f in families)

    return f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{cfg["title"]} — PSEUDA</title>
<style>{css}</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="../index.html">
        <span class="brand-emoji">💧</span>
        <span class="brand-text">
            <span class="brand-name">PSEUDA</span>
            <span class="brand-tagline">Pseudomonas Unified Database for Analysis</span>
        </span>
    </a>
    <div class="links">
        <a href="../index.html">Home</a>
        <a href="../pages/mlst.html">MLST</a>
        <a href="../pages/past.html">PAST</a>
        <a href="../pages/master.html">MASTER</a>
        <a href="../pages/amr.html"{active_amr}>AMR</a>
        <a href="../pages/vir.html"{active_vir}>Virulence</a>
        <a href="../pages/plasmid.html"{active_plasmid}>Plasmids</a>
        <a href="../geography.html">Geography</a>
        <a href="../statistics.html">Statistics</a>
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
        <button class="tab-btn" data-tab="freq">📊 All {cfg["noun_pl"].title()}</button>
        <button class="tab-btn" data-tab="about">ℹ️ About</button>
    </div>

    <!-- Tab 1: search -->
    <div class="tab-panel active" id="tab-search">
        <div class="gene-picker">
            <div class="meta-filters">
                <label class="mf-label"><span>Country</span>
                    <select id="flt-country" class="mf-select"><option value="">All countries</option></select>
                </label>
                <label class="mf-label"><span>Source</span>
                    <select id="flt-source" class="mf-select"><option value="">All sources</option></select>
                </label>
                <button id="flt-clear" class="mf-clear" title="Clear filters">✕ Clear</button>
            </div>
            <span class="picker-label">Quick pick — click {cfg["noun_pl"]} to filter samples</span>
            <div class="chip-row" id="chip-row"></div>
            <div style="display:flex;justify-content:space-between;align-items:center;">
                <span style="font-size:.82em;color:#94a3b8;">
                    Pick up to 5 {cfg["noun_pl"]}. Match ALL = samples must carry every selected {cfg["noun"]}.
                </span>
                <span id="load-status" style="display:none;font-size:.82em;color:#059669;font-weight:600;"></span>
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

    <!-- Tab 2: all genes -->
    <div class="tab-panel" id="tab-freq">
        <div class="freq-controls">
            <input type="text" id="freq-search" placeholder="🔍 Search gene name or family...">
            <select id="freq-family"><option value="">All families</option>{family_options}</select>
            <input type="number" id="freq-min-prev" value="0" min="0" max="100" step="1"
                   style="width:130px;" placeholder="Min prevalence %">
        </div>
        <div class="table-wrap">
            <div class="table-scroll">
                <table><thead id="freq-head"></thead><tbody id="freq-body"></tbody></table>
            </div>
        </div>
    </div>

    <!-- Tab 3: about -->
    <div class="tab-panel" id="tab-about">
        <div class="about-content">
            <h2>About this dataset</h2>
            <p>This page lets you retrieve genomes by <strong>{cfg["short_name"]}</strong> {cfg["noun"]} content.
            Pick up to 5 {cfg["noun_pl"]}, choose <strong>Match ANY</strong> or <strong>Match ALL</strong>, and
            download the accession list.</p>

            <h3>Data source</h3>
            <p>{cfg["short_name"]} presence is derived from <strong>PseudoScope v1.3.0</strong> running:</p>
            <ul>
                {data_source_lis}
            </ul>

            <h3>Hit filter</h3>
            <p>{about_filter}</p>

            <h3>How to use it</h3>
            <ol style="padding-left:24px;margin-bottom:14px;color:#475569;">
                <li>Click a quick-pick gene chip</li>
                <li>Add up to 4 more genes — table updates instantly</li>
                <li>Switch between <strong>Match ANY</strong> and <strong>Match ALL</strong></li>
                <li>Click <strong>🧬 Accessions</strong> to download the list</li>
                <li>Feed to <code>datasets download genome accession --inputfile list.txt</code></li>
            </ol>

            <h3>Cite</h3>
            <ul>
                <li>Beckley B. <em>PseudoScope v1.3.0</em>. GitHub 2026.
                    <a href="https://github.com/bbeckley-hub/pseudoscope" target="_blank">GitHub</a></li>
            </ul>
        </div>
    </div>
</main>

<footer class="argus-footer">
    <div class="footer-line full-name"><strong>PSEUDA</strong> — Pseudomonas Unified Database for Analysis</div>
    <div class="footer-line">Part of the <strong style="color:#d4af37;">ARGUS</strong> family · University of Ghana Medical School · MIT License</div>
    <div class="footer-line">Data updated {GENERATED_AT} · <a href="https://github.com/bbeckley-hub/pseuda">GitHub</a> · <a href="about.html">About</a></div>
</footer>

<script>{js}</script>
</body>
</html>'''


# ═══════════════════════════════════════════════════════════════════════════
# BUILD ONE DB
# ═══════════════════════════════════════════════════════════════════════════
def build_one(cfg, meta):
    freq_path = MERGED / cfg["freq_tsv"]
    all_path = MERGED / cfg["raw_tsv"]
    if not freq_path.exists() or not all_path.exists():
        print(f"⚠️  Missing {freq_path.name} or {all_path.name} — skipping {cfg['key']}")
        return

    print(f"\n▶ {cfg['short_name']}")
    headline = HEADLINE_GENES.get(cfg["key"], [])
    gene_meta, samples, unmatched = build_sample_index(all_path, headline, meta)
    print(f"   {len(gene_meta)} headline genes")
    print(f"   {len(samples):,} samples indexed")
    if unmatched:
        print(f"   {len(unmatched)} unmatched gene names (top 5):")
        for g, c in unmatched.most_common(5):
            print(f"      {g}: {c}")

    index_data = {"genes": gene_meta, "samples": samples}
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    index_path = DATA_DIR / cfg["index_json"]
    with open(index_path, "w", encoding="utf-8") as f:
        json.dump(index_data, f, ensure_ascii=False, separators=(',', ':'))
    print(f"   ✓ {index_path.name} ({index_path.stat().st_size / 1024:.0f} KB)")

    freq_rows = load_freq(freq_path)
    print(f"   {len(freq_rows)} genes in freq table")

    html = build_html(cfg, gene_meta, freq_rows)
    (DOCS / "pages").mkdir(exist_ok=True)
    out_path = DOCS / "pages" / cfg["out_html"]
    out_path.write_text(html, encoding="utf-8")
    print(f"   ✓ {out_path.name} ({out_path.stat().st_size / 1024:.0f} KB)")


def main():
    ap = argparse.ArgumentParser(description="Generate PSEUDA gene retrieval pages")
    ap.add_argument("--db", "-d", default="all", choices=["all", "amr", "vir", "plasmid"])
    args = ap.parse_args()

    DOCS.mkdir(exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("PSEUDA GENE PAGE GENERATOR")
    print("=" * 60)

    meta = load_metadata(METADATA)
    print(f"Loaded metadata for {len(meta):,} accessions")

    keys = list(DB_CONFIG.keys()) if args.db == "all" else [args.db]
    for k in keys:
        build_one(DB_CONFIG[k], meta)

    print("\n✅ Done")


if __name__ == "__main__":
    main()
