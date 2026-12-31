#!/usr/bin/env python3
"""
generate_gene_page.py — ECLIPSE gene retrieval pages.

v1.1 (clinical chip curation):
  HEADLINE_GENES replaced with curated, clinically significant
  chip sets (see inspect_genes.py report); compile_patterns now
  supports per-chip match modes ("exact" alleles vs "prefix"
  families); min_genomes lowered to 1 so mcr/blaKPC-2/fosA3
  chips survive.

v1.3.3 (bug fixes):
  nav ACTIVE chip matched by basename (was exact-match, so
  prefixed hrefs never lit up); sample index now rejects
  non-assembly accessions (WP_... protein ids) -- rescued from
  other columns when possible, else skipped with a count.

v1.3 (canonical style fix):
  replaced the extracted v1.2 CSS with the canonical
  generate_master.py v0.4 house style: full sf-* footer CSS
  (v1.2 only carried the .argus-footer top rule, which is why
  the footer rendered unstyled), house .note-block how-to note,
  canonical 1100/900/700/600 breakpoints. FOOTER_HTML/HOWTO are
  hard-coded canonical values -- no more mlst.html extraction.

v1.2 (house-style port):
  nav / footer / nav+footer CSS / how-to-read note extracted at patch
  time from docs/pages/mlst.html (MLST v0.4.2 house style); NCBI
  Datasets links on every accession; universe stat in About + build
  log; client-side #generated-at footer stamp. Determinism law kept:
  no datetime.now() inside stats.

One script, three modules (--db amr|vfdb|plasmid). Builds:
  docs/pages/<db>.html      — interactive page
  docs/data/<db>_index.json — per-accession gene presence index

Reads:  <db>_all.tsv, <db>_gene_freq.tsv, eclipse_metadata.tsv, ncbi_dataset.tsv
"""

import csv
import json
import re
import sys
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter, defaultdict

# =========================================================================
# CONFIG
# =========================================================================
MODULES = {
    "amr": {
        "key":         "amr",
        "title":       "AMR Genes",
        "subtitle":    "Antimicrobial resistance · AMRFinderPlus + mutations",
        "accent":      "#dc2626",
        "accent_dark": "#991b1b",
        "icon":        "💊",
        "source_note": "AMRFinderPlus against CARD, ResFinder, ARG-ANNOT, MEGARes",
        "raw_tsv":     "amr_all.tsv",
        "freq_tsv":    "amr_gene_freq.tsv",
        "index_json":  "amr_index.json",
        "out_html":    "pages/amr.html",
    },
    "vfdb": {
        "key":         "vfdb",
        "title":       "Virulence Factors",
        "subtitle":    "Virulence gene catalogue · ABRicate + VFDB",
        "accent":      "#e11d48",
        "accent_dark": "#9f1239",
        "icon":        "🦠",
        "source_note": "ABRicate against the Virulence Factor Database (VFDB)",
        "raw_tsv":     "vfdb_all.tsv",
        "freq_tsv":    "vfdb_gene_freq.tsv",
        "index_json":  "vfdb_index.json",
        "out_html":    "pages/vfdb.html",
    },
    "plasmid": {
        "key":         "plasmid",
        "title":       "Plasmid Replicons",
        "subtitle":    "Replicon typing · ABRicate + PlasmidFinder",
        "accent":      "#7c3aed",
        "accent_dark": "#5b21b6",
        "icon":        "🔌",
        "source_note": "ABRicate against the PlasmidFinder database",
        "raw_tsv":     "plasmid_all.tsv",
        "freq_tsv":    "plasmid_gene_freq.tsv",
        "index_json":  "plasmid_index.json",
        "out_html":    "pages/plasmid.html",
    },
}


# =========================================================================
# HOUSE STYLE (v1.2) — extracted at patch time from mlst.html
# (MLST v0.4.2 house style: argus-nav, canonical footer, how-to-read note)
# =========================================================================
NAV_HEAD = '<nav class="argus-nav">\n    <a class="brand" href="../index.html">\n        <span class="brand-emoji">&#x1F311;</span>\n        <span class="brand-text">\n            <span class="brand-name"><span style="color:#6d28d9">E</span><span style="color:#7c3aed">C</span><span style="color:#8b5cf6">L</span><span style="color:#a78bfa">I</span><span style="color:#c4b5fd">P</span><span style="color:#ddd6fe">S</span><span style="color:#ede9fe">E</span></span>\n            <span class="brand-tagline">E. coli Library for Integrated Pathogen Surveillance and Epidemiology</span>\n        </span>\n    </a>\n    <div class="links">'

NAV_TAIL = '</div>\n</nav>'

NAV_LINKS = [('../index.html', 'Home'), ('../pages/mlst.html', 'MLST'), ('../pages/serotypes.html', 'Serotype'), ('../pages/chtyper.html', 'CH Typer'), ('../pages/phylogroups.html', 'Phylogroup'), ('../master.html', 'Master'), ('../pages/amr.html', 'AMR'), ('../pages/vfdb.html', 'Virulence'), ('../pages/plasmid.html', 'Plasmids'), ('../statistics.html', 'Statistics'), ('../trends.html', 'Trends'), ('../compare.html', 'Compare'), ('../geography.html', 'Geography'), ('../lineages.html', 'Lineages'), ('../downloads.html', 'Downloads'), ('../cli.html', 'CLI Manual'), ('../about.html', 'About')]

FOOTER_HTML = """<footer class="argus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">ECLIPSE</div>
        <div class="sf-fullname">E. coli Library for Integrated Pathogen Surveillance and Epidemiology</div>
        <p class="sf-mission">Publicly sequenced <em>Escherichia coli</em> genomes &#x2014; MLST, serotype,
        phylogroup, AMR, virulence and plasmid typing layers, queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley &#xB7; University of Ghana Medical School<br>
        Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/eclipse">&#x2B50; Star the ECLIPSE repo</a>
        <div class="sf-argus">Part of the ARGUS family of bacterial surveillance databases</div>
      </div>
      <div class="sf-col">
        <div class="sf-head">Tools &amp; Pipelines</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/EcoliTyper">EcoliTyper</a> &#x2014; <em>E. coli</em> typing pipeline</li>
          <li><a href="https://github.com/bbeckley-hub/argus-cli">ARGUS-CLI</a> &#x2014; ESKAPEE-wide accessions</li>
          <li><a href="https://github.com/bbeckley-hub/staphscope-typing-tool">StaphScope</a> &#x2014; <em>S. aureus</em> typing</li>
          <li><a href="https://github.com/bbeckley-hub/acinetoscope">AcinetoScope</a> &#x2014; <em>A. baumannii</em> typing</li>
          <li><a href="https://github.com/bbeckley-hub/pseudoscope">PseudoScope</a> &#x2014; HPC typing pipeline</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Data Sources &amp; Schema</div>
        <ul>
          <li><a href="https://www.ncbi.nlm.nih.gov/genbank/">NCBI GenBank/RefSeq</a> &#x2014; assemblies &amp; metadata</li>
          <li><a href="https://pubmlst.org/">PubMLST</a> &#x2014; MLST schemes</li>
          <li><a href="https://github.com/bbeckley-hub/argus-data">argus-data</a> &#x2014; data bundle</li>
          <li><a href="https://github.com/bbeckley-hub/argus-code">argus-code</a> &#x2014; pipeline &amp; site generators</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Cite &amp; Contact</div>
        <ul>
          <li><a href="mailto:brownbeckley94@gmail.com">brownbeckley94@gmail.com</a></li>
          <li><a href="https://github.com/bbeckley-hub/eclipse/issues">Report an issue</a></li>
          <li><a href="../cli.html">CLI manual</a> &#xB7; <a href="../about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> &#x2014; The authors wish to acknowledge the
    University of Ghana for providing the computing resource for this work. Typing was performed on the
    <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP
    High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were
    retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> &#x2014; ECLIPSE is an independent, unfunded project,
    developed and maintained by a single author.</div>
    <div class="sf-bottom">
      <span class="sf-legal">&#xA9; 2026 Brown Beckley &#xB7;
      <a href="https://github.com/bbeckley-hub/eclipse/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Updated <span id="generated-at"></span></span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>"""

HOWTO_CLASS = 'note-block'

HOWTO_TEMPLATE = """<div class="__HOWTO_CLASS__">
    <h3>&#x1F4D6; How to read this page</h3>
    <p><strong>__ICON__ __TITLE__.</strong> The quick-pick chips and the
    autocomplete search cover the clinically significant markers: __SCOPE__.
    Select up to five markers and the results table returns every genome
    (from the __UNIVERSE__-genome prevalence universe) that carries them,
    with country / source / year metadata, one-click exports
    (TSV &#xB7; CSV &#xB7; JSON &#xB7; accessions) and an NCBI Datasets link on every
    accession. This build curates <strong>__NCHIPS__</strong> headline markers
    over <strong>__NGENES__</strong> unique __UNIT__.
    <strong>Navigating:</strong> click any accession to open its NCBI record in
    a new tab; combine markers with <strong>Match ANY</strong> (union) or
    <strong>Match ALL</strong> (intersection).</p>
</div>"""

HOWTO_SCOPE = {
    "amr":     "ESBL/carbapenemase/AmpC alleles, colistin (mcr), quinolone markers, 16S methyltransferases, aminoglycosides, tetracycline/sulfonamide/trimethoprim classes",
    "vfdb":    "STEC/EHEC Shiga-toxin and LEE markers, ETEC toxins, EAEC dispersin/anti-aggregation proteins, EPEC bundle-forming pilus, ExPEC fimbriae, toxins and siderophore systems",
    "plasmid": "family-level replicon chips that union all PlasmidFinder variants (IncF, IncI, IncX, IncN, Col and more)",
}


# =========================================================================
# CURATED HEADLINE GENES
# =========================================================================
# These get rendered as quick-pick chips. Full gene list still searchable
# via autocomplete; frequency table shows everything.
HEADLINE_GENES = {
    # ------------------------------------------------------------------
    # Curated clinical chip sets (v1.1) — see inspect_genes.py report.
    #   "match": "exact"  -> ^name(.N)?$  (allele-level chips)
    #   "match": "prefix" -> ^name…       (family-level chips; default)
    # Prevalences below are from the v1.0 inspection (~1.8K-genome
    # AMR/VFDB universe, ~1K plasmid universe).
    # ------------------------------------------------------------------
    "amr": [
        # --- ESBL ---
        {"id": "ctxm15", "label": "blaCTX-M-15", "patterns": ["blaCTX-M-15"], "match": "exact"},   # 32.78%
        {"id": "ctxm27", "label": "blaCTX-M-27", "patterns": ["blaCTX-M-27"], "match": "exact"},   # 2.26%
        {"id": "ctxm55", "label": "blaCTX-M-55", "patterns": ["blaCTX-M-55"], "match": "exact"},   # 1.24%
        {"id": "ctxm14", "label": "blaCTX-M-14", "patterns": ["blaCTX-M-14"], "match": "exact"},   # 0.49%
        {"id": "shv12",  "label": "blaSHV-12",   "patterns": ["blaSHV-12"],  "match": "exact"},    # 0.27%
        {"id": "tem1",   "label": "blaTEM-1",    "patterns": ["blaTEM-1"],   "match": "exact"},    # 42.86% (exact: not -116/-169/-190)
        {"id": "temprom", "label": "blaTEM promoter variants", "patterns": ["blaTEMp"]},
        # --- Carbapenemases ---
        {"id": "ndm5",   "label": "blaNDM-5",    "patterns": ["blaNDM-5"],   "match": "exact"},    # 11.11%
        {"id": "ndmany", "label": "blaNDM (any)", "patterns": ["blaNDM"]},                          # NDM-1/-19 + NDM-5
        {"id": "kpc2",   "label": "blaKPC-2",    "patterns": ["blaKPC-2"],   "match": "exact"},    # 0.22%
        {"id": "oxa48like", "label": "blaOXA-48-like", "patterns": ["blaOXA-48", "blaOXA-181", "blaOXA-232", "blaOXA-244"]},
        # --- AmpC (acquired) ---
        {"id": "cmy2",   "label": "blaCMY-2",    "patterns": ["blaCMY-2"],   "match": "exact"},    # 3.45%
        {"id": "dha1",   "label": "blaDHA-1",    "patterns": ["blaDHA-1"],   "match": "exact"},    # 0.27%
        # --- Colistin (mcr-1.1 / mcr-9.1 / mcr-10.1 in data) ---
        {"id": "mcrany", "label": "mcr (any)",   "patterns": ["mcr"]},
        # --- Quinolone ---
        {"id": "qnrs1",  "label": "qnrS1",       "patterns": ["qnrS1"],   "match": "exact"},       # 8.25%
        {"id": "qnrbany", "label": "qnrB (any)", "patterns": ["qnrB"]},                            # qnrB1 + qnrB19
        {"id": "aaciibcr", "label": "aac(6')-Ib-cr", "patterns": ["aac(6')-Ib-cr"]},                # 16.06% (incl. -cr5)
        {"id": "gyras83l", "label": "gyrA_S83L", "patterns": ["gyrA_S83L"], "match": "exact"},      # 42.91%
        {"id": "parcs80i", "label": "parC_S80I", "patterns": ["parC_S80I"], "match": "exact"},      # 36.28%
        # --- 16S methyltransferases / aminoglycosides ---
        {"id": "rmtb",   "label": "rmtB (16S-MTase)", "patterns": ["rmtB"]},                        # 3.29% (incl. rmtB1)
        {"id": "aada1",  "label": "aadA1",       "patterns": ["aadA1"],  "match": "exact"},         # 17.25%
        {"id": "aada2",  "label": "aadA2",       "patterns": ["aadA2"],  "match": "exact"},         # 10.62%
        {"id": "aac3any", "label": "aac(3) (any)", "patterns": ["aac(3)"]},                         # -IVa 0.27% / -VIa 1.13%
        # --- Tetracycline ---
        {"id": "tetA",   "label": "tet(A)",      "patterns": ["tet(A)"]},                           # 34.56%
        {"id": "tetB",   "label": "tet(B)",      "patterns": ["tet(B)"]},                           # 26.90%
        # --- Sulfonamide / trimethoprim ---
        {"id": "sul1",   "label": "sul1",        "patterns": ["sul1"],  "match": "exact"},          # 32.29%
        {"id": "sul2",   "label": "sul2",        "patterns": ["sul2"],  "match": "exact"},          # 48.03%
        {"id": "sul3",   "label": "sul3",        "patterns": ["sul3"],  "match": "exact"},          # 2.70%
        {"id": "dfrany", "label": "dfrA (any)",  "patterns": ["dfrA"]},                             # dfrA1/12/14/17 union
        # --- Phenicol / fosfomycin ---
        {"id": "cata1",  "label": "catA1",       "patterns": ["catA1"], "match": "exact"},          # 8.84%
        {"id": "flor",   "label": "floR",        "patterns": ["floR"]},                             # 1.73% (incl. floR2)
        {"id": "fosa3",  "label": "fosA3",       "patterns": ["fosA3"], "match": "exact"},          # 0.27%
    ],
    "vfdb": [
        # --- STEC / EHEC (stx ships as subunits stx1A/B, stx2A/B) ---
        {"id": "stx1",  "label": "stx1 (Shiga toxin 1)", "patterns": ["stx1"]},                     # 1.05% union
        {"id": "stx2",  "label": "stx2 (Shiga toxin 2)", "patterns": ["stx2"]},                     # 1.10% union
        {"id": "eae",   "label": "eae (intimin, LEE)",   "patterns": ["eae"]},                      # 0.72%
        {"id": "tir",   "label": "tir (TIR receptor)",   "patterns": ["tir"]},                      # 0.11%
        {"id": "espa",  "label": "espA",                 "patterns": ["espA"]},                     # 0.66%
        {"id": "espb",  "label": "espB",                 "patterns": ["espB"]},                     # 0.72%
        {"id": "leet3ss", "label": "LEE T3SS (esc/ces apparatus)", "patterns": ["esc", "ces"]},     # ~1.4%
        {"id": "nleb",  "label": "nleB (effector)",      "patterns": ["nleB"]},                     # 0.55/0.77%
        {"id": "nlec",  "label": "nleC (effector)",      "patterns": ["nleC"]},                     # 0.44%
        # --- ETEC ---
        {"id": "elta",  "label": "eltA (heat-labile toxin, LT)", "patterns": ["eltA"], "match": "exact"},  # 0.28%
        {"id": "estia", "label": "estIa (heat-stable toxin, ST)", "patterns": ["estIa"], "match": "exact"},  # 0.55%
        {"id": "cfafim", "label": "CFA/I fimbriae (cfa)", "patterns": ["cfa"]},                     # cfaA/B/C ~34-38%
        # --- EAEC (NOTE: aggR is NOT in this VFDB build — it is only in
        #     the AMRFinderPlus 'plus' catalogue on the AMR page) ---
        {"id": "aap",   "label": "aap (dispersin)",      "patterns": ["aap"],  "match": "exact"},   # 5.12% (exact: not paa)
        {"id": "aata",  "label": "aatA (anti-aggregation protein)", "patterns": ["aatA"], "match": "exact"},  # 3.80%
        {"id": "pic",   "label": "pic (mucinase)",       "patterns": ["pic"],  "match": "exact"},   # 4.02%
        {"id": "pet",   "label": "pet (plasmid-encoded toxin)", "patterns": ["pet"], "match": "exact"},      # 0.61%
        # --- EPEC ---
        {"id": "bfp",   "label": "bfp (bundle-forming pilus)", "patterns": ["bfp"]},                # bfpA/E ~0.2-5%
        # --- ExPEC / UPEC ---
        {"id": "papa",  "label": "papA (P fimbriae)",    "patterns": ["papA"]},                     # 0.50%
        {"id": "papc",  "label": "papC (P fimbriae)",    "patterns": ["papC"], "match": "exact"},   # 9.86%
        {"id": "papg",  "label": "papG (P fimbriae adhesin)", "patterns": ["papG"]},                 # 8.70%
        {"id": "sfaa",  "label": "sfaA (S fimbriae)",    "patterns": ["sfaA"], "match": "exact"},   # 0.22%
        {"id": "foca",  "label": "focA (F1C fimbriae)",  "patterns": ["focA"], "match": "exact"},   # 0.77%
        {"id": "hlya",  "label": "hlyA (alpha-haemolysin)", "patterns": ["hlyA"]},                  # 8.59%
        {"id": "cnf1",  "label": "cnf1 (cytotoxic necrotizing factor)", "patterns": ["cnf1"], "match": "exact"},  # 4.35%
        {"id": "iuta",  "label": "iutA (aerobactin receptor)", "patterns": ["iutA"], "match": "exact"},  # 34.31%
        {"id": "iuca",  "label": "iucA (aerobactin synthesis)", "patterns": ["iucA"], "match": "exact"},  # 34.36%
        {"id": "iron",  "label": "iroN (salmochelin)",   "patterns": ["iroN"], "match": "exact"},   # 8.15%
        {"id": "kpsm",  "label": "kpsM (group 2 capsule)", "patterns": ["kpsM"]},                   # 26.27%
        {"id": "sat",   "label": "sat (secreted autotransporter toxin)", "patterns": ["sat"], "match": "exact"},  # 14.37%
        {"id": "tsh",   "label": "tsh (temperature-sensitive haemagglutinin)", "patterns": ["tsh"], "match": "exact"},  # 11.89%
        {"id": "fyua",  "label": "fyuA/psn (yersiniabactin receptor)", "patterns": ["fyuA/psn"], "match": "exact"},  # 43.06%
        {"id": "irp2",  "label": "irp2 (yersiniabactin)", "patterns": ["irp2"], "match": "exact"},  # 42.35%
    ],
    "plasmid": [
        # Family-level prefix chips are INTENTIONAL here: PlasmidFinder
        # names carry variant suffixes (IncFIB(AP001918)_1, IncFII(pRSB107)_1…)
        # and a family chip should union all of them.
        {"id": "incfia", "label": "IncFIA",     "patterns": ["IncFIA"]},     # 35.90% (+HI1 3.11%)
        {"id": "incfib", "label": "IncFIB",     "patterns": ["IncFIB"]},     # 59.32% (+7 variants)
        {"id": "incfic", "label": "IncFIC",     "patterns": ["IncFIC"]},     # 12.43%
        {"id": "incfii", "label": "IncFII",     "patterns": ["IncFII"]},     # 12.19% + 13 named variants
        {"id": "inci1",  "label": "IncI1",      "patterns": ["IncI1"]},      # 19.06%
        {"id": "inci2",  "label": "IncI2",      "patterns": ["IncI2"]},      # 0.60% + Delta 1.67%
        {"id": "incx1",  "label": "IncX1",      "patterns": ["IncX1"]},      # 5.14% (+X10)
        {"id": "incx2",  "label": "IncX2",      "patterns": ["IncX2"]},      # 0.18%
        {"id": "incx3",  "label": "IncX3",      "patterns": ["IncX3"]},      # 8.78% — blaNDM/blaOXA vector
        {"id": "incx4",  "label": "IncX4",      "patterns": ["IncX4"]},      # 1.25% — mcr vector
        {"id": "incn",   "label": "IncN",       "patterns": ["IncN"]},       # union of IncN/N2/N4
        {"id": "incy",   "label": "IncY",       "patterns": ["IncY"]},       # 12.54%
        {"id": "incbokz", "label": "IncB/O/K/Z", "patterns": ["IncB/O/K/Z"]}, # 4 variants ~7%
        {"id": "incac",  "label": "IncA/C",     "patterns": ["IncA/C"]},     # 0.60% + 0.12%
        {"id": "inchi2", "label": "IncHI2 (mcr vector)", "patterns": ["IncHI2"]}, # 1.85% + HI2A 1.79%
        {"id": "incr",   "label": "IncR",       "patterns": ["IncR"]},       # 2.45%
        {"id": "col156", "label": "Col156",     "patterns": ["Col156"]},     # 29.57%
        {"id": "colphad28", "label": "Col(pHAD28)", "patterns": ["Col(pHAD28)"]},  # 31.96%
        {"id": "colmg828", "label": "Col(MG828)", "patterns": ["Col(MG828)"]},     # 20.01%
        {"id": "colbs512", "label": "Col(BS512)", "patterns": ["Col(BS512)"]},     # 15.41%
        {"id": "colrnai", "label": "ColRNAI",   "patterns": ["ColRNAI"]},    # 9.14%
        {"id": "colpvc", "label": "ColpVC",     "patterns": ["ColpVC"]},     # 4.42%
        {"id": "colpec648", "label": "ColpEC648", "patterns": ["ColpEC648"]},  # 3.29%
        {"id": "p0111",  "label": "p0111",      "patterns": ["p0111"]},      # 3.94%
    ],
}


# =========================================================================
# Helpers
# =========================================================================
def normalize_acc(raw):
    s = (raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


def load_gca_gcf(path):
    m = {}
    if not path.exists():
        return m
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            a = (row.get("Assembly Accession") or "").strip()
            pa = (row.get("Assembly Paired Assembly Accession") or "").strip()
            if a.startswith("GCA_") and pa.startswith("GCF_"):
                m[a] = pa
            elif a.startswith("GCF_") and pa.startswith("GCA_"):
                m[pa] = a
    return m


def load_metadata(path):
    out = {}
    if not path.exists():
        return out
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            if not acc:
                continue
            out[acc] = {
                "country": (row.get("country") or "").strip() or "—",
                "source":  (row.get("source")  or "").strip() or "—",
                "year":    (row.get("year")    or "").strip() or "—",
            }
    return out


def meta_for(acc, meta, gca2gcf):
    hit = meta.get(acc)
    if hit:
        return hit
    alt = gca2gcf.get(acc)
    if alt:
        return meta.get(alt) or {}
    return {}


def compile_patterns(headline_genes):
    """Return list of (length, regex, gene_idx) sorted longest first.

    Per-chip match modes (v1.1 clinical curation):
      "exact"  — ^name(.N)?$   allele-level: blaCTX-M-15 must NOT swallow
                 blaCTX-M-155; dfrA1 must NOT swallow dfrA12/14/17;
                 blaTEM-1 must NOT swallow blaTEM-116/169/190.
      "prefix" — ^name…        family-level (default): mcr-1.1/mcr-9.1/
                 mcr-10.1 under "mcr"; stx1A/stx1B under "stx1";
                 IncFIB(AP001918)_1 and friends under "IncFIB".
    """
    compiled = []
    for idx, g in enumerate(headline_genes):
        mode = g.get("match", "prefix")
        for p in g["patterns"]:
            if mode == "exact":
                regex = re.compile(r"^" + re.escape(p) + r"(?:\.\d+)?$",
                                   re.IGNORECASE)
            else:
                regex = re.compile(r"^" + re.escape(p), re.IGNORECASE)
            compiled.append((len(p), regex, idx))
    compiled.sort(key=lambda x: -x[0])
    return compiled


# =========================================================================
# Sample index builder
# =========================================================================
def build_sample_index(all_tsv, headline_genes, meta, gca2gcf,
                       min_prevalence_pct=0.0, min_genomes=1):
    """Build per-accession gene index.

    Returns (gene_meta_list, sample_dict) where:
      gene_meta_list = [{id, label, n_genomes, prev_pct}, ...]
      sample_dict    = {accession: {"g": [gene_idx, ...],
                                    "c": country, "s": source, "y": year}}
    """
    print(f"   Building sample index from {all_tsv.name}...")
    compiled = compile_patterns(headline_genes)

    # Map every unique gene name → headline index (or None)
    gene_to_idx = {}
    gene_counter = Counter()
    gene_genomes = defaultdict(set)
    samples_genes = defaultdict(set)
    all_accs = set()
    n_bad = 0  # v1.3.3: rows dropped for non-assembly accessions

    with open(all_tsv, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        n = 0
        for row in reader:
            n += 1
            if n % 500_000 == 0:
                print(f"      ... {n:,} rows")
            acc = normalize_acc(row.get("accession", ""))
            gene = (row.get("gene") or "").strip()
            if not acc or not gene:
                continue
            # v1.3.3: sample keys MUST be genome assembly accessions.
            # Protein ids (WP_/NP_/YP_...) or contig ids leaked into the
            # index from some <module>_all.tsv rows and rendered as fake
            # genome links.  Rescue from another column if possible.
            if not (acc.startswith("GCA_") or acc.startswith("GCF_")):
                fixed = None
                for v in row.values():
                    v = normalize_acc(v or "")
                    if v.startswith("GCA_") or v.startswith("GCF_"):
                        fixed = v
                        break
                if fixed is None:
                    n_bad += 1
                    continue
                acc = fixed
            all_accs.add(acc)

            idx = gene_to_idx.get(gene)
            if idx is None and gene not in gene_to_idx:
                idx = None
                for _, regex, i in compiled:
                    if regex.match(gene):
                        idx = i
                        break
                gene_to_idx[gene] = idx

            if idx is None:
                continue
            gene_counter[idx] += 1
            gene_genomes[idx].add(acc)
            samples_genes[acc].add(idx)

    if n_bad:
        print(f"   ⚠️  skipped {n_bad:,} rows with non-assembly accessions "
              f"(no GCA_/GCF_ id found in the row)")
    total_samples = len(samples_genes)
    print(f"   {total_samples:,} samples carry ≥1 headline gene")
    print(f"   Universe: {len(all_accs):,} genomes scanned")

    # Compute gene metadata with prevalence cutoff
    genes_out = []
    idx_remap = {}  # old idx -> new idx
    for idx, g in enumerate(headline_genes):
        n = len(gene_genomes.get(idx, []))
        pct = round(n / total_samples * 100, 2) if total_samples else 0.0
        if n < min_genomes or pct < min_prevalence_pct:
            continue
        idx_remap[idx] = len(genes_out)
        genes_out.append({
            "id":  g["id"],
            "label": g["label"],
            "n":   n,
            "pct": pct,
        })

    # Build sample dict with remapped indices + metadata
    samples_out = {}
    for acc, old_indices in samples_genes.items():
        new_indices = [idx_remap[i] for i in old_indices if i in idx_remap]
        if not new_indices:
            continue
        m = meta_for(acc, meta, gca2gcf)
        samples_out[acc] = {
            "g": sorted(new_indices),
            "c": m.get("country", "—") or "—",
            "s": m.get("source",  "—") or "—",
            "y": m.get("year",    "—") or "—",
        }

    print(f"   {len(genes_out)} headline genes retained (from {len(headline_genes)})")
    return genes_out, samples_out, len(all_accs)


# =========================================================================
# Frequency table
# =========================================================================
def load_freq(path, module):
    """Return list of freq rows with normalized keys."""
    if not path.exists():
        return []
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            gene = (r.get("gene") or "").strip()
            if not gene:
                continue
            try:
                n = int(r.get("num_genomes", 0) or 0)
                pct = float(r.get("prevalence_pct", 0) or 0)
                occ = int(r.get("num_occurrences", 0) or 0)
            except ValueError:
                continue

            row = {"gene": gene, "n": n, "pct": pct, "occ": occ}

            if module == "amr":
                row["cls"]  = (r.get("class")     or "").strip()
                row["sub"]  = (r.get("subclass")  or "").strip()
                row["type"] = (r.get("gene_type") or "").strip()
            elif module == "vfdb":
                row["cls"] = (r.get("vfc_class")   or "").strip()
                row["sub"] = (r.get("vf_category") or "").strip()
            # plasmid: just gene

            rows.append(row)
    return rows


# =========================================================================
# CSS
# =========================================================================
CSS = r"""
:root {
    --gold: #d4af37;
    --navy: #0a1628;
    --accent: __ACCENT__;
    --accent-dark: __ACCENT_DARK__;
    --accent-light: __ACCENT__22;
    --bg: #f8fafc;
    --card: #ffffff;
    --text: #1e293b;
    --muted: #64748b;
    --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.55;
    -webkit-font-smoothing: antialiased;
}

.argus-nav {
    background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 100;
    border-bottom: 2px solid __ACCENT__44;
}
.argus-nav .brand { display: flex; align-items: center; gap: 20px;
    text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji {
    font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px __ACCENT__aa); flex-shrink: 0;
}
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name {
    font-weight: 900; font-size: 3.45em; letter-spacing: 2px;
    color: var(--gold); line-height: 1;
}
.argus-nav .brand-tagline {
    font-size: 1.0em; font-weight: 400;
    color: #94a3b8; line-height: 1.15; max-width: 520px;
}
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a {
    color: #cbd5e1; text-decoration: none;
    padding: 7px 12px; border-radius: 6px;
    font-size: 0.84em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap;
}
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active {
    background: __ACCENT__; color: white; font-weight: 700;
    box-shadow: 0 3px 10px __ACCENT__66;
}

.page-header {
    background:
        radial-gradient(circle at 20% 30%, __ACCENT__22 0%, transparent 55%),
        radial-gradient(circle at 80% 70%, __ACCENT__14 0%, transparent 45%),
        linear-gradient(135deg, #0a1628 0%, #1e293b 55%, __ACCENT_DARK__55 100%);
    color: white; padding: 44px 32px 36px;
    position: relative; overflow: hidden;
}
.page-header::before {
    content: '';
    position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 36px 36px;
    opacity: 0.6; pointer-events: none;
}
.page-header .inner { position: relative; z-index: 1; max-width: 1400px; }
.page-header .module-eyebrow {
    display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.78em; font-weight: 800; letter-spacing: 1.5px;
    text-transform: uppercase; color: __ACCENT__;
    padding: 5px 14px; border-radius: 20px;
    background: __ACCENT__22; border: 1px solid __ACCENT__44;
    margin-bottom: 12px;
}
.page-header h1 {
    font-size: 2.6em; margin-bottom: 6px; font-weight: 900;
    letter-spacing: -0.5px; line-height: 1.1;
}
.page-header .subtitle { color: #cbd5e1; font-size: 1.05em; margin-bottom: 24px; }

main { max-width: 1500px; margin: 0 auto; padding: 24px 32px 60px; }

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
    cursor: pointer; transition: all 0.15s; font-family: inherit;
}
.tab-btn:hover { background: #f1f5f9; color: var(--text); }
.tab-btn.active { background: __ACCENT__; color: white; box-shadow: 0 3px 10px __ACCENT__55; }
.tab-panel { display: none; }
.tab-panel.active { display: block; }

.gene-picker {
    background: var(--card); border-radius: 12px;
    border: 1px solid var(--border);
    padding: 20px; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    margin-bottom: 18px;
}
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
.gene-chip:hover { border-color: __ACCENT__; color: __ACCENT__; }
.gene-chip.selected {
    background: __ACCENT__; border-color: __ACCENT__;
    color: white; box-shadow: 0 3px 8px __ACCENT__55;
}
.gene-chip.disabled { opacity: 0.4; cursor: not-allowed; background: #f1f5f9; }
.gene-chip .prevalence {
    font-size: 0.85em; opacity: 0.7;
    margin-left: 4px; font-weight: 600;
}

.search-wrap {
    position: relative; margin-bottom: 14px;
}
.search-wrap input {
    width: 100%; padding: 12px 14px 12px 42px;
    border: 2px solid var(--border); border-radius: 10px;
    font-size: 0.95em; font-family: inherit; outline: none;
    transition: border 0.15s;
}
.search-wrap input:focus { border-color: __ACCENT__; box-shadow: 0 0 0 3px __ACCENT__22; }
.search-wrap::before {
    content: '\1F50D'; position: absolute; left: 14px; top: 50%;
    transform: translateY(-50%); font-size: 15px; opacity: 0.6;
}
.autocomplete {
    position: absolute; top: calc(100% + 4px); left: 0; right: 0;
    background: white; border: 1px solid var(--border);
    border-radius: 10px; box-shadow: 0 10px 30px rgba(0,0,0,0.12);
    max-height: 380px; overflow-y: auto;
    z-index: 50; display: none;
}
.autocomplete.open { display: block; }
.autocomplete .ac-item {
    padding: 10px 16px; cursor: pointer; border-bottom: 1px solid #f1f5f9;
    display: flex; align-items: center; justify-content: space-between; gap: 12px;
}
.autocomplete .ac-item:last-child { border-bottom: none; }
.autocomplete .ac-item:hover, .autocomplete .ac-item.active { background: __ACCENT__11; }
.autocomplete .ac-gene { font-family: 'SF Mono', Monaco, monospace; font-weight: 700; color: var(--text); font-size: 0.9em; }
.autocomplete .ac-meta { font-size: 0.78em; color: var(--muted); }
.autocomplete .ac-pct { font-family: 'SF Mono', Monaco, monospace; font-weight: 700; color: __ACCENT__; font-size: 0.82em; }
.autocomplete .ac-empty { padding: 20px; text-align: center; color: var(--muted); font-size: 0.9em; }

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
    background: __ACCENT__; color: white;
    font-size: 0.85em; font-weight: 700;
    font-family: 'SF Mono', Monaco, monospace;
}
.selected-gene .remove { cursor: pointer; font-weight: 900; padding: 0 4px; opacity: 0.85; }
.selected-gene .remove:hover { opacity: 1; }
.selected-empty { color: var(--muted); font-style: italic; font-size: 0.9em; }
.mode-toggle {
    display: flex; gap: 4px; background: #f1f5f9;
    padding: 4px; border-radius: 8px; margin-left: auto;
}
.mode-btn {
    padding: 6px 16px; border: none; border-radius: 6px;
    background: transparent; cursor: pointer;
    font-size: 0.85em; font-weight: 700;
    color: var(--muted); font-family: inherit;
    transition: all 0.15s;
}
.mode-btn.active { background: white; color: __ACCENT__; box-shadow: 0 1px 3px rgba(0,0,0,0.08); }

.result-bar {
    display: flex; align-items: center; justify-content: space-between;
    gap: 12px; margin-bottom: 14px; flex-wrap: wrap;
}
.result-count { font-size: 1.05em; font-weight: 700; color: var(--text); }
.result-count strong { color: __ACCENT__; font-size: 1.15em; }
.result-hint { color: var(--muted); font-size: 0.92em; }
.export-bar { display: flex; gap: 8px; align-items: center; flex-wrap: wrap; }
.export-btn {
    padding: 9px 16px; border: none; border-radius: 8px;
    font-size: 0.88em; font-weight: 700; cursor: pointer;
    transition: all 0.15s; color: white; background: __ACCENT__; font-family: inherit;
}
.export-btn:hover:not(:disabled) { transform: translateY(-1px); box-shadow: 0 4px 12px __ACCENT__55; }
.export-btn:disabled { opacity: 0.4; cursor: not-allowed; }
.export-btn.secondary { background: #64748b; }

.table-wrap {
    background: var(--card); border-radius: 12px;
    border: 1px solid var(--border);
    overflow: hidden; box-shadow: 0 2px 8px rgba(0,0,0,0.04);
}
.table-scroll { max-height: 68vh; overflow: auto; }
table { width: 100%; border-collapse: collapse; font-size: 0.88em; }
thead th {
    background: #f1f5f9; padding: 11px 13px; text-align: left;
    font-weight: 800; color: #334155; font-size: 0.78em;
    text-transform: uppercase; letter-spacing: 0.5px;
    position: sticky; top: 0; z-index: 5;
    cursor: pointer; user-select: none;
    border-bottom: 2px solid var(--border); white-space: nowrap;
}
thead th:hover { background: #e2e8f0; }
thead th.sortable::after { content: ' \21C5'; opacity: 0.35; font-size: 0.85em; }
thead th.sorted-asc::after { content: ' \25B2'; opacity: 1; color: __ACCENT__; }
thead th.sorted-desc::after { content: ' \25BC'; opacity: 1; color: __ACCENT__; }
tbody td { padding: 10px 13px; border-bottom: 1px solid #f1f5f9; vertical-align: middle; }
tbody tr:hover td { background: #fafbfc; }
.accession-cell {
    font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; color: var(--text); font-size: 0.85em;
}
.meta-cell { font-size: 0.85em; color: #475569; }
.match-yes { color: #059669; font-weight: 900; font-size: 1.1em; text-align: center; }
.match-no  { color: #e2e8f0; text-align: center; }
.copy-btn {
    padding: 4px 10px; font-size: 0.78em; font-weight: 700;
    border-radius: 6px; border: 1px solid var(--border);
    background: white; cursor: pointer; font-family: inherit;
    color: var(--muted); transition: all 0.15s;
}
.copy-btn:hover { border-color: __ACCENT__; color: __ACCENT__; }

.freq-controls {
    display: flex; gap: 12px; margin-bottom: 14px; flex-wrap: wrap;
    background: var(--card); padding: 14px 18px;
    border-radius: 12px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    align-items: center;
}
.freq-controls input, .freq-controls select {
    padding: 9px 12px; border: 2px solid var(--border);
    border-radius: 8px; font-size: 0.9em; font-family: inherit;
    color: var(--text); outline: none;
}
.freq-controls input { flex: 1; min-width: 200px; }
.freq-controls input:focus, .freq-controls select:focus { border-color: __ACCENT__; }
.prev-bar-track { flex: 1; height: 10px; background: #f1f5f9; border-radius: 5px; overflow: hidden; }
.prev-bar-fill { height: 100%; background: linear-gradient(90deg, __ACCENT__ 0%, __ACCENT_DARK__ 100%); border-radius: 5px; }
.prev-cell { display: flex; align-items: center; gap: 10px; min-width: 200px; }
.prev-value { font-weight: 700; font-size: 0.88em; min-width: 52px; text-align: right; }
.num-cell { font-family: 'SF Mono', Monaco, monospace; font-weight: 700; color: #334155; text-align: right; }
.gene-name { font-family: 'SF Mono', Monaco, monospace; font-weight: 700; color: var(--text); }
.family-pill {
    display: inline-block; padding: 2px 9px; border-radius: 12px;
    background: #f1f5f9; color: #475569;
    font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; font-size: 0.78em;
}
.add-gene-btn {
    padding: 3px 10px; font-size: 0.78em; font-weight: 700;
    border: 1px solid __ACCENT__33; border-radius: 6px;
    background: white; color: __ACCENT__; cursor: pointer;
    font-family: inherit; transition: all 0.15s;
}
.add-gene-btn:hover { background: __ACCENT__; color: white; border-color: __ACCENT__; }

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
.pagination button:hover:not(:disabled) { background: __ACCENT__; color: white; border-color: __ACCENT__; }
.pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.pagination .page-info { color: var(--muted); font-weight: 600; }
.page-size-label { display: flex; align-items: center; gap: 6px; font-size: 0.85em; color: var(--muted); font-weight: 700; margin-left: auto; white-space: nowrap; }
.page-size-label select { padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px; background: white; font-family: inherit; font-size: 1em; cursor: pointer; font-weight: 700; color: var(--text); }

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted); }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }

.about-content {
    background: var(--card); border-radius: 12px;
    padding: 30px 36px; border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    max-width: 900px;
}
.about-content h2 { color: var(--navy); margin-bottom: 14px; font-size: 1.5em; border-bottom: 3px solid __ACCENT__; padding-bottom: 10px; display: inline-block; }
.about-content h3 { color: #334155; margin: 24px 0 10px; font-size: 1.1em; }
.about-content p { margin-bottom: 12px; color: #475569; }
.about-content ul, .about-content ol { padding-left: 24px; margin-bottom: 14px; }
.about-content li { margin-bottom: 6px; color: #475569; }
.about-content code { background: #f1f5f9; padding: 2px 6px; border-radius: 4px; font-size: 0.9em; font-family: 'SF Mono', Monaco, monospace; }
.about-content a { color: __ACCENT__; text-decoration: none; font-weight: 700; }
.about-content a:hover { text-decoration: underline; }

/* footer is now the canonical sf-* block (see v1.3 additions) */

@media (max-width: 900px) {
    .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .argus-nav .brand-tagline { max-width: 100%; }
    .argus-nav .brand-emoji { font-size: 3.6em; }
    .argus-nav .brand-name { font-size: 2.2em; }
}
@media (max-width: 700px) {
    .page-header { padding: 28px 20px 24px; }
    .page-header h1 { font-size: 1.8em; }
    main { padding: 20px 16px 40px; }
    .argus-nav { padding: 14px 16px; }
    .tab-strip { width: 100%; }
    .mode-toggle { margin-left: 0; }
    .freq-controls { flex-direction: column; align-items: stretch; }
}



/* ==== v1.3.2 canonical house style -- nav / sf-* footer / note-block
   (generate_master.py v0.4) ==== */

/* ---- nav ---- */
.argus-nav {
    background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 100;
    border-bottom: 2px solid __ACCENT__44;
}
.argus-nav .brand {
    display: flex; align-items: center; gap: 16px;
    text-decoration: none; flex-shrink: 0;
}
.argus-nav .brand-emoji {
    font-size: 5.6em; line-height: 1;
    filter: drop-shadow(0 0 14px __ACCENT__aa); flex-shrink: 0;
}
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 2px; }
.argus-nav .brand-name {
    font-weight: 900; font-size: 3.45em; letter-spacing: 2px;
    color: var(--gold); line-height: 1;
}
.argus-nav .brand-tagline {
    font-size: 1.0em; font-weight: 400; color: #94a3b8;
    line-height: 1.15; max-width: 520px;
}
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a {
    color: #cbd5e1; text-decoration: none; padding: 7px 12px;
    border-radius: 6px; font-size: 0.84em; font-weight: 500;
    transition: all 0.15s; white-space: nowrap;
}
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active {
    background: #7c3aed; color: white; font-weight: 700;
    box-shadow: 0 3px 10px #7c3aed66;
}

/* ---- canonical sf-* footer ---- */
.argus-footer { background: var(--navy); color: #94a3b8;
    margin-top: 40px; padding: 0; text-align: left; font-size: 0.88em;
    line-height: 1.6; border-top: 2px solid __ACCENT__33; }
.sf-wrap { max-width: 1180px; margin: 0 auto; padding: 0 32px; }
.sf-grid { display: grid; grid-template-columns: 1.35fr 1fr 1.1fr 1fr;
    gap: 32px; padding: 46px 0 38px; }
.sf-logo { font-size: 1.55em; font-weight: 900; color: #7c3aed;
    letter-spacing: 1.5px; margin-bottom: 10px; }
.sf-fullname { color: #cbd5e1; font-weight: 600; line-height: 1.5;
    margin-bottom: 12px; }
.sf-mission { color: #94a3b8; margin-bottom: 12px; }
.sf-affil { color: #64748b; font-size: 0.92em; margin-bottom: 14px; }
.sf-star { display: inline-block; background: rgba(124,58,237,0.18);
    border: 1px solid rgba(196,181,252,0.35); color: #c4b5fd;
    padding: 7px 14px; border-radius: 8px; text-decoration: none;
    font-weight: 700; font-size: 0.9em; transition: background 0.15s; }
.sf-star:hover { background: rgba(124,58,237,0.35); }
.sf-argus { margin-top: 12px; color: var(--gold); font-weight: 700;
    font-size: 0.92em; }
.sf-head { color: #c4b5fd; font-weight: 800; font-size: 0.78em;
    text-transform: uppercase; letter-spacing: 1.2px; margin-bottom: 13px;
    padding-bottom: 8px; border-bottom: 1px solid rgba(196,181,252,0.2); }
.sf-col ul { list-style: none; margin: 0; padding: 0; }
.sf-col li { margin-bottom: 9px; }
.sf-col a { color: #cbd5e1; text-decoration: none; font-weight: 500;
    border-bottom: 1px dotted rgba(203,213,225,0.3); transition: color 0.15s; }
.sf-col a:hover { color: #c4b5fd; border-bottom-color: #c4b5fd; }
.sf-note { color: #64748b; font-size: 0.88em; margin-top: 10px; }
.sf-band { background: rgba(255,255,255,0.03);
    border-top: 1px solid rgba(196,181,252,0.12); padding: 15px 0; }
.sf-band strong { color: #c4b5fd; font-weight: 800; }
.sf-band a { color: #c4b5fd; text-decoration: none; font-weight: 600; }
.sf-band a:hover { text-decoration: underline; }
.sf-bottom { border-top: 1px solid rgba(196,181,252,0.15); margin-top: 2px;
    padding: 18px 0 26px; display: flex; justify-content: space-between;
    flex-wrap: wrap; gap: 8px 20px; align-items: baseline; }
.sf-legal { color: #64748b; font-size: 0.9em; }
.sf-legal a { color: #94a3b8; text-decoration: none; }
.sf-legal a:hover { color: #c4b5fd; }

/* ---- note block (How to read this page) ---- */
.note-block { background: var(--card); border: 1px solid var(--border);
    border-left: 5px solid var(--accent); border-radius: 12px;
    padding: 18px 22px; margin: 36px 0 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.note-block h3 { font-size: 1.0em; color: var(--navy);
    font-weight: 800; margin-bottom: 8px; }
.note-block p { font-size: 0.92em; color: #475569; }
.note-block code { background: #f1f5f9; padding: 1px 6px; border-radius: 4px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; }

/* ---- NCBI Datasets links on accessions ---- */
.accession-cell a { color: var(--accent); text-decoration: none;
    border-bottom: 1px dotted currentColor; }
.accession-cell a:hover { color: var(--accent-dark);
    border-bottom-style: solid; }

/* ---- responsive (nav / footer / note) ---- */
@media (max-width: 1100px) {
    .argus-nav .brand-emoji { font-size: 3.4em; }
    .argus-nav .brand-name { font-size: 2.2em; }
}
@media (max-width: 900px) {
    .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .argus-nav .brand-tagline { max-width: 100%; }
    .argus-nav .brand-emoji { font-size: 2.4em; }
    .argus-nav .brand-name { font-size: 1.3em; }
    .sf-grid { grid-template-columns: 1fr 1fr; }
}
@media (max-width: 700px) {
    .argus-nav { padding: 14px 16px; }
    .note-block { padding: 14px 16px; }
}
@media (max-width: 600px) {
    .sf-grid { grid-template-columns: 1fr; }
    .sf-bottom { flex-direction: column; text-align: center; }
}
"""


# =========================================================================
# JavaScript
# =========================================================================
JS = r"""
const MODULE_KEY = "__MODULE_KEY__";
const MAX_GENES = 5;
const INDEX_URL = "__INDEX_URL__";

let indexLoaded = false;
let indexLoading = false;
let geneMeta = [];             // [{id, label, n, pct}, ...]
let sampleData = {};            // {acc: {g: [idx], c: "…", s: "…", y: "…"}}
let selected = [];              // array of gene indices
let matchMode = 'ANY';
let results = [];
let currentPage = 1;
let pageSize = 100;
let sortKey = null;
let sortAsc = true;

// ---- DOM ----
const searchEl = document.getElementById('gene-search');
const autocompleteEl = document.getElementById('autocomplete');
const chipRow = document.getElementById('chip-row');
const selectedBar = document.getElementById('selected-bar');
const resultCountEl = document.getElementById('result-count');
const theadEl = document.getElementById('table-head');
const tbodyEl = document.getElementById('table-body');
const paginationEl = document.getElementById('pagination');
const loadStatus = document.getElementById('load-status');

// =========================================================================
// Load index (lazy)
// =========================================================================
async function ensureIndex() {
    if (indexLoaded || indexLoading) return;
    indexLoading = true;
    loadStatus.textContent = 'Loading sample index…';
    loadStatus.style.display = 'inline-block';
    try {
        const resp = await fetch(INDEX_URL);
        if (!resp.ok) throw new Error('HTTP ' + resp.status);
        const data = await resp.json();
        geneMeta = data.genes || [];
        sampleData = data.samples || {};
        indexLoaded = true;
        loadStatus.textContent = '✓ Loaded (' + Object.keys(sampleData).length.toLocaleString() + ' samples)';
        setTimeout(function() { loadStatus.style.display = 'none'; }, 2500);
        renderChips();
        renderSelectedBar();
        runSearch();
    } catch (e) {
        loadStatus.textContent = '⚠️ Could not load index: ' + e.message;
        loadStatus.style.color = '#dc2626';
        const parent = loadStatus.closest('.gene-picker');
        if (parent && !parent.querySelector('.file-help')) {
            const help = document.createElement('div');
            help.className = 'file-help';
            help.style.cssText = 'margin-top:12px;padding:12px 14px;background:#fef3c7;border-left:4px solid #f59e0b;border-radius:6px;color:#78350f;font-size:0.88em;line-height:1.5;';
            help.innerHTML =
                '<strong>⚠️ Browser blocked the data fetch</strong><br>' +
                'Serve the folder over HTTP, not <code>file://</code>:<br>' +
                '<code style="display:inline-block;margin-top:6px;padding:3px 8px;background:#fff;border-radius:3px;font-family:monospace;">cd ~/eclipse/docs &amp;&amp; python3 -m http.server 8000</code><br>' +
                'Then open <code>http://localhost:8000/pages/__MODULE_KEY__.html</code>';
            parent.appendChild(help);
        }
    } finally {
        indexLoading = false;
    }
}

// =========================================================================
// Helpers
// =========================================================================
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

// =========================================================================
// Chips
// =========================================================================
function renderChips() {
    if (!indexLoaded) {
        chipRow.innerHTML = '<div style="color:#94a3b8;font-size:0.9em;padding:8px;">Loading gene list…</div>';
        return;
    }
    // Show genes sorted by prevalence descending (universals first? No —
    // show more discriminative genes first, i.e., 5%–95% range)
    const displayed = geneMeta.slice()
        .sort(function(a, b) {
            const aDist = Math.abs(a.pct - 50);
            const bDist = Math.abs(b.pct - 50);
            return aDist - bDist;
        })
        .slice(0, 60);

    chipRow.innerHTML = displayed.map(function(g) {
        const isSel = selected.includes(geneMeta.indexOf(g));
        const isDisabled = !isSel && selected.length >= MAX_GENES;
        const cls = 'gene-chip' + (isSel ? ' selected' : '') + (isDisabled ? ' disabled' : '');
        return '<button class="' + cls + '" data-gene-idx="' + geneMeta.indexOf(g) + '" ' +
            'title="' + g.n.toLocaleString() + ' genomes (' + g.pct + '%)">' +
            esc(g.label) +
            '<span class="prevalence">' + g.pct.toFixed(1) + '%</span>' +
            '</button>';
    }).join('');
    chipRow.querySelectorAll('.gene-chip').forEach(function(btn) {
        btn.addEventListener('click', function() {
            const idx = parseInt(btn.dataset.geneIdx);
            toggleGene(idx);
        });
    });
}

function toggleGene(idx) {
    const pos = selected.indexOf(idx);
    if (pos >= 0) {
        selected.splice(pos, 1);
    } else if (selected.length < MAX_GENES) {
        selected.push(idx);
    }
    renderChips();
    renderSelectedBar();
    runSearch();
}

// =========================================================================
// Selected bar
// =========================================================================
function renderSelectedBar() {
    if (selected.length === 0) {
        selectedBar.innerHTML =
            '<span class="label">Selected genes</span>' +
            '<span class="selected-empty">Pick up to ' + MAX_GENES +
            ' genes from the chips or search box above</span>';
        return;
    }
    const chips = selected.map(function(idx) {
        const g = geneMeta[idx];
        return '<span class="selected-gene">' + esc(g.label) +
            '<span class="remove" data-idx="' + idx + '">×</span></span>';
    }).join('');
    selectedBar.innerHTML =
        '<span class="label">Selected (' + selected.length + '/' + MAX_GENES + ')</span>' +
        chips +
        '<div class="mode-toggle">' +
            '<button class="mode-btn ' + (matchMode === 'ANY' ? 'active' : '') + '" data-mode="ANY">Match ANY</button>' +
            '<button class="mode-btn ' + (matchMode === 'ALL' ? 'active' : '') + '" data-mode="ALL">Match ALL</button>' +
        '</div>';
    selectedBar.querySelectorAll('.remove').forEach(function(el) {
        el.addEventListener('click', function() {
            const idx = parseInt(el.dataset.idx);
            selected = selected.filter(function(x) { return x !== idx; });
            renderChips();
            renderSelectedBar();
            runSearch();
        });
    });
    selectedBar.querySelectorAll('.mode-btn').forEach(function(btn) {
        btn.addEventListener('click', function() {
            matchMode = btn.dataset.mode;
            renderSelectedBar();
            runSearch();
        });
    });
}

// =========================================================================
// Autocomplete
// =========================================================================
searchEl.addEventListener('input', function() {
    const term = searchEl.value.trim().toLowerCase();
    if (!term || !indexLoaded) {
        autocompleteEl.classList.remove('open');
        return;
    }
    const matches = geneMeta
        .map(function(g, idx) { return { g: g, idx: idx }; })
        .filter(function(x) {
            return x.g.label.toLowerCase().indexOf(term) !== -1 ||
                   x.g.id.toLowerCase().indexOf(term) !== -1;
        })
        .slice(0, 30);

    if (matches.length === 0) {
        autocompleteEl.innerHTML = '<div class="ac-empty">No genes match "' + esc(term) + '"</div>';
        autocompleteEl.classList.add('open');
        return;
    }
    autocompleteEl.innerHTML = matches.map(function(x) {
        return '<div class="ac-item" data-idx="' + x.idx + '">' +
            '<div><div class="ac-gene">' + esc(x.g.label) + '</div>' +
            '<div class="ac-meta">' + x.g.n.toLocaleString() + ' genomes</div></div>' +
            '<div class="ac-pct">' + x.g.pct.toFixed(1) + '%</div>' +
            '</div>';
    }).join('');
    autocompleteEl.classList.add('open');
    autocompleteEl.querySelectorAll('.ac-item').forEach(function(item) {
        item.addEventListener('click', function() {
            const idx = parseInt(item.dataset.idx);
            if (!selected.includes(idx) && selected.length < MAX_GENES) {
                selected.push(idx);
                renderChips();
                renderSelectedBar();
                runSearch();
            }
            searchEl.value = '';
            autocompleteEl.classList.remove('open');
        });
    });
});
document.addEventListener('click', function(e) {
    if (!searchEl.contains(e.target) && !autocompleteEl.contains(e.target)) {
        autocompleteEl.classList.remove('open');
    }
});

// =========================================================================
// Search
// =========================================================================
function runSearch() {
    if (!indexLoaded || selected.length === 0) {
        results = [];
        currentPage = 1;
        renderResults();
        return;
    }
    const selSet = new Set(selected);
    const matches = [];
    for (const acc in sampleData) {
        const rec = sampleData[acc];
        const genes = rec.g || [];
        const presentSet = new Set(genes);
        let ok = false;
        let okFlags;
        if (matchMode === 'ANY') {
            okFlags = selected.map(function(i) { return presentSet.has(i); });
            ok = okFlags.some(function(x) { return x; });
        } else {
            okFlags = selected.map(function(i) { return presentSet.has(i); });
            ok = okFlags.every(function(x) { return x; });
        }
        if (ok) matches.push({ acc: acc, rec: rec, okFlags: okFlags });
    }
    results = matches;
    currentPage = 1;
    renderResults();
}

// =========================================================================
// Results table
// =========================================================================
function renderResults() {
    // Header
    let html = '<tr><th>Accession</th>';
    for (const idx of selected) {
        html += '<th style="text-align:center;">' + esc(geneMeta[idx].label) + '</th>';
    }
    html += '<th>Country</th><th>Source</th><th>Year</th><th>Copy</th></tr>';
    theadEl.innerHTML = html;

    if (selected.length === 0) {
        resultCountEl.innerHTML = '<span class="result-hint">No genes selected</span>';
        tbodyEl.innerHTML = '<tr><td colspan="99"><div class="empty-state">' +
            '<div class="icon">🧬</div>' +
            '<div>Pick one or more genes above to retrieve matching genomes</div>' +
            '</div></td></tr>';
        paginationEl.innerHTML = '';
        updateExportButtons();
        return;
    }
    if (!indexLoaded) {
        resultCountEl.innerHTML = '<span class="result-hint">Waiting for index…</span>';
        tbodyEl.innerHTML = '<tr><td colspan="99"><div class="empty-state">' +
            '<div class="icon">⏳</div><div>Loading…</div></div></td></tr>';
        paginationEl.innerHTML = '';
        updateExportButtons();
        return;
    }

    const n = results.length;
    resultCountEl.innerHTML = '<strong>' + n.toLocaleString() + '</strong> genome' +
        (n === 1 ? '' : 's') + ' match';

    if (n === 0) {
        tbodyEl.innerHTML = '<tr><td colspan="99"><div class="empty-state">' +
            '<div class="icon">🔍</div><div>No genomes match your selection</div>' +
            '</div></td></tr>';
        paginationEl.innerHTML = '';
        updateExportButtons();
        return;
    }

    const totalPages = Math.max(1, Math.ceil(n / pageSize));
    if (currentPage > totalPages) currentPage = totalPages;
    const start = (currentPage - 1) * pageSize;
    const slice = results.slice(start, start + pageSize);

    tbodyEl.innerHTML = slice.map(function(r) {
        let cells = '<td class="accession-cell"><a href="https://www.ncbi.nlm.nih.gov/datasets/genome/' + encodeURIComponent(r.acc) + '/" target="_blank" rel="noopener">' + esc(r.acc) + '</a></td>';
        for (const ok of r.okFlags) {
            cells += '<td class="' + (ok ? 'match-yes' : 'match-no') + '">' +
                (ok ? '✓' : '·') + '</td>';
        }
        cells += '<td class="meta-cell">' + esc(r.rec.c) + '</td>';
        cells += '<td class="meta-cell">' + esc(r.rec.s) + '</td>';
        cells += '<td class="meta-cell">' + esc(r.rec.y) + '</td>';
        cells += '<td><button class="copy-btn" data-acc="' + esc(r.acc) + '">📋</button></td>';
        return '<tr>' + cells + '</tr>';
    }).join('');

    tbodyEl.querySelectorAll('.copy-btn').forEach(function(btn) {
        btn.addEventListener('click', function() {
            navigator.clipboard.writeText(btn.dataset.acc);
            const old = btn.textContent;
            btn.textContent = '✓';
            setTimeout(function() { btn.textContent = old; }, 1200);
        });
    });

    paginationEl.innerHTML =
        '<button id="prev-page"' + (currentPage === 1 ? ' disabled' : '') + '>← Prev</button>' +
        '<span class="page-info">Page ' + currentPage + ' / ' + totalPages + ' · ' +
        n.toLocaleString() + ' matches</span>' +
        '<button id="next-page"' + (currentPage === totalPages ? ' disabled' : '') + '>Next →</button>' +
        '<label class="page-size-label">Show <select id="page-size">' +
        '<option value="50"' + (pageSize === 50 ? ' selected' : '') + '>50</option>' +
        '<option value="100"' + (pageSize === 100 ? ' selected' : '') + '>100</option>' +
        '<option value="500"' + (pageSize === 500 ? ' selected' : '') + '>500</option>' +
        '</select> per page</label>';

    const prevBtn = document.getElementById('prev-page');
    const nextBtn = document.getElementById('next-page');
    const pageSizeSel = document.getElementById('page-size');
    if (prevBtn) prevBtn.addEventListener('click', function() {
        if (currentPage > 1) { currentPage--; renderResults(); }
    });
    if (nextBtn) nextBtn.addEventListener('click', function() {
        if (currentPage < totalPages) { currentPage++; renderResults(); }
    });
    if (pageSizeSel) pageSizeSel.addEventListener('change', function(e) {
        pageSize = parseInt(e.target.value);
        currentPage = 1;
        renderResults();
    });

    updateExportButtons();
}

function updateExportButtons() {
    document.querySelectorAll('.export-btn').forEach(function(b) {
        b.disabled = selected.length === 0 || results.length === 0;
    });
}

// =========================================================================
// Exports
// =========================================================================
document.querySelectorAll('.export-btn').forEach(function(btn) {
    btn.addEventListener('click', function() {
        if (selected.length === 0 || results.length === 0) return;
        const fmt = btn.dataset.fmt;
        const stamp = new Date().toISOString().slice(0, 10);
        const geneIds = selected.map(function(i) { return geneMeta[i].id; }).join('_');
        const base = 'eclipse_' + MODULE_KEY + '_' + geneIds + '_' + stamp;

        if (fmt === 'accessions') {
            download(base + '_accessions.txt', results.map(function(r) { return r.acc; }).join('\n'), 'text/plain');
            return;
        }

        const geneLabels = selected.map(function(i) { return geneMeta[i].label; });
        const headers = ['Accession'].concat(geneLabels).concat(['Country', 'Source', 'Year']);

        if (fmt === 'tsv' || fmt === 'csv') {
            const sep = fmt === 'tsv' ? '\t' : ',';
            const q = fmt === 'csv';
            const lines = [headers.map(function(h) { return q ? '"' + h + '"' : h; }).join(sep)];
            for (const r of results) {
                const vals = [r.acc]
                    .concat(r.okFlags.map(function(ok) { return ok ? '1' : '0'; }))
                    .concat([r.rec.c, r.rec.s, r.rec.y]);
                lines.push(vals.map(function(v) {
                    const s = String(v);
                    if (q) return '"' + s.replace(/"/g, '""') + '"';
                    return s.replace(/\t/g, ' ');
                }).join(sep));
            }
            download(base + '.' + fmt, lines.join('\n'),
                fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
        } else if (fmt === 'json') {
            const out = results.map(function(r) {
                const o = { accession: r.acc };
                selected.forEach(function(i, k) {
                    o[geneMeta[i].label] = r.okFlags[k];
                });
                o.country = r.rec.c;
                o.source = r.rec.s;
                o.year = r.rec.y;
                return o;
            });
            download(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        }
    });
});

// =========================================================================
// Frequency table (Tab 2)
// =========================================================================
const FREQ_DATA = __FREQ_DATA__;

let freqSortKey = 'pct';
let freqSortAsc = false;

function freqRender() {
    const termEl = document.getElementById('freq-search');
    const clsEl = document.getElementById('freq-class');
    const minEl = document.getElementById('freq-min-pct');
    const term = (termEl ? termEl.value : '').toLowerCase();
    const cls = clsEl ? clsEl.value : '';
    const minPct = parseFloat(minEl ? minEl.value : '0') || 0;

    let rows = FREQ_DATA.filter(function(r) {
        if (term) {
            const hay = (r.gene + ' ' + (r.cls || '') + ' ' + (r.sub || '')).toLowerCase();
            if (hay.indexOf(term) === -1) return false;
        }
        if (cls && r.cls !== cls) return false;
        if (r.pct < minPct) return false;
        return true;
    });

    rows.sort(function(a, b) {
        const av = a[freqSortKey], bv = b[freqSortKey];
        if (typeof av === 'number' && typeof bv === 'number')
            return freqSortAsc ? av - bv : bv - av;
        return freqSortAsc
            ? String(av).localeCompare(String(bv))
            : String(bv).localeCompare(String(av));
    });

    const thead2 = document.getElementById('freq-head');
    const tbody2 = document.getElementById('freq-body');

    const hasClass = FREQ_DATA.length > 0 && FREQ_DATA[0].cls !== undefined;
    const hasSub   = FREQ_DATA.length > 0 && FREQ_DATA[0].sub !== undefined;
    const cols = [
        { key: 'gene', label: 'Gene' },
    ];
    if (hasClass) cols.push({ key: 'cls', label: 'Class' });
    if (hasSub)   cols.push({ key: 'sub', label: 'Subclass' });
    cols.push({ key: 'n',   label: 'Genomes',     right: true });
    cols.push({ key: 'pct', label: 'Prevalence',  right: false });
    cols.push({ key: 'occ', label: 'Occurrences', right: true });
    cols.push({ key: '_add', label: '' });

    thead2.innerHTML = '<tr>' + cols.map(function(c) {
        if (c.key === '_add') return '<th></th>';
        const s = freqSortKey === c.key ? (freqSortAsc ? 'sorted-asc' : 'sorted-desc') : '';
        return '<th class="sortable ' + s + '" data-fkey="' + c.key + '">' + c.label + '</th>';
    }).join('') + '</tr>';

    thead2.querySelectorAll('th.sortable').forEach(function(th) {
        th.addEventListener('click', function() {
            const k = th.dataset.fkey;
            if (freqSortKey === k) freqSortAsc = !freqSortAsc;
            else { freqSortKey = k; freqSortAsc = false; }
            freqRender();
        });
    });

    if (rows.length === 0) {
        tbody2.innerHTML = '<tr><td colspan="' + cols.length + '"><div class="empty-state">' +
            '<div class="icon">🔍</div><div>No genes match</div></div></td></tr>';
        return;
    }

    tbody2.innerHTML = rows.slice(0, 2000).map(function(r) {
        let cells = '<td><span class="gene-name">' + esc(r.gene) + '</span></td>';
        if (hasClass) cells += '<td>' + (r.cls ? '<span class="family-pill">' + esc(r.cls) + '</span>' : '—') + '</td>';
        if (hasSub)   cells += '<td>' + (r.sub ? '<span class="family-pill">' + esc(r.sub) + '</span>' : '—') + '</td>';
        cells += '<td class="num-cell">' + r.n.toLocaleString() + '</td>';
        const barW = Math.max(0.5, Math.min(100, r.pct));
        const color = r.pct >= 50 ? '#991b1b' : (r.pct >= 10 ? '#b45309' : '#64748b');
        cells += '<td><div class="prev-cell">' +
            '<div class="prev-bar-track"><div class="prev-bar-fill" style="width:' + barW + '%;"></div></div>' +
            '<span class="prev-value" style="color:' + color + '">' + r.pct.toFixed(2) + '%</span>' +
            '</div></td>';
        cells += '<td class="num-cell">' + r.occ.toLocaleString() + '</td>';
        // Add button only if gene is in the headline set (index by label match)
        const inHeadline = geneMeta.findIndex(function(g) { return g.label === r.gene; });
        if (inHeadline >= 0) {
            cells += '<td><button class="add-gene-btn" data-idx="' + inHeadline + '">+ Add</button></td>';
        } else {
            cells += '<td></td>';
        }
        return '<tr>' + cells + '</tr>';
    }).join('');

    tbody2.querySelectorAll('.add-gene-btn').forEach(function(btn) {
        btn.addEventListener('click', function() {
            const idx = parseInt(btn.dataset.idx);
            if (!selected.includes(idx) && selected.length < MAX_GENES) {
                selected.push(idx);
                renderChips();
                renderSelectedBar();
                runSearch();
                // Switch to search tab
                document.querySelectorAll('.tab-btn').forEach(function(b) { b.classList.remove('active'); });
                document.querySelectorAll('.tab-panel').forEach(function(p) { p.classList.remove('active'); });
                document.querySelector('.tab-btn[data-tab="search"]').classList.add('active');
                document.getElementById('tab-search').classList.add('active');
            }
        });
    });
}

// =========================================================================
// Tabs
// =========================================================================
document.querySelectorAll('.tab-btn').forEach(function(btn) {
    btn.addEventListener('click', function() {
        document.querySelectorAll('.tab-btn').forEach(function(b) { b.classList.remove('active'); });
        document.querySelectorAll('.tab-panel').forEach(function(p) { p.classList.remove('active'); });
        btn.classList.add('active');
        document.getElementById('tab-' + btn.dataset.tab).classList.add('active');
        if (btn.dataset.tab === 'freq') freqRender();
    });
});

// =========================================================================
// Frequency table wiring
// =========================================================================
['freq-search', 'freq-class', 'freq-min-pct'].forEach(function(id) {
    const el = document.getElementById(id);
    if (!el) return;
    el.addEventListener('input', function() {
        clearTimeout(window._ft);
        window._ft = setTimeout(freqRender, 200);
    });
    el.addEventListener('change', freqRender);
});

// =========================================================================
// Init
// =========================================================================
renderChips();
renderSelectedBar();
renderResults();
freqRender();

// Trigger index load on first user interaction with the picker
document.addEventListener('click', function() {
    ensureIndex();
}, { once: true });

// v1.2: client-side build stamp for the house-style footer
(function() {
    var el = document.getElementById('generated-at');
    if (el && !el.textContent.trim()) {
        el.textContent = new Date().toISOString().replace('T', ' ').slice(0, 16) + ' UTC';
    }
})();
"""


# =========================================================================
# HTML builder
# =========================================================================
def build_html(cfg, gene_meta, freq_rows, stats):
    freq_json = json.dumps(freq_rows, ensure_ascii=False).replace("</", "<\\/")
    css = (CSS
        .replace("__ACCENT__", cfg["accent"])
        .replace("__ACCENT_DARK__", cfg["accent_dark"]))
    js = (JS
        .replace("__MODULE_KEY__", cfg["key"])
        .replace("__INDEX_URL__", "../data/" + cfg["index_json"])
        .replace("__FREQ_DATA__", freq_json))

    active_href = {"amr": "amr.html", "vfdb": "vfdb.html",
                   "plasmid": "plasmid.html"}[cfg["key"]]
    # v1.3.3: match the active link by BASENAME so any href prefix works
    # (bare "amr.html", "../amr.html", "pages/amr.html" ...).  The old
    # exact == comparison missed prefixed hrefs, so the violet active
    # chip never rendered on the gene pages.
    nav_html = "".join(
        '<a href="' + href + '"' + (' class="active"'
            if href.split("/")[-1] == active_href else '') + '>' + label + '</a>'
        for href, label in NAV_LINKS
    )

    # Family dropdown for freq table
    has_class = any(r.get("cls") for r in freq_rows)
    has_sub   = any(r.get("sub") for r in freq_rows)
    class_options = ""
    if has_class:
        all_cls = sorted(set(r["cls"] for r in freq_rows if r.get("cls")))
        class_options = "".join('<option value="' + c + '">' + c + '</option>' for c in all_cls)

    class_filter_html = ""
    if has_class:
        class_filter_html = (
            '<select id="freq-class"><option value="">All classes</option>'
            + class_options + '</select>'
        )

    generated = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    footer_html = FOOTER_HTML.replace("__GEN_DATE__", generated)
    howto_html = (HOWTO_TEMPLATE
        .replace("__HOWTO_CLASS__", HOWTO_CLASS)
        .replace("__ICON__", cfg["icon"])
        .replace("__TITLE__", cfg["title"])
        .replace("__SCOPE__", HOWTO_SCOPE[cfg["key"]])
        .replace("__NCHIPS__", str(len(HEADLINE_GENES[cfg["key"]])))
        .replace("__NGENES__", "{:,}".format(stats["total_genes"]))
        .replace("__UNIT__", stats["unit_label"])
        .replace("__UNIVERSE__", "{:,}".format(stats["universe"])))

    # Total samples shown in header
    total_samples = stats["total_samples"]

    return f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{cfg["title"]} — ECLIPSE</title>
<meta name="description" content="Interactive {cfg["title"].lower()} retrieval for E. coli genomes in the ECLIPSE resource.">
<style>
{css}
</style>
</head>
<body>

{NAV_HEAD}{nav_html}{NAV_TAIL}

<header class="page-header">
    <div class="inner">
        <div class="module-eyebrow">{cfg["icon"]} GENE MODULE</div>
        <h1>{cfg["title"]}</h1>
        <div class="subtitle">{cfg["subtitle"]}</div>
    </div>
</header>

<main>
    {howto_html}

    <div class="tab-strip">
        <button class="tab-btn active" data-tab="search">🔎 Gene Search</button>
        <button class="tab-btn" data-tab="freq">📊 All Genes</button>
        <button class="tab-btn" data-tab="about">ℹ️ About</button>
    </div>

    <!-- ============ TAB 1: SEARCH ============ -->
    <div class="tab-panel active" id="tab-search">
        <div class="gene-picker">
            <span class="picker-label">🔍 Search genes (autocomplete over all {stats["total_genes"]:,} genes)</span>
            <div class="search-wrap">
                <input type="text" id="gene-search" placeholder="Type a gene name — e.g. blaCTX-M-15, mcr-1, stx2, IncFIB">
                <div class="autocomplete" id="autocomplete"></div>
            </div>
            <span class="picker-label">Quick pick — most discriminative genes</span>
            <div class="chip-row" id="chip-row"></div>
            <div style="display:flex;justify-content:space-between;align-items:center;font-size:0.82em;color:#94a3b8;">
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

    <!-- ============ TAB 2: ALL GENES ============ -->
    <div class="tab-panel" id="tab-freq">
        <div class="freq-controls">
            <input type="text" id="freq-search" placeholder="🔍 Search gene name or class...">
            {class_filter_html}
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
            Showing up to 2,000 rows. For the complete list including all variant alleles,
            download <a href="../downloads.html" style="color:{cfg["accent"]};font-weight:700;">{cfg["freq_tsv"]}.gz</a> from the Downloads page.
        </p>
    </div>

    <!-- ============ TAB 3: ABOUT ============ -->
    <div class="tab-panel" id="tab-about">
        <div class="about-content">
            <h2>About this module</h2>
            <p>
                This page lets you retrieve E. coli genomes by <strong>{cfg["title"].lower()}</strong>.
                Pick up to five genes, choose whether samples must match
                <strong>any</strong> or <strong>all</strong> of them, and download the
                accession list — ready for
                <code>datasets download genome accession --inputfile list.txt</code>.
            </p>

            <h3>Source</h3>
            <p>{cfg["source_note"]}.</p>

            <h3>How to use it</h3>
            <ol>
                <li>Click a quick-pick chip, or use the autocomplete search to find any of the {stats["total_genes"]:,} genes</li>
                <li>Add up to 5 genes — the results table updates instantly</li>
                <li>Switch between <strong>Match ANY</strong> (union) and <strong>Match ALL</strong> (intersection)</li>
                <li>Click <strong>🧬 Accessions</strong> to download the accession list as plain text</li>
                <li>Or use TSV/CSV/JSON for per-gene presence flags plus metadata</li>
            </ol>

            <h3>Coverage in this build</h3>
            <ul>
                <li><strong>{stats["total_samples"]:,}</strong> genomes carry at least one {cfg["title"].lower()} determinant</li>
                <li><strong>{stats["total_genes"]:,}</strong> unique {stats["unit_label"]}</li>
                <li><strong>{stats["total_records"]:,}</strong> presence records</li>
                <li><strong>{stats["universe"]:,}</strong> genomes scanned for this module (prevalence universe)</li>
            </ul>

            <h3>Full data download</h3>
            <p>
                For the complete presence matrix (long format:
                <code>accession | gene | num_hits | identities</code>)
                and the full frequency table, go to the
                <a href="../downloads.html">Downloads page</a>. All files are gzipped TSVs.
            </p>

            <h3>Cite</h3>
            <ul>
                <li>EcoliTyper: Beckley B, Amarh V. <em>BMC Bioinformatics</em> 2026.
                    <a href="https://doi.org/10.1186/s12859-026-06529-6" target="_blank">DOI</a></li>
            </ul>
        </div>
    </div>
</main>

{footer_html}

<script>
{js}
</script>
</body>
</html>'''


# =========================================================================
# Main
# =========================================================================
def build_one(cfg, in_dir, out_dir, data_dir):
    all_path = in_dir / cfg["raw_tsv"]
    freq_path = in_dir / cfg["freq_tsv"]

    if not all_path.exists() or not freq_path.exists():
        print(f"⚠️  Missing {all_path.name} or {freq_path.name} — skipping {cfg['key']}")
        return

    print(f"\n▶ {cfg['title']}")

    meta = load_metadata(in_dir / "eclipse_metadata.tsv")
    gca2gcf = load_gca_gcf(in_dir / "ncbi_dataset.tsv")
    print(f"   Metadata: {len(meta):,} · GCA↔GCF pairs: {len(gca2gcf):,}")

    headline = HEADLINE_GENES.get(cfg["key"], [])
    genes, samples, universe = build_sample_index(all_path, headline, meta, gca2gcf,
                                                  min_genomes=1)

    # Write index JSON
    data_dir.mkdir(parents=True, exist_ok=True)
    index_path = data_dir / cfg["index_json"]
    with open(index_path, "w", encoding="utf-8") as f:
        json.dump({"genes": genes, "samples": samples}, f,
                  ensure_ascii=False, separators=(",", ":"))
    sz = index_path.stat().st_size / 1024
    print(f"   ✓ {index_path.name} ({sz:.0f} KB)")

    freq_rows = load_freq(freq_path, cfg["key"])
    print(f"   Frequency table: {len(freq_rows):,} genes")

    stats = {
        "total_samples": len(samples),
        "total_genes":   len(freq_rows),
        "total_records": sum(r["occ"] for r in freq_rows),
        "unit_label":    "genes" if cfg["key"] != "plasmid" else "replicons",
        "universe":      universe,
    }

    html = build_html(cfg, genes, freq_rows, stats)
    out_path = out_dir / cfg["out_html"]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    print(f"   ✓ {out_path.name} ({out_path.stat().st_size / 1024:.0f} KB)")


def main():
    ap = argparse.ArgumentParser(description="Generate ECLIPSE gene retrieval pages")
    ap.add_argument("--db", "-d", default="all",
                    choices=["all", "amr", "vfdb", "plasmid"])
    ap.add_argument("--dir", default=".", help="Directory with merged TSVs")
    ap.add_argument("--outdir", default="../docs", help="Output root (../docs)")
    args = ap.parse_args()

    in_dir  = Path(args.dir).resolve()
    out_dir = Path(args.outdir).resolve()
    data_dir = out_dir / "data"

    print("=" * 64)
    print("ECLIPSE GENE RETRIEVAL PAGE GENERATOR")
    print("=" * 64)

    keys = list(MODULES.keys()) if args.db == "all" else [args.db]
    for k in keys:
        build_one(MODULES[k], in_dir, out_dir, data_dir)

    print("\n" + "=" * 64)
    print("✅ Done")
    print("=" * 64)


if __name__ == "__main__":
    main()
