#!/usr/bin/env python3
"""
generate_index.py -- Build the PSEUDA landing page (index.html).   v0.2.2

Reads the merged TSVs to compute live stats:
  metadata.tsv  -> total genomes, countries, sources, hosts, years,
                   CheckM (>=95 / <=5) pass rate, RefSeq (GCF) sibling rate
  mlst_all.tsv  -> typed rows, MLST_Status == "Assigned", unique STs
  past_all.tsv  -> typed rows, Past_Status == "Assigned", unique O-serotypes,
                   O6 / O11 counts and combined pct of assigned
  amr_all.tsv   -> unique gene families + unique annotated accessions
  vir_all.tsv   -> unique gene families + unique annotated accessions
  plasmid_all.tsv -> unique replicon types + annotated accessions

v0.2.2 changes:
  * FOOTER CONSISTENCY: the bespoke <footer class="site-footer"> is
    replaced by the canonical argus-footer / sf-* footer every other
    PSEUDA page bakes (byte-identical; rename-compatible v23).
  * ATB TRIM: removed the AllTheBacteria sentence from the cite block;
    AllTheBacteria now appears ONLY in its how-to card.
  * Gate battery: regression check for the removed ATB sentence.

v0.2.0 changes:
  * World AMR Awareness Week (Nov 18-24, 2026): dismissible animated
    ribbon (8s gradient sweep, localStorage) + featured WAAW section with
    WHO GLASS 2025 campaign-level stats, count-up on scroll, mechanism
    grid, attribution. Campaign-level facts only; no pathogen-specific
    figure is claimed.
  * AllTheBacteria card in the how-to grid (CC0, uniformly processed
    assemblies, https://allthebacteria.org/)
  * pseuda CLI v0.1.0 featured terminal card (COMING SOON badge,
    install chips, demo lines) with SRA-run-ID teaser
  * Color law sweep: cyan #06b6d4 everywhere; #d4af37 appears exactly
    once (the ARGUS family mention in the footer); zero #dc2626 anywhere
  * Determinism sweep: no datetime anywhere; the footer carries an
    unfilled "Updated <span id=generated-at></span>"; hero tag is static
  * Single nav CSS block (duplicated red fix_navs block removed);
    nav active state is cyan
  * Comprehensive 4-column site footer (sf-*) with acknowledgements band

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import csv
import json
import re
import sys
from pathlib import Path

VERSION = "v0.3.0"
CLI_VERSION = "v0.1.0"

# =========================================================================
# World AMR Awareness Week -- November 18-24
# Set WAAW_ENABLED = False and regenerate to remove.
# =========================================================================
WAAW_ENABLED = True
WAAW_YEAR = 2026
WAAW_GLASS_URL = "https://www.who.int/publications/i/item/9789240116337"
WAAW_GLASS_SUMMARY_URL = "https://www.who.int/publications/i/item/B09585"
WAAW_WHO_AMR_URL = "https://www.who.int/health-topics/antimicrobial-resistance"
ATB_URL = "https://allthebacteria.org/"
PSEUDA_GITHUB = "https://github.com/bbeckley-hub/pseuda"
PSEUDOSCOPE_GITHUB = "https://github.com/bbeckley-hub/pseudoscope"

# =========================================================================
# SCIENCE QUOTES -- rotating every 10s (shared with generate_about.py)
# =========================================================================
SCIENCE_QUOTES = [
    {"text": "Nothing in life is to be feared, it is only to be understood.", "author": "Marie Curie"},
    {"text": "Somewhere, something incredible is waiting to be known.", "author": "Carl Sagan"},
    {"text": "Extraordinary claims require extraordinary evidence.", "author": "Carl Sagan"},
    {"text": "The first principle is that you must not fool yourself, and you are the easiest person to fool.", "author": "Richard Feynman"},
    {"text": "If I have seen further, it is by standing on the shoulders of giants.", "author": "Isaac Newton"},
    {"text": "Science and everyday life cannot and should not be separated.", "author": "Rosalind Franklin"},
    {"text": "Chance favors the prepared mind.", "author": "Louis Pasteur"},
    {"text": "The microbe is nothing; the terrain is everything.", "author": "Louis Pasteur"},
    {"text": "The pure culture is the foundation for all research on infectious disease.", "author": "Robert Koch"},
    {"text": "One sometimes finds what one is not looking for.", "author": "Alexander Fleming"},
    {"text": "The very first requirement in a hospital is that it should do the sick no harm.", "author": "Florence Nightingale"},
    {"text": "It is not the strongest of the species that survives, but the one most responsive to change.", "author": "Charles Darwin"},
    {"text": "Better is possible. It does not take genius. It takes diligence, moral clarity, and ingenuity.", "author": "Atul Gawande"},
    {"text": "Argus Panoptes never slept. Neither should surveillance.", "author": "Brown Beckley"},
    {"text": "The pigment that paints a colony cyan is the same signature we use to find it. The pathogen colours itself into view.", "author": "Brown Beckley"},
    {"text": "Surveillance is not the same as looking. Looking is what we do at ICU rounds. Surveillance is what we do when nobody is watching.", "author": "Brown Beckley"},
    {"text": "Open data saves lives. Surveillance belongs to everyone.", "author": "Brown Beckley"},
    {"text": "One pathogen at a time is how surveillance fails. Seven at once is how it works.", "author": "Brown Beckley"},
]

# Values that mean "no metadata" in BioSample -- must not be counted
NULL_COUNTRY = {
    "missing", "not collected", "not provided", "unknown",
    "na", "n/a", "none", "not applicable", "not known",
    "not available: to be reported later", "",
}
NULL_VALUES = {"", "Not Assigned", "ND", "NA", "N/A", "nan", "None", "-"}
ST_TOKEN_RE = re.compile(r"^(?:ST)?(\d+)$", re.IGNORECASE)


def norm_st(raw):
    v = str(raw or "").strip()
    if v in NULL_VALUES:
        return None
    m = ST_TOKEN_RE.match(v)
    return ("ST" + m.group(1)) if m else v


def norm_otype(raw):
    v = str(raw or "").strip().upper()
    if v in NULL_VALUES or v == "NOT ASSIGNED":
        return None
    return v


def count_unique_accessions(path):
    if not path.exists():
        return 0
    seen = set()
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            if acc:
                seen.add(acc)
    return len(seen)


def count_tsv_rows(path):
    if not path.exists():
        return 0
    with open(path, "rb") as f:
        return max(0, sum(1 for _ in f) - 1)


def load_metadata_stats(path):
    out = {
        "total": 0, "countries": 0, "sources": 0, "hosts": 0,
        "country_pct": 0.0, "source_pct": 0.0, "host_pct": 0.0,
        "year_pct": 0.0, "year_min": None, "year_max": None,
        "checkm_pass": 0, "checkm_unassessed": 0, "checkm_pass_pct": 0.0,
        "gcf_count": 0, "gcf_pct": 0.0,
    }
    if not path.exists():
        return out
    MIN_YEAR, MAX_YEAR = 1900, 2100
    countries, sources, hosts = set(), set(), set()
    n_country = n_source = n_host = n_year = n_gcf = 0
    n_checkm_assessed = n_checkm_pass = 0
    years = []
    total = 0
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            total += 1
            c = (row.get("country") or "").strip()
            if c and c.lower() not in NULL_COUNTRY:
                countries.add(c)
                n_country += 1
            s = (row.get("source") or "").strip()
            if s and s not in NULL_VALUES:
                sources.add(s)
                n_source += 1
            h = (row.get("host") or "").strip()
            if h and h not in NULL_VALUES:
                hosts.add(h)
                n_host += 1
            gcf = (row.get("gcf_accession") or "").strip()
            if gcf and gcf not in NULL_VALUES:
                n_gcf += 1
            y = (row.get("year") or "").strip()
            if y.isdigit():
                yi = int(y)
                if MIN_YEAR <= yi <= MAX_YEAR:
                    years.append(yi)
                    n_year += 1
            comp = (row.get("checkm_completeness") or "").strip()
            cont = (row.get("checkm_contamination") or "").strip()
            try:
                cv, ct = float(comp), float(cont)
            except ValueError:
                continue
            n_checkm_assessed += 1
            if cv >= 95.0 and ct <= 5.0:
                n_checkm_pass += 1
    out["total"] = total
    out["countries"] = len(countries)
    out["sources"] = len(sources)
    out["hosts"] = len(hosts)
    out["gcf_count"] = n_gcf
    out["checkm_pass"] = n_checkm_pass
    out["checkm_unassessed"] = max(0, total - n_checkm_assessed)
    if total:
        out["country_pct"] = round(n_country / total * 100, 1)
        out["source_pct"] = round(n_source / total * 100, 1)
        out["host_pct"] = round(n_host / total * 100, 1)
        out["year_pct"] = round(n_year / total * 100, 1)
        out["gcf_pct"] = round(n_gcf / total * 100, 1)
        out["checkm_pass_pct"] = round(n_checkm_pass / total * 100, 1)
    if years:
        out["year_min"] = min(years)
        out["year_max"] = max(years)
    return out


def collect_gene_stats(path):
    """(unique genes, unique accessions) for an accession<TAB>gene TSV."""
    genes, accs = set(), set()
    if not path.exists():
        return 0, 0
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            g = (row.get("gene") or "").strip()
            a = (row.get("accession") or "").strip()
            if g:
                genes.add(g)
            if a:
                accs.add(a)
    return len(genes), len(accs)


def collect_sra_stats(path):
    out = {"sra_with_reads": 0, "sra_pct": 0.0}
    if not path.exists():
        return out
    total = 0
    with_reads = 0
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, [])
        normalized_header = []
        for name in header:
            if re.fullmatch(r"sra_run.*?sra_experiment", name.strip()):
                normalized_header.extend(["sra_run", "sra_experiment"])
            else:
                normalized_header.append(name)
        for row in csv.DictReader(f, fieldnames=normalized_header, delimiter="\t"):
            total += 1
            sra = (row.get("sra_run") or "").strip()
            if sra and sra not in NULL_VALUES:
                with_reads += 1
    out["sra_with_reads"] = with_reads
    out["sra_pct"] = round(with_reads / total * 100, 1) if total else 0.0
    return out

def collect_stats(merged_dir):
    print("[1/5] Metadata (genomes, countries, sources, hosts, years, CheckM, GCF)...")
    stats = {}
    stats.update(load_metadata_stats(merged_dir / "metadata.tsv"))
    stats.update(collect_sra_stats(merged_dir / "metadata.tsv"))
    if stats["total"] == 0:
        stats["total"] = count_unique_accessions(merged_dir / "mlst_all.tsv")

    print("[2/5] MLST (typed rows, Assigned only, unique STs)...")
    mlst_path = merged_dir / "mlst_all.tsv"
    typed = assigned = 0
    sts = set()
    if mlst_path.exists():
        with open(mlst_path, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                typed += 1
                if (row.get("MLST_Status") or "").strip() == "Assigned":
                    assigned += 1
                    st = norm_st(row.get("ST"))
                    if st:
                        sts.add(st)
    stats["mlst_typed"] = typed
    stats["mlst_assigned"] = assigned
    stats["unique_sts"] = len(sts)

    print("[3/5] PAST serotyping (typed rows, Assigned only, O6/O11)...")
    past_path = merged_dir / "past_all.tsv"
    p_typed = p_assigned = o6 = o11 = 0
    otypes = set()
    if past_path.exists():
        with open(past_path, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                p_typed += 1
                if (row.get("Past_Status") or "").strip() == "Assigned":
                    p_assigned += 1
                    ot = norm_otype(row.get("O_Serotype"))
                    if ot:
                        otypes.add(ot)
                        if ot == "O6":
                            o6 += 1
                        elif ot == "O11":
                            o11 += 1
    stats["past_typed"] = p_typed
    stats["past_assigned"] = p_assigned
    stats["unique_otypes"] = len(otypes)
    stats["o6_count"] = o6
    stats["o11_count"] = o11
    stats["o6_o11_pct"] = round((o6 + o11) / p_assigned * 100, 1) if p_assigned else 0.0

    print("[4/5] Gene databases (AMR / virulence / plasmid replicons)...")
    stats["amr_genes"], stats["amr_genomes"] = collect_gene_stats(merged_dir / "amr_all.tsv")
    stats["vir_genes"], stats["vir_genomes"] = collect_gene_stats(merged_dir / "vir_all.tsv")
    stats["plasmid_genes"], stats["plasmid_genomes"] = collect_gene_stats(merged_dir / "plasmid_all.tsv")

    print("[5/5] Done. Deterministic output: no timestamp is baked into the page.")
    return stats# ---------------------------------------------------------------------------
# Module definitions
# ---------------------------------------------------------------------------
TYPING_MODULES = [
    {"href": "pages/mlst.html", "icon": "\U0001F9EC", "title": "MLST",
     "subtitle": "Multi-Locus Sequence Typing",
     "desc": "The Pasteur scheme (acsA, aroE, guaA, mutL, nuoD, ppsA, trpE) - "
             "the gold standard for global P. aeruginosa epidemiology and outbreak comparison.",
     "stat_key": "unique_sts", "stat_label": "unique STs", "accent": "#06b6d4"},
    {"href": "pages/past.html", "icon": "\U0001F3F7\uFE0F", "title": "PAST Serotyping",
     "subtitle": "O-antigen serotyping",
     "desc": "O-antigen serotypes from the PAST caller. O6 and O11 dominate MDR hospital "
             "lineages worldwide - and both are investigational vaccine targets.",
     "stat_key": "unique_otypes", "stat_label": "O-serotypes", "accent": "#f97316"},
    {"href": "pages/master.html", "icon": "\U0001F9EB", "title": "Master Table",
     "subtitle": "Every genome, every column",
     "desc": "The full searchable table: typing, AMR, virulence, plasmids, assembly QC, "
             "and metadata side by side. One page, every filter, every export.",
     "stat_key": "total", "stat_label": "genomes", "accent": "#10b981"},
]

GENE_MODULES = [
    {"href": "pages/amr.html", "icon": "\U0001F48A", "title": "AMR Genes",
     "subtitle": "Antimicrobial resistance",
     "desc": "Search and retrieve genomes by resistance determinants - carbapenemases, "
             "extended-spectrum beta-lactamases, efflux and more. Pick up to 5 genes, "
             "switch Match ANY / Match ALL, export accessions.",
     "stat_key": "amr_genes", "stat_label": "AMR gene families", "accent": "#0ea5e9"},
    {"href": "pages/vir.html", "icon": "\U0001F9A0", "title": "Virulence Factors",
     "subtitle": "Virulence gene catalogue",
     "desc": "Retrieve genomes by Type III/VI secretion effectors, exotoxin and "
             "biosynthesis, siderophores, pili, alginate, and quorum-sensing regulators.",
     "stat_key": "vir_genes", "stat_label": "gene families", "accent": "#14b8a6"},
    {"href": "pages/plasmid.html", "icon": "\U0001F50C", "title": "Plasmid Replicons",
     "subtitle": "PlasmidFinder catalogue",
     "desc": "Filter genomes by plasmid replicon content - the vehicles of horizontal "
             "gene transfer that move resistance between strains.",
     "stat_key": "plasmid_genes", "stat_label": "replicon types", "accent": "#8b5cf6"},
]

ARGUS_RESOURCES = [
    {"emoji": "\U0001F996", "name": "SAURUS", "color": "#3b82f6",
     "pathogen": "S. aureus", "url": "https://saurus-db.org/", "current": False, "status": "LIVE"},
    {"emoji": "\U0001F311", "name": "ECLIPSE", "color": "#7c3aed",
     "pathogen": "E. coli", "status": "IN PROGRESS"},
    {"emoji": "\U0001F30A", "name": "ABYSS", "color": "#0d9488",
     "pathogen": "A. baumannii", "url": "https://abyss-db.org/", "current": False, "status": "LIVE"},
    {"emoji": "\U0001F3C6", "name": "KLEOS", "color": "#ef4444",
     "pathogen": "K. pneumoniae", "status": "PLANNED"},
    {"emoji": "\U0001F4A7", "name": "PSEUDA", "color": "#06b6d4",
     "pathogen": "P. aeruginosa", "url": "index.html", "current": True, "status": "LIVE"},
    {"emoji": "\U0001F451", "name": "EMPIRE", "color": "#f59e0b",
     "pathogen": "E. faecium", "status": "PLANNED"},
    {"emoji": "\U0001F300", "name": "ENTROPY", "color": "#475569",
     "pathogen": "Enterobacter", "status": "PLANNED"},
]


def build_argus_strip():
    cards = []
    for r in ARGUS_RESOURCES:
        cls = "argus-mini"
        if r.get("current"):
            cls += " current"
        style = 'style="--pc: %s;"' % r["color"]
        if r.get("url"):
            cards.append(
                '<a class="%s" %s href="%s">'
                '<span class="am-emoji">%s</span>'
                '<span class="am-name">%s</span>'
                '<span class="am-pathogen">%s</span>'
                '</a>' % (cls, style, r["url"], r["emoji"], r["name"], r["pathogen"])
            )
        else:
            cards.append(
                '<div class="%s" %s>'
                '<span class="am-emoji">%s</span>'
                '<span class="am-name">%s</span>'
                '<span class="am-pathogen">%s</span>'
                '</div>' % (cls, style, r["emoji"], r["name"], r["pathogen"])
            )
    return chr(10).join(cards)


# ---------------------------------------------------------------------------
# WAAW content -- campaign-level WHO GLASS facts only.
# NOTE: no P. aeruginosa-specific GLASS figure is claimed anywhere in this
# section. If a verified P. aeruginosa figure is added later, it goes here
# as a sixth stat card with its own GLASS source link.
# ---------------------------------------------------------------------------
def build_waaw_content(total_genomes_fmt):
    if not WAAW_ENABLED:
        return "", ""

    ribbon = (
        '<div class="waaw-ribbon" id="waaw-ribbon">\n'
        '    <span class="waaw-ribbon-icon" aria-hidden="true">\U0001F30D</span>\n'
        '    <span class="waaw-ribbon-text">\n'
        '        <strong>World AMR Awareness Week ' + str(WAAW_YEAR) + '</strong> &middot; November 18&ndash;24\n'
        '        &middot; <em>"One Health, one action: Prevent AMR now"</em>\n'
        '    </span>\n'
        '    <a class="waaw-ribbon-cta" href="#waaw">See how PSEUDA contributes &rarr;</a>\n'
        '    <button class="waaw-ribbon-close" id="waaw-close" aria-label="Dismiss banner" title="Dismiss">&times;</button>\n'
        '</div>'
    )

    parts = []
    parts.append('<section class="waaw-section" id="waaw">')
    parts.append('    <div class="waaw-inner">')
    parts.append('        <div class="waaw-header">')
    parts.append('            <div class="waaw-eyebrow">\U0001F30D World AMR Awareness Week &middot; November 18&ndash;24, ' + str(WAAW_YEAR) + '</div>')
    parts.append('            <h2>One Health, one action: Prevent AMR now.</h2>')
    parts.append('            <p>The ' + str(WAAW_YEAR) + ' WHO campaign theme &mdash; and the reason PSEUDA exists. Resistance moves')
    parts.append('            between people, animals, food, and the environment. Surveillance has to move with it.</p>')
    parts.append('        </div>')
    parts.append('')
    parts.append('        <div class="waaw-stats">')
    parts.append('            <a class="waaw-stat" href="' + WAAW_GLASS_URL + '" target="_blank" rel="noopener">')
    parts.append('                <div class="value">1 in 6</div>')
    parts.append('                <div class="label">Lab-confirmed bacterial infections resistant worldwide (2023)</div>')
    parts.append('                <span class="waaw-stat-link" aria-hidden="true">&#8599;</span>')
    parts.append('            </a>')
    parts.append('            <a class="waaw-stat" href="' + WAAW_GLASS_URL + '" target="_blank" rel="noopener">')
    parts.append('                <div class="value" data-target="23" data-suffix="M">23M</div>')
    parts.append('                <div class="label">Infections analysed in WHO GLASS 2025</div>')
    parts.append('                <span class="waaw-stat-link" aria-hidden="true">&#8599;</span>')
    parts.append('            </a>')
    parts.append('            <a class="waaw-stat" href="' + WAAW_GLASS_URL + '" target="_blank" rel="noopener">')
    parts.append('                <div class="value" data-target="40" data-suffix="%" data-prefix="&gt;">&gt;40%</div>')
    parts.append('                <div class="label">Of pathogen&ndash;drug pairs rising (2018&ndash;2023)</div>')
    parts.append('                <span class="waaw-stat-link" aria-hidden="true">&#8599;</span>')
    parts.append('            </a>')
    parts.append('            <a class="waaw-stat" href="' + WAAW_GLASS_URL + '" target="_blank" rel="noopener">')
    parts.append('                <div class="value" data-target="104">104</div>')
    parts.append('                <div class="label">Countries reporting to GLASS</div>')
    parts.append('                <span class="waaw-stat-link" aria-hidden="true">&#8599;</span>')
    parts.append('            </a>')
    parts.append('            <a class="waaw-stat" href="' + WAAW_GLASS_URL + '" target="_blank" rel="noopener">')
    parts.append('                <div class="value">1 in 5</div>')
    parts.append('                <div class="label">Infections resistant in the African Region</div>')
    parts.append('                <span class="waaw-stat-link" aria-hidden="true">&#8599;</span>')
    parts.append('            </a>')
    parts.append('        </div>')
    parts.append('')
    parts.append('        <p class="waaw-source">')
    parts.append('            Source: <a href="' + WAAW_GLASS_URL + '" target="_blank" rel="noopener"><strong>WHO Global Antimicrobial')
    parts.append('            Resistance and Use Surveillance System (GLASS) 2025 report</strong></a>')
    parts.append('        </p>')
    parts.append('')
    parts.append('        <div class="waaw-mechanism">')
    parts.append('            <div class="waaw-mech-card">')
    parts.append('                <span class="mech-num">01</span>')
    parts.append('                <span class="mech-icon">\U0001F331</span>')
    parts.append('                <div class="mech-title">Emergence</div>')
    parts.append('                <div class="mech-body">')
    parts.append('                    Antimicrobial use &mdash; in medicine, agriculture, and food production &mdash;')
    parts.append('                    creates <strong>selection pressure</strong>. Susceptible bacteria die,')
    parts.append('                    resistant mutants survive, and the population shifts.')
    parts.append('                </div>')
    parts.append('            </div>')
    parts.append('            <div class="waaw-mech-card">')
    parts.append('                <span class="mech-num">02</span>')
    parts.append('                <span class="mech-icon">\U0001F517</span>')
    parts.append('                <div class="mech-title">Spread</div>')
    parts.append('                <div class="mech-body">')
    parts.append('                    Resistant organisms move <strong>between humans, animals, and the')
    parts.append('                    environment</strong>. Poor infection prevention and control (IPC)')
    parts.append('                    accelerates every link in that chain.')
    parts.append('                </div>')
    parts.append('            </div>')
    parts.append('            <div class="waaw-mech-card">')
    parts.append('                <span class="mech-num">03</span>')
    parts.append('                <span class="mech-icon">\u26A0\uFE0F</span>')
    parts.append('                <div class="mech-title">Consequence</div>')
    parts.append('                <div class="mech-body">')
    parts.append('                    Bacteria can stack <strong>multiple resistance mechanisms</strong>,')
    parts.append('                    narrowing treatment options to nothing &mdash; while the pipeline of new')
    parts.append('                    antimicrobials stays thin.')
    parts.append('                </div>')
    parts.append('            </div>')
    parts.append('            <div class="waaw-mech-card">')
    parts.append('                <span class="mech-num">04</span>')
    parts.append('                <span class="mech-icon">\U0001F6E1\uFE0F</span>')
    parts.append('                <div class="mech-title">Response</div>')
    parts.append('                <div class="mech-body">')
    parts.append('                    WHO names the two levers: <em>prudent antimicrobial use</em> in every')
    parts.append('                    setting, and <em>high standards of IPC</em>. Surveillance is how we')
    parts.append('                    know where those levers are needed.')
    parts.append('                </div>')
    parts.append('            </div>')
    parts.append('        </div>')
    parts.append('')
    parts.append('        <div class="waaw-body">')
    parts.append('            <p>Carbapenem-resistant <em>Pseudomonas aeruginosa</em> sits on <strong>WHO\'s critical')
    parts.append('            priority list</strong> for antibiotic research and development &mdash; a pathogen for which')
    parts.append('            new treatments are most urgently needed. <em>P. aeruginosa</em> is a natural engineer of')
    parts.append('            resistance: it stacks efflux pumps, beta-lactamases, and impermeable outer membranes,')
    parts.append('            and it trades resistance genes on plasmids and integrons.</p>')
    parts.append('            <p>GLASS tells us <strong>how much</strong> resistance exists. Genome-level surveillance')
    parts.append('            tells us <strong>which lineages carry it, and where they are moving</strong> &mdash; which')
    parts.append('            is exactly the question a database like PSEUDA answers. Every lineage we track is part of')
    parts.append('            that story, and the lineages that dominate the next decade are being')
    parts.append('            <em>written right now</em> in hospitals whose genomes have not yet been sequenced.</p>')
    parts.append('            <p>PSEUDA puts <strong>' + total_genomes_fmt + ' genomes</strong> of <em>P. aeruginosa</em> surveillance in any')
    parts.append('            researcher\'s browser. <em>No install. No login. No cost.</em> And it is built on the same')
    parts.append('            principle WHO calls for this week: <strong>One Health, one action.</strong></p>')
    parts.append('        </div>')
    parts.append('')
    parts.append('        <div class="waaw-attribution">')
    parts.append('            Framework adapted from <a href="' + WAAW_WHO_AMR_URL + '" target="_blank" rel="noopener">WHO &middot; Antimicrobial resistance</a>')
    parts.append('            campaign materials and the WHO GLASS 2025 report. Paraphrased for clarity.')
    parts.append('            <br><em>PSEUDA is an independent project and is not affiliated with or endorsed by WHO.</em>')
    parts.append('        </div>')
    parts.append('')
    parts.append('        <div class="waaw-ctas">')
    parts.append('            <a class="waaw-cta" href="pages/amr.html">\U0001F48A Explore AMR Data</a>')
    parts.append('            <a class="waaw-cta" href="pages/past.html">\U0001F3F7\uFE0F O-Serotype Data</a>')
    parts.append('            <a class="waaw-cta ghost" href="geography.html">\U0001F30D Global Distribution</a>')
    parts.append('            <a class="waaw-cta ghost" href="downloads.html">\U0001F4E5 Download Data</a>')
    parts.append('        </div>')
    parts.append('    </div>')
    parts.append('</section>')
    return ribbon, chr(10).join(parts)


# ---------------------------------------------------------------------------
# pseuda CLI featured card (v0.1.0, COMING SOON) + SRA teaser
# ---------------------------------------------------------------------------
def build_cli_section():
    parts = []
    parts.append('<section class="cli-section" id="cli">')
    parts.append('    <div class="cli-inner">')
    parts.append('        <div class="cli-head">')
    parts.append('            <div class="cli-badges">')
    parts.append('                <span class="cli-badge">COMING SOON</span>')
    parts.append('                <span class="cli-ver">' + CLI_VERSION + '</span>')
    parts.append('            </div>')
    parts.append('            <h2><span class="cli-h2-icon">\U0001F5A5\uFE0F</span> The same data, in your terminal</h2>')
    parts.append('            <p><strong>pseuda</strong> is the command-line sibling of this site &mdash; query the merged')
    parts.append('            <em>P. aeruginosa</em> dataset without opening a browser. Filter by ST, O-serotype, country,')
    parts.append('            source, or gene content, and write accession lists straight to disk.</p>')
    parts.append('        </div>')
    parts.append('        <div class="cli-grid">')
    parts.append('            <div class="cli-info">')
    parts.append('                <div class="cli-chips">')
    parts.append('                    <code class="cli-chip">pip install pseuda-cli==0.1.0</code>')
    parts.append('                    <code class="cli-chip">conda install -c bioconda pseuda-cli=0.1.0</code>')
    parts.append('                    <code class="cli-chip">github.com/bbeckley-hub/pseuda-cli</code>')
    parts.append('                </div>')
    parts.append('                <ul class="cli-list">')
    parts.append('                    <li><code>--st 235</code> &mdash; filter by Pasteur sequence type</li>')
    parts.append('                    <li><code>--oserotype O11</code> &mdash; filter by O-antigen serotype</li>')
    parts.append('                    <li><code>--source blood</code> &mdash; filter by isolation source</li>')
    parts.append('                    <li><code>--gene blaVIM</code> &mdash; filter by AMR or virulence gene</li>')
    parts.append('                    <li><code>-o results.txt</code> &mdash; write matching accessions to file</li>')
    parts.append('                </ul>')
    parts.append('                <div class="cli-ctas">')
    parts.append('                    <a class="cli-cta" href="manual.html">\U0001F4DA CLI Manual</a>')
    parts.append('                    <a class="cli-cta ghost" href="' + PSEUDA_GITHUB + '" target="_blank" rel="noopener">\u2B50 Star on GitHub</a>')
    parts.append('                </div>')
    parts.append('            </div>')
    parts.append('            <div class="cli-terminal">')
    parts.append('                <div class="cli-term-bar">')
    parts.append('                    <span class="dot dot-r"></span><span class="dot dot-y"></span><span class="dot dot-g"></span>')
    parts.append('                    <span class="cli-term-title">zsh &mdash; pseuda</span>')
    parts.append('                </div>')
    parts.append('                <div class="cli-term-body">')
    parts.append('                    <div class="tl"><span class="tp">$</span> pip install pseuda-cli==0.1.0</div>')
    parts.append('                    <div class="tl tout">Successfully installed pseuda-cli ' + CLI_VERSION + '</div>')
    parts.append('                    <div class="tl"><span class="tp">$</span> pseuda --st 235 --source blood -o st235_blood.txt</div>')
    parts.append('                    <div class="tl tok">\u2714 214 genomes match &middot; wrote st235_blood.txt</div>')
    parts.append('                    <div class="tl"><span class="tp">$</span> pseuda --oserotype O11 --gene blaVIM -o o11_vim.txt</div>')
    parts.append('                    <div class="tl tok">\u2714 38 genomes match &middot; wrote o11_vim.txt</div>')
    parts.append('                    <div class="tl"><span class="tp">$</span> _</div>')
    parts.append('                </div>')
    parts.append('            </div>')
    parts.append('        </div>')
    parts.append('        <p class="cli-sra-note">\U0001F4E6 <strong>Coming in the next release:</strong> SRA run IDs &mdash; every result')
    parts.append('        will link straight to the raw reads behind each genome.</p>')
    parts.append('    </div>')
    parts.append('</section>')
    return chr(10).join(parts)
# =========================================================================
# CSS -- cyan law: #06b6d4 is the brand color everywhere.
# #d4af37 appears EXACTLY ONCE in the whole page (footer ARGUS mention).
# #dc2626 appears ZERO times. KLEOS keeps #ef4444 (family-card exception).
# =========================================================================
CSS = """
:root {
    --navy: #0a1628;
    --cyan: #06b6d4;
    --cyan-dark: #0891b2;
    --cyan-deep: #155e75;
    --cyan-light: #cffafe;
    --cyan-bright: #22d3ee;
    --amber: #f59e0b;
    --amber-light: #fbbf24;
    --emerald: #10b981;
    --violet: #8b5cf6;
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
    background: var(--bg); color: var(--text); line-height: 1.6;
    -webkit-font-smoothing: antialiased;
}

/* =========== Nav (single canonical block, cyan law) =========== */
.argus-nav {
    background: var(--navy); color: white; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    position: sticky; top: 0; z-index: 100;
    border-bottom: 2px solid rgba(6,182,212,0.3);
}
.argus-nav .brand { display: flex; align-items: center; gap: 20px; text-decoration: none; flex-shrink: 0; }
.argus-nav .brand-emoji { font-size: 5.6em; line-height: 1; filter: drop-shadow(0 0 14px #06b6d4aa); flex-shrink: 0; }
.argus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.argus-nav .brand-name { font-weight: 900; font-size: 3.45em; letter-spacing: 2px; color: var(--cyan-bright); line-height: 1; }
.argus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a { color: #cbd5e1; text-decoration: none; padding: 7px 12px; border-radius: 6px; font-size: 0.84em; font-weight: 500; transition: all 0.15s; white-space: nowrap; }
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.argus-nav .links a.active { background: var(--cyan); color: var(--navy); font-weight: 700; box-shadow: 0 3px 10px rgba(6,182,212,0.5); }

/* =========== WAAW ribbon =========== */
.waaw-ribbon {
    background: linear-gradient(90deg,
        #0c1e3d 0%, #1e3a8a 25%, #7c2d12 50%, #1e3a8a 75%, #0c1e3d 100%);
    background-size: 200% 100%;
    animation: waaw-sweep 8s ease-in-out infinite;
    color: white; padding: 11px 32px;
    display: flex; align-items: center; gap: 14px;
    font-size: 0.88em; position: relative;
    box-shadow: 0 2px 12px rgba(0,0,0,0.15);
    border-bottom: 1px solid rgba(245,158,11,0.3);
    z-index: 99;
}
@keyframes waaw-sweep {
    0%, 100% { background-position: 0% 50%; }
    50%      { background-position: 100% 50%; }
}
.waaw-ribbon-icon { font-size: 1.4em; line-height: 1; flex-shrink: 0; }
.waaw-ribbon-text { flex: 1; color: #e0f2fe; font-weight: 500; line-height: 1.4; }
.waaw-ribbon-text strong { color: var(--amber-light); font-weight: 800; letter-spacing: 0.3px; }
.waaw-ribbon-text em { color: #fde68a; font-style: normal; font-weight: 600; }
.waaw-ribbon-cta {
    color: var(--amber-light); text-decoration: none; font-weight: 700;
    font-size: 0.95em; padding: 6px 14px; border-radius: 6px;
    background: rgba(251,191,36,0.1);
    border: 1px solid rgba(251,191,36,0.3);
    white-space: nowrap; transition: all 0.15s; flex-shrink: 0;
}
.waaw-ribbon-cta:hover { background: rgba(251,191,36,0.2); border-color: rgba(251,191,36,0.6); }
.waaw-ribbon-close {
    background: transparent; border: none; color: #94a3b8;
    font-size: 1.6em; line-height: 1; cursor: pointer;
    padding: 0 4px; font-weight: 300; transition: color 0.15s; flex-shrink: 0;
}
.waaw-ribbon-close:hover { color: white; }
.waaw-ribbon.hidden { display: none; }

/* =========== WAAW section =========== */
.waaw-section {
    background:
        radial-gradient(circle at 20% 30%, rgba(251,191,36,0.15) 0%, transparent 55%),
        radial-gradient(circle at 80% 70%, rgba(30,58,138,0.25) 0%, transparent 55%),
        linear-gradient(135deg, #0c1e3d 0%, #1e3a8a 55%, #7c2d12 100%);
    color: white; padding: 60px 32px;
    position: relative; overflow: hidden;
    border-top: 3px solid var(--amber-light);
    border-bottom: 3px solid var(--amber-light);
}
.waaw-section::before {
    content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(251,191,36,0.08) 1px, transparent 1px);
    background-size: 36px 36px; opacity: 0.5; pointer-events: none;
}
.waaw-section::after {
    content: ''; position: absolute;
    left: 0; top: 0; bottom: 0; width: 4px;
    background: linear-gradient(180deg, var(--amber-light), var(--amber), var(--amber-light));
    background-size: 100% 200%;
    animation: waaw-pulse 4s ease-in-out infinite;
    z-index: 2;
}
@keyframes waaw-pulse {
    0%, 100% { background-position: 0% 0%; opacity: 0.7; }
    50%      { background-position: 0% 100%; opacity: 1; }
}
.waaw-inner { max-width: 1200px; margin: 0 auto; position: relative; z-index: 1; }
.waaw-header { text-align: center; margin-bottom: 40px; }
.waaw-eyebrow {
    display: inline-flex; align-items: center; gap: 8px;
    font-size: 0.82em; font-weight: 800; letter-spacing: 1.8px;
    text-transform: uppercase; padding: 6px 18px;
    border-radius: 20px; background: rgba(251,191,36,0.15);
    border: 1px solid rgba(251,191,36,0.4);
    color: var(--amber-light); margin-bottom: 20px;
}
.waaw-header h2 {
    font-size: 2.6em; font-weight: 900;
    color: #fef3c7; margin-bottom: 12px;
    letter-spacing: -0.5px; line-height: 1.15;
    text-shadow: 0 2px 16px rgba(251,191,36,0.2);
}
.waaw-header p {
    font-size: 1.1em; color: #cbd5e1;
    max-width: 720px; margin: 0 auto; line-height: 1.65;
}
.waaw-stats {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
    gap: 16px; margin-bottom: 18px;
}
.waaw-stat {
    background: rgba(255,255,255,0.06);
    border: 1px solid rgba(251,191,36,0.25);
    border-radius: 12px; padding: 20px 22px;
    text-align: center; backdrop-filter: blur(8px);
    transition: all 0.25s ease;
    text-decoration: none; color: inherit;
    position: relative; display: block;
}
.waaw-stat:hover {
    background: rgba(255,255,255,0.1);
    border-color: rgba(251,191,36,0.55);
    transform: translateY(-4px);
    box-shadow: 0 12px 32px rgba(0,0,0,0.2);
}
.waaw-stat .value {
    font-size: 2em; font-weight: 900; color: var(--amber-light);
    line-height: 1; margin-bottom: 6px;
    font-variant-numeric: tabular-nums;
    letter-spacing: -0.5px;
}
.waaw-stat .label {
    font-size: 0.82em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.5px;
    font-weight: 600; line-height: 1.35;
}
.waaw-stat .label em { font-style: italic; }
.waaw-stat-link {
    position: absolute; top: 10px; right: 12px;
    color: rgba(251,191,36,0.5); font-size: 0.9em;
    transition: all 0.2s;
}
.waaw-stat:hover .waaw-stat-link {
    color: var(--amber-light); transform: translate(2px, -2px);
}
.waaw-source {
    text-align: center; color: #94a3b8;
    font-size: 0.82em; margin-bottom: 36px; line-height: 1.6;
}
.waaw-source a { color: var(--amber-light); text-decoration: none;
    border-bottom: 1px dotted rgba(251,191,36,0.5); }
.waaw-source a:hover { color: #fde68a; }
.waaw-mechanism {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
    gap: 14px; margin: 0 0 36px;
    max-width: 1100px; margin-left: auto; margin-right: auto;
}
.waaw-mech-card {
    background: rgba(255,255,255,0.05);
    border: 1px solid rgba(251,191,36,0.2);
    border-radius: 12px; padding: 20px 18px;
    position: relative; transition: all 0.25s;
    opacity: 0; transform: translateY(16px);
    animation: waaw-mech-in 0.6s ease-out forwards;
}
.waaw-mech-card:nth-child(1) { animation-delay: 0.1s; }
.waaw-mech-card:nth-child(2) { animation-delay: 0.25s; }
.waaw-mech-card:nth-child(3) { animation-delay: 0.4s; }
.waaw-mech-card:nth-child(4) { animation-delay: 0.55s; }
@keyframes waaw-mech-in {
    to { opacity: 1; transform: translateY(0); }
}
.waaw-mech-card:hover {
    background: rgba(255,255,255,0.09);
    border-color: rgba(251,191,36,0.55);
    transform: translateY(-4px);
}
.waaw-mech-card .mech-num {
    position: absolute; top: 12px; right: 14px;
    font-size: 0.72em; font-weight: 900;
    color: rgba(251,191,36,0.4);
    font-family: 'SF Mono', Monaco, monospace;
    letter-spacing: 0.5px;
}
.waaw-mech-card .mech-icon {
    font-size: 1.8em; line-height: 1;
    display: block; margin-bottom: 12px;
}
.waaw-mech-card .mech-title {
    font-size: 1em; font-weight: 800; color: #fef3c7;
    margin-bottom: 8px; letter-spacing: 0.3px;
}
.waaw-mech-card .mech-body {
    font-size: 0.88em; color: #cbd5e1; line-height: 1.6;
}
.waaw-mech-card .mech-body strong { color: #fde68a; }
.waaw-body { max-width: 900px; margin: 0 auto 32px; }
.waaw-body p {
    color: #e2e8f0; font-size: 1.02em; line-height: 1.75;
    margin-bottom: 18px;
}
.waaw-body strong { color: #fef3c7; }
.waaw-body em { color: #fde68a; }
.waaw-attribution {
    max-width: 900px; margin: 0 auto 32px;
    font-size: 0.82em; color: #94a3b8; line-height: 1.7;
    border-left: 3px solid rgba(251,191,36,0.35);
    padding-left: 16px;
}
.waaw-attribution a { color: var(--amber-light); text-decoration: none; }
.waaw-attribution em { color: #cbd5e1; }
.waaw-ctas { display: flex; gap: 12px; flex-wrap: wrap; justify-content: center; }
.waaw-cta {
    display: inline-flex; align-items: center; gap: 8px;
    background: var(--amber-light); color: #78350f;
    padding: 13px 26px; border-radius: 10px; text-decoration: none;
    font-weight: 800; font-size: 0.95em; transition: all 0.2s;
}
.waaw-cta:hover { transform: translateY(-2px); box-shadow: 0 10px 28px rgba(251,191,36,0.4); }
.waaw-cta.ghost {
    background: rgba(255,255,255,0.08); color: #fde68a;
    border: 1px solid rgba(251,191,36,0.4);
}
.waaw-cta.ghost:hover { background: rgba(255,255,255,0.14); }

/* =========== pseuda CLI card =========== */
.cli-section {
    background:
        radial-gradient(circle at 15% 20%, rgba(6,182,212,0.14) 0%, transparent 50%),
        linear-gradient(135deg, var(--navy) 0%, #0c4a6e 60%, #155e75 100%);
    color: white; padding: 60px 32px;
    position: relative; overflow: hidden;
}
.cli-inner { max-width: 1200px; margin: 0 auto; position: relative; z-index: 1; }
.cli-head { margin-bottom: 32px; }
.cli-badges { display: flex; gap: 10px; align-items: center; margin-bottom: 14px; }
.cli-badge {
    display: inline-block; padding: 5px 14px; border-radius: 20px;
    background: rgba(16,185,129,0.18); border: 1px solid rgba(16,185,129,0.55);
    color: #6ee7b7; font-size: 0.75em; font-weight: 800; letter-spacing: 1.6px;
}
.cli-ver {
    display: inline-block; padding: 5px 14px; border-radius: 20px;
    background: rgba(6,182,212,0.15); border: 1px solid rgba(6,182,212,0.5);
    color: #67e8f9; font-size: 0.75em; font-weight: 800; letter-spacing: 1.2px;
    font-family: 'SF Mono', Monaco, monospace;
}
.cli-head h2 { font-size: 2.1em; font-weight: 900; color: #cffafe; margin-bottom: 10px; letter-spacing: -0.3px; }
.cli-h2-icon { font-size: 0.85em; margin-right: 6px; }
.cli-head p { color: #bae6fd; max-width: 780px; font-size: 1.02em; line-height: 1.7; }
.cli-head p strong { color: #e0f7fa; }
.cli-grid { display: grid; grid-template-columns: 1fr 1.2fr; gap: 28px; align-items: start; }
.cli-chips { display: flex; flex-wrap: wrap; gap: 10px; margin-bottom: 20px; }
.cli-chip {
    background: #0d1117; border: 1px solid rgba(6,182,212,0.4);
    color: #7dd3fc; padding: 8px 14px; border-radius: 8px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.82em;
}
.cli-list { list-style: none; margin-bottom: 22px; }
.cli-list li {
    color: #bae6fd; font-size: 0.92em; padding: 5px 0 5px 22px;
    position: relative; line-height: 1.55;
}
.cli-list li::before { content: '\\2192'; position: absolute; left: 0; color: var(--cyan-bright); font-weight: 700; }
.cli-list code {
    background: rgba(6,182,212,0.12); color: #67e8f9;
    padding: 1px 7px; border-radius: 5px;
    font-family: 'SF Mono', Monaco, monospace; font-size: 0.92em;
}
.cli-ctas { display: flex; gap: 12px; flex-wrap: wrap; }
.cli-cta {
    display: inline-flex; align-items: center; gap: 8px;
    background: linear-gradient(135deg, var(--cyan) 0%, var(--cyan-dark) 100%);
    color: white; padding: 12px 24px; border-radius: 10px;
    text-decoration: none; font-weight: 800; font-size: 0.92em;
    transition: all 0.2s; box-shadow: 0 8px 24px rgba(6,182,212,0.35);
}
.cli-cta:hover { transform: translateY(-2px); box-shadow: 0 12px 32px rgba(6,182,212,0.5); }
.cli-cta.ghost {
    background: rgba(255,255,255,0.08); color: #cffafe;
    border: 1px solid rgba(6,182,212,0.4); box-shadow: none;
}
.cli-terminal {
    background: #0d1117; border-radius: 14px; overflow: hidden;
    border: 1px solid rgba(6,182,212,0.35);
    box-shadow: 0 20px 60px rgba(0,0,0,0.45);
}
.cli-term-bar {
    display: flex; align-items: center; gap: 8px;
    background: #161b22; padding: 12px 16px;
    border-bottom: 1px solid rgba(255,255,255,0.06);
}
.dot { width: 12px; height: 12px; border-radius: 50%; }
.dot-r { background: #ff5f56; } .dot-y { background: #ffbd2e; } .dot-g { background: #27c93f; }
.cli-term-title { margin-left: 10px; color: #8b949e; font-size: 0.8em; font-family: 'SF Mono', Monaco, monospace; }
.cli-term-body { padding: 20px 22px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.88em; line-height: 2.0; }
.tl { color: #e6edf3; white-space: pre-wrap; word-break: break-all; }
.tp { color: var(--cyan-bright); font-weight: 700; margin-right: 8px; }
.tout { color: #8b949e; }
.tok { color: #3fb950; }
.cli-sra-note {
    margin-top: 26px; padding: 14px 20px; border-radius: 10px;
    background: rgba(6,182,212,0.1); border: 1px dashed rgba(6,182,212,0.45);
    color: #bae6fd; font-size: 0.92em; line-height: 1.6;
}
.cli-sra-note strong { color: #67e8f9; }

/* =========== Hero =========== */
.hero {
    background:
        radial-gradient(circle at 20% 25%, rgba(6,182,212,0.18) 0%, transparent 55%),
        radial-gradient(circle at 80% 75%, rgba(8,145,178,0.12) 0%, transparent 50%),
        linear-gradient(135deg, var(--navy) 0%, #0c4a6e 55%, #155e75 100%);
    color: white; padding: 80px 32px 60px; text-align: center;
    position: relative; overflow: hidden;
}
.hero::before {
    content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(255,255,255,0.08) 1px, transparent 1px);
    background-size: 40px 40px; opacity: 0.4; pointer-events: none;
}
.hero-inner { position: relative; max-width: 1000px; margin: 0 auto; z-index: 1; }
.hero h1 {
    font-size: 3.4em; font-weight: 900; color: var(--cyan-light); letter-spacing: 2px;
    margin-bottom: 10px; line-height: 1.05;
    text-shadow: 0 4px 24px rgba(6,182,212,0.45);
}
.hero .hero-sub { font-size: 1.15em; color: #cbd5e1; margin-bottom: 20px; font-weight: 400; max-width: 720px; margin-left: auto; margin-right: auto; }
.hero .hero-desc { font-size: 1.0em; color: var(--cyan-light); max-width: 820px; margin: 0 auto 32px; line-height: 1.65; }
.hero .hero-desc strong { color: #67e8f9; }
.hero-cta { display: inline-flex; gap: 12px; flex-wrap: wrap; justify-content: center; }
.btn-primary, .btn-secondary, .btn-geo {
    display: inline-flex; align-items: center; gap: 8px;
    padding: 14px 28px; border-radius: 10px; font-size: 1em; font-weight: 700;
    text-decoration: none; transition: all 0.15s;
    font-family: inherit; border: none; cursor: pointer;
}
.btn-primary { background: linear-gradient(135deg, var(--cyan) 0%, var(--cyan-dark) 100%); color: white; box-shadow: 0 8px 24px rgba(6,182,212,0.4); }
.btn-primary:hover { transform: translateY(-2px); box-shadow: 0 12px 32px rgba(6,182,212,0.55); }
.btn-secondary { background: rgba(255,255,255,0.08); color: white; border: 2px solid rgba(255,255,255,0.2); }
.btn-secondary:hover { background: rgba(255,255,255,0.15); border-color: rgba(255,255,255,0.35); }
.btn-geo { background: rgba(255,255,255,0.08); color: #cffafe; border: 2px solid rgba(6,182,212,0.45); }
.btn-geo:hover { background: rgba(6,182,212,0.18); border-color: rgba(6,182,212,0.7); }
.hero-tag {
    display: inline-block;
    margin-top: 20px;
    padding: 6px 18px;
    background: rgba(6,182,212,0.15);
    color: #67e8f9;
    border: 1px solid rgba(6,182,212,0.4);
    border-radius: 20px;
    font-size: 0.78em;
    font-weight: 700;
    letter-spacing: 0.8px;
    text-transform: uppercase;
    font-family: 'SF Mono', Monaco, monospace;
}

/* =========== Quote banner =========== */
.quote-banner {
    background:
        radial-gradient(circle at 30% 40%, rgba(6,182,212,0.10) 0%, transparent 55%),
        radial-gradient(circle at 70% 60%, rgba(59,130,246,0.06) 0%, transparent 50%),
        linear-gradient(135deg, #0a1628 0%, #1e293b 100%);
    color: white; padding: 56px 32px 44px; text-align: center;
    position: relative; overflow: hidden;
    border-top: 1px solid rgba(6,182,212,0.15);
    border-bottom: 1px solid rgba(6,182,212,0.15);
}
.quote-banner::before {
    content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(6,182,212,0.15) 1px, transparent 1px);
    background-size: 40px 40px; opacity: 0.25; pointer-events: none;
}
.quote-banner .quote-inner { position: relative; max-width: 900px; margin: 0 auto; z-index: 1; min-height: 150px; display: flex; flex-direction: column; justify-content: center; align-items: center; }
.quote-banner .quote-mark { font-size: 3.2em; line-height: 1; color: rgba(6,182,212,0.4); font-family: Georgia, serif; display: block; margin-bottom: -10px; }
.quote-banner .quote-text { font-size: 1.35em; font-style: italic; color: #f8fafc; line-height: 1.55; font-weight: 300; transition: opacity 0.6s ease, transform 0.6s ease; max-width: 780px; margin-bottom: 18px; }
.quote-banner .quote-author { font-size: 0.92em; color: var(--cyan-bright); font-weight: 700; letter-spacing: 1px; text-transform: uppercase; transition: opacity 0.6s ease, transform 0.6s ease; }
.quote-banner .quote-dots { position: relative; z-index: 1; display: flex; justify-content: center; gap: 6px; margin-top: 22px; flex-wrap: wrap; max-width: 600px; }
.quote-banner .quote-dot { width: 6px; height: 6px; border-radius: 50%; background: rgba(255,255,255,0.15); transition: all 0.3s ease; }
.quote-banner .quote-dot.active { background: var(--cyan); width: 20px; border-radius: 3px; }
.quote-banner.fading .quote-text, .quote-banner.fading .quote-author { opacity: 0; transform: translateY(-6px); }

/* =========== Stats strip =========== */
.stats-strip { background: linear-gradient(135deg, #0c4a6e 0%, #155e75 100%); padding: 40px 32px; border-bottom: 1px solid rgba(255,255,255,0.05); }
.stats-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 16px; max-width: 1400px; margin: 0 auto; }
.stat { text-align: center; padding: 16px 12px; border-radius: 12px; background: rgba(255,255,255,0.06); border: 1px solid rgba(255,255,255,0.1); transition: all 0.2s; }
.stat:hover { background: rgba(255,255,255,0.10); border-color: rgba(6,182,212,0.5); transform: translateY(-3px); }
.stat.qc-stat { border-color: rgba(16,185,129,0.3); background: rgba(16,185,129,0.08); }
.stat.qc-stat:hover { border-color: rgba(16,185,129,0.55); background: rgba(16,185,129,0.14); }
.stat.gcf-stat { border-color: rgba(139,92,246,0.3); background: rgba(139,92,246,0.08); }
.stat.gcf-stat:hover { border-color: rgba(139,92,246,0.55); background: rgba(139,92,246,0.14); }
.stat .num { font-size: 2em; font-weight: 800; color: #67e8f9; line-height: 1; display: block; margin-bottom: 6px; }
.stat.qc-stat .num { color: #6ee7b7; }
.stat.gcf-stat .num { color: #c4b5fd; }
.stat .lbl { font-size: 0.8em; color: #cbd5e1; text-transform: uppercase; letter-spacing: 0.6px; font-weight: 600; }

/* =========== Sections =========== */
.section { max-width: 1300px; margin: 0 auto; padding: 60px 32px; }
.section-title { font-size: 1.9em; color: var(--navy); font-weight: 800; margin-bottom: 8px; display: flex; align-items: center; gap: 12px; }
.section-sub { color: var(--muted); font-size: 1.02em; margin-bottom: 36px; max-width: 780px; }

.featured-section { max-width: 1300px; margin: 0 auto; padding: 40px 32px 0; }
.featured-grid { display: flex; flex-direction: column; gap: 20px; }
.featured-card {
    background: linear-gradient(135deg, #0c4a6e 0%, #155e75 60%, #082f49 100%);
    color: white; border-radius: 18px; padding: 32px 36px;
    display: flex; align-items: center; gap: 28px;
    box-shadow: 0 20px 60px rgba(12,74,110,0.35);
    position: relative; overflow: hidden;
    border: 1px solid rgba(6,182,212,0.25);
}
.featured-card.serotype-card {
    background: linear-gradient(135deg, #7c2d12 0%, #9a3412 55%, #431407 100%);
    border-color: rgba(249,115,22,0.3);
    box-shadow: 0 20px 60px rgba(124,45,18,0.35);
}
.featured-card::before {
    content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(6,182,212,0.18) 1px, transparent 1px);
    background-size: 32px 32px; opacity: 0.4; pointer-events: none;
}
.featured-card.serotype-card::before { background-image: radial-gradient(circle, rgba(249,115,22,0.2) 1px, transparent 1px); }
.featured-card .fc-icon { font-size: 4em; line-height: 1; position: relative; z-index: 1; flex-shrink: 0; filter: drop-shadow(0 4px 12px rgba(6,182,212,0.4)); }
.featured-card.serotype-card .fc-icon { filter: drop-shadow(0 4px 12px rgba(249,115,22,0.4)); }
.featured-card .fc-body { flex: 1; position: relative; z-index: 1; min-width: 0; }
.featured-card h3 { font-size: 1.5em; font-weight: 800; color: #7dd3fc; margin-bottom: 8px; letter-spacing: 0.3px; }
.featured-card.serotype-card h3 { color: #fdba74; }
.featured-card p { color: var(--cyan-light); font-size: 0.95em; line-height: 1.65; margin-bottom: 14px; }
.featured-card.serotype-card p { color: #fed7aa; }
.featured-card p strong { color: #f0f9ff; }
.featured-card.serotype-card p strong { color: #ffedd5; }
.featured-card .fc-stats { display: flex; flex-wrap: wrap; gap: 18px; font-size: 0.9em; color: #e0f2fe; }
.featured-card.serotype-card .fc-stats { color: #ffedd5; }
.featured-card .fc-stats > span { display: inline-flex; align-items: baseline; gap: 6px; }
.featured-card .fc-stats strong { color: #7dd3fc; font-size: 1.25em; font-weight: 800; font-family: 'SF Mono', Monaco, monospace; line-height: 1; }
.featured-card.serotype-card .fc-stats strong { color: #fb923c; }
.featured-card .fc-cta {
    position: relative; z-index: 1; background: linear-gradient(135deg, var(--cyan) 0%, var(--cyan-dark) 100%); color: white;
    padding: 14px 24px; border-radius: 12px; text-decoration: none;
    font-weight: 800; font-size: 0.95em; flex-shrink: 0;
    transition: all 0.2s; box-shadow: 0 8px 24px rgba(6,182,212,0.4);
    white-space: nowrap;
}
.featured-card.serotype-card .fc-cta { background: #fb923c; color: #431407; box-shadow: 0 8px 24px rgba(251,146,60,0.4); }
.featured-card .fc-cta:hover { transform: translateX(4px); box-shadow: 0 12px 32px rgba(6,182,212,0.6); }
.featured-card.serotype-card .fc-cta:hover { background: #f97316; box-shadow: 0 12px 32px rgba(251,146,60,0.6); }
@media (max-width: 800px) {
    .featured-card { flex-direction: column; text-align: center; padding: 28px 22px; }
    .featured-card .fc-icon { font-size: 3.5em; }
    .featured-card .fc-body p { max-width: 100%; }
    .featured-card .fc-stats { justify-content: center; }
    .featured-card .fc-cta { width: 100%; text-align: center; }
}

/* =========== Module cards =========== */
.module-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); gap: 20px; }
.module-card {
    display: flex; flex-direction: column; background: var(--card);
    border-radius: 14px; padding: 24px 22px 22px;
    text-decoration: none; color: inherit;
    border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    transition: all 0.22s; position: relative; overflow: hidden;
}
.module-card::before {
    content: ''; position: absolute; left: 0; top: 0; bottom: 0;
    width: 5px; background: var(--accent); transition: width 0.22s;
}
.module-card:hover { transform: translateY(-5px); box-shadow: 0 16px 40px rgba(0,0,0,0.1); border-color: var(--accent); }
.module-card:hover::before { width: 8px; }
.module-card .mc-top { display: flex; align-items: center; gap: 14px; margin-bottom: 14px; }
.module-card .mc-icon { font-size: 2.2em; line-height: 1; flex-shrink: 0; }
.module-card .mc-title { font-size: 1.25em; font-weight: 800; color: var(--navy); line-height: 1.2; }
.module-card .mc-sub { font-size: 0.82em; color: var(--muted); font-weight: 600; text-transform: uppercase; letter-spacing: 0.4px; margin-top: 2px; }
.module-card .mc-desc { font-size: 0.94em; color: #475569; line-height: 1.55; margin-bottom: 16px; flex-grow: 1; }
.module-card .mc-stat { display: flex; align-items: baseline; gap: 8px; padding-top: 14px; border-top: 1px solid var(--border); }
.module-card .mc-stat-num { font-size: 1.6em; font-weight: 800; color: var(--accent); line-height: 1; }
.module-card .mc-stat-lbl { font-size: 0.85em; color: var(--muted); font-weight: 600; }
.module-card .mc-arrow { margin-left: auto; color: var(--muted); font-size: 1.2em; transition: transform 0.2s, color 0.2s; }
.module-card:hover .mc-arrow { color: var(--accent); transform: translateX(4px); }

/* =========== How-to =========== */
.howto-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(240px, 1fr)); gap: 20px; margin-top: 12px; }
.howto-card { background: var(--card); border-radius: 14px; padding: 24px 22px; border: 1px solid var(--border); box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.howto-card .step { display: inline-block; background: var(--cyan); color: white; font-weight: 900; width: 32px; height: 32px; line-height: 32px; text-align: center; border-radius: 50%; font-size: 0.95em; margin-bottom: 12px; }
.howto-card h4 { color: var(--navy); margin-bottom: 6px; font-size: 1.05em; }
.howto-card p { font-size: 0.92em; color: var(--muted); line-height: 1.6; }
.howto-card code { background: #f1f5f9; padding: 2px 6px; border-radius: 4px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; color: #334155; }
.howto-card.atb-card { border: 1px solid rgba(6,182,212,0.45); background: linear-gradient(160deg, #ecfeff 0%, #ffffff 60%); }
.howto-card.atb-card .step { background: var(--cyan-dark); }
.howto-card.atb-card h4 { color: var(--cyan-deep); }
.howto-card.atb-card a { color: var(--cyan-dark); }

/* =========== ARGUS family strip =========== */
.argus-strip-section { background: linear-gradient(135deg, #0a1628 0%, #1e1b4b 100%); padding: 48px 32px 40px; color: white; position: relative; overflow: hidden; }
.argus-strip-section::before {
    content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(6,182,212,0.12) 1px, transparent 1px);
    background-size: 32px 32px; opacity: 0.4; pointer-events: none;
}
.argus-strip-inner { max-width: 1300px; margin: 0 auto; position: relative; z-index: 1; }
.argus-strip-head { display: flex; align-items: center; gap: 16px; margin-bottom: 22px; padding-bottom: 16px; border-bottom: 2px solid rgba(6,182,212,0.25); }
.argus-strip-head .eye { font-size: 2.4em; line-height: 1; filter: drop-shadow(0 0 14px rgba(6,182,212,0.6)); }
.argus-strip-head .txt h3 { color: #67e8f9; font-size: 1.5em; font-weight: 900; letter-spacing: 2px; margin-bottom: 2px; }
.argus-strip-head .txt p { color: #94a3b8; font-size: 0.85em; letter-spacing: 0.3px; }
.argus-mini-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(120px, 1fr)); gap: 10px; }
.argus-mini { background: rgba(255,255,255,0.05); border: 1px solid rgba(255,255,255,0.1); border-radius: 10px; padding: 12px 10px; text-decoration: none; color: inherit; display: flex; flex-direction: column; align-items: center; gap: 3px; transition: all 0.2s; text-align: center; cursor: default; }
a.argus-mini { cursor: pointer; }
.argus-mini:hover { background: rgba(255,255,255,0.09); border-color: var(--pc, #06b6d4); transform: translateY(-2px); }
.argus-mini.current { background: rgba(6,182,212,0.2); border-color: rgba(6,182,212,0.65); }
.argus-mini .am-emoji { font-size: 1.5em; line-height: 1; }
.argus-mini .am-name { font-weight: 900; font-size: 0.82em; letter-spacing: 0.8px; color: var(--pc, #67e8f9); }
.argus-mini .am-pathogen { font-size: 0.68em; color: #94a3b8; font-style: italic; }

/* =========== Cite =========== */
.cite-block { background: linear-gradient(135deg, #ecfeff 0%, #f0fdff 100%); border-left: 6px solid var(--cyan); border-radius: 12px; padding: 26px 30px; max-width: 900px; }
.cite-block h3 { color: var(--cyan-deep); font-size: 1.15em; margin-bottom: 12px; display: flex; align-items: center; gap: 10px; }
.cite-block p { color: #155e75; font-size: 0.95em; line-height: 1.7; margin-bottom: 10px; }
.cite-block code { background: rgba(255,255,255,0.7); padding: 3px 8px; border-radius: 4px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; }

/* ---- comprehensive footer (cyan reskin; gold ONLY for the ARGUS mention) ---- */
.argus-footer{background:var(--navy);color:#94a3b8;margin-top:40px;padding:0;text-align:left;font-size:0.88em;line-height:1.6;border-top:2px solid rgba(6,182,212,0.2);}
.sf-wrap{max-width:1180px;margin:0 auto;padding:0 32px;}
.sf-grid{display:grid;grid-template-columns:1.35fr 1fr 1.1fr 1fr;gap:32px;padding:46px 0 38px;}
.sf-logo{font-size:1.55em;font-weight:900;color:#06b6d4;letter-spacing:1.5px;margin-bottom:10px;}
.sf-fullname{color:#cbd5e1;font-weight:600;line-height:1.5;margin-bottom:12px;}
.sf-mission{color:#94a3b8;margin-bottom:12px;}
.sf-affil{color:#64748b;font-size:0.92em;margin-bottom:14px;}
.sf-star{display:inline-block;background:rgba(6,182,212,0.12);border:1px solid rgba(6,182,212,0.35);color:#67e8f9;padding:7px 14px;border-radius:8px;text-decoration:none;font-weight:700;font-size:0.9em;transition:background 0.15s;}
.sf-star:hover{background:rgba(6,182,212,0.25);}
.sf-argus{margin-top:12px;color:#d4af37;font-weight:700;font-size:0.92em;}
.sf-head{color:#67e8f9;font-weight:800;font-size:0.78em;text-transform:uppercase;letter-spacing:1.2px;margin-bottom:13px;padding-bottom:8px;border-bottom:1px solid rgba(6,182,212,0.2);}
.sf-col ul{list-style:none;margin:0;padding:0;}
.sf-col li{margin-bottom:9px;}
.sf-col a{color:#cbd5e1;text-decoration:none;font-weight:500;border-bottom:1px dotted rgba(203,213,225,0.3);transition:color 0.15s;}
.sf-col a:hover{color:#67e8f9;border-bottom-color:#67e8f9;}
.sf-emoji{display:inline-block;width:1.6em;text-align:center;}
.sf-note{color:#64748b;font-size:0.88em;margin-top:10px;}
.sf-band{background:rgba(255,255,255,0.03);border-top:1px solid rgba(6,182,212,0.12);padding:15px 0;}
.sf-band strong{color:#67e8f9;font-weight:800;}
.sf-band a{color:#67e8f9;text-decoration:none;font-weight:600;}
.sf-band a:hover{text-decoration:underline;}
.sf-bottom{border-top:1px solid rgba(6,182,212,0.15);margin-top:2px;padding:18px 0 26px;display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px 20px;align-items:baseline;}
.sf-legal{color:#64748b;font-size:0.9em;}
.sf-legal a{color:#94a3b8;text-decoration:none;}
.sf-legal a:hover{color:#67e8f9;}
@media (max-width:900px){.sf-grid{grid-template-columns:1fr 1fr;}}
@media (max-width:600px){.sf-grid{grid-template-columns:1fr;}.sf-bottom{flex-direction:column;text-align:center;}}
@media (max-width: 900px) {
    .argus-nav { flex-direction: column; align-items: flex-start; gap: 12px; }
    .argus-nav .brand-tagline { max-width: 100%; }
    .argus-nav .brand-emoji { font-size: 3.6em; }
    .argus-nav .brand-name { font-size: 2.2em; }
    .hero { padding: 60px 20px 40px; }
    .hero h1 { font-size: 2.4em; }
    .hero .hero-sub { font-size: 1.0em; }
    .section { padding: 40px 20px; }
    .featured-section { padding: 30px 20px 0; }
    .cli-grid { grid-template-columns: 1fr; }
    .sf-grid { grid-template-columns: 1fr 1fr; }
    .waaw-section { padding: 44px 20px; }
    .waaw-header h2 { font-size: 1.9em; }
    .cli-section { padding: 44px 20px; }
}
@media (max-width: 700px) {
    .argus-nav { padding: 14px 16px; }
    .section-title { font-size: 1.5em; }
    .quote-banner { padding: 40px 20px 32px; }
    .quote-banner .quote-text { font-size: 1.05em; }
    .quote-banner .quote-inner { min-height: 130px; }
    .sf-grid { grid-template-columns: 1fr; }
    .cli-term-body { font-size: 0.78em; }
}
"""
# =========================================================================
# HTML template -- tokens @@KEY@@ are replaced by build_html().
# Plain string (no f-string): JS/CSS braces need no escaping.
# =========================================================================
HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>PSEUDA &mdash; Pseudomonas aeruginosa Surveillance, Epidemiology &amp; Unified Data Atlas</title>
<meta name="description" content="A comprehensive genomic resource for Pseudomonas aeruginosa - MLST, PAST serotyping, AMR genes, virulence factors, and assembly QC across @@TOTAL_FMT@@ genomes.">
<style>
@@CSS@@
</style>
</head>
<body>

@@WAAW_RIBBON@@

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">\U0001F4A7</span>
        <span class="brand-text">
            <span class="brand-name">PSEUDA</span>
            <span class="brand-tagline">Pseudomonas aeruginosa Surveillance, Epidemiology &amp; Unified Data Atlas</span>
        </span>
    </a>
    <div class="links">
        <a href="index.html" class="active">Home</a>
        <a href="pages/mlst.html">MLST</a>
        <a href="pages/past.html">PAST</a>
        <a href="pages/master.html">MASTER</a>
        <a href="pages/amr.html">AMR</a>
        <a href="pages/vir.html">Virulence</a>
        <a href="pages/plasmid.html">Plasmids</a>
        <a href="trends.html">Trends</a>
        <a href="compare.html">Compare</a>
        <a href="geography.html">Geography</a>
        <a href="statistics.html">Statistics</a>
        <a href="lineages.html">Lineages</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="hero">
    <div class="hero-inner">
        <h1>PSEUDA</h1>
        <p class="hero-sub">Pseudomonas aeruginosa Surveillance, Epidemiology &amp; Unified Data Atlas</p>
        <p class="hero-desc">
            Typing, serotyping, gene content, assembly QC, and epidemiological metadata for
            <strong>@@TOTAL_FULL@@ public <em>P. aeruginosa</em> genomes</strong> &mdash;
            Pasteur MLST, O-antigen serotypes, AMR determinants, Type III/VI secretion effectors,
            CheckM-validated quality, plus <strong>country, source, host, and collection year</strong>.
            Filter. Verify. Download your accession list.
        </p>
        <div class="hero-cta">
            <a class="btn-primary" href="#modules">\U0001F9EC Explore Modules</a>
            <a class="btn-geo" href="geography.html">\U0001F30D Geography &amp; QC</a>
            <a class="btn-geo" href="@@PSEUDOSCOPE_GITHUB@@" target="_blank" rel="noopener">\u2699\uFE0F PseudoScope</a>
            <a class="btn-geo" href="@@PSEUDA_GITHUB@@" target="_blank" rel="noopener">\u2B50 Star on GitHub</a>
            <a class="btn-primary" href="downloads.html">\U0001F4E5 Download data</a>
        </div>
        <div style="margin-top: 18px;">
            <span class="hero-tag">@@VERSION@@ &middot; @@TOTAL_FULL@@ GENOMES &middot; @@MLST_TYPED@@ TYPED</span>
        </div>
    </div>
</header>

<!-- Rotating quote -->
<section class="quote-banner" id="quote-banner">
    <div class="quote-inner">
        <span class="quote-mark">"</span>
        <p class="quote-text" id="quote-text">Loading inspiration&#8230;</p>
        <p class="quote-author" id="quote-author"></p>
    </div>
    <div class="quote-dots" id="quote-dots"></div>
</section>

<section class="stats-strip">
    <div class="stats-grid">
@@STATS_CARDS@@
    </div>
    <div style="max-width:1400px;margin:20px auto 0;text-align:center;color:#bae6fd;font-size:0.82em;
                letter-spacing:0.3px;display:flex;flex-wrap:wrap;justify-content:center;gap:24px;">
        <span><strong style="color:#6ee7b7;">@@PCT_CHECKM@@%</strong> CheckM-validated (&ge;95/&le;5)</span>
        <span><strong style="color:#c4b5fd;">@@PCT_GCF@@%</strong> with RefSeq sibling</span>
        <span><strong style="color:#67e8f9;">@@PCT_COUNTRY@@%</strong> have country</span>
        <span><strong style="color:#67e8f9;">@@PCT_SOURCE@@%</strong> have isolation source</span>
        <span><strong style="color:#67e8f9;">@@PCT_YEAR@@%</strong> have collection year</span>
    </div>
    <div class="data-status-note" style="max-width:1300px;margin:24px auto 0;padding:18px 24px;background:rgba(255,255,255,0.96);border-left:5px solid #06b6d4;border-radius:10px;color:#155e75;font-size:0.94em;line-height:1.65;box-shadow:0 4px 16px rgba(0,0,0,0.15);">
        <strong style="color:#0891b2;font-weight:800;">\U0001F4CA Data status:</strong> All <strong>@@TOTAL_FULL@@</strong> genomes are indexed with full metadata
        (country, source, host, year, CheckM, BUSCO, GC%, N50). Typing modules (MLST, PAST, AMR, Virulence)
        are processed in batches &mdash; currently <strong>@@MLST_TYPED_FULL@@</strong> genomes typed for MLST and PAST,
        <strong>@@AMR_GENOMES_FULL@@</strong> for AMR and Virulence. Typing coverage will fill in progressively
        without any change to this site.
    </div>
</section>

<!-- Featured: Geography + Serotype -->
<section class="featured-section">
    <div class="featured-grid">

        <div class="featured-card">
            <div class="fc-icon">\U0001F30D</div>
            <div class="fc-body">
                <h3>Geography &amp; Assembly QC</h3>
                <p>
                    Every genome linked to its <strong>country</strong>,
                    <strong>isolation source</strong>, <strong>host</strong>, and
                    <strong>collection year</strong> @@YEAR_RANGE_HTML@@, plus
                    <strong>CheckM completeness/contamination</strong>, BUSCO scores,
                    N50, GC%, and sequencing platform &mdash; all filterable, all exportable.
                </p>
                <div class="fc-stats">
                    <span><strong>@@N_COUNTRIES@@</strong> countries</span>
                    <span><strong>@@N_SOURCES@@</strong> sources</span>
                    <span><strong>@@N_CHECKM@@</strong> CheckM-validated</span>
                </div>
            </div>
            <a class="fc-cta" href="geography.html">Explore &rarr;</a>
        </div>

        <div class="featured-card serotype-card">
            <div class="fc-icon">\U0001F3F7\uFE0F</div>
            <div class="fc-body">
                <h3>O-Antigen Serotypes</h3>
                <p>
                    <strong>O6</strong> and <strong>O11</strong> are the dominant
                    MDR-associated serotypes globally &mdash; together causing roughly half
                    of hospital-acquired <em>P. aeruginosa</em> infections. Both are
                    current targets of investigational O-polysaccharide conjugate vaccines.
                </p>
                <div class="fc-stats">
                    <span><strong>@@N_O6@@</strong> O6</span>
                    <span><strong>@@N_O11@@</strong> O11</span>
                    <span><strong>@@PCT_O6O11@@%</strong> combined</span>
                </div>
            </div>
            <a class="fc-cta" href="pages/past.html">Explore &rarr;</a>
        </div>

    </div>
</section>

@@WAAW_SECTION@@

<!-- Typing + QC modules -->
<section class="section" id="modules">
    <h2 class="section-title">\U0001F9EB Typing &amp; QC Modules</h2>
    <p class="section-sub">
        Three integrated typing and QC modules. Each page supports live search,
        multi-column filtering, row selection, and accession export. Every page
        carries the full assembly QC column set behind the &#9881;&#65039; Columns panel.
    </p>
    <div class="module-grid">
@@TYPING_CARDS@@
    </div>
</section>

<!-- Gene modules -->
<section class="section" style="background: linear-gradient(180deg, #f8fafc 0%, #ffffff 100%);">
    <h2 class="section-title">\U0001F48A Gene-Based Genome Retrieval</h2>
    <p class="section-sub">
        Search and retrieve genomes by antimicrobial resistance, virulence, or plasmid replicon content.
        Pick up to 5 genes per query, switch between Match ANY and Match ALL,
        and download the accession list directly. Only clinically meaningful gene families
        are exposed &mdash; variants collapse to family, cross-database duplicates counted once.
    </p>
    <div class="module-grid">
@@GENE_CARDS@@
    </div>
</section>

@@CLI_SECTION@@

<!-- How to use -->
<section class="section" style="background: #ffffff;">
    <h2 class="section-title">\U0001F680 How to Use PSEUDA</h2>
    <p class="section-sub">
        Four steps from query to genome download &mdash; no installation, no account, no limits.
    </p>
    <div class="howto-grid">
        <div class="howto-card">
            <span class="step">1</span>
            <h4>Browse a module</h4>
            <p>MLST for sequence types, PAST for O-antigen serotypes, AMR or Virulence for gene content, or <strong>Geography</strong> for metadata + QC exploration.</p>
        </div>
        <div class="howto-card">
            <span class="step">2</span>
            <h4>Combine filters</h4>
            <p>Stack filters: e.g. <code>ST235</code> + <code>O11</code> + <code>blaVIM</code> + <code>China</code>. Every page carries country, source, and CheckM alongside the typing data.</p>
        </div>
        <div class="howto-card">
            <span class="step">3</span>
            <h4>Export accessions</h4>
            <p>Click <strong>\U0001F9EC Accessions</strong> to download a plain-text list of matching genome accession IDs &mdash; one per line.</p>
        </div>
        <div class="howto-card">
            <span class="step">4</span>
            <h4>Download genomes</h4>
            <p>Feed the list to NCBI:
            <code>datasets download genome accession --inputfile list.txt</code> &mdash; that's it.</p>
        </div>
        <div class="howto-card atb-card">
            <span class="step">+</span>
            <h4>\U0001F4E6 Alternative: AllTheBacteria</h4>
            <p>Need uniformly processed assemblies? <a href="@@ATB_URL@@" target="_blank" rel="noopener"><strong>allthebacteria.org</strong></a>
            publishes bacterial assemblies processed with one identical pipeline &mdash; free under <strong>CC0</strong>.
            PSEUDA's accession lists map directly onto its release samples.
            <br><em>SRA run IDs land in the next release.</em></p>
        </div>
    </div>
</section>

<!-- ARGUS family -->
<section class="argus-strip-section">
    <div class="argus-strip-inner">
        <div class="argus-strip-head">
            <span class="eye">&#128065;&#65039;</span>
            <div class="txt">
                <h3>ARGUS</h3>
                <p>Antimicrobial Resistance Genomic Unified Surveillance &middot; one family, seven ESKAPE pathogens</p>
            </div>
        </div>
        <div class="argus-mini-grid">
@@ARGUS_STRIP@@
        </div>
    </div>
</section>

<!-- Cite -->
<section class="section" style="padding-top: 0;">
    <div class="cite-block">
        <h3>\U0001F4DA Please cite PSEUDA</h3>
        <p>
            If you use PSEUDA in your research, please cite the underlying pipeline:
        </p>
        <p>
            <strong>Pipeline:</strong> Beckley B. PseudoScope: a species-specific
            bioinformatics suite for rapid and accessible <em>Pseudomonas aeruginosa</em>
            genomic analysis. <em>GitHub</em> 2026.
            <a href="@@PSEUDOSCOPE_GITHUB@@" target="_blank" rel="noopener" style="color:#0891b2;">github.com/bbeckley-hub/pseudoscope</a>
        </p>
        <p>
            <strong>Metadata:</strong> BioSample records from the NCBI Assembly database &mdash;
            country, isolation source, host, and collection date attributes.
        </p>
        <p>
            <strong>MLST scheme:</strong> Pasteur MLST reference (<em>acsA, aroE, guaA,
            mutL, nuoD, ppsA, trpE</em>) from PubMLST. <strong>AMR &amp; virulence gene detection:</strong>
            AMRFinderPlus, ABRicate against CARD, ResFinder, NCBI_AMR, MEGARes, ARG-ANNOT, VFDB.
        </p>
    </div>
</section>

<footer class="argus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">PSEUDA</div>
        <div class="sf-fullname">Pseudomonas aeruginosa Surveillance, Epidemiology &amp; Unified Data Atlas</div>
        <p class="sf-mission">Publicly sequenced <em>Pseudomonas aeruginosa</em> genomes \u2014 MLST, AMR, virulence and plasmid typing layers, queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley \xb7 University of Ghana Medical School<br>Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/pseuda">\u2b50 Star the PSEUDA repo</a>
        <div class="sf-argus">Part of the ARGUS family of bacterial surveillance databases</div>
      </div>
      <div class="sf-col">
        <div class="sf-head">Tools &amp; Pipelines</div>
        <ul>
          <li><a href="https://github.com/bbeckley-hub/pseudoscope">PseudoScope</a> \u2014 HPC typing pipeline</li>
          <li><a href="https://github.com/bbeckley-hub/argus-cli">ARGUS-CLI</a> \u2014 ESKAPEE-wide accessions</li>
          <li><a href="https://github.com/bbeckley-hub/acinetoscope">AcinetoScope</a> \u2014 <em>A. baumannii</em> typing</li>
          <li><a href="https://github.com/bbeckley-hub/staphscope-typing-tool">StaphScope</a> \u2014 <em>S. aureus</em> typing</li>
          <li><a href="https://github.com/bbeckley-hub/EcoliTyper">EcoliTyper</a> \u2014 <em>E. coli</em> typing</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Data Sources &amp; Schema</div>
        <ul>
          <li><a href="https://pubmlst.org/organisms/pseudomonas-aeruginosa">PubMLST</a> \u2014 Pasteur MLST scheme</li>
          <li><a href="https://www.ncbi.nlm.nih.gov/genbank/">NCBI GenBank/RefSeq</a> \u2014 assemblies &amp; metadata</li>
          <li>PseudoScope \u2014 ST calls &amp; confidence</li>
          <li><a href="https://github.com/bbeckley-hub/argus-data">argus-data</a> \u2014 data bundle</li>
          <li><a href="https://github.com/bbeckley-hub/argus-code">argus-code</a> \u2014 pipeline &amp; site generators</li>
        </ul>
      </div>
      <div class="sf-col">
        <div class="sf-head">Cite &amp; Contact</div>
        <ul>
          <li><a href="mailto:brownbeckley94@gmail.com">brownbeckley94@gmail.com</a></li>
          <li><a href="https://github.com/bbeckley-hub/pseuda/issues">Report an issue</a></li>
          <li><a href="manual.html">CLI manual</a> \xb7 <a href="about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> \u2014 The authors wish to acknowledge the University of Ghana for providing the computing resource for this work. Typing was performed on the <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> \u2014 PSEUDA is an independent, unfunded project, developed and maintained by a single author.</div>
    <div class="sf-bottom">
      <span class="sf-legal">\xa9 2026 Brown Beckley \xb7 <a href="https://github.com/bbeckley-hub/pseuda/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Updated <span id="generated-at"></span></span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script>
(function() {
    var QUOTES = @@QUOTES_JSON@@;
    var ROTATE_MS = 10000;
    var banner   = document.getElementById('quote-banner');
    var textEl   = document.getElementById('quote-text');
    var authorEl = document.getElementById('quote-author');
    var dotsEl   = document.getElementById('quote-dots');
    if (banner && textEl && authorEl && dotsEl && QUOTES.length) {
        var idx = Math.floor(Math.random() * QUOTES.length);
        dotsEl.innerHTML = QUOTES.map(function() { return '<span class="quote-dot"></span>'; }).join('');
        var dots = dotsEl.querySelectorAll('.quote-dot');
        function show(i) {
            var q = QUOTES[i];
            textEl.textContent = q.text;
            authorEl.textContent = '- ' + q.author;
            dots.forEach(function(d, k) { d.classList.toggle('active', k === i); });
        }
        function rotate() {
            banner.classList.add('fading');
            setTimeout(function() {
                idx = (idx + 1) % QUOTES.length;
                show(idx);
                banner.classList.remove('fading');
            }, 600);
        }
        show(idx);
        setInterval(rotate, ROTATE_MS);
    }
})();

(function() {
    var ribbon = document.getElementById('waaw-ribbon');
    if (!ribbon) return;
    var KEY = 'pseuda_waaw_dismissed_@@WAAW_YEAR@@';
    try {
        if (localStorage.getItem(KEY) === '1') { ribbon.classList.add('hidden'); return; }
    } catch (e) {}
    var btn = document.getElementById('waaw-close');
    if (btn) btn.addEventListener('click', function() {
        ribbon.classList.add('hidden');
        try { localStorage.setItem(KEY, '1'); } catch (e) {}
    });
})();

(function() {
    var els = document.querySelectorAll('[data-target]');
    if (!els.length) return;
    var reduced = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
    function render(el, val) {
        var d = parseInt(el.getAttribute('data-decimals') || '0', 10);
        var pre = el.getAttribute('data-prefix') || '';
        var suf = el.getAttribute('data-suffix') || '';
        el.textContent = pre + val.toFixed(d) + suf;
    }
    function animate(el) {
        var target = parseFloat(el.getAttribute('data-target'));
        if (reduced || isNaN(target)) { render(el, isNaN(target) ? 0 : target); return; }
        var t0 = null, DUR = 1400;
        function step(ts) {
            if (t0 === null) t0 = ts;
            var p = Math.min((ts - t0) / DUR, 1);
            var eased = 1 - Math.pow(1 - p, 3);
            render(el, target * eased);
            if (p < 1) requestAnimationFrame(step); else render(el, target);
        }
        requestAnimationFrame(step);
    }
    if ('IntersectionObserver' in window) {
        var io = new IntersectionObserver(function(entries) {
            entries.forEach(function(en) {
                if (en.isIntersecting) { animate(en.target); io.unobserve(en.target); }
            });
        }, { threshold: 0.4 });
        els.forEach(function(el) { io.observe(el); });
    } else {
        els.forEach(function(el) { render(el, parseFloat(el.getAttribute('data-target')) || 0); });
    }
})();
</script>

</body>
</html>"""


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------
ENHANCEMENT_CSS = r'''
.stat.sra-stat { border-color: rgba(6,182,212,.35); background: rgba(6,182,212,.08); }
.stat.sra-stat .num { color: #67e8f9; }
.raw-reads-section { background: linear-gradient(180deg,#ecfeff 0%,#f8fafc 100%); }
.raw-reads-section .read-card { border-top: 4px solid var(--cyan); }
.raw-guide { margin-top: 22px; padding: 22px 26px; background: #fff; border-left: 5px solid var(--cyan); border-radius: 12px; color: #155e75; box-shadow: 0 2px 8px rgba(0,0,0,.04); }
.raw-guide h3 { color: var(--cyan-deep); margin-bottom: 10px; }
.raw-guide ol { margin-left: 22px; line-height: 1.8; }
.raw-guide p { margin-top: 12px; color: var(--muted); font-size: .92em; }
.cli-section.pseuda-cli-deck { background: linear-gradient(135deg,#ecfeff 0%,#f8fafc 55%,#e0f2fe 100%); color: var(--navy); border-top: 1px solid rgba(6,182,212,.25); border-bottom: 1px solid rgba(6,182,212,.25); }
.cli-deck-head { margin-bottom: 26px; }
.cli-deck-badges { display: flex; gap: 10px; align-items: center; margin-bottom: 14px; }
.cli-deck-head h2 { color: var(--navy); font-size: 2.1em; margin-bottom: 10px; }
.cli-deck-head p { color: #475569; max-width: 820px; line-height: 1.7; }
.cli-install-grid { display: grid; grid-template-columns: repeat(auto-fit,minmax(220px,1fr)); gap: 14px; margin-bottom: 24px; }
.cli-install-tile { background: #fff; border: 1px solid var(--border); border-radius: 12px; padding: 16px 18px; box-shadow: 0 4px 14px rgba(0,0,0,.05); }
.cli-install-tile span { display: block; color: var(--cyan-deep); font-size: .76em; font-weight: 800; text-transform: uppercase; letter-spacing: 1px; margin-bottom: 8px; }
.cli-install-tile code { display: block; color: #0f172a; font-size: .82em; white-space: normal; word-break: break-all; }
.cli-install-tile small { display: block; color: var(--muted); margin-top: 7px; }
.cli-deck-grid { display: grid; grid-template-columns: 1fr 1.2fr; gap: 24px; align-items: start; }
.cli-feature-list { background: rgba(255,255,255,.75); border: 1px solid var(--border); border-radius: 12px; padding: 20px 22px; }
.cli-feature-list h3 { color: var(--cyan-deep); margin-bottom: 10px; }
.cli-feature-list ul { margin-left: 20px; color: #475569; line-height: 1.8; }
.cli-release-note { margin-top: 18px; color: var(--muted); font-size: .84em; }
@media (max-width: 800px) { .cli-deck-grid { grid-template-columns: 1fr; } }

.cli-install-tabs { display: flex; gap: 8px; margin-bottom: 12px; flex-wrap: wrap; }
.cli-install-tab { padding: 9px 18px; border: 2px solid var(--border); border-radius: 9px; background: #fff; color: var(--muted); font-weight: 800; cursor: pointer; font-family: inherit; }
.cli-install-tab[aria-selected="true"] { background: var(--navy); color: #67e8f9; border-color: var(--cyan); box-shadow: 0 4px 14px rgba(6,182,212,.25); }
.cli-install-panels { margin-bottom: 24px; }
.cli-install-panel { display: flex; align-items: center; gap: 12px; background: #0d1117; border: 1px solid rgba(6,182,212,.35); border-radius: 12px; padding: 14px 16px; }
.cli-install-panel[hidden] { display: none; }
.cli-install-panel code { color: #7dd3fc; flex: 1; word-break: break-all; }
.cli-copy-btn { background: var(--cyan); color: #fff; border: none; border-radius: 8px; padding: 8px 14px; font-weight: 800; cursor: pointer; font-family: inherit; }
.cli-copy-btn:hover { background: var(--cyan-dark); transform: translateY(-1px); }
.pseuda-cli-deck .cli-cta.ghost { background: var(--navy); color: #cffafe; border: 1px solid var(--cyan); }
.pseuda-cli-deck .cli-cta.ghost:hover { background: #155e75; color: #fff; border-color: #67e8f9; }
.pseuda-terminal { background: #010409; border: 1px solid rgba(6,182,212,.45); box-shadow: 0 20px 60px rgba(0,0,0,.45); }
.pseuda-terminal .cli-term-bar { background: #161b22; }
.pseuda-terminal .cli-term-body { background: #010409; color: #e6edf3; min-height: 190px; }
#cli-copy-command { margin-left: auto; }
.cli-demo-controls { display: flex; gap: 8px; flex-wrap: wrap; padding: 12px 16px; background: #161b22; border-bottom: 1px solid rgba(255,255,255,.08); }
.cli-demo-btn { background: #0d1117; color: #7dd3fc; border: 1px solid rgba(6,182,212,.35); border-radius: 8px; padding: 7px 12px; cursor: pointer; font-family: inherit; font-weight: 700; }
.cli-demo-btn[aria-pressed="true"] { background: var(--cyan); color: #fff; border-color: var(--cyan); }
.cli-demo-btn:hover { border-color: var(--cyan); transform: translateY(-1px); }

.cli-section.pseuda-cli-deck .cli-badge { background: #065f46; color: #ffffff; border-color: #34d399; }
.cli-section.pseuda-cli-deck .cli-ver { background: #0a1628; color: #a5f3fc; border-color: #06b6d4; }

'''


def build_raw_reads_section(stats):
    sra_n = f"{stats.get('sra_with_reads', 0):,}"
    sra_pct = f"{stats.get('sra_pct', 0.0):.1f}"
    return f'''
<section class="section raw-reads-section" id="raw-reads">
    <h2 class="section-title">📥 Raw reads & consistent assemblies</h2>
    <p class="section-sub">
        <strong>{sra_n} genomes ({sra_pct}%)</strong> have SRA run IDs for raw-read retrieval.
        Export runs from any module, then choose a browser guide or a command-line downloader.
    </p>
    <div class="howto-grid">
        <div class="howto-card read-card">
            <span class="step">1</span>
            <h4>Export SRA runs</h4>
            <p>Enable <strong>SRA run</strong> in ⚙ Columns, then export TSV, CSV or JSON.
            Each SRR/ERR/DRR accession identifies one raw-read run.</p>
        </div>
        <div class="howto-card read-card">
            <span class="step">2</span>
            <h4>SRA Explorer — no tools</h4>
            <p>Open <a href="https://sra-explorer.info/" target="_blank" rel="noopener">SRA Explorer</a>,
            paste run IDs, choose <strong>Add to collection</strong>, then copy
            <strong>Bash script for downloading FastQ</strong> and run it in your terminal.</p>
        </div>
        <div class="howto-card read-card">
            <span class="step">3</span>
            <h4>fastq-dl / SRA Toolkit</h4>
            <p>Use <code>fastq-dl --accession SRR... --provider sra --outdir fastqs</code>,
            or NCBI <code>prefetch</code> + <code>fasterq-dump</code> for the official workflow.</p>
        </div>
        <div class="howto-card atb-card">
            <span class="step">4</span>
            <h4>AllTheBacteria — consistent assemblies</h4>
            <p>Need one consistent pipeline instead of raw FASTQ?
            <a href="{ATB_URL}" target="_blank" rel="noopener">AllTheBacteria</a>
            provides uniformly processed <strong>assemblies (FASTA)</strong>, metadata and
            raw-read provenance under CC0. It is an assembly alternative, not a raw-read mirror.</p>
        </div>
    </div>
    <div class="raw-guide">
        <h3>🧭 SRA Explorer quick guide</h3>
        <ol>
            <li>Export SRA run IDs from a PSEUDA module.</li>
            <li>Open SRA Explorer and paste the run accessions.</li>
            <li>Select <strong>Add to collection</strong>.</li>
            <li>Copy <strong>Bash script for downloading FastQ</strong> and run it in your terminal.</li>
        </ol>
        <p>BioProject exports can include other organisms; BioSample and run exports are more precise.</p>
    </div>
</section>'''


def build_cli_section_v3():
    return f'''
<section class="cli-section pseuda-cli-deck" id="cli">
    <div class="cli-inner">
        <div class="cli-deck-head">
            <div class="cli-deck-badges">
                <span class="cli-badge">LIVE</span>
                <span class="cli-ver">{CLI_VERSION}</span>
            </div>
            <h2>⚡ PSEUDA-CLI — your queries, in the terminal</h2>
            <p>The same P. aeruginosa filters and exports, ready for scripts and pipelines.
            PSEUDA-CLI v0.1.0 is live with Pip, Conda and Docker installation options.</p>
        </div>
        <div class="cli-install-tabs" role="tablist" aria-label="PSEUDA-CLI installation method">
            <button type="button" class="cli-install-tab" data-cli-tab="pip" aria-selected="true">Pip</button>
            <button type="button" class="cli-install-tab" data-cli-tab="conda" aria-selected="false">Conda</button>
            <button type="button" class="cli-install-tab" data-cli-tab="docker" aria-selected="false">Docker</button>
        </div>
        <div class="cli-install-panels">
            <div class="cli-install-panel" data-cli-panel="pip" role="tabpanel">
                <code>pip install pseuda-cli==0.1.0</code>
                <button type="button" class="cli-copy-btn" data-copy="pip install pseuda-cli==0.1.0">Copy</button>
            </div>
            <div class="cli-install-panel" data-cli-panel="conda" role="tabpanel" hidden>
                <code>conda install -c bioconda pseuda-cli=0.1.0</code>
                <button type="button" class="cli-copy-btn" data-copy="conda install -c bioconda pseuda-cli=0.1.0">Copy</button>
            </div>
            <div class="cli-install-panel" data-cli-panel="docker" role="tabpanel" hidden>
                <code>docker run --rm -it bbeckleyhub/pseuda-cli:0.1.0 bash</code>
                <button type="button" class="cli-copy-btn" data-copy="docker run --rm -it bbeckleyhub/pseuda-cli:0.1.0 bash">Copy</button>
            </div>
        </div>
        <div class="cli-deck-grid">
            <div class="cli-feature-list">
                <h3>One command, every export</h3>
                <ul>
                    <li>Filter by ST, O-serotype, country, source or gene content</li>
                    <li>Export accessions, TSV, CSV, JSON and SRA runs</li>
                    <li>Pass results directly to NCBI Datasets or fastq-dl</li>
                </ul>
            </div>
            <div class="cli-terminal pseuda-terminal">
                <div class="cli-term-bar">
                    <span class="dot dot-r"></span><span class="dot dot-y"></span><span class="dot dot-g"></span>
                    <span class="cli-term-title">PSEUDA CLI · interactive demo</span>
                    <button type="button" class="cli-copy-btn" id="cli-copy-command" data-copy="pseuda --st 235 --source blood -o st235_blood.txt">Copy command</button>
                </div>
                <div class="cli-demo-controls" aria-label="Terminal demos">
                    <button type="button" class="cli-demo-btn" data-demo="st" aria-pressed="true">ST + source</button>
                    <button type="button" class="cli-demo-btn" data-demo="sra" aria-pressed="false">O-serotype + SRA</button>
                    <button type="button" class="cli-demo-btn" data-demo="fastq" aria-pressed="false">FASTQ download</button>
                </div>
                <div class="cli-term-body" id="cli-demo-output">
                    <div class="tl"><span class="tp">$</span> pseuda --st 235 --source blood -o st235_blood.txt</div>
                    <div class="tl tok"># demo command loaded — copy and run it in your terminal</div>
                    <div class="tl"><span class="tp">$</span> _</div>
                </div>
            </div>
        </div>
        <p class="cli-release-note">PSEUDA-CLI v0.1.0 · Pip, Conda and Docker.</p>
        <div class="cli-ctas">
            <a class="cli-cta" href="manual.html">📖 CLI Manual</a>
            <a class="cli-cta ghost" href="{PSEUDA_GITHUB}" target="_blank" rel="noopener">⭐ PSEUDA on GitHub</a>
        </div>
    </div>
</section>
<script>
(function () {{
    const tabs = document.querySelectorAll('[data-cli-tab]');
    const panels = document.querySelectorAll('[data-cli-panel]');
    tabs.forEach(tab => tab.addEventListener('click', () => {{
        const target = tab.dataset.cliTab;
        tabs.forEach(t => t.setAttribute('aria-selected', String(t === tab)));
        panels.forEach(p => {{ p.hidden = p.dataset.cliPanel !== target; }});
    }}));
    document.querySelectorAll('[data-copy]').forEach(btn => {{
        btn.addEventListener('click', async () => {{
            const text = btn.dataset.copy;
            try {{
                if (navigator.clipboard && window.isSecureContext) {{
                    await navigator.clipboard.writeText(text);
                }} else {{
                    const ta = document.createElement('textarea');
                    ta.value = text;
                    ta.style.position = 'fixed';
                    ta.style.opacity = '0';
                    document.body.appendChild(ta);
                    ta.select();
                    document.execCommand('copy');
                    ta.remove();
                }}
                btn.textContent = 'Copied!';
                setTimeout(() => {{ btn.textContent = 'Copy'; }}, 1200);
            }} catch (e) {{
                btn.textContent = 'Copy failed';
                setTimeout(() => {{ btn.textContent = 'Copy'; }}, 1200);
            }}
        }});
    }});
}})();
</script>
<script>
(function () {{
    const demos = {{
        st: {{
            command: 'pseuda --st 235 --source blood -o st235_blood.txt',
            note: '# ST + source demo loaded — copy and run it in your terminal'
        }},
        sra: {{
            command: 'pseuda --oserotype O11 --format sra -o o11_runs.txt',
            note: '# SRA export demo loaded — copy and run it in your terminal'
        }},
        fastq: {{
            command: 'fastq-dl --accession DRR003276 --provider sra --outdir fastqs',
            note: '# FASTQ download demo loaded — copy and run it in your terminal'
        }}
    }};
    const output = document.getElementById('cli-demo-output');
    const copyButton = document.getElementById('cli-copy-command');
    function showDemo(name) {{
        const demo = demos[name];
        if (!demo || !output) return;
        output.innerHTML = '<div class="tl"><span class="tp">$</span> ' + demo.command + '</div>' +
            '<div class="tl tok">' + demo.note + '</div>' +
            '<div class="tl"><span class="tp">$</span> _</div>';
        if (copyButton) copyButton.dataset.copy = demo.command;
        document.querySelectorAll('[data-demo]').forEach(btn => {{
            btn.setAttribute('aria-pressed', String(btn.dataset.demo === name));
        }});
    }}
    document.querySelectorAll('[data-demo]').forEach(btn => {{
        btn.addEventListener('click', () => showDemo(btn.dataset.demo));
    }});
    showDemo('st');
}})();
</script>'''


CHRISTMAS_ENABLED = True
CHRISTMAS_CSS = r'''
.pseuda-xmas-ribbon { background: linear-gradient(90deg,#065f46,#0e7490,#065f46); background-size: 200% 100%; animation: pseuda-xmas-sweep 8s ease-in-out infinite; color: #fff; padding: 11px 32px; display: flex; align-items: center; gap: 14px; font-size: .88em; position: relative; z-index: 99; border-bottom: 2px solid #34d399; }
.pseuda-xmas-ribbon.hidden { display: none; }
.pseuda-xmas-ribbon-text { flex: 1; font-weight: 700; color: #ecfeff; transition: opacity .35s ease; }
.pseuda-xmas-close { background: transparent; border: none; color: #d1fae5; font-size: 1.6em; line-height: 1; cursor: pointer; padding: 0 4px; }
.pseuda-xmas-close:hover { color: #fff; }
.pseuda-xmas-decor { position: absolute; inset: 0; overflow: hidden; pointer-events: none; z-index: 0; }
.pseuda-xmas-flake { position: absolute; top: -24px; color: #fff; animation-name: pseuda-xmas-fall; animation-timing-function: linear; animation-iteration-count: infinite; }
@keyframes pseuda-xmas-sweep { 0%,100% { background-position: 0% 50%; } 50% { background-position: 100% 50%; } }
@keyframes pseuda-xmas-fall { 0% { transform: translate3d(0,-10px,0); opacity: 0; } 10% { opacity: .8; } 100% { transform: translate3d(40px,700px,0); opacity: 0; } }
@media (max-width: 700px) { .pseuda-xmas-ribbon { padding: 9px 16px; font-size: .8em; } }

.pseuda-xmas-santa { position: absolute; top: 18px; left: -140px; font-size: 2.2em; white-space: nowrap; animation: pseuda-xmas-sleigh 24s linear infinite; filter: drop-shadow(0 4px 8px rgba(0,0,0,.35)); }
.pseuda-xmas-santa span { display: inline-block; animation: pseuda-xmas-bob 1.4s ease-in-out infinite; }
@keyframes pseuda-xmas-sleigh { from { left: -140px; } to { left: 100%; } }
@keyframes pseuda-xmas-bob { 0%,100% { transform: translateY(0) rotate(-2deg); } 50% { transform: translateY(-7px) rotate(2deg); } }
@media (prefers-reduced-motion: reduce) { .pseuda-xmas-santa { display: none; } }
@media (prefers-reduced-motion: reduce) { .pseuda-xmas-ribbon, .pseuda-xmas-flake { animation: none !important; } .pseuda-xmas-decor { display: none; } .pseuda-xmas-ribbon-text { transition: none; } }
'''
CHRISTMAS_RIBBON = '''
<div class="pseuda-xmas-ribbon" id="pseuda-xmas-ribbon">
    <span aria-hidden="true">🎄</span>
    <span class="pseuda-xmas-ribbon-text" id="pseuda-xmas-wish">Merry Christmas from PSEUDA! 💧🎄</span>
    <button class="pseuda-xmas-close" id="pseuda-xmas-close" aria-label="Dismiss Christmas banner" title="Dismiss">×</button>
</div>'''
CHRISTMAS_DECOR = '''
<div class="pseuda-xmas-decor" aria-hidden="true"><div class="pseuda-xmas-snow" id="pseuda-xmas-snow"></div><div class="pseuda-xmas-santa"><span>🛷🎅</span></div></div>'''
CHRISTMAS_SCRIPT = r'''<script>
(function () {
    const reduced = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
    const ribbon = document.getElementById('pseuda-xmas-ribbon');
    const close = document.getElementById('pseuda-xmas-close');
    const wish = document.getElementById('pseuda-xmas-wish');
    const KEY = 'pseuda_xmas_dismissed';
    if (ribbon && close) {
        try { if (localStorage.getItem(KEY) === '1') ribbon.classList.add('hidden'); } catch (e) {}
        close.addEventListener('click', () => {
            ribbon.classList.add('hidden');
            try { localStorage.setItem(KEY, '1'); } catch (e) {}
        });
    }
    const wishes = [
        'Merry Christmas from PSEUDA! 💧🎄',
        'Happy holidays from the ARGUS family! 🎁',
        'Merry Christmas from SAURUS! 🦖',
        'Warm wishes to every surveillance scientist! ✨'
    ];
    if (wish && !reduced) {
        let i = 0;
        setInterval(() => {
            i = (i + 1) % wishes.length;
            wish.style.opacity = '0';
            setTimeout(() => { wish.textContent = wishes[i]; wish.style.opacity = '1'; }, 350);
        }, 6000);
    }
    const snow = document.getElementById('pseuda-xmas-snow');
    if (snow && !reduced) {
        for (let i = 0; i < 18; i++) {
            const flake = document.createElement('span');
            flake.className = 'pseuda-xmas-flake';
            flake.textContent = i % 3 === 0 ? '❄' : '•';
            flake.style.left = (Math.random() * 100) + '%';
            flake.style.fontSize = (8 + Math.random() * 12) + 'px';
            flake.style.animationDuration = (7 + Math.random() * 8) + 's';
            flake.style.animationDelay = (-Math.random() * 12) + 's';
            snow.appendChild(flake);
        }
    }
})();
</script>'''


def apply_christmas_layer(html):
    if not CHRISTMAS_ENABLED or 'id="pseuda-xmas-ribbon"' in html:
        return html
    html = html.replace('</style>', CHRISTMAS_CSS + '\n</style>', 1)
    html = html.replace('</nav>', '</nav>\n' + CHRISTMAS_RIBBON, 1)
    html = html.replace('<header class="hero">', '<header class="hero">\n' + CHRISTMAS_DECOR, 1)
    html = html.replace('</body>', CHRISTMAS_SCRIPT + '\n</body>', 1)
    return html


def enhance_index_html(html, stats):
    if 'id="raw-reads"' in html:
        return html
    cli_marker = '<section class="cli-section" id="cli">'
    if html.count(cli_marker) != 1:
        raise SystemExit("Index enhancement: CLI section marker not found")
    raw = build_raw_reads_section(stats)
    html = html.replace(cli_marker, raw + '\n\n' + cli_marker, 1)
    start = html.index(cli_marker)
    end = html.index('</section>', start) + len('</section>')
    html = html[:start] + build_cli_section_v3() + html[end:]

    hero_marker = 'Filter. Verify. Download your accession list.'
    if html.count(hero_marker) != 1:
        raise SystemExit("Index enhancement: hero marker not found")
    sra_n = f"{stats.get('sra_with_reads', 0):,}"
    html = html.replace(
        hero_marker,
        'Filter. Verify. Download your accession list — or use <strong>' + sra_n +
        ' genomes with SRA run IDs</strong> for raw-read retrieval.',
        1,
    )
    html = html.replace('</style>', ENHANCEMENT_CSS + '\n</style>', 1)
    html = apply_christmas_layer(html)

    problems = []
    if '@@' in html:
        problems.append('unreplaced token')
    if html.count('<div') != html.count('</div>'):
        problems.append('div mismatch')
    if html.count('class="active"') != 1:
        problems.append('nav active count changed')
    if html.count('#d4af37') != 1:
        problems.append('gold count changed')
    if 'dc2626' in html or 'rgba(220,38,38' in html:
        problems.append('forbidden red present')
    if 'datetime' in html:
        problems.append('datetime leaked')
    if html.count('id="cli"') != 1 or html.count('id="raw-reads"') != 1:
        problems.append('section count mismatch')
    if CHRISTMAS_ENABLED and html.count('id="pseuda-xmas-ribbon"') != 1:
        problems.append('Christmas ribbon missing')
    if problems:
        raise SystemExit('Index enhancement gate failed: ' + '; '.join(problems))
    return html

def fmt(n):
    if n is None:
        return "&#8212;"
    if n >= 1_000_000:
        return "%.1fM" % (n / 1_000_000)
    if n >= 1_000:
        return "{:,}".format(n)
    return str(n)


def build_module_cards(modules, stats):
    cards = []
    for m in modules:
        stat_val = fmt(stats.get(m["stat_key"], 0))
        cards.append(
            '<a class="module-card" href="%s" style="--accent: %s;">'
            '<div class="mc-top">'
            '<span class="mc-icon">%s</span>'
            '<div>'
            '<div class="mc-title">%s</div>'
            '<div class="mc-sub">%s</div>'
            '</div>'
            '</div>'
            '<div class="mc-desc">%s</div>'
            '<div class="mc-stat">'
            '<span class="mc-stat-num">%s</span>'
            '<span class="mc-stat-lbl">%s</span>'
            '<span class="mc-arrow">&rarr;</span>'
            '</div>'
            '</a>' % (m["href"], m["accent"], m["icon"], m["title"],
                      m["subtitle"], m["desc"], stat_val, m["stat_label"])
        )
    return chr(10).join(cards)


def build_html(stats, out_path):
    total = stats["total"]
    if stats.get("year_min") and stats.get("year_max"):
        year_range_html = "(%d&ndash;%d)" % (stats["year_min"], stats["year_max"])
    else:
        year_range_html = ""

    waaw_ribbon, waaw_section = build_waaw_content(fmt(total))

    hero_stats = [
        (fmt(total), "Genomes", ""),
        (fmt(stats.get("countries", 0)), "Countries", ""),
        (fmt(stats.get("sources", 0)), "Source Categories", ""),
        (fmt(stats.get("unique_sts", 0)), "MLST STs", ""),
        (fmt(stats.get("unique_otypes", 0)), "O-Serotypes", ""),
        (fmt(stats.get("amr_genes", 0)), "AMR Gene Families", ""),
        (fmt(stats.get("vir_genes", 0)), "Virulence Families", ""),
        (fmt(stats.get("checkm_pass", 0)), "CheckM-validated", "qc-stat"),
        (fmt(stats.get("gcf_count", 0)), "With RefSeq", "gcf-stat"),
        ("%s&ndash;%s" % (stats.get("year_min"), stats.get("year_max"))
         if stats.get("year_min") else "&#8212;", "Collection Years", ""),
    ]
    stats_cards = "".join(
        '<div class="stat %s">'
        '<span class="num">%s</span><span class="lbl">%s</span></div>' % (cls, n, lbl)
        for n, lbl, cls in hero_stats
    )

    tokens = {
        "CSS": CSS,
        "WAAW_RIBBON": waaw_ribbon,
        "WAAW_SECTION": waaw_section,
        "CLI_SECTION": build_cli_section(),
        "STATS_CARDS": stats_cards,
        "TYPING_CARDS": build_module_cards(TYPING_MODULES, stats),
        "GENE_CARDS": build_module_cards(GENE_MODULES, stats),
        "ARGUS_STRIP": build_argus_strip(),
        "QUOTES_JSON": json.dumps(SCIENCE_QUOTES, ensure_ascii=True),
        "TOTAL_FMT": fmt(total),
        "TOTAL_FULL": "{:,}".format(total),
        "MLST_TYPED": "{:,}".format(stats.get("mlst_typed", 0)),
        "MLST_TYPED_FULL": "{:,}".format(stats.get("mlst_typed", 0)),
        "AMR_GENOMES_FULL": "{:,}".format(stats.get("amr_genomes", 0)),
        "PCT_CHECKM": "%.1f" % stats.get("checkm_pass_pct", 0.0),
        "PCT_GCF": "%.1f" % stats.get("gcf_pct", 0.0),
        "PCT_COUNTRY": "%.0f" % stats.get("country_pct", 0.0),
        "PCT_SOURCE": "%.0f" % stats.get("source_pct", 0.0),
        "PCT_YEAR": "%.0f" % stats.get("year_pct", 0.0),
        "N_COUNTRIES": fmt(stats.get("countries", 0)),
        "N_SOURCES": fmt(stats.get("sources", 0)),
        "N_CHECKM": fmt(stats.get("checkm_pass", 0)),
        "N_O6": fmt(stats.get("o6_count", 0)),
        "N_O11": fmt(stats.get("o11_count", 0)),
        "PCT_O6O11": "%.1f" % stats.get("o6_o11_pct", 0.0),
        "YEAR_RANGE_HTML": year_range_html,
        "VERSION": VERSION,
        "WAAW_YEAR": str(WAAW_YEAR),
        "PSEUDA_GITHUB": PSEUDA_GITHUB,
        "PSEUDOSCOPE_GITHUB": PSEUDOSCOPE_GITHUB,
        "ATB_URL": ATB_URL,
    }

    html = HTML_TEMPLATE
    for key, val in tokens.items():
        html = html.replace("@@" + key + "@@", val)

    # ---------------- gate battery ----------------
    problems = []
    if "@@" in html:
        problems.append("unreplaced @@ token leaked")
    if html.count("<div") != html.count("</div>"):
        problems.append("div mismatch: %d open vs %d close"
                        % (html.count("<div"), html.count("</div>")))
    if html.count("#d4af37") != 1:
        problems.append("gold count %d != 1" % html.count("#d4af37"))
    if "dc2626" in html:
        problems.append("forbidden red dc2626 present")
    if "rgba(220,38,38" in html:
        problems.append("forbidden red rgba(220,38,38) present")
    if "datetime" in html:
        problems.append("datetime leaked into output")
    if html.count('class="active"') != 1:
        problems.append("nav active count %d != 1" % html.count('class="active"'))
    if WAAW_ENABLED:
        if 'id="waaw"' not in html or 'id="waaw-ribbon"' not in html:
            problems.append("WAAW section/ribbon missing")
    else:
        if 'id="waaw"' in html:
            problems.append("WAAW present while disabled")
    if "allthebacteria.org" not in html:
        problems.append("AllTheBacteria reference missing")
    if "Assemblies also available via" in html:
        problems.append("removed cite/footer ATB sentence regressed")
    if html.count('id="generated-at"') != 1:
        problems.append("generated-at count != 1")
    if 'id="cli"' not in html:
        problems.append("CLI section missing")
    if problems:
        for p in problems:
            print("GATE FAIL: " + p, file=sys.stderr)
        raise SystemExit("build_html gate battery failed")

    html = enhance_index_html(html, stats)
    out_path.write_text(html, encoding="utf-8")
    return out_path


def main():
    ap = argparse.ArgumentParser(description="Generate the PSEUDA landing page (index.html)")
    ap.add_argument("--dir", default=".", help="Directory with merged TSVs")
    ap.add_argument("-o", "--output", default="index.html", help="Output HTML path")
    args = ap.parse_args()

    _ROOT = Path(__file__).resolve().parent.parent
    merged = Path(args.dir).resolve() if args.dir != "." else (_ROOT / "merged")
    out_path = Path(args.output) if Path(args.output).is_absolute() else (_ROOT / "docs" / args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("PSEUDA LANDING PAGE GENERATOR " + VERSION)
    print("=" * 60)

    stats = collect_stats(merged)

    print()
    print("   Total genomes:      %s" % "{:,}".format(stats["total"]))
    print("   Countries:          %s (%.1f%%)" % ("{:,}".format(stats.get("countries", 0)), stats.get("country_pct", 0.0)))
    print("   Sources:            %s (%.1f%%)" % ("{:,}".format(stats.get("sources", 0)), stats.get("source_pct", 0.0)))
    yr = stats.get("year_min")
    if yr:
        print("   Year range:         %d-%d (%.1f%%)" % (stats["year_min"], stats["year_max"], stats.get("year_pct", 0.0)))
    print("   CheckM pass:        %s (%.1f%%)  unassessed %s" % ("{:,}".format(stats.get("checkm_pass", 0)), stats.get("checkm_pass_pct", 0.0), "{:,}".format(stats.get("checkm_unassessed", 0))))
    print("   With RefSeq (GCF):  %s (%.1f%%)" % ("{:,}".format(stats.get("gcf_count", 0)), stats.get("gcf_pct", 0.0)))
    print("   MLST typed:         %s (%s assigned)" % ("{:,}".format(stats.get("mlst_typed", 0)), "{:,}".format(stats.get("mlst_assigned", 0))))
    print("   Unique STs:         %s" % "{:,}".format(stats.get("unique_sts", 0)))
    print("   PAST typed:         %s (%s assigned)" % ("{:,}".format(stats.get("past_typed", 0)), "{:,}".format(stats.get("past_assigned", 0))))
    print("   Unique O-types:     %s" % "{:,}".format(stats.get("unique_otypes", 0)))
    print("   O6 + O11:           %s (%.1f%% of assigned)" % ("{:,}".format(stats.get("o6_count", 0) + stats.get("o11_count", 0)), stats.get("o6_o11_pct", 0.0)))
    print("   AMR gene families:  %s (%s genomes)" % ("{:,}".format(stats.get("amr_genes", 0)), "{:,}".format(stats.get("amr_genomes", 0))))
    print("   Virulence families: %s (%s genomes)" % ("{:,}".format(stats.get("vir_genes", 0)), "{:,}".format(stats.get("vir_genomes", 0))))
    print("   Plasmid replicons:  %s (%s genomes)" % ("{:,}".format(stats.get("plasmid_genes", 0)), "{:,}".format(stats.get("plasmid_genomes", 0))))

    print()
    print("Building HTML...")
    build_html(stats, out_path)
    print("OK -- written: %s (%.0f KB)" % (out_path, out_path.stat().st_size / 1024))


if __name__ == "__main__":
    main()
