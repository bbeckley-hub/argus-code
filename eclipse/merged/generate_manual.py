#!/usr/bin/env python3
"""
generate_manual.py — Build the ECLIPSE CLI Manual page (cli.html).

Documents the released `eclipse` command-line interface (v0.1.0):
  * standalone, for the E. coli community
  * installed via pip / uv / pipx / Docker
  * data bundle: ECLIPSE data v1.0.0 (431,592 genomes)

The CLI is live on PyPI (eclipse-cli) and Docker Hub
(bbeckleyhub/eclipse-cli). Data is refreshed via `eclipse init`.

House style: violet chrome + brand/nav/footer in the canonical
generate_mlst.py / generate_lineages.py pattern; client-side #generated-at
stamp — NO datetime.now() in output.

Reads:   generate_mlst.py (same dir, optional) for the canonical NAV
Writes:  ../docs/cli.html

Author: Brown Beckley <brownbeckley94@gmail.com>
"""

import argparse
import importlib.util
import re
from pathlib import Path


# =========================================================================
# CLI metadata (mirrors the eclipse CLI — update in sync)
# =========================================================================
CLI_VERSION = "0.1.0"
DATA_VERSION = "1.0.0"
CLI_AUTHOR = "Brown Beckley"
CLI_AFFILIATION = "University of Ghana Medical School, Accra, Ghana"

# ---- page accents (ECLIPSE house violet) ----
PAGE_ACCENT = "#7c3aed"
PAGE_ACCENT_D = "#5b21b6"
GOLD = "#d4af37"

# ---- headline numbers (real ECLIPSE data — update in sync with the site) ----
N_GENOMES = 431592
N_ST_TYPED = 52620       # unique ST-typed after dedup
N_SEROTYPES = 2826       # unique O:H serotype values
TOP_CLONE = "ST131"
TOP_CLONE_N = 4650
TOP_CLONE_PCT = 8.8

MODULE_TITLE = "CLI Manual"

REPO_URL = "https://github.com/bbeckley-hub/eclipse-cli"
REPO_ISSUES = "https://github.com/bbeckley-hub/eclipse-cli/issues"
PYPI_URL = "https://pypi.org/project/eclipse-cli/"
DOCKER_URL = "https://hub.docker.com/r/bbeckleyhub/eclipse-cli"
DATA_RELEASE_URL = "https://github.com/bbeckley-hub/argus-data/releases/tag/eclipse-data-v1.0.0"
DATA_SHA256 = "3ddaf55860f5c4bde86cb503e8572ac9c4f34a31195d2870e0dda1967dc79e5e"


# =========================================================================
# EXAMPLE CATEGORIES — the master example gallery (real ECLIPSE numbers)
# Every flag name and every count below is verified against data v1.0.0.
# =========================================================================
EXAMPLE_CATEGORIES = [
    {
        "id": "counting",
        "icon": "&#x1F4CA;",
        "title": "Counting Genomes",
        "desc": "--count prints only the row count and exits — no banner noise, no exports. The fastest way to size a query.",
        "examples": [
            {
                "title": "ST131 globally",
                "desc": "The pandemic extraintestinal pathogenic E. coli clone.",
                "cmd": "eclipse --st 131 --count",
                "note": "Returns 4,650 genomes (8.8% of the ST-typed dataset).",
            },
            {
                "title": "Phylogroup B2",
                "desc": "The phylogroup behind most extraintestinal pathogenic lineages.",
                "cmd": "eclipse --phylogroup B2 --count",
                "note": "Returns 12,400 genomes.",
            },
            {
                "title": "Serotype O25:H4",
                "desc": "The canonical ST131 serotype, though not exclusive to ST131.",
                "cmd": "eclipse --serotype O25:H4 --count",
                "note": "Returns 3,888 genomes.",
            },
            {
                "title": "Genomes from Ghana",
                "desc": "African surveillance coverage.",
                "cmd": "eclipse --country Ghana --count",
                "note": "Returns 543 genomes. The African data gap in action.",
            },
            {
                "title": "Acquired carbapenemases",
                "desc": "Any genome carrying KPC, NDM, VIM, IMP, or an OXA-48-like enzyme.",
                "cmd": "eclipse --crab --count",
                "note": "Returns 234 genomes.",
            },
        ],
    },
    {
        "id": "export",
        "icon": "&#x1F4E4;",
        "title": "Exporting Accessions",
        "desc": "Every query exports a clean accession list. Combine formats in one command to get metadata tables and lists side by side.",
        "examples": [
            {
                "title": "Plain-text accession list",
                "desc": "One accession per line — the format NCBI datasets and every downstream pipeline consume.",
                "cmd": "eclipse --st 131 -o st131.txt",
                "note": "Writes 4,650 accessions (POSIX trailing newline — wc -l equals 4,650).",
            },
            {
                "title": "Metadata table AND accession list together",
                "desc": "One command, two files.",
                "cmd": "eclipse --st 131 --format tsv,accession -o st131_results",
                "note": "Produces st131_results.tsv (4,651 lines incl. header) and st131_results.txt (4,650 accessions).",
            },
            {
                "title": "Three formats at once",
                "desc": "TSV + JSON + accession list — one command, three files.",
                "cmd": "eclipse --st 131 --format tsv,json,accession -o st131_all",
            },
        ],
    },
    {
        "id": "biosample",
        "icon": "&#x1F4E5;",
        "title": "BioSample and BioProject",
        "desc": "Export BioSample and BioProject identifiers for sample-level metadata or study-level tracking — deduplicated across the selection.",
        "examples": [
            {
                "title": "BioSample identifiers for ST131",
                "desc": "One line per BioSample, deduplicated.",
                "cmd": "eclipse --st 131 --format biosample -o st131_bs",
                "note": "Writes st131_bs_biosamples.txt.",
            },
            {
                "title": "BioProject identifiers",
                "desc": "One line per submission — useful for bulk study downloads.",
                "cmd": "eclipse --st 131 --format bioproject -o st131_bp",
                "note": "Writes st131_bp_bioprojects.txt.",
            },
            {
                "title": "Both at once",
                "desc": "BioSample + BioProject for the same selection.",
                "cmd": "eclipse --st 131 --format biosample,bioproject -o st131_meta",
            },
        ],
    },
    {
        "id": "genotype",
        "icon": "&#x1F9EC;",
        "title": "Genotype Queries",
        "desc": "Filter by gene content across the AMR, VFDB, plasmid, and mutation layers. Match ALL genes (default) or ANY with --any.",
        "examples": [
            {
                "title": "Extended-spectrum beta-lactamases",
                "desc": "Match ANY — blaCTX-M-15 OR blaTEM-1.",
                "cmd": "eclipse --amr blaCTX-M-15,blaTEM-1 --any --count",
                "note": "Returns 1,042 genomes (union). Default AND would require both.",
            },
            {
                "title": "ST131 with blaCTX-M-15",
                "desc": "The classic ESBL gene on ST131.",
                "cmd": "eclipse --st 131 --amr blaCTX-M-15 --count",
            },
            {
                "title": "Virulence gene aap",
                "desc": "aap (dispersin) — one of the curated VFDB families in the E. coli catalogue.",
                "cmd": "eclipse --vir aap --count",
                "note": "Returns 141 genomes.",
            },
            {
                "title": "Plasmid replicon filter",
                "desc": "IncFIA-family replicons. Prefix matches family members via the '(' boundary.",
                "cmd": "eclipse --plasmid IncFIA --count",
                "note": "Returns 651 genomes. IncFIB is a wider family — 1,109 genomes.",
            },
        ],
    },
    {
        "id": "metadata",
        "icon": "&#x1F30D;",
        "title": "Metadata Queries",
        "desc": "Combine genotype with country, region, source, host, and year.",
        "examples": [
            {
                "title": "ST131 in the United States",
                "desc": "The dominant USA clone.",
                "cmd": "eclipse --st 131 --country \"United States\" --count",
            },
            {
                "title": "Blood isolates from Africa",
                "desc": "Region + source combined with AND.",
                "cmd": "eclipse --region Africa --source blood --count",
                "note": "Returns 660 genomes.",
            },
            {
                "title": "Human-host isolates",
                "desc": "Host species filter.",
                "cmd": "eclipse --host \"Homo sapiens\" --count",
                "note": "Returns 194,550 genomes.",
            },
        ],
    },
    {
        "id": "quality",
        "icon": "&#x2699;&#xFE0F;",
        "title": "Quality Filters",
        "desc": "Filter by assembly quality, CheckM completeness, and contamination.",
        "examples": [
            {
                "title": "Complete genomes only",
                "desc": "assembly_level == 'Complete Genome'.",
                "cmd": "eclipse --complete-only --count",
                "note": "Returns 8,454 genomes.",
            },
            {
                "title": "High-completeness assemblies",
                "desc": "CheckM completeness ≥ 95%.",
                "cmd": "eclipse --min-completeness 95 --count",
                "note": "Returns 53,684 genomes.",
            },
            {
                "title": "Complete and clean",
                "desc": "Complete Genome AND CheckM contamination ≤ 2%.",
                "cmd": "eclipse --complete-only --max-contamination 2 --count",
                "note": "Returns 5,273 genomes.",
            },
        ],
    },
    {
        "id": "diagnostics",
        "icon": "&#x1F41E;",
        "title": "Diagnostics",
        "desc": "When a query returns 0 genomes, --debug shows exactly where the count dropped.",
        "examples": [
            {
                "title": "Debug an impossible genotype",
                "desc": "ST131 is O25:H4 — it is never serotype O157:H7. The debug trail shows which filter empties the result.",
                "cmd": "eclipse --st 131 --serotype \"O157:H7\" --debug --count",
                "note": "Shows the exact step where the count drops to 0.",
            },
            {
                "title": "Quiet mode for pipelines",
                "desc": "Suppresses banner and footer — clean stdout for scripting.",
                "cmd": "eclipse --st 131 -q | head -5",
                "note": "Exits silently when piped — no BrokenPipeError.",
            },
        ],
    },
    {
        "id": "lineages",
        "icon": "&#x1F3F7;&#xFE0F;",
        "title": "Lineage Signatures",
        "desc": "Use --lineage to apply a curated genotype shortcut in one flag. Override any component by passing the specific flag yourself.",
        "examples": [
            {
                "title": "ST131 in Japan",
                "desc": "ST131 signature, restricted to Japan.",
                "cmd": "eclipse --lineage ST131 --country Japan --count",
            },
            {
                "title": "ST131-H30 (fimH30)",
                "desc": "The pandemic subclone: ST131 + fimH30.",
                "cmd": "eclipse --lineage ST131-H30 --count",
            },
            {
                "title": "List available signatures",
                "desc": "An unknown lineage prints the full list of options and exits 1.",
                "cmd": "eclipse --lineage XYZ",
                "note": "Shows all 13 shortcuts.",
            },
        ],
    },
]


# =========================================================================
# LINEAGE SIGNATURES — the 13 shortcuts shipped in the CLI.
# Each card shows the exact CLI expansion, so what you read is what runs.
# =========================================================================
LINEAGES = [
    {"name": "ST131",     "color": "#7c3aed", "sig": "--st 131"},
    {"name": "ST131-H30", "color": "#a78bfa", "sig": "--st 131 --fimh 30"},
    {"name": "ST73",      "color": "#0ea5e9", "sig": "--st 73"},
    {"name": "ST95",      "color": "#0d9488", "sig": "--st 95"},
    {"name": "ST69",      "color": "#f59e0b", "sig": "--st 69"},
    {"name": "ST10",      "color": "#64748b", "sig": "--st 10"},
    {"name": "ST405",     "color": "#0891b2", "sig": "--st 405"},
    {"name": "ST648",     "color": "#7e22ce", "sig": "--st 648"},
    {"name": "ST410",     "color": "#dc2626", "sig": "--st 410"},
    {"name": "ST38",      "color": "#65a30d", "sig": "--st 38"},
    {"name": "ST12",      "color": "#84cc16", "sig": "--st 12"},
    {"name": "ST127",     "color": "#db2777", "sig": "--st 127"},
    {"name": "ST1193",    "color": "#ec4899", "sig": "--st 1193"},
]


# =========================================================================
# CORE FLAGS — reference table. Every flag name matches `eclipse --help`.
# =========================================================================
FLAGS = [
    {"group": "Typing filters", "items": [
        {"flag": "--st",           "desc": "MLST Sequence Type",                         "ex": "--st 131  or  --st ST131"},
        {"flag": "--fumc",         "desc": "CHTyper FumC allele type",                   "ex": "--fumc 11  or  --fumc fumC11"},
        {"flag": "--fimh",         "desc": "CHTyper FimH allele type",                   "ex": "--fimh 30  or  --fimh fimH30"},
        {"flag": "--serotype",     "desc": "Full O:H serotype, O only, or H only",       "ex": "--serotype O25:H4  or  O157  or  H4"},
        {"flag": "--o-type",       "desc": "O antigen only",                             "ex": "--o-type O25"},
        {"flag": "--h-type",       "desc": "H flagellin only",                           "ex": "--h-type H4"},
        {"flag": "--phylogroup",   "desc": "Clermont phylogroup (A / B1 / B2 / D / E / F)", "ex": "--phylogroup B2"},
        {"flag": "--has-st",       "desc": "Only genomes with an MLST ST assigned",      "ex": "--has-st"},
        {"flag": "--has-serotype", "desc": "Only genomes with a serotype assigned",      "ex": "--has-serotype"},
        {"flag": "--has-chtyper",  "desc": "Only genomes with a CHTyper FumC/FimH result", "ex": "--has-chtyper"},
    ]},
    {"group": "Gene content", "items": [
        {"flag": "--amr",      "desc": "AMR gene(s), comma-separated (AMRFinderPlus)",   "ex": "--amr blaCTX-M-15,tetA"},
        {"flag": "--vir",      "desc": "VFDB virulence gene(s), comma-separated",        "ex": "--vir aap"},
        {"flag": "--plasmid",  "desc": "Plasmid replicon(s), comma-separated",           "ex": "--plasmid IncFIB,IncFIA"},
        {"flag": "--mutation", "desc": "Point mutation(s), comma-separated",             "ex": "--mutation gyrA_S83L"},
        {"flag": "--any",      "desc": "Match ANY gene in a flag (default: ALL)",        "ex": "--amr blaCTX-M-15,blaTEM-1 --any"},
        {"flag": "--crab",     "desc": "Acquired carbapenemase filter (KPC, NDM, VIM, IMP, OXA-48-like)", "ex": "--crab"},
    ]},
    {"group": "Epidemiological metadata", "items": [
        {"flag": "--country", "desc": "Country of origin (searches country and country_raw)", "ex": "--country USA  or  --country China"},
        {"flag": "--region",  "desc": "Region or continent",                             "ex": "--region Africa"},
        {"flag": "--source",  "desc": "Isolation source",                                "ex": "--source blood"},
        {"flag": "--host",    "desc": "Host species",                                    "ex": "--host \"Homo sapiens\""},
        {"flag": "--year",    "desc": "Collection year or range",                        "ex": "--year 2019  or  2015-2023"},
    ]},
    {"group": "Quality filters", "items": [
        {"flag": "--complete-only",      "desc": "Only Complete Genome assemblies",      "ex": "--complete-only"},
        {"flag": "--min-completeness",   "desc": "Minimum CheckM completeness (%)",      "ex": "--min-completeness 95"},
        {"flag": "--max-contamination",  "desc": "Maximum CheckM contamination (%)",     "ex": "--max-contamination 2"},
    ]},
    {"group": "Boolean exclusions", "items": [
        {"flag": "--not-st",         "desc": "Exclude MLST ST match",                    "ex": "--not-st 131"},
        {"flag": "--not-serotype",   "desc": "Exclude serotype match",                   "ex": "--not-serotype O25:H4"},
        {"flag": "--not-phylogroup", "desc": "Exclude phylogroup match",                 "ex": "--not-phylogroup B2"},
        {"flag": "--not-country",    "desc": "Exclude country match",                    "ex": "--not-country China"},
        {"flag": "--not-amr",        "desc": "Exclude AMR gene(s)",                      "ex": "--not-amr blaNDM"},
        {"flag": "--not-crab",       "desc": "Exclude carbapenemase producers",          "ex": "--not-crab"},
        {"flag": "(all fields)",     "desc": "Every filter has a --not- twin. Comma = OR within a flag.", "ex": "--not-st 131,ST73"},
    ]},
    {"group": "Output", "items": [
        {"flag": "--format, -f", "desc": "One or more formats: accession, tsv, csv, json, biosample, bioproject", "ex": "--format tsv,accession"},
        {"flag": "-o, --output", "desc": "Output base path (extension added per format)", "ex": "-o st131_results"},
        {"flag": "--count",      "desc": "Print count only and exit",                    "ex": "--count"},
        {"flag": "-q, --quiet",  "desc": "Suppress banner and footer (for scripting)",   "ex": "-q"},
        {"flag": "--debug",      "desc": "Show row counts after each filter",            "ex": "--debug"},
    ]},
    {"group": "Shortcuts and diagnostics", "items": [
        {"flag": "--lineage",   "desc": "Pre-defined lineage shortcut (13 total, see the grid below)", "ex": "--lineage ST131  or  ST131-H30"},
        {"flag": "--config",    "desc": "JSON config file for reproducible queries",     "ex": "--config query.json"},
        {"flag": "--data-dir",  "desc": "Override the data directory",                   "ex": "--data-dir /scratch/eclipse"},
        {"flag": "--list",      "desc": "List unique values for a field and exit",       "ex": "--list st  or  --list serotype"},
        {"flag": "--examples",  "desc": "Show the example gallery",                      "ex": "--examples"},
        {"flag": "--about",     "desc": "Author, affiliation, citations, and links",     "ex": "--about"},
        {"flag": "--version",   "desc": "Show CLI version and data version",             "ex": "--version"},
    ]},
]


# ---------------------------------------------------------------------------
# Small HTML helpers
# ---------------------------------------------------------------------------
def esc(s):
    return (str(s)
            .replace("&", "&amp;")
            .replace("<", "&lt;")
            .replace(">", "&gt;")
            .replace('"', "&quot;"))


def code_block(cmd, comment=None):
    inner = ('<span class="prompt">$ </span><span class="cmd">' + esc(cmd) + '</span>')
    if comment:
        inner += '\n<span class="comment"># ' + esc(comment) + '</span>'
    return (
        '<div class="code-block">'
        '<button class="copy-btn" onclick="copyCode(this)">&#x1F4CB; Copy</button>'
        '<pre><code>' + inner + '</code></pre>'
        '</div>'
    )


def build_toc():
    sections = [
        ("quickstart",    "&#x1F680;  Quick Start"),
        ("install",       "&#x1F4E6;  Installation"),
        ("first-query",   "&#x1F3AF;  Your First Query"),
        ("flags",         "&#x1F9FE;  Core Flags"),
        ("lineages",      "&#x1F3F7;&#xFE0F;  Lineage Signatures"),
        ("examples",      "&#x1F4DA;  Example Queries"),
        ("multi-format",  "&#x1F4E4;  Multi-Format Output"),
        ("config",        "&#x1F501;  Reproducible Configs"),
        ("pipeline",      "&#x2699;&#xFE0F;  Pipeline Integration"),
        ("diagnostics",   "&#x1F41E;  Troubleshooting"),
        ("cli-commands",  "&#x1F4BB;  CLI Commands"),
        ("support",       "&#x2B50;  Support the Project"),
    ]
    out = ['<nav class="toc"><div class="toc-title">On This Page</div><ul>']
    for anchor, label in sections:
        out.append('<li><a class="section-h" href="#' + anchor + '">' + label + '</a></li>')
    out.append("</ul></nav>")
    return "".join(out)


def build_flags_tables():
    out = []
    for grp in FLAGS:
        out.append('<div class="flag-group-title">' + grp["group"] + '</div>')
        out.append(
            '<table class="flag-table">'
            '<thead><tr><th>Flag</th><th>Description</th><th>Example</th></tr></thead>'
            '<tbody>'
        )
        for item in grp["items"]:
            out.append(
                '<tr>'
                '<td><code>' + item["flag"] + '</code></td>'
                '<td>' + item["desc"] + '</td>'
                '<td class="flag-ex"><code>' + esc(item["ex"]) + '</code></td>'
                '</tr>'
            )
        out.append('</tbody></table>')
    return "".join(out)


def build_lineage_grid():
    out = ['<div class="lineage-grid">']
    for l in LINEAGES:
        out.append(
            '<div class="lineage-card" style="--lc: ' + l["color"] + ';">'
            '<div class="lc-name">' + l["name"] + '</div>'
            '<div class="lc-sig">eclipse ' + esc(l["sig"]) + '</div>'
            '</div>'
        )
    out.append('</div>')
    return "".join(out)


def build_example_sections():
    out = []
    for cat in EXAMPLE_CATEGORIES:
        items = []
        for ex in cat["examples"]:
            block = (
                '<div class="example-item">'
                '<div class="ex-title">' + ex["title"] + '</div>'
                '<div class="ex-desc">' + ex["desc"] + '</div>'
                + code_block(ex["cmd"])
            )
            if ex.get("note"):
                block += '<div class="ex-note">&#x1F4A1; ' + ex["note"] + '</div>'
            block += '</div>'
            items.append(block)
        out.append(
            '<h3 id="ex-' + cat["id"] + '">' + cat["icon"] + ' ' + cat["title"] + '</h3>'
            '<p>' + cat["desc"] + '</p>'
            '<div class="example-list">' + "".join(items) + '</div>'
        )
    return "".join(out)


# =========================================================================
# BRAND + NAV  (unchanged from canonical chrome)
# =========================================================================
BRAND_NAME_HTML = (
    '<span style="color:#6d28d9">E</span>'
    '<span style="color:#7c3aed">C</span>'
    '<span style="color:#8b5cf6">L</span>'
    '<span style="color:#a78bfa">I</span>'
    '<span style="color:#c4b5fd">P</span>'
    '<span style="color:#ddd6fe">S</span>'
    '<span style="color:#ede9fe">E</span>'
)

NAV_FALLBACK = [
    ("index.html",      "Home",       False),
    ("statistics.html", "Statistics", False),
    ("trends.html",     "Trends",     False),
    ("compare.html",    "Compare",    False),
    ("pages/mlst.html", "MLST",       False),
    ("cli.html",        "CLI Manual", True),
]


def load_nav():
    try:
        ref = Path(__file__).resolve().parent / "generate_mlst.py"
        spec = importlib.util.spec_from_file_location("_mlst_nav_ref_manual", ref)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        nav = getattr(mod, "NAV", None)
        if nav:
            out = []
            for entry in nav:
                href, label = entry[0], entry[1]
                active = len(entry) > 2 and bool(entry[2])
                out.append((href, label, active))
            return out, "generate_mlst.py (canonical)"
    except Exception:
        pass
    return NAV_FALLBACK, "FALLBACK — check hrefs against generate_mlst.py!"


def render_nav(nav):
    def is_cli(href):
        return href.rstrip("/").rsplit("/", 1)[-1] == "cli.html"

    if not any(is_cli(h) for h, _l, _a in nav):
        nav = list(nav) + [("cli.html", "CLI Manual", True)]
    parts = []
    for href, label, _a in nav:
        cls = ' class="active"' if is_cli(href) else ""
        parts.append('<a href="' + href + '"' + cls + '>' + label + '</a>')
    nav_html = "".join(parts)
    assert nav_html.count('class="active"') == 1, "exactly one active nav link expected"
    return nav_html


# =========================================================================
# CSS — canonical chrome (spliced verbatim from generate_lineages.py)
# =========================================================================
CSS_CHROME = """
:root {
    --gold: #d4af37;
    --navy: #0a1628;
    --accent: __ACCENT__;
    --accent-dark: __ACCENT_D__;
    --accent-light: #ede9fe;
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
    background: var(--bg); color: var(--text); line-height: 1.5;
    -webkit-font-smoothing: antialiased;
}
:focus-visible { outline: 3px solid __ACCENT__88; outline-offset: 2px; }
@media (prefers-reduced-motion: reduce) {
    *, *::before, *::after { transition: none !important; animation: none !important; }
}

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
    background: var(--accent); color: white; font-weight: 700;
    box-shadow: 0 3px 10px __ACCENT__66;
}

.page-header {
    background:
        radial-gradient(circle at 20% 25%, __ACCENT__26 0%, transparent 55%),
        radial-gradient(circle at 80% 75%, rgba(30,27,75,0.55) 0%, transparent 50%),
        linear-gradient(135deg, #0a1628 0%, #2e1065 55%, #1e1b4b 100%);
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
    text-transform: uppercase; color: #c4b5fd;
    padding: 5px 14px; border-radius: 20px;
    background: __ACCENT__22; border: 1px solid __ACCENT__44;
    margin-bottom: 12px;
}
.page-header h1 {
    font-size: 2.6em; margin-bottom: 6px; font-weight: 900;
    letter-spacing: -0.5px; line-height: 1.1;
}
.page-header .subtitle { color: #cbd5e1; font-size: 1.05em; margin-bottom: 26px; }
.stat-row {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(150px, 1fr));
    gap: 12px; max-width: 1400px;
}
.stat-card {
    background: rgba(255,255,255,0.06);
    border: 1px solid rgba(255,255,255,0.12);
    border-radius: 10px; padding: 14px 16px;
    backdrop-filter: blur(8px);
    transition: all 0.2s;
}
.stat-card:hover {
    background: rgba(255,255,255,0.09);
    border-color: __ACCENT__66; transform: translateY(-2px);
}
.stat-card.highlight { background: __ACCENT__33; border-color: __ACCENT__88; }
.stat-card .value {
    font-size: 1.65em; font-weight: 900;
    color: #c4b5fd; line-height: 1.1; letter-spacing: -0.5px;
}
.stat-card.highlight .value { color: #f5f3ff; }
.stat-card .label {
    font-size: 0.74em; color: #cbd5e1;
    text-transform: uppercase; letter-spacing: 0.6px;
    margin-top: 4px; font-weight: 600;
}

main { max-width: 1400px; margin: 0 auto; padding: 28px 32px 60px; }

.argus-footer { background: var(--navy); color: #94a3b8;
    margin-top: 40px; padding: 0; text-align: left; font-size: 0.88em;
    line-height: 1.6; border-top: 2px solid __ACCENT__33; }
.sf-wrap { max-width: 1180px; margin: 0 auto; padding: 0 32px; }
.sf-grid { display: grid; grid-template-columns: 1.35fr 1fr 1.1fr 1fr;
    gap: 32px; padding: 46px 0 38px; }
.sf-logo { font-size: 1.55em; font-weight: 900; color: var(--accent);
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

.sr-only {
    position: absolute; width: 1px; height: 1px;
    padding: 0; margin: -1px; overflow: hidden;
    clip: rect(0,0,0,0); white-space: nowrap; border: 0;
}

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
    .stat-card .value { font-size: 1.35em; }
}
@media (max-width: 600px) {
    .sf-grid { grid-template-columns: 1fr; }
    .sf-bottom { flex-direction: column; text-align: center; }
}
"""

# =========================================================================
# PAGE CSS (manual-page specifics; violet re-skin of the manual pattern)
# =========================================================================
CSS_MAN = """
.hero-tag {
    display: inline-block;
    background: __ACCENT__22;
    color: #ddd6fe;
    padding: 6px 18px; border-radius: 20px;
    font-size: 0.85em; font-weight: 700;
    letter-spacing: 0.5px;
    border: 1px solid __ACCENT__66;
    margin-top: 2px;
}
.hero-badges {
    display: flex; gap: 10px; flex-wrap: wrap; margin-top: 14px;
    align-items: center;
}
.hero-badges a { text-decoration: none; }
.hero-badges img { height: 22px; display: block; }
.hero-cta {
    margin-top: 24px;
    display: flex; gap: 12px; justify-content: center; flex-wrap: wrap;
}
.hero-cta a {
    display: inline-flex; align-items: center; gap: 10px;
    padding: 12px 24px; border-radius: 10px;
    text-decoration: none; font-weight: 800; font-size: 0.95em;
    transition: all 0.18s; letter-spacing: 0.3px;
}
.hero-cta a.primary { background: var(--accent); color: #ffffff; }
.hero-cta a.primary:hover {
    background: var(--accent-dark);
    transform: translateY(-2px);
    box-shadow: 0 8px 20px __ACCENT__55;
}
.hero-cta a.secondary {
    background: rgba(255,255,255,0.08); color: #ddd6fe;
    border: 2px solid __ACCENT__77;
}
.hero-cta a.secondary:hover { background: __ACCENT__33; color: #ffffff; transform: translateY(-2px); }

.manual-layout {
    max-width: 1400px;
    margin: 0 auto;
    padding: 40px 32px 60px;
    display: grid;
    grid-template-columns: 240px 1fr;
    gap: 40px;
    align-items: start;
}
.toc {
    position: sticky;
    top: 110px;
    background: var(--card);
    border-radius: 12px;
    padding: 22px 20px;
    border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    max-height: calc(100vh - 140px);
    overflow-y: auto;
}
.toc .toc-title {
    font-size: 0.78em; font-weight: 800;
    color: var(--accent-dark);
    text-transform: uppercase; letter-spacing: 1px;
    margin-bottom: 14px; padding-bottom: 10px;
    border-bottom: 2px solid var(--accent);
}
.toc ul { list-style: none; margin: 0; padding: 0; }
.toc li { margin-bottom: 4px; }
.toc a {
    display: block; padding: 6px 10px; border-radius: 6px;
    text-decoration: none; color: #475569;
    font-size: 0.88em; font-weight: 500; transition: all 0.12s;
}
.toc a:hover { background: #f1f5f9; color: var(--navy); }
.toc a.section-h { font-weight: 700; color: var(--navy); margin-top: 8px; }
.toc a.section-h:hover { background: var(--accent-light); }

.manual-content { min-width: 0; }
.manual-section {
    background: var(--card);
    border-radius: 14px;
    padding: 34px 40px;
    margin-bottom: 26px;
    border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    scroll-margin-top: 110px;
}
.manual-section h2 {
    font-size: 1.6em; color: var(--navy);
    margin-bottom: 18px;
    display: flex; align-items: center; gap: 14px;
    padding-bottom: 12px;
    border-bottom: 3px solid var(--accent);
    font-weight: 800;
}
.manual-section h3 {
    font-size: 1.15em; color: #334155;
    margin: 26px 0 12px; font-weight: 700;
}
.manual-section p { color: #475569; margin-bottom: 14px; font-size: 1.0em; line-height: 1.7; }
.manual-section ul, .manual-section ol { margin: 8px 0 16px 24px; color: #475569; }
.manual-section li { margin-bottom: 8px; line-height: 1.65; }
.manual-section code {
    background: #f1f5f9; padding: 2px 7px; border-radius: 5px;
    font-family: 'SF Mono', Monaco, monospace;
    font-size: 0.88em; color: #334155; border: 1px solid #e2e8f0;
}
.manual-section a {
    color: var(--accent-dark); text-decoration: none; font-weight: 600;
    border-bottom: 1px dotted var(--accent-dark);
}
.manual-section a:hover { color: var(--accent); border-bottom-color: var(--accent); }
.lead { font-size: 1.08em; color: #334155; line-height: 1.75; margin-bottom: 20px; }

.code-block { position: relative; margin: 14px 0 10px; }
.code-block pre {
    background: var(--navy);
    color: #e2e8f0;
    padding: 18px 60px 18px 22px;
    border-radius: 10px;
    overflow-x: auto;
    font-family: 'SF Mono', Monaco, 'Cascadia Code', monospace;
    font-size: 0.92em; line-height: 1.6; margin: 0;
    border-left: 4px solid var(--accent);
}
.code-block pre code {
    background: transparent; border: none; padding: 0;
    color: inherit; font-size: inherit;
}
.code-block .prompt { color: #64748b; user-select: none; }
.code-block .cmd { color: #c4b5fd; }
.code-block .comment { color: #64748b; font-style: italic; }
.copy-btn {
    position: absolute; top: 12px; right: 12px;
    background: rgba(255,255,255,0.08); color: #e2e8f0;
    border: 1px solid rgba(255,255,255,0.15);
    padding: 6px 12px; border-radius: 6px;
    font-size: 0.78em; font-weight: 700; cursor: pointer;
    font-family: inherit; transition: all 0.15s;
}
.copy-btn:hover { background: var(--accent); color: #ffffff; border-color: var(--accent); }
.copy-btn.copied { background: var(--accent); color: #ffffff; border-color: var(--accent); }

.example-list { display: flex; flex-direction: column; gap: 22px; }
.example-item {
    background: #f8fafc; border-radius: 12px; padding: 22px 24px;
    border: 1px solid var(--border);
    border-left: 4px solid var(--accent);
}
.example-item .ex-title { font-size: 1.05em; font-weight: 800; color: var(--navy); margin-bottom: 6px; }
.example-item .ex-desc { font-size: 0.92em; color: var(--muted); margin-bottom: 12px; line-height: 1.55; }
.example-item .ex-note {
    margin-top: 8px; font-size: 0.85em; color: #92400e;
    background: #fffbeb; padding: 6px 12px; border-radius: 6px;
    display: inline-block; border-left: 3px solid #f59e0b;
}

.flag-table { width: 100%; border-collapse: collapse; margin: 14px 0 20px; font-size: 0.92em; }
.flag-table th {
    background: var(--navy); color: #c4b5fd;
    padding: 12px 16px; text-align: left;
    font-weight: 700; font-size: 0.82em;
    text-transform: uppercase; letter-spacing: 0.5px; border: none;
}
.flag-table td { padding: 10px 16px; border-bottom: 1px solid var(--border); vertical-align: top; }
.flag-table tr:hover td { background: #f8fafc; }
.flag-table td code {
    background: var(--navy); color: #c4b5fd;
    padding: 3px 10px; border-radius: 5px;
    font-weight: 700; font-size: 0.88em; border: none;
}
.flag-table td.flag-ex code { background: #f1f5f9; color: #475569; font-weight: 500; }
.flag-group-title {
    font-size: 0.78em; font-weight: 800;
    color: var(--accent-dark);
    text-transform: uppercase; letter-spacing: 1px;
    margin: 22px 0 8px; padding-bottom: 6px;
    border-bottom: 1px solid var(--border);
}

.lineage-grid {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(240px, 1fr));
    gap: 14px; margin-top: 16px;
}
.lineage-card {
    background: #f8fafc; border-radius: 10px; padding: 16px 18px;
    border-left: 5px solid var(--lc, var(--accent));
    border-top: 1px solid var(--border);
    border-right: 1px solid var(--border);
    border-bottom: 1px solid var(--border);
    transition: all 0.15s;
}
.lineage-card:hover { transform: translateY(-2px); box-shadow: 0 8px 20px rgba(0,0,0,0.08); }
.lineage-card .lc-name {
    font-size: 1.05em; font-weight: 900;
    color: var(--lc, var(--accent-dark));
    margin-bottom: 6px; letter-spacing: 0.3px;
}
.lineage-card .lc-sig {
    font-size: 0.82em; color: #475569;
    font-family: 'SF Mono', Monaco, monospace; line-height: 1.5;
}

.callout { padding: 16px 20px; border-radius: 10px; margin: 16px 0; font-size: 0.95em; line-height: 1.65; }
.callout.info    { background: #eff6ff; border-left: 4px solid #3b82f6; color: #1e3a8a; }
.callout.success { background: #f0fdf4; border-left: 4px solid #16a34a; color: #065f46; }
.callout.warn    { background: #fffbeb; border-left: 4px solid #f59e0b; color: #78350f; }
.callout.danger  { background: #fef2f2; border-left: 4px solid #dc2626; color: #991b1b; }
.callout strong { font-weight: 800; }

.support-section {
    background: linear-gradient(135deg, #0a1628 0%, #2e1065 100%);
    border-left: 6px solid var(--accent);
}
.support-section h2 { color: #c4b5fd; border-bottom-color: var(--accent); }
.support-section p { color: #cbd5e1; font-size: 1.05em; line-height: 1.75; }
.support-section p strong { color: #f8fafc; }
.support-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
    gap: 16px; margin-top: 20px;
}
.support-card {
    background: rgba(255,255,255,0.06);
    border: 1px solid rgba(255,255,255,0.1);
    border-radius: 12px; padding: 18px 20px;
}
.support-card .s-icon { font-size: 1.8em; margin-bottom: 8px; line-height: 1; }
.support-card .s-title { font-weight: 800; font-size: 1em; margin-bottom: 6px; color: #c4b5fd; }
.support-card .s-text { font-size: 0.88em; color: #cbd5e1; line-height: 1.5; margin-bottom: 12px; }
.support-card a {
    display: inline-block; padding: 8px 16px; border-radius: 8px;
    text-decoration: none; font-weight: 800; font-size: 0.85em;
    background: var(--accent); color: #ffffff;
    border-bottom: none !important;
}
.support-card a:hover { background: var(--accent-dark); }

.to-top {
    position: fixed; bottom: 28px; right: 28px;
    width: 48px; height: 48px; border-radius: 50%;
    border: none; background: var(--accent); color: #ffffff;
    font-size: 1.3em; font-weight: 900; line-height: 1; cursor: pointer;
    box-shadow: 0 6px 20px rgba(0,0,0,0.25);
    opacity: 0; visibility: hidden; transform: translateY(12px);
    transition: all 0.25s ease; z-index: 9999;
}
.to-top.visible { opacity: 1; visibility: visible; transform: translateY(0); }
.to-top:hover { background: var(--accent-dark); transform: translateY(-3px); }

@media (max-width: 600px) {
    .to-top { bottom: 18px; right: 18px; width: 42px; height: 42px; }
}
@media (max-width: 1000px) {
    .manual-layout { grid-template-columns: 1fr; padding: 24px 20px 50px; }
    .toc { position: static; max-height: none; }
    .manual-section { padding: 26px 22px; }
    .manual-section h2 { font-size: 1.3em; }
}
@media (max-width: 600px) {
    .hero-cta { flex-direction: column; align-items: stretch; }
    .hero-cta a { justify-content: center; }
}
"""

# =========================================================================
# JS (unchanged)
# =========================================================================
JS = r"""
function copyCode(btn) {
    const pre = btn.nextElementSibling;
    const text = pre.innerText.replace(/^\$ /gm, '').replace(/^# .*$/gm, '').trim();
    navigator.clipboard.writeText(text).then(() => {
        const original = btn.textContent;
        btn.textContent = '\u2713 Copied';
        btn.classList.add('copied');
        setTimeout(() => {
            btn.textContent = original;
            btn.classList.remove('copied');
        }, 1500);
    });
}

const sections = document.querySelectorAll('.manual-section');
const tocLinks = document.querySelectorAll('.toc a');
const observer = new IntersectionObserver((entries) => {
    entries.forEach(entry => {
        if (entry.isIntersecting) {
            const id = entry.target.id;
            tocLinks.forEach(a => {
                const on = a.getAttribute('href') === '#' + id;
                a.style.background = on ? 'rgba(124,58,237,0.12)' : '';
                a.style.color = on ? 'var(--accent-dark)' : '';
                a.style.fontWeight = on ? '700' : '';
            });
        }
    });
}, { rootMargin: '-110px 0px -80% 0px' });
sections.forEach(s => observer.observe(s));

const toTopBtn = document.getElementById('to-top');
const toggleToTop = () => toTopBtn.classList.toggle('visible', window.scrollY > 600);
window.addEventListener('scroll', toggleToTop, { passive: true });
toggleToTop();
toTopBtn.addEventListener('click', () => window.scrollTo(0, 0));

(function () {
    const el = document.getElementById('generated-at');
    if (el) el.textContent = new Date().toISOString().slice(0, 10);
})();
"""

# =========================================================================
# Fixed content blocks with literal braces (kept out of f-strings)
# =========================================================================
CONFIG_EX = (
    '<div class="code-block">\n'
    '<button class="copy-btn" onclick="copyCode(this)">&#x1F4CB; Copy</button>\n'
    '<pre><code>{\n'
    '  "st": "131",\n'
    '  "fimh": "30",\n'
    '  "country": "United States",\n'
    '  "source": "blood",\n'
    '  "format": "tsv,accession",\n'
    '  "output": "st131_h30_us_blood"\n'
    '}</code></pre>\n'
    '</div>'
)

DEBUG_EX = (
    '<div class="code-block">'
    '<pre><code>'
    '<span class="comment">  [debug] Initial load: 431,592 rows</span>\n'
    '<span class="comment">  [debug] --st 131: 4,650 rows</span>\n'
    '<span class="comment">  [debug] --serotype O157:H7: 0 rows   \u2190 the culprit</span>'
    '</code></pre>'
    '</div>'
)

SNAKEMAKE_EX = (
    '<div class="code-block">\n'
    '<button class="copy-btn" onclick="copyCode(this)">&#x1F4CB; Copy</button>\n'
    '<pre><code><span class="comment"># Snakemake rule</span>\n'
    'rule download_st131:\n'
    '    output: "data/st131.txt"\n'
    '    shell:\n'
    '        "eclipse --st 131 --country \'United States\' -q -o data/st131"</code></pre>\n'
    '</div>'
)


# =========================================================================
# Page content
# =========================================================================
def build_content():
    # ---- QUICK START ----
    quickstart = f'''
        <section class="manual-section" id="quickstart">
            <h2>&#x1F680; Quick Start</h2>
            <p class="lead">
                The most common workflow is <strong>filter &#x2192; verify &#x2192; export</strong>.
                Here's the whole thing in four commands:
            </p>
            {code_block("eclipse --st 131 --count", "Step 1: how many ST131 genomes exist globally?")}
            {code_block("eclipse --st 131 --country \"United States\" --source blood --count", "Step 2: narrow to USA bloodstream isolates")}
            {code_block("eclipse --st 131 --country \"United States\" --source blood -o st131_blood.txt", "Step 3: export the accession list")}
            {code_block("datasets download genome accession --inputfile st131_blood.txt --filename st131_blood.zip", "Step 4: download the genomes from NCBI")}
            <div class="callout success">
                <strong>That's it.</strong> Four commands, four steps &#x2014; from "I want ST131
                bloodstream isolates from the USA" to "I have the genome files on my laptop."
                No scripting, no intermediate files, no pipeline.
            </div>
        </section>
'''

    # ---- INSTALL ----
    install = f'''
        <section class="manual-section" id="install">
            <h2>&#x1F4E6; Installation</h2>
            <p>
                The <code>eclipse</code> CLI is a lightweight Python package. It requires
                <strong>Python 3.9+</strong> and <code>pandas</code>. No other dependencies, no root
                access. The full <strong>431,592-genome dataset ships bundled inside the
                package</strong> &#x2014; queries run locally with no API keys and no network
                access after setup.
            </p>
            <p>Choose whichever method fits your workflow &#x2014; all of them deliver the same CLI:</p>

            <h3>pip (standard)</h3>
            {code_block("pip install eclipse-cli")}

            <h3>uv (fastest)</h3>
            {code_block("uv tool install eclipse-cli")}

            <h3>pipx (isolated environment)</h3>
            {code_block("pipx install eclipse-cli")}

            <h3>Docker</h3>
            {code_block("docker pull bbeckleyhub/eclipse-cli:0.1.0")}
            {code_block("docker run --rm bbeckleyhub/eclipse-cli:0.1.0 --st 131 --count")}

            <h3>Verify the install</h3>
            {code_block("eclipse --version", "CLI version + data version")}
            {code_block("eclipse --st 131 --count", "should print 4,650")}

            <h3>Refresh the data bundle</h3>
            <p>
                The CLI and the data are versioned independently. Install or refresh the data
                bundle at any time with <code>eclipse init</code>. The bundle ships
                <strong>15 gzipped files, 24 MB</strong>, verified with SHA-256.
            </p>
            {code_block("eclipse init", "install latest data release")}
            {code_block("eclipse init -v 1.0.0", "pin to a specific data version")}
            {code_block("eclipse init -f eclipse-data.zip", "install from a local zip (offline)")}

            <div class="callout info">
                <strong>Release status:</strong> Data bundle
                <strong>v{DATA_VERSION}</strong> is live at
                <a href="{DATA_RELEASE_URL}" target="_blank" rel="noopener">argus-data/eclipse-data-v{DATA_VERSION}</a>
                &#x2014; SHA-256 <code>{DATA_SHA256[:16]}&#x2026;</code>.
                The wheel bundles this exact release, so after <code>pip install</code> the CLI
                works out of the box with no further setup.
            </div>
        </section>
'''

    # ---- FIRST QUERY ----
    first_query = f'''
        <section class="manual-section" id="first-query">
            <h2>&#x1F3AF; Your First Query</h2>
            <p>
                Once installed, let the CLI introduce itself &#x2014; it documents itself in the
                terminal:
            </p>
            {code_block("eclipse --examples", "Show the full example gallery")}
            {code_block("eclipse --about", "Show author, affiliation, citations, and links")}

            <p>Now try your first real query &#x2014; count ST131 genomes:</p>
            {code_block("eclipse --lineage ST131 --count")}

            <p>You should see <code>{TOP_CLONE_N:,}</code>. That's the number of
            ST131 genomes in the ECLIPSE database right now &#x2014; {TOP_CLONE_PCT}% of the
            {N_ST_TYPED:,} ST-typed genomes.</p>
        </section>
'''

    # ---- FLAGS ----
    flags = f'''
        <section class="manual-section" id="flags">
            <h2>&#x1F9FE; Core Flags</h2>
            <p class="lead">
                Every flag can be combined with every other flag. The CLI applies them
                sequentially &#x2014; each filter narrows the result set further. Commas inside a
                flag mean OR; <code>--not-</code> twins exclude.
            </p>
            __FLAGS_HTML__
        </section>
'''

    # ---- LINEAGES ----
    lineages = f'''
        <section class="manual-section" id="lineages">
            <h2>&#x1F3F7;&#xFE0F; Lineage Signatures</h2>
            <p class="lead">
                Typing an entire clone's genotype by hand is tedious. Use <code>--lineage</code> to
                apply a curated signature shortcut in one flag. Any flag you pass <em>alongside</em>
                <code>--lineage</code> will override or add to the signature.
            </p>
            __LINEAGE_HTML__

            <h3>Override or extend a signature</h3>
            <p>
                For example, ST131 is globally distributed. Restrict it to Japan:
            </p>
            {code_block("eclipse --lineage ST131 --country Japan --count")}

            <p>
                The <code>ST131</code> signature is <code>--st 131</code>. Your
                <code>--country Japan</code> flag is added on top, narrowing the result. If you
                also wanted the pandemic subclone, use <code>--lineage ST131-H30</code>
                (equivalent to <code>--st 131 --fimh 30</code>).
            </p>
            <div class="callout info">
                <strong>What's in a signature?</strong> Most lineage shortcuts are pure MLST
                shortcuts &#x2014; <code>--lineage ST73</code> is <code>--st 73</code>, no more,
                no less. Only <code>ST131-H30</code> adds a second filter
                (<code>--fimh 30</code>) because H30 is defined by fimH typing, not ST alone.
                The cards above show the exact expansion for each one.
            </div>
        </section>
'''

    # ---- EXAMPLES GALLERY ----
    examples = f'''
        <section class="manual-section" id="examples">
            <h2>&#x1F4DA; Example Queries</h2>
            <p class="lead">
                Copy-paste any of these commands. Each is a real query that returns real data.
                The full list is also available in the terminal with <code>eclipse --examples</code>.
            </p>
            __EXAMPLES_HTML__
        </section>
'''

    # ---- MULTI-FORMAT ----
    multi_format = f'''
        <section class="manual-section" id="multi-format">
            <h2>&#x1F4E4; Multi-Format Output</h2>
            <p class="lead">
                Need both the metadata table <em>and</em> the accession list? Request both in one
                run. You can also export BioSamples and BioProjects directly for the same
                selection.
            </p>

            <h3>Two files, one command</h3>
            {code_block("eclipse --st 131 --format tsv,accession -o st131_results", "produces st131_results.tsv + st131_results.txt")}

            <h3>Three formats at once</h3>
            {code_block("eclipse --st 131 --format tsv,json,accession -o st131_all", "produces .tsv, .json, and .txt")}

            <h3>BioSample and BioProject identifiers</h3>
            {code_block("eclipse --st 131 --format biosample,bioproject -o st131_meta", "produces st131_meta_biosamples.txt + st131_meta_bioprojects.txt")}

            <h3>Which format should I use?</h3>
            <table class="flag-table">
                <thead>
                    <tr><th>Format</th><th>Best for</th><th>Extension</th></tr>
                </thead>
                <tbody>
                    <tr>
                        <td><code>accession</code></td>
                        <td>Downstream NCBI <code>datasets</code> downloads, pipeline integration</td>
                        <td><code>.txt</code></td>
                    </tr>
                    <tr>
                        <td><code>biosample</code></td>
                        <td>Sample-level metadata, <code>fastq-dl --group-by-sample</code></td>
                        <td><code>_biosamples.txt</code></td>
                    </tr>
                    <tr>
                        <td><code>bioproject</code></td>
                        <td>Study-level bulk downloading</td>
                        <td><code>_bioprojects.txt</code></td>
                    </tr>
                    <tr>
                        <td><code>tsv</code></td>
                        <td>Excel, R, pandas &#x2014; tab-separated for easy parsing</td>
                        <td><code>.tsv</code></td>
                    </tr>
                    <tr>
                        <td><code>csv</code></td>
                        <td>Sharing with collaborators who prefer CSV</td>
                        <td><code>.csv</code></td>
                    </tr>
                    <tr>
                        <td><code>json</code></td>
                        <td>Web apps, jq, JavaScript, reproducible archival</td>
                        <td><code>.json</code></td>
                    </tr>
                </tbody>
            </table>

            <div class="callout info">
                <strong>Tip:</strong> If you pass <code>-o</code> without a recognized extension,
                the CLI appends the correct one for each format. So
                <code>-o st131_results</code> works &#x2014; you don't have to add <code>.tsv</code>.
                Also, <code>accession</code> exports terminate with a POSIX newline so
                <code>wc -l</code> reports exactly the row count (4,650 for ST131, not 4,649).
            </div>
        </section>
'''

    # ---- CONFIG ----
    config = f'''
        <section class="manual-section" id="config">
            <h2>&#x1F501; Reproducible Configs</h2>
            <p class="lead">
                For recurring surveillance tasks, save your query as a JSON config file and
                share it with collaborators. Anyone with the same data release will reproduce
                your exact result set.
            </p>

            <h3>Create <code>st131_h30_us_blood.json</code></h3>
            {CONFIG_EX}

            <h3>Run it</h3>
            {code_block("eclipse --config st131_h30_us_blood.json")}

            <div class="callout success">
                <strong>Reproducibility guarantee:</strong> When you email that JSON file to a
                collaborator, they run the same command and get identical results &#x2014;
                byte-for-byte, assuming the same ECLIPSE data release. This is exactly the
                reproducibility model that journals and funders are asking for.
            </div>

            <h3>Override a config value from the command line</h3>
            <p>
                Config values are defaults. Any command-line flag overrides the corresponding
                config field:
            </p>
            {code_block("eclipse --config st131_h30_us_blood.json --country Japan", "runs the same query but for Japan instead of the United States")}
        </section>
'''

    # ---- PIPELINE ----
    pipeline = f'''
        <section class="manual-section" id="pipeline">
            <h2>&#x2699;&#xFE0F; Pipeline Integration</h2>
            <p class="lead">
                The CLI is designed to fit into existing pipelines. It writes to stdout, exits
                silently when piped, and never decorates its output when <code>-q</code> is set.
            </p>

            <h3>Pipe accessions directly into NCBI datasets</h3>
            {code_block("eclipse --st 131 | datasets download genome accession --inputfile /dev/stdin --filename st131.zip", "No intermediate file needed")}

            <h3>Chain with other tools</h3>
            {code_block("eclipse --st 131 -q | wc -l", "Count how many genomes match (quiet mode, no banner)")}
            {code_block("eclipse --st 131 -q > accessions.txt && datasets download genome accession --inputfile accessions.txt --filename st131.zip", "Shell pipeline — download immediately")}

            <h3>Use in a Snakemake or Nextflow rule</h3>
            <p>Because <code>eclipse</code> exits silently when piped and accepts <code>-q</code>,
            it can be called directly from any pipeline tool:</p>
            {SNAKEMAKE_EX}

            <div class="callout warn">
                <strong>Quiet mode matters:</strong> always pass <code>-q</code> when calling
                <code>eclipse</code> from a pipeline or script. It suppresses the banner and
                footer &#x2014; so the only thing that reaches your stdout is the data.
            </div>
        </section>
'''

    # ---- DIAGNOSTICS ----
    diagnostics = f'''
        <section class="manual-section" id="diagnostics">
            <h2>&#x1F41E; Troubleshooting</h2>

            <h3>Zero matches &#x2014; but the query should work?</h3>
            <p>
                The most common reason a query returns 0 is that the genotype you're asking
                for <em>doesn't exist in nature</em>. For example, ST131 is O25:H4 &#x2014; it is
                never serotype O157:H7. Run with <code>--debug</code> to see exactly where the
                count drops:
            </p>
            {code_block('eclipse --st 131 --serotype "O157:H7" --debug --count', "shows which filter is the culprit")}
            <p>You'll see something like:</p>
            {DEBUG_EX}

            <h3>Unknown gene error</h3>
            <p>
                If you pass a gene name that isn't in the catalogue, the CLI refuses to run and
                prints the valid names. This is deliberate &#x2014; a silently wrong answer is
                worse than a loud failure. The VFDB catalogue for E. coli is a curated subset;
                the common ones are <code>aap</code>, <code>aata</code>, <code>elta</code>,
                <code>espa</code>, <code>espb</code>, <code>fyua</code>, <code>iron</code>,
                <code>irp2</code>, <code>iuca</code>, <code>iuta</code>, <code>kpsm</code>,
                <code>leet3ss</code>.
            </p>

            <h3>Data bundle not found</h3>
            <p>
                The CLI needs the ECLIPSE data tables locally. Grab the bundle from the
                <a href="downloads.html">Downloads page</a> and bootstrap it:
            </p>
            {code_block("eclipse init", "or: eclipse init -f /path/to/eclipse-data.zip")}

            <h3>BrokenPipeError when piping to head / less</h3>
            <p>
                This is <em>not a bug</em> &#x2014; it's Python's default behaviour. The CLI
                suppresses it automatically when it detects a pipe.
            </p>

            <h3>Still stuck?</h3>
            <p>
                Open an issue at
                <a href="{REPO_ISSUES}" target="_blank" rel="noopener">github.com/bbeckley-hub/eclipse-cli/issues</a>
                &#x2014; include your terminal command and the <code>--debug</code> output.
            </p>
        </section>
'''

    # ---- CLI COMMANDS ----
    cli_commands = f'''
        <section class="manual-section" id="cli-commands">
            <h2>&#x1F4BB; Built-in CLI Commands</h2>
            <p class="lead">
                The CLI documents itself. You don't have to remember the manual.
            </p>

            <table class="flag-table">
                <thead>
                    <tr><th>Command</th><th>What it does</th></tr>
                </thead>
                <tbody>
                    <tr>
                        <td><code>eclipse</code></td>
                        <td>Bare invocation &#x2014; shows banner, help, and a quick-start hint</td>
                    </tr>
                    <tr>
                        <td><code>eclipse init</code></td>
                        <td>Install or refresh the data bundle (add <code>-f eclipse-data.zip</code> for offline installs, <code>-v 1.0.0</code> to pin a version)</td>
                    </tr>
                    <tr>
                        <td><code>eclipse --examples</code></td>
                        <td>Full gallery of example queries (same as this manual's gallery)</td>
                    </tr>
                    <tr>
                        <td><code>eclipse --about</code></td>
                        <td>Author, affiliation, citations, and links</td>
                    </tr>
                    <tr>
                        <td><code>eclipse --list FIELD</code></td>
                        <td>List unique values for a column &#x2014; <code>st</code>, <code>serotype</code>, <code>phylogroup</code>, <code>country</code>, <code>fumc</code>, <code>fimh</code>, <code>o_type</code>, <code>h_type</code>, <code>region</code>, <code>source</code>, <code>host</code>, <code>year</code>, <code>assembly_level</code></td>
                    </tr>
                    <tr>
                        <td><code>eclipse --help</code></td>
                        <td>Formal help &#x2014; full flag reference</td>
                    </tr>
                    <tr>
                        <td><code>eclipse --version</code></td>
                        <td>CLI version and data version</td>
                    </tr>
                </tbody>
            </table>

            <h3>Explore the data</h3>
            {code_block("eclipse --list serotype", "list all 2,826 unique serotype values")}
            {code_block("eclipse --list country", "list all 162 unique countries")}
            {code_block("eclipse --list st", "list all unique MLST STs")}

            <div class="callout info">
                <strong>Two homes for the same queries.</strong> <code>eclipse</code> is the
                standalone CLI for the <em>E. coli</em> community &#x2014; every flag on this page
                works against the 431,592-genome dataset behind this site. The same query
                interface is also the <em>E. coli</em> module of
                <strong>ARGUS-CLI</strong>, which covers all ESKAPEE pathogens &#x2014;
                <em>S. aureus</em> (SAURUS), <em>E. coli</em> (ECLIPSE), <em>K. pneumoniae</em>
                (KLEOS), <em>A. baumannii</em> (ABYSS), <em>P. aeruginosa</em> (PSEUDA),
                <em>E. faecium</em> (EMPIRE) and <em>Enterobacter</em> (ENTROPY) &#x2014; over
                <strong>1&nbsp;million accessions</strong> in total.
            </div>
        </section>
'''

    # ---- SUPPORT ----
    support = f'''
        <section class="manual-section support-section">
            <h2>&#x2B50; Support the Project</h2>
            <p>
                The <code>eclipse</code> CLI and the ECLIPSE resource are developed and maintained by
                <strong>{CLI_AUTHOR}</strong> ({CLI_AFFILIATION}) as an independent, unfunded project.
            </p>
            <div class="support-grid">
                <div class="support-card">
                    <div class="s-icon">&#x2B50;</div>
                    <div class="s-title">Star the repo</div>
                    <div class="s-text">A GitHub star helps other researchers discover ECLIPSE.</div>
                    <a href="{REPO_URL}" target="_blank" rel="noopener">&#x2B50; Star on GitHub</a>
                </div>
                <div class="support-card">
                    <div class="s-icon">&#x1F41B;</div>
                    <div class="s-title">Report bugs</div>
                    <div class="s-text">Found an error? Open an issue &#x2014; every report improves the resource.</div>
                    <a href="{REPO_ISSUES}" target="_blank" rel="noopener">&#x1F41B; Open an issue</a>
                </div>
                <div class="support-card">
                    <div class="s-icon">&#x1F4DA;</div>
                    <div class="s-title">Cite us</div>
                    <div class="s-text">EcoliTyper: <em>BMC Bioinformatics</em> &#x2014; doi:10.1186/s12859-026-06529-6.</div>
                    <a href="about.html#citation">&#x1F4DA; See citation</a>
                </div>
            </div>
        </section>
'''

    return (quickstart + install + first_query + flags + lineages + examples
            + multi_format + config + pipeline + diagnostics + cli_commands + support)


def stat_cards_html():
    cards = [
        ("Genomes",   f"{N_GENOMES:,}", True),
        ("ST-typed",  f"{N_ST_TYPED:,}", False),
        ("Serotypes", f"{N_SEROTYPES:,}", False),
        ("Top clone", f"{TOP_CLONE} &#xB7; {TOP_CLONE_N:,}", False),
    ]
    return "".join(
        '<div class="stat-card' + (' highlight' if hl else '') + '">'
        '<div class="value">' + v + '</div><div class="label">' + l + '</div></div>'
        for l, v, hl in cards
    )


# =========================================================================
# HTML template
# =========================================================================
HTML_T = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>__MODULE_TITLE__ &#x2014; ECLIPSE</title>
<meta name="description" content="Manual for the eclipse command-line interface &#x2014; query 431,592 Escherichia coli genomes from your terminal. Install via pip, uv, pipx, or Docker. Standalone for the E. coli community, and the E. coli module of ARGUS-CLI.">
<style>
__CSS__
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">&#x1F311;</span>
        <span class="brand-text">
            <span class="brand-name">__BRAND_NAME__</span>
            <span class="brand-tagline">E. coli Library for Integrated Pathogen Surveillance and Epidemiology</span>
        </span>
    </a>
    <div class="links">__NAV__</div>
</nav>

<header class="page-header">
    <div class="inner">
        <div class="module-eyebrow">&#x2328;&#xFE0F; ARGUS-CLI &#xB7; E. COLI MODULE</div>
        <h1>__MODULE_TITLE__</h1>
        <div class="subtitle">Query 431,592 <em>Escherichia coli</em> genomes from your terminal &#x2014; filter, verify, export.</div>
        <div class="hero-tag">v__CLI_VERSION__ &#xB7; &#x2705; released &#xB7; data v__DATA_VERSION__</div>
        <div class="hero-badges">
            <a href="__PYPI_URL__" target="_blank" rel="noopener"><img src="https://img.shields.io/pypi/v/eclipse-cli.svg" alt="PyPI"></a>
            <a href="__DOCKER_URL__" target="_blank" rel="noopener"><img src="https://img.shields.io/docker/v/bbeckleyhub/eclipse-cli?label=Docker%20Hub&logo=docker" alt="Docker Hub"></a>
            <a href="__DATA_RELEASE_URL__" target="_blank" rel="noopener"><img src="https://img.shields.io/badge/data%20release-v__DATA_VERSION__-blue" alt="Data release"></a>
            <a href="https://github.com/bbeckley-hub/eclipse-cli/blob/main/LICENSE" target="_blank" rel="noopener"><img src="https://img.shields.io/badge/License-MIT-yellow.svg" alt="License: MIT"></a>
        </div>
        <div class="hero-cta">
            <a class="primary" href="#quickstart">&#x1F680; Get Started</a>
            <a class="secondary" href="__PYPI_URL__" target="_blank" rel="noopener">&#x1F4E6; pip install eclipse-cli</a>
            <a class="secondary" href="#examples">&#x1F4DA; Browse examples</a>
        </div>
        <div class="stat-row">__STAT_CARDS__</div>
    </div>
</header>

<div class="manual-layout">
    __TOC__
    <div class="manual-content">
__CONTENT__
    </div>
</div>

<footer class="argus-footer">
  <div class="sf-wrap">
    <div class="sf-grid">
      <div class="sf-col">
        <div class="sf-logo">ECLIPSE</div>
        <div class="sf-fullname">E. coli Library for Integrated Pathogen Surveillance and Epidemiology</div>
        <p class="sf-mission">Publicly sequenced <em>Escherichia coli</em> genomes &#x2014; MLST, serotype,
        phylogroup, AMR, virulence and plasmid typing layers, queryable from your browser or terminal.</p>
        <p class="sf-affil">Brown Beckley &#xB7; University of Ghana Medical School<br>
        Department of Medical Biochemistry, Accra, Ghana</p>
        <a class="sf-star" href="https://github.com/bbeckley-hub/eclipse-cli">&#x2B50; Star the ECLIPSE CLI repo</a>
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
          <li><a href="https://github.com/bbeckley-hub/eclipse-cli/issues">Report an issue</a></li>
          <li><a href="cli.html">CLI manual</a> &#xB7; <a href="about.html">About</a></li>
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
      <a href="https://github.com/bbeckley-hub/eclipse-cli/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Updated <span id="generated-at"></span></span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<button class="to-top" id="to-top" aria-label="Back to top" title="Back to top">&#x2191;</button>

<script>
__JS__
</script>
</body>
</html>
"""


# =========================================================================
# Build
# =========================================================================
def build_html(nav):
    css = (CSS_CHROME + CSS_MAN)
    css = css.replace("__ACCENT__", PAGE_ACCENT).replace("__ACCENT_D__", PAGE_ACCENT_D)

    content = build_content()
    content = (content
               .replace("__FLAGS_HTML__", build_flags_tables())
               .replace("__LINEAGE_HTML__", build_lineage_grid())
               .replace("__EXAMPLES_HTML__", build_example_sections()))

    html = (HTML_T
            .replace("__MODULE_TITLE__", MODULE_TITLE)
            .replace("__CLI_VERSION__", CLI_VERSION)
            .replace("__DATA_VERSION__", DATA_VERSION)
            .replace("__REPO_URL__", REPO_URL)
            .replace("__PYPI_URL__", PYPI_URL)
            .replace("__DOCKER_URL__", DOCKER_URL)
            .replace("__DATA_RELEASE_URL__", DATA_RELEASE_URL)
            .replace("__BRAND_NAME__", BRAND_NAME_HTML)
            .replace("__NAV__", render_nav(nav))
            .replace("__STAT_CARDS__", stat_cards_html())
            .replace("__TOC__", build_toc())
            .replace("__CONTENT__", content)
            .replace("__CSS__", css)
            .replace("__JS__", JS))

    # ---- build asserts (fail loudly, never ship a broken page) ----
    for token in ("__MODULE_TITLE__", "__CLI_VERSION__", "__DATA_VERSION__",
                  "__REPO_URL__", "__PYPI_URL__", "__DOCKER_URL__",
                  "__DATA_RELEASE_URL__", "__BRAND_NAME__", "__NAV__",
                  "__STAT_CARDS__", "__TOC__", "__CONTENT__", "__CSS__",
                  "__JS__", "__FLAGS_HTML__", "__LINEAGE_HTML__",
                  "__EXAMPLES_HTML__", "__ACCENT__", "__ACCENT_D__"):
        assert token not in html, "placeholder not replaced: " + token
    assert "datetime" not in html, "no datetime leakage into output"
    assert len(re.findall(r'<a [^>]*class="active"', html)) == 1, "exactly one active nav <a>"
    assert html.count(GOLD) == 1, "gold hex must appear exactly once (the :root var)"
    assert "under development" not in html, "release-state page must not show stale dev framing"
    assert "released" in html, "release status must be visible"
    assert "--vfdb" not in html, "stale flag name --vfdb (should be --vir)"
    assert "eclipse_data_all.zip" not in html, "stale bundle name (should be eclipse-data.zip)"
    assert html.rstrip().endswith("</html>"), "page must end with </html>"
    return html


# =========================================================================
# Main
# =========================================================================
def main():
    ap = argparse.ArgumentParser(description="Generate the ECLIPSE CLI Manual page")
    ap.add_argument("-o", "--output", default="../docs/cli.html",
                    help="Output HTML path (default: ../docs/cli.html)")
    args = ap.parse_args()

    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print("=" * 62)
    print(f"ECLIPSE CLI MANUAL v{CLI_VERSION} -- data v{DATA_VERSION} -- eclipse command reference")
    print("=" * 62)

    nav, nav_src = load_nav()
    print(f"\n   nav: {len(nav)} links -- {nav_src}")

    html = build_html(nav)
    out_path.write_text(html, encoding="utf-8")

    print(f"\n   {N_GENOMES:,} genomes \u00b7 {N_ST_TYPED:,} ST-typed \u00b7 "
          f"{N_SEROTYPES:,} serotypes \u00b7 top clone {TOP_CLONE} ({TOP_CLONE_N:,})")
    print(f"   example categories: {len(EXAMPLE_CATEGORIES)}"
          f" \u00b7 total examples: {sum(len(c['examples']) for c in EXAMPLE_CATEGORIES)}")
    print(f"   lineage signatures: {len(LINEAGES)} \u00b7 flag groups: {len(FLAGS)}")
    print(f"\n\u2705 Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")
    print("Done.")


if __name__ == "__main__":
    main()