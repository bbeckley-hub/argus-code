#!/usr/bin/env python3
"""
generate_index.py — Build the PSEUDA landing page (index.html).
"""

import csv
import json
import sys
import argparse
from pathlib import Path
from datetime import datetime
from collections import Counter

SCIENCE_QUOTES = [
    {"text": "Nothing in life is to be feared, it is only to be understood.", "author": "Marie Curie"},
    {"text": "Somewhere, something incredible is waiting to be known.", "author": "Carl Sagan"},
    {"text": "Extraordinary claims require extraordinary evidence.", "author": "Carl Sagan"},
    {"text": "The first principle is that you must not fool yourself — and you are the easiest person to fool.", "author": "Richard Feynman"},
    {"text": "I would rather have questions that can't be answered than answers that can't be questioned.", "author": "Richard Feynman"},
    {"text": "If I have seen further, it is by standing on the shoulders of giants.", "author": "Isaac Newton"},
    {"text": "Look up at the stars and not down at your feet.", "author": "Stephen Hawking"},
    {"text": "Science and everyday life cannot and should not be separated.", "author": "Rosalind Franklin"},
    {"text": "The reward for work well done is the opportunity to do more.", "author": "Jonas Salk"},
    {"text": "Chance favors the prepared mind.", "author": "Louis Pasteur"},
    {"text": "Science knows no country, because knowledge belongs to humanity.", "author": "Louis Pasteur"},
    {"text": "The microbe is nothing; the terrain is everything.", "author": "Louis Pasteur"},
    {"text": "Gentlemen, it is the microbes who will have the last word.", "author": "Louis Pasteur"},
    {"text": "The pure culture is the foundation for all research on infectious disease.", "author": "Robert Koch"},
    {"text": "One sometimes finds what one is not looking for.", "author": "Alexander Fleming"},
    {"text": "Medicine is a science of uncertainty and an art of probability.", "author": "William Osler"},
    {"text": "It is not the strongest of the species that survives, but the one most responsive to change.", "author": "Charles Darwin"},
    {"text": "Better is possible. It does not take genius. It takes diligence, moral clarity, and ingenuity.", "author": "Atul Gawande"},
    {"text": "Every genome is a story. PSEUDA helps you read the chapters on serotype, lineage, and quality.", "author": "Brown Beckley"},
    {"text": "PseudoScope turns raw sequence into structured, decision-ready typing information.", "author": "Brown Beckley"},
    {"text": "Open data saves lives. Surveillance belongs to everyone.", "author": "Brown Beckley"},
    {"text": "Behind every O-antigen serotype, there is an epidemiological story worth telling.", "author": "Brown Beckley"},
    {"text": "Where a pathogen comes from is half the story of where it goes next.", "author": "Brown Beckley"},
    {"text": "Argus Panoptes never slept. Neither should surveillance.", "author": "Brown Beckley"},
    {"text": "One pathogen at a time is how surveillance fails. Seven at once is how it works.", "author": "Brown Beckley"},
]

NULL_COUNTRY = {
    "missing", "not collected", "not provided", "unknown",
    "na", "n/a", "none", "not applicable", "not known",
    "not available: to be reported later", "",
}


def count_tsv_rows(path):
    if not path.exists():
        return 0
    with open(path, "rb") as f:
        return max(0, sum(1 for _ in f) - 1)


def count_unique_col(path, column, skip_empty=True):
    if not path.exists():
        return 0
    seen = set()
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            v = (row.get(column) or "").strip()
            if skip_empty and (not v or v in ("Not Assigned", "—", "ND", "NA")):
                continue
            seen.add(v)
    return len(seen)


def count_status(path, status_col, value):
    if not path.exists():
        return 0
    n = 0
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if (row.get(status_col) or "").strip() == value:
                n += 1
    return n


def load_metadata_stats(path):
    out = {
        "total": 0, "countries": 0, "sources": 0, "hosts": 0,
        "country_pct": 0.0, "source_pct": 0.0, "host_pct": 0.0, "year_pct": 0.0,
        "year_min": None, "year_max": None,
        "checkm_pass": 0, "checkm_pass_pct": 0.0,
        "checkm_unassessed": 0,
        "gcf_count": 0, "gcf_pct": 0.0,
    }
    if not path.exists():
        return out

    now_year = datetime.now().year
    MIN_YEAR, MAX_YEAR = 1900, now_year

    countries, sources, hosts = set(), set(), set()
    n_country = n_source = n_host = n_year = 0
    n_checkm_pass = n_checkm_unassessed = n_gcf = 0
    years = []
    total = 0

    def _f(v):
        try:
            return float(v)
        except (ValueError, TypeError):
            return None

    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            total += 1
            c = (row.get("country") or "").strip()
            if c and c.lower() not in NULL_COUNTRY:
                countries.add(c); n_country += 1
            s = (row.get("source") or "").strip()
            if s:
                sources.add(s); n_source += 1
            h = (row.get("host") or "").strip()
            if h:
                hosts.add(h); n_host += 1
            y = (row.get("year") or "").strip()
            if y.isdigit():
                yi = int(y)
                if MIN_YEAR <= yi <= MAX_YEAR:
                    years.append(yi); n_year += 1
            c_complete = _f(row.get("checkm_completeness"))
            c_contam   = _f(row.get("checkm_contamination"))
            if c_complete is None:
                n_checkm_unassessed += 1
            elif c_complete >= 95 and (c_contam is not None and c_contam <= 5):
                n_checkm_pass += 1
            gcf = (row.get("gcf_accession") or "").strip()
            if gcf and gcf not in ("—", "NA", ""):
                n_gcf += 1

    out["total"] = total
    out["countries"] = len(countries)
    out["sources"] = len(sources)
    out["hosts"] = len(hosts)
    out["checkm_pass"] = n_checkm_pass
    out["checkm_unassessed"] = n_checkm_unassessed
    out["gcf_count"] = n_gcf
    if total:
        out["country_pct"] = round(n_country / total * 100, 1)
        out["source_pct"]  = round(n_source / total * 100, 1)
        out["host_pct"]    = round(n_host / total * 100, 1)
        out["year_pct"]    = round(n_year / total * 100, 1)
        out["checkm_pass_pct"] = round(n_checkm_pass / total * 100, 1)
        out["gcf_pct"]         = round(n_gcf / total * 100, 1)
    if years:
        out["year_min"] = min(years)
        out["year_max"] = max(years)
    return out


def collect_stats(merged_dir):
    print("📊 Collecting statistics from merged TSVs...")
    stats = {}
    mstats = load_metadata_stats(merged_dir / "metadata.tsv")
    stats.update(mstats)

    mlst = merged_dir / "mlst_all.tsv"
    stats["mlst_typed"]    = count_tsv_rows(mlst)
    stats["mlst_assigned"] = count_status(mlst, "MLST_Status", "Assigned")
    stats["unique_sts"]    = count_unique_col(mlst, "ST")

    past = merged_dir / "past_all.tsv"
    stats["past_typed"]    = count_tsv_rows(past)
    stats["past_assigned"] = count_status(past, "Past_Status", "Assigned")
    stats["unique_otypes"] = count_unique_col(past, "O_Serotype")

    o6 = o11 = 0
    if past.exists():
        with open(past, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                ot = (row.get("O_Serotype") or "").strip()
                if ot == "O6":   o6 += 1
                elif ot == "O11": o11 += 1
    stats["o6_count"] = o6
    stats["o11_count"] = o11
    stats["o6_o11_pct"] = round((o6 + o11) / max(1, stats["past_assigned"]) * 100, 1)

    amr = merged_dir / "amr_all.tsv"
    stats["amr_genes"] = count_unique_col(amr, "gene")
    stats["amr_genomes"] = count_unique_col(amr, "accession")

    vir = merged_dir / "vir_all.tsv"
    stats["vir_genes"] = count_unique_col(vir, "gene")
    stats["vir_genomes"] = count_unique_col(vir, "accession")

    stats["generated"] = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    return stats


# ═══════════════════════════════════════════════════════════════════════════
# MODULE DEFINITIONS
# ═══════════════════════════════════════════════════════════════════════════
TYPING_MODULES = [
    {
        "href": "mlst.html", "icon": "🧬", "title": "MLST",
        "subtitle": "Pasteur Multi-Locus Sequence Typing",
        "desc": "Sequence types (STs) — the gold-standard for global P. aeruginosa epidemiology. ST235, ST111, ST175 are the MDR-associated clones highlighted in the table.",
        "stat_key": "unique_sts", "stat_label": "unique STs", "accent": "#06b6d4",
    },
    {
        "href": "past.html", "icon": "🏷️", "title": "PAST Serotyping",
        "subtitle": "O-Antigen serotype distribution",
        "desc": "O-antigen serotypes from PseudoScope PAST. O6 and O11 (the MDR-dominant serotypes) are highlighted as vaccine targets.",
        "stat_key": "unique_otypes", "stat_label": "O-serotypes", "accent": "#0891b2",
    },
    {
        "href": "geography.html", "icon": "🌍", "title": "Geography & QC",
        "subtitle": "Metadata + assembly quality",
        "desc": "Country, source, host, year, plus CheckM completeness and contamination for every genome. All 22 assembly QC columns available via ⚙ Columns.",
        "stat_key": "countries", "stat_label": "countries", "accent": "#14b8a6",
    },
]

GENE_MODULES = [
    {
        "href": "amr.html", "icon": "💊", "title": "AMR Genes",
        "subtitle": "Resistance determinants",
        "desc": "Search genomes by clinically relevant resistance genes — carbapenemases (blaVIM, blaIMP, blaNDM, blaKPC), ESBLs, aminoglycoside resistance, polymyxin (mcr), and chromosomal mutations (gyrA, parC, pmrB, mexR, oprD).",
        "stat_key": "amr_genes", "stat_label": "gene families", "accent": "#dc2626",
    },
    {
        "href": "vir.html", "icon": "🦠", "title": "Virulence Factors",
        "subtitle": "T3SS, T6SS, toxins, biofilm",
        "desc": "Retrieve genomes by Type III secretion effectors (exoS, exoT, exoU, exoY), T6SS components, exotoxin A, pyocyanin biosynthesis, siderophores, pili, alginate, and quorum-sensing regulators.",
        "stat_key": "vir_genes", "stat_label": "gene families", "accent": "#06b6d4",
    },
]


ARGUS_RESOURCES = [
    {"emoji": "🦖", "name": "SAURUS", "color": "#3b82f6",
     "pathogen": "S. aureus", "url": "https://saurus-db.org/", "current": False, "status": "LIVE"},
    {"emoji": "🌑", "name": "ECLIPSE", "color": "#7c3aed",
     "pathogen": "E. coli", "status": "IN PROGRESS"},
    {"emoji": "🌊", "name": "ABYSS", "color": "#0d9488",
     "pathogen": "A. baumannii", "url": "https://abyss-db.org/", "current": False, "status": "LIVE"},
    {"emoji": "🏆", "name": "KLEOS", "color": "#dc2626",
     "pathogen": "K. pneumoniae", "status": "PLANNED"},
    {"emoji": "💧", "name": "PSEUDA", "color": "#06b6d4",
     "pathogen": "P. aeruginosa", "url": "index.html", "current": True, "status": "LIVE"},
    {"emoji": "👑", "name": "EMPIRE", "color": "#f59e0b",
     "pathogen": "E. faecium", "status": "PLANNED"},
    {"emoji": "🌀", "name": "ENTROPY", "color": "#475569",
     "pathogen": "Enterobacter", "status": "PLANNED"},
]


def build_argus_strip():
    cards = []
    for r in ARGUS_RESOURCES:
        cls = "argus-mini"
        if r.get("current"):
            cls += " current"
        style = f'style="--pc: {r["color"]};"'
        if r.get("url"):
            cards.append(
                f'<a class="{cls}" {style} href="{r["url"]}">'
                f'<span class="am-emoji">{r["emoji"]}</span>'
                f'<span class="am-name">{r["name"]}</span>'
                f'<span class="am-pathogen">{r["pathogen"]}</span>'
                f'</a>'
            )
        else:
            cards.append(
                f'<div class="{cls}" {style}>'
                f'<span class="am-emoji">{r["emoji"]}</span>'
                f'<span class="am-name">{r["name"]}</span>'
                f'<span class="am-pathogen">{r["pathogen"]}</span>'
                f'</div>'
            )
    return chr(10).join(cards)


# ═══════════════════════════════════════════════════════════════════════════
# CSS
# ═══════════════════════════════════════════════════════════════════════════
CSS = """
:root {
    --gold: #d4af37;
    --navy: #0a1628;
    --cyan: #06b6d4;
    --cyan-dark: #0891b2;
    --cyan-deep: #155e75;
    --cyan-light: #cffafe;
    --cyan-bg: #ecfeff;
    --emerald: #10b981;
    --amber: #f59e0b;
    --red: #dc2626;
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
.argus-nav .brand-name { font-weight: 900; font-size: 3.45em; letter-spacing: 2px; color: var(--gold); line-height: 1; }
.argus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.argus-nav .links { display: flex; gap: 3px; align-items: center; flex-wrap: wrap; }
.argus-nav .links a { color: #cbd5e1; text-decoration: none; padding: 7px 12px; border-radius: 6px; font-size: 0.84em; font-weight: 500; transition: all 0.15s; white-space: nowrap; }
.argus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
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
    font-size: 3.4em; font-weight: 900; color: var(--gold); letter-spacing: 2px;
    margin-bottom: 10px; line-height: 1.05;
    text-shadow: 0 4px 24px rgba(212,175,55,0.25);
}
.hero .hero-sub { font-size: 1.15em; color: #cbd5e1; margin-bottom: 20px; font-weight: 400; max-width: 720px; margin-left: auto; margin-right: auto; }
.hero .hero-desc { font-size: 1.0em; color: #cffafe; max-width: 820px; margin: 0 auto 32px; line-height: 1.65; }
.hero .hero-desc strong { color: #67e8f9; }
.hero-cta { display: inline-flex; gap: 12px; flex-wrap: wrap; justify-content: center; }
.btn-primary, .btn-secondary, .btn-geo {
    display: inline-flex; align-items: center; gap: 8px;
    padding: 14px 28px; border-radius: 10px; font-size: 1em; font-weight: 700;
    text-decoration: none; transition: all 0.15s;
    font-family: inherit; border: none; cursor: pointer;
}
.btn-primary { background: var(--gold); color: var(--navy); box-shadow: 0 8px 24px rgba(212,175,55,0.35); }
.btn-primary:hover { transform: translateY(-2px); box-shadow: 0 12px 32px rgba(212,175,55,0.5); background: #e0bc47; }
.btn-secondary { background: rgba(255,255,255,0.08); color: white; border: 2px solid rgba(255,255,255,0.2); }
.btn-secondary:hover { background: rgba(255,255,255,0.15); border-color: rgba(255,255,255,0.35); }
.btn-geo { background: linear-gradient(135deg, var(--cyan) 0%, var(--cyan-dark) 100%); color: white; box-shadow: 0 8px 24px rgba(6,182,212,0.4); }
.btn-geo:hover { transform: translateY(-2px); box-shadow: 0 12px 32px rgba(6,182,212,0.55); }
.btn-gold { background: var(--gold); color: var(--navy); box-shadow: 0 8px 24px rgba(212,175,55,0.35); }
.btn-gold:hover { transform: translateY(-2px); box-shadow: 0 12px 32px rgba(212,175,55,0.5); background: #e0bc47; }

.hero-tag {
    display: inline-block;
    margin-top: 20px;
    padding: 6px 18px;
    background: rgba(212,175,55,0.15);
    color: var(--gold);
    border: 1px solid rgba(212,175,55,0.4);
    border-radius: 20px;
    font-size: 0.78em;
    font-weight: 700;
    letter-spacing: 0.8px;
    text-transform: uppercase;
}

.data-status {
    max-width: 1300px;
    margin: 24px auto 0;
    padding: 18px 24px;
    background: rgba(255, 255, 255, 0.96);
    border-left: 5px solid var(--cyan);
    border-radius: 10px;
    color: #155e75;
    font-size: 0.94em;
    line-height: 1.65;
    box-shadow: 0 4px 16px rgba(0,0,0,0.15);
}
.data-status strong { color: #0891b2; font-weight: 800; }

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
.quote-banner .quote-author { font-size: 0.92em; color: var(--cyan); font-weight: 700; letter-spacing: 1px; text-transform: uppercase; transition: opacity 0.6s ease, transform 0.6s ease; }
.quote-banner .quote-dots { position: relative; z-index: 1; display: flex; justify-content: center; gap: 6px; margin-top: 22px; flex-wrap: wrap; max-width: 600px; }
.quote-banner .quote-dot { width: 6px; height: 6px; border-radius: 50%; background: rgba(255,255,255,0.15); transition: all 0.3s ease; }
.quote-banner .quote-dot.active { background: var(--cyan); width: 20px; border-radius: 3px; }
.quote-banner.fading .quote-text, .quote-banner.fading .quote-author { opacity: 0; transform: translateY(-6px); }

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
.featured-card p { color: #cffafe; font-size: 0.95em; line-height: 1.65; margin-bottom: 14px; }
.featured-card.serotype-card p { color: #fed7aa; }
.featured-card p strong { color: #f0f9ff; }
.featured-card.serotype-card p strong { color: #ffedd5; }
.featured-card .fc-stats { display: flex; flex-wrap: wrap; gap: 18px; font-size: 0.9em; color: #e0f2fe; }
.featured-card.serotype-card .fc-stats { color: #ffedd5; }
.featured-card .fc-stats > span { display: inline-flex; align-items: baseline; gap: 6px; }
.featured-card .fc-stats strong { color: var(--gold); font-size: 1.25em; font-weight: 800; font-family: 'SF Mono', Monaco, monospace; line-height: 1; }
.featured-card.serotype-card .fc-stats strong { color: #fb923c; }
.featured-card .fc-cta {
    position: relative; z-index: 1; background: var(--gold); color: var(--navy);
    padding: 14px 24px; border-radius: 12px; text-decoration: none;
    font-weight: 800; font-size: 0.95em; flex-shrink: 0;
    transition: all 0.2s; box-shadow: 0 8px 24px rgba(212,175,55,0.4);
    white-space: nowrap;
}
.featured-card.serotype-card .fc-cta { background: #fb923c; color: #431407; box-shadow: 0 8px 24px rgba(251,146,60,0.4); }
.featured-card .fc-cta:hover { transform: translateX(4px); box-shadow: 0 12px 32px rgba(212,175,55,0.6); background: #e0bc47; }
.featured-card.serotype-card .fc-cta:hover { background: #f97316; box-shadow: 0 12px 32px rgba(251,146,60,0.6); }
@media (max-width: 800px) {
    .featured-card { flex-direction: column; text-align: center; padding: 28px 22px; }
    .featured-card .fc-icon { font-size: 3.5em; }
    .featured-card .fc-body p { max-width: 100%; }
    .featured-card .fc-stats { justify-content: center; }
    .featured-card .fc-cta { width: 100%; text-align: center; }
}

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

.howto-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(240px, 1fr)); gap: 20px; margin-top: 12px; }
.howto-card { background: var(--card); border-radius: 14px; padding: 24px 22px; border: 1px solid var(--border); box-shadow: 0 2px 8px rgba(0,0,0,0.04); }
.howto-card .step { display: inline-block; background: var(--cyan); color: white; font-weight: 900; width: 32px; height: 32px; line-height: 32px; text-align: center; border-radius: 50%; font-size: 0.95em; margin-bottom: 12px; }
.howto-card h4 { color: var(--navy); margin-bottom: 6px; font-size: 1.05em; }
.howto-card p { font-size: 0.92em; color: var(--muted); line-height: 1.6; }
.howto-card code { background: #f1f5f9; padding: 2px 6px; border-radius: 4px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; color: #334155; }

.argus-strip-section { background: linear-gradient(135deg, #0a1628 0%, #1e1b4b 100%); padding: 48px 32px 40px; color: white; position: relative; overflow: hidden; }
.argus-strip-section::before {
    content: ''; position: absolute; inset: 0;
    background-image: radial-gradient(circle, rgba(212,175,55,0.1) 1px, transparent 1px);
    background-size: 32px 32px; opacity: 0.4; pointer-events: none;
}
.argus-strip-inner { max-width: 1300px; margin: 0 auto; position: relative; z-index: 1; }
.argus-strip-head { display: flex; align-items: center; gap: 16px; margin-bottom: 22px; padding-bottom: 16px; border-bottom: 2px solid rgba(212,175,55,0.25); }
.argus-strip-head .eye { font-size: 2.4em; line-height: 1; filter: drop-shadow(0 0 14px rgba(212,175,55,0.6)); }
.argus-strip-head .txt h3 { color: var(--gold); font-size: 1.5em; font-weight: 900; letter-spacing: 2px; margin-bottom: 2px; }
.argus-strip-head .txt p { color: #94a3b8; font-size: 0.85em; letter-spacing: 0.3px; }
.argus-mini-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(120px, 1fr)); gap: 10px; }
.argus-mini { background: rgba(255,255,255,0.05); border: 1px solid rgba(255,255,255,0.1); border-radius: 10px; padding: 12px 10px; text-decoration: none; color: inherit; display: flex; flex-direction: column; align-items: center; gap: 3px; transition: all 0.2s; text-align: center; cursor: default; }
a.argus-mini { cursor: pointer; }
.argus-mini:hover { background: rgba(255,255,255,0.09); border-color: var(--pc, #d4af37); transform: translateY(-2px); }
.argus-mini.current { background: rgba(6,182,212,0.2); border-color: rgba(6,182,212,0.65); }
.argus-mini .am-emoji { font-size: 1.5em; line-height: 1; }
.argus-mini .am-name { font-weight: 900; font-size: 0.82em; letter-spacing: 0.8px; color: var(--pc, #d4af37); }
.argus-mini .am-pathogen { font-size: 0.68em; color: #94a3b8; font-style: italic; }

.cite-block { background: linear-gradient(135deg, #ecfeff 0%, #f0fdff 100%); border-left: 6px solid var(--cyan); border-radius: 12px; padding: 26px 30px; max-width: 900px; }
.cite-block h3 { color: var(--cyan-deep); font-size: 1.15em; margin-bottom: 12px; display: flex; align-items: center; gap: 10px; }
.cite-block p { color: #155e75; font-size: 0.95em; line-height: 1.7; margin-bottom: 10px; }
.cite-block code { background: rgba(255,255,255,0.7); padding: 3px 8px; border-radius: 4px; font-family: 'SF Mono', Monaco, monospace; font-size: 0.85em; }

.argus-footer { background: var(--navy); color: #94a3b8; padding: 40px 32px; text-align: center; font-size: 0.88em; margin-top: 40px; border-top: 2px solid #06b6d433; }
.argus-footer .footer-line { margin: 8px 0; }
.argus-footer a { color: var(--gold); text-decoration: none; font-weight: 600; }
.argus-footer a:hover { text-decoration: underline; }
.argus-footer .full-name { color: #cbd5e1; font-size: 1em; letter-spacing: 0.2px; margin-bottom: 14px; }
.argus-footer .full-name strong { color: var(--gold); }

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
}
@media (max-width: 700px) {
    .argus-nav { padding: 14px 16px; }
    .section-title { font-size: 1.5em; }
    .quote-banner { padding: 40px 20px 32px; }
    .quote-banner .quote-text { font-size: 1.05em; }
    .quote-banner .quote-inner { min-height: 130px; }
}
"""


def build_html(stats, out_path):
    generated = stats["generated"]
    quotes_json = json.dumps(SCIENCE_QUOTES, ensure_ascii=False)
    argus_strip_html = build_argus_strip()

    def fmt(n):
        if n is None: return "—"
        if n >= 1_000_000: return f"{n/1_000_000:.1f}M"
        if n >= 1_000: return f"{n:,}"
        return str(n)

    if stats.get("year_min") and stats.get("year_max"):
        year_range = f"{stats['year_min']}–{stats['year_max']}"
    else:
        year_range = "—"

    hero_stats = [
        (fmt(stats["total"]),                     "Genomes",              ""),
        (fmt(stats.get("countries", 0)),          "Countries",            ""),
        (fmt(stats.get("sources", 0)),            "Source Categories",    ""),
        (fmt(stats.get("unique_sts", 0)),         "MLST STs",             ""),
        (fmt(stats.get("unique_otypes", 0)),      "O-Serotypes",          ""),
        (fmt(stats.get("amr_genes", 0)),          "AMR Gene Families",    ""),
        (fmt(stats.get("vir_genes", 0)),          "Virulence Families",   ""),
        (fmt(stats.get("checkm_pass", 0)),        "CheckM-validated",     "qc-stat"),
        (fmt(stats.get("gcf_count", 0)),          "With RefSeq",          "gcf-stat"),
        (year_range,                              "Collection Years",     ""),
    ]
    stats_html = "".join(
        f'<div class="stat {cls}">'
        f'<span class="num">{n}</span><span class="lbl">{l}</span></div>'
        for n, l, cls in hero_stats
    )

    def module_card(m):
        stat_val = fmt(stats.get(m["stat_key"], 0))
        return f'''
        <a class="module-card" href="{m["href"]}" style="--accent: {m["accent"]};">
            <div class="mc-top">
                <span class="mc-icon">{m["icon"]}</span>
                <div>
                    <div class="mc-title">{m["title"]}</div>
                    <div class="mc-sub">{m["subtitle"]}</div>
                </div>
            </div>
            <div class="mc-desc">{m["desc"]}</div>
            <div class="mc-stat">
                <span class="mc-stat-num">{stat_val}</span>
                <span class="mc-stat-lbl">{m["stat_label"]}</span>
                <span class="mc-arrow">→</span>
            </div>
        </a>'''

    typing_cards = "".join(module_card(m) for m in TYPING_MODULES)
    gene_cards   = "".join(module_card(m) for m in GENE_MODULES)

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>PSEUDA — Pseudomonas Unified Database for Analysis</title>
<meta name="description" content="A comprehensive genomic resource for Pseudomonas aeruginosa — MLST, PAST serotyping, AMR genes, virulence factors, and assembly QC across {fmt(stats['total'])} genomes.">
<style>
{CSS}
</style>
</head>
<body>

<nav class="argus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">💧</span>
        <span class="brand-text">
            <span class="brand-name">PSEUDA</span>
            <span class="brand-tagline">Pseudomonas Unified Database for Analysis</span>
        </span>
    </a>
    <div class="links">
        <a href="index.html" class="active">Home</a>
        <a href="pages/mlst.html">MLST</a>
        <a href="pages/past.html">PAST</a>
        <a href="pages/master.html">MASTER</a>
        <a href="pages/amr.html">AMR</a>
        <a href="pages/vir.html">Virulence</a>
        <a href="geography.html">Geography</a>
        <a href="statistics.html">Statistics</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="hero">
    <div class="hero-inner">
        <h1>PSEUDA</h1>
        <p class="hero-sub">Pseudomonas Unified Database for Analysis</p>
        <p class="hero-desc">
            Typing, serotyping, gene content, assembly QC, and epidemiological metadata for
            <strong>{stats['total']:,} public <em>P. aeruginosa</em> genomes</strong> —
            Pasteur MLST, O-antigen serotypes, AMR determinants, Type III/VI secretion effectors,
            CheckM-validated quality, plus <strong>country, source, host, and collection year</strong>.
            Filter. Verify. Download your accession list.
        </p>
        <div class="hero-cta">
            <a class="btn-primary" href="#modules">🧬 Explore Modules</a>
            <a class="btn-geo" href="geography.html">🌍 Geography &amp; QC</a>
            <a class="btn-geo" href="https://github.com/bbeckley-hub/pseudoscope" target="_blank">⚙ PseudoScope</a>
            <a class="btn-geo" href="https://github.com/bbeckley-hub/pseuda" target="_blank">⭐ Star on GitHub</a>
            <a class="btn-primary" href="downloads.html">📥 Download data</a>
        </div>
        <div style="margin-top: 18px;">
            <span class="hero-tag">v0.1.0 · {stats['total']:,} GENOMES · {stats['mlst_typed']:,} TYPED · {generated[:10]}</span>
        </div>
    </div>
</header>

<!-- Rotating quote -->
<section class="quote-banner" id="quote-banner">
    <div class="quote-inner">
        <span class="quote-mark">"</span>
        <p class="quote-text" id="quote-text">Loading inspiration…</p>
        <p class="quote-author" id="quote-author"></p>
    </div>
    <div class="quote-dots" id="quote-dots"></div>
</section>

<section class="stats-strip">
    <div class="stats-grid">
        {stats_html}
    </div>
    <div style="max-width:1400px;margin:20px auto 0;text-align:center;color:#bae6fd;font-size:0.82em;
                letter-spacing:0.3px;display:flex;flex-wrap:wrap;justify-content:center;gap:24px;">
        <span><strong style="color:#6ee7b7;">{stats.get('checkm_pass_pct', 0):.1f}%</strong> CheckM-validated (≥95/≤5)</span>
        <span><strong style="color:#c4b5fd;">{stats.get('gcf_pct', 0):.1f}%</strong> with RefSeq sibling</span>
        <span><strong style="color:#67e8f9;">{stats.get('country_pct', 0):.0f}%</strong> have country</span>
        <span><strong style="color:#67e8f9;">{stats.get('source_pct', 0):.0f}%</strong> have isolation source</span>
        <span><strong style="color:#67e8f9;">{stats.get('year_pct', 0):.0f}%</strong> have collection year</span>
    </div>
    <div class="data-status">
        <strong>📊 Data status:</strong> All <strong>{stats['total']:,}</strong> genomes are indexed with full metadata
        (country, source, host, year, CheckM, BUSCO, GC%, N50). Typing modules (MLST, PAST, AMR, Virulence)
        are processed in batches — currently <strong>{stats['mlst_typed']:,}</strong> genomes typed for MLST and PAST,
        <strong>{stats['amr_genomes']:,}</strong> for AMR and Virulence. Typing coverage will fill in progressively
        without any change to this site.
    </div>
</section>

<!-- Featured: Geography + Serotype -->
<section class="featured-section">
    <div class="featured-grid">

        <div class="featured-card">
            <div class="fc-icon">🌍</div>
            <div class="fc-body">
                <h3>Geography &amp; Assembly QC</h3>
                <p>
                    Every genome linked to its <strong>country</strong>,
                    <strong>isolation source</strong>, <strong>host</strong>, and
                    <strong>collection year</strong>, plus
                    <strong>CheckM completeness/contamination</strong>, BUSCO scores,
                    N50, GC%, and sequencing platform — all filterable, all exportable.
                </p>
                <div class="fc-stats">
                    <span><strong>{fmt(stats.get('countries', 0))}</strong> countries</span>
                    <span><strong>{fmt(stats.get('sources', 0))}</strong> sources</span>
                    <span><strong>{fmt(stats.get('checkm_pass', 0))}</strong> CheckM-validated</span>
                </div>
            </div>
            <a class="fc-cta" href="geography.html">Explore →</a>
        </div>

        <div class="featured-card serotype-card">
            <div class="fc-icon">🏷️</div>
            <div class="fc-body">
                <h3>O-Antigen Serotypes</h3>
                <p>
                    <strong>O6</strong> and <strong>O11</strong> are the dominant
                    MDR-associated serotypes globally — together causing roughly half
                    of hospital-acquired <em>P. aeruginosa</em> infections. Both are
                    current targets of investigational O-polysaccharide conjugate vaccines.
                </p>
                <div class="fc-stats">
                    <span><strong>{fmt(stats.get('o6_count', 0))}</strong> O6</span>
                    <span><strong>{fmt(stats.get('o11_count', 0))}</strong> O11</span>
                    <span><strong>{stats.get('o6_o11_pct', 0):.1f}%</strong> combined</span>
                </div>
            </div>
            <a class="fc-cta" href="past.html">Explore →</a>
        </div>

    </div>
</section>

<!-- Typing + QC modules -->
<section class="section" id="modules">
    <h2 class="section-title">🧫 Typing &amp; QC Modules</h2>
    <p class="section-sub">
        Three integrated typing and QC modules. Each page supports live search,
        multi-column filtering, row selection, and accession export. Every page
        carries the full assembly QC column set behind the ⚙ Columns panel.
    </p>
    <div class="module-grid">
        {typing_cards}
    </div>
</section>

<!-- Gene modules -->
<section class="section" style="background: linear-gradient(180deg, #f8fafc 0%, #ffffff 100%);">
    <h2 class="section-title">💊 Gene-Based Genome Retrieval</h2>
    <p class="section-sub">
        Search and retrieve genomes by antimicrobial resistance or virulence gene content.
        Pick up to 5 genes per query, switch between Match ANY and Match ALL,
        and download the accession list directly. Only clinically meaningful gene families
        are exposed — variants collapse to family, cross-database duplicates counted once.
    </p>
    <div class="module-grid">
        {gene_cards}
    </div>
</section>

<!-- How to use -->
<section class="section" style="background: #ffffff;">
    <h2 class="section-title">🚀 How to Use PSEUDA</h2>
    <p class="section-sub">
        Four steps from query to genome download — no installation, no account, no limits.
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
            <p>Click <strong>🧬 Accessions</strong> to download a plain-text list of matching genome accession IDs — one per line.</p>
        </div>
        <div class="howto-card">
            <span class="step">4</span>
            <h4>Download genomes</h4>
            <p>Feed the list to NCBI:
            <code>datasets download genome accession --inputfile list.txt</code> — that's it.</p>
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
            {argus_strip_html}
        </div>
    </div>
</section>

<!-- Cite -->
<section class="section" style="padding-top: 0;">
    <div class="cite-block">
        <h3>📚 Please cite PSEUDA</h3>
        <p>
            If you use PSEUDA in your research, please cite the underlying pipeline:
        </p>
        <p>
            <strong>Pipeline:</strong> Beckley B. PseudoScope: a species-specific
            bioinformatics suite for rapid and accessible <em>Pseudomonas aeruginosa</em>
            genomic analysis. <em>GitHub</em> 2026.
            <a href="https://github.com/bbeckley-hub/pseudoscope" target="_blank" style="color:#0891b2;">github.com/bbeckley-hub/pseudoscope</a>
        </p>
        <p>
            <strong>Metadata:</strong> BioSample records from the NCBI Assembly database —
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
    <div class="footer-line full-name">
        <strong>PSEUDA</strong> — Pseudomonas Unified Database for Analysis
    </div>
    <div class="footer-line">
        Part of the <strong style="color:#d4af37;">ARGUS</strong> family ·
        University of Ghana Medical School · Department of Medical Biochemistry · MIT License
    </div>
    <div class="footer-line">
        <a href="https://github.com/bbeckley-hub/pseuda">⭐ Star on GitHub</a> ·
        <a href="https://argus-db.org/" target="_blank">ARGUS</a> ·
        <a href="mailto:brownbeckley94@gmail.com">Contact</a> ·
        Data updated {generated}
    </div>
</footer>

<script>
(function() {{
    const QUOTES = {quotes_json};
    const ROTATE_MS = 10000;
    const banner   = document.getElementById('quote-banner');
    const textEl   = document.getElementById('quote-text');
    const authorEl = document.getElementById('quote-author');
    const dotsEl   = document.getElementById('quote-dots');
    let idx = Math.floor(Math.random() * QUOTES.length);
    dotsEl.innerHTML = QUOTES.map(() => '<span class="quote-dot"></span>').join('');
    const dots = dotsEl.querySelectorAll('.quote-dot');
    function show(i) {{
        const q = QUOTES[i];
        textEl.textContent = q.text;
        authorEl.textContent = '— ' + q.author;
        dots.forEach((d, k) => d.classList.toggle('active', k === i));
    }}
    function rotate() {{
        banner.classList.add('fading');
        setTimeout(() => {{
            idx = (idx + 1) % QUOTES.length;
            show(idx);
            banner.classList.remove('fading');
        }}, 600);
    }}
    show(idx);
    setInterval(rotate, ROTATE_MS);
}})();
</script>

</body>
</html>'''

    out_path.write_text(html, encoding="utf-8")
    return out_path


def main():
    ap = argparse.ArgumentParser(description="Generate the PSEUDA landing page")
    ap.add_argument("--dir", default=".", help="Directory with merged TSVs")
    ap.add_argument("-o", "--output", default="index.html", help="Output HTML path")
    args = ap.parse_args()

    # Default paths: <script>/../merged and <script>/../docs/index.html
    _ROOT = Path(__file__).resolve().parent.parent
    merged = Path(args.dir).resolve() if args.dir != "." else (_ROOT / "merged")
    out_path = Path(args.output) if Path(args.output).is_absolute() else (_ROOT / "docs" / args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("PSEUDA LANDING PAGE GENERATOR")
    print("=" * 60)

    stats = collect_stats(merged)

    print()
    print(f"   Total genomes:      {stats['total']:,}")
    print(f"   Countries:          {stats.get('countries', 0):,}  ({stats.get('country_pct', 0):.1f}%)")
    print(f"   Sources:            {stats.get('sources', 0):,}  ({stats.get('source_pct', 0):.1f}%)")
    print(f"   Hosts:              {stats.get('hosts', 0):,}  ({stats.get('host_pct', 0):.1f}%)")
    yr_min, yr_max = stats.get("year_min"), stats.get("year_max")
    print(f"   Year range:         {yr_min}–{yr_max}  ({stats.get('year_pct', 0):.1f}%)" if yr_min else "   Year range:         —")
    print()
    print(f"   CheckM pass:        {stats['checkm_pass']:,}  ({stats.get('checkm_pass_pct', 0):.1f}%)")
    print(f"   CheckM unassessed:  {stats['checkm_unassessed']:,}")
    print(f"   With RefSeq (GCF):  {stats['gcf_count']:,}  ({stats.get('gcf_pct', 0):.1f}%)")
    print()
    print(f"   MLST typed:         {stats['mlst_typed']:,}  ({stats['mlst_assigned']:,} assigned)")
    print(f"   Unique STs:         {stats['unique_sts']:,}")
    print(f"   PAST typed:         {stats['past_typed']:,}  ({stats['past_assigned']:,} assigned)")
    print(f"   Unique O-types:     {stats['unique_otypes']:,}")
    print(f"   O6 + O11:           {stats['o6_count'] + stats['o11_count']:,}  ({stats.get('o6_o11_pct', 0):.1f}% of typed)")
    print()
    print(f"   AMR gene families:  {stats['amr_genes']:,}  ({stats['amr_genomes']:,} genomes annotated)")
    print(f"   Virulence families: {stats['vir_genes']:,}  ({stats['vir_genomes']:,} genomes annotated)")
    print()
    print(f"   Quotes loaded:      {len(SCIENCE_QUOTES)}")

    print()
    print("🎨 Building HTML...")
    build_html(stats, out_path)
    print(f"✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()