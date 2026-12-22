#!/usr/bin/env python3
"""
generate_lineages.py — SAURUS lineage reference page.

Reads:   staphscope_lineage_db.py   (LINEAGE_DATABASE dict — CC-level metadata)
         cc_analysis.json           (from analyze_lineages.py)
Writes:  lineages.html              (self-contained)

Author: Brown Beckley
"""

import csv
import json
import importlib.util
import argparse
from pathlib import Path
from datetime import datetime

_GENERATED_AT = datetime.now().strftime('%Y-%m-%d %H:%M')

ACCENT = "#8b5cf6"  # purple


# ---------------------------------------------------------------------------
# Load lineage DB from sidecar Python module
# ---------------------------------------------------------------------------
def load_lineage_db(path):
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found. Save the StaphScope LINEAGE_DATABASE dict there."
        )
    spec = importlib.util.spec_from_file_location("lineage_db", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return getattr(mod, "LINEAGE_DATABASE", {})


# ---------------------------------------------------------------------------
# Enrich each CC with sample data from cc_analysis.json
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# ST -> CC lookup + per-CC accession index, built from mlst_all.tsv
# ---------------------------------------------------------------------------
def _normalize_acc(raw):
    """Strip .fna / .fasta / .fa suffixes."""
    s = str(raw or "").strip()
    for ext in (".fna", ".fasta", ".fa"):
        if s.endswith(ext):
            s = s[: -len(ext)]
    return s


def _norm_st(raw):
    """Canonicalise an ST string: '5' -> 'ST5', 'ST5' -> 'ST5'."""
    s = str(raw or "").strip()
    if not s or s in ("ND", "NA", "-", "Not Assigned"):
        return ""
    if not s.upper().startswith("ST"):
        s = f"ST{s}"
    return s


def build_st_to_cc_from_cc_txt(cc_path):
    """Majority-vote ST -> CC lookup from cc.txt.

    cc.txt is Shelenkov's GCA-accession -> CC -> ST mapping. We ignore the
    accession column entirely and use only the ST -> CC relationship, which
    is deterministic and stable. Returns {ST_display: CC_display}.
    """
    from collections import Counter, defaultdict

    cc_path = Path(cc_path)
    if not cc_path.exists():
        print(f"  WARN  {cc_path} not found")
        return {}

    votes = defaultdict(Counter)
    with open(cc_path, encoding="utf-8") as f:
        first = f.readline()
        if not first.startswith("#"):
            f.seek(0)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            cc = parts[1].strip()
            st = _norm_st(parts[2])
            if not cc or not st or cc == "NA":
                continue
            votes[st][cc] += 1

    lookup = {st: c.most_common(1)[0][0] for st, c in votes.items()}
    print(f"  ST->CC lookup: {len(lookup)} unique STs mapped")
    return lookup


def build_cc_index_from_mlst(mlst_path, st_to_cc):
    """Return (cc_to_accessions, cc_to_count) from mlst_all.tsv.

    cc_to_accessions: {CC: sorted list of normalized accessions}
    cc_to_count:      {CC: int}
    """
    from collections import defaultdict

    mlst_path = Path(mlst_path)
    if not mlst_path.exists():
        print(f"  WARN  {mlst_path} not found")
        return {}, {}

    cc_to_acc = defaultdict(list)
    unmapped = 0
    total = 0

    import csv
    with open(mlst_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            total += 1
            acc = _normalize_acc(row.get("accession", ""))
            if not acc:
                continue
            st = _norm_st(row.get("ST", ""))
            if not st:
                unmapped += 1
                continue
            cc = st_to_cc.get(st)
            if not cc:
                unmapped += 1
                continue
            cc_to_acc[cc].append(acc)

    cc_to_count = {cc: len(accs) for cc, accs in cc_to_acc.items()}
    print(f"  MLST rows read: {total:,}")
    print(f"  Accessions mapped to CC: {sum(cc_to_count.values()):,}")
    print(f"  Unmapped (no ST or no CC): {unmapped:,}")
    print(f"  Unique CCs in mlst_all: {len(cc_to_count)}")

    return dict(cc_to_acc), cc_to_count


def load_lineage_counts(merged_dir):
    """Convenience: build ST->CC + per-CC counts from the merged dir.

    Returns (st_to_cc, cc_to_acc, cc_to_count).
    """
    merged_dir = Path(merged_dir)
    st_to_cc = build_st_to_cc_from_cc_txt(merged_dir / "cc.txt")
    cc_to_acc, cc_to_count = build_cc_index_from_mlst(
        merged_dir / "mlst_all.tsv", st_to_cc
    )
    return st_to_cc, cc_to_acc, cc_to_count


def enrich(lineage_db, analysis):
    """Add live_stats to each CC entry."""
    # Use the mlst_all-derived cc_to_count passed in as `analysis` (a dict
    # of CC -> count). If it looks like a cc_analysis.json structure, fall
    # back to the old behaviour.
    if isinstance(analysis, dict) and "top_ccs" in analysis:
        # Legacy path — old cc_analysis.json
        top_ccs = {x["cc"]: x["n"] for x in analysis.get("top_ccs", [])}
        covered = {x["cc"]: x["n"] for x in analysis.get("covered_ccs", [])}
        uncovered = {x["cc"]: x["n"] for x in analysis.get("uncovered_ccs", [])}
    else:
        # New path — analysis is {CC: count}
        top_ccs = dict(analysis)
        covered = dict(analysis)
        uncovered = {}

    # Load per-CC top STs from cc.txt
    cc_top_sts = {}
    cc_path = Path("cc.txt")
    if cc_path.exists():
        from collections import defaultdict, Counter
        cc_sts = defaultdict(Counter)
        with open(cc_path, encoding="utf-8") as f:
            first = f.readline()  # header
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                cc = parts[1].strip()
                st = parts[2].strip()
                if cc and cc != "NA" and st and st != "ND":
                    cc_sts[cc][st] += 1
        cc_top_sts = {cc: cnt.most_common(6) for cc, cnt in cc_sts.items()}

    enriched = []
    for cc, data in lineage_db.items():
        n = top_ccs.get(cc, 0)
        entry = {
            "cc": cc,
            "name": data.get("primary_name", cc),
            "type": data.get("type", "Unknown"),
            "risk_level": data.get("risk_level", "UNKNOWN"),
            "outbreak_potential": data.get("outbreak_potential", "UNKNOWN"),
            "sequence_types": data.get("sequence_types", []),
            "spa_types": data.get("common_spa_types", []),
            "sccmec_types": data.get("sccmec_types", []),
            "regions": data.get("geographic_distribution", {}).get("regions", []),
            "geo_notes": data.get("geographic_distribution", {}).get("notes", ""),
            "prevalence": data.get("geographic_distribution", {}).get("prevalence", ""),
            "virulence": data.get("virulence_profile", {}),
            "resistance": data.get("resistance_profile", {}),
            "clinical": data.get("clinical_significance", ""),
            "refs": data.get("key_references", []),
            "subtypes": data.get("subtypes", []),
            "n_samples": n,
            "top_sts": cc_top_sts.get(cc, []),
            "in_dataset": n > 0,
        }
        enriched.append(entry)

    # Add any CCs present in data but missing from DB (e.g. CC93)
    known = {e["cc"] for e in enriched}
    for cc, n in top_ccs.items():
        if cc not in known:
            enriched.append({
                "cc": cc,
                "name": f"{cc} (unclassified)",
                "type": "Unknown",
                "risk_level": "UNKNOWN",
                "outbreak_potential": "UNKNOWN",
                "sequence_types": [],
                "spa_types": [],
                "sccmec_types": [],
                "regions": [],
                "geo_notes": "",
                "prevalence": "",
                "virulence": {},
                "resistance": {},
                "clinical": "Lineage not yet in the reference database.",
                "refs": [],
                "subtypes": [],
                "n_samples": n,
                "top_sts": cc_top_sts.get(cc, []),
                "in_dataset": True,
            })

    # Sort: in-dataset first, then by sample count desc, then alphabetic
    enriched.sort(key=lambda e: (-e["n_samples"], e["cc"]))
    return enriched


# ---------------------------------------------------------------------------
# CSS
# ---------------------------------------------------------------------------
CSS = """
:root {
    --gold: #d4af37; --navy: #0a1628; --accent: __ACCENT__;
    --bg: #f8fafc; --card: #fff; --text: #1e293b;
    --muted: #64748b; --border: #e2e8f0;
}
* { margin: 0; padding: 0; box-sizing: border-box; }
body {
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.5;
}
.saurus-nav {
    background: var(--navy); color: #fff; padding: 20px 32px;
    display: flex; align-items: center; justify-content: space-between;
    gap: 24px; box-shadow: 0 2px 12px rgba(0,0,0,0.1);
    position: sticky; top: 0; z-index: 100;
}
.saurus-nav .brand { display: flex; align-items: center; gap: 20px; text-decoration: none; flex-shrink: 0; }
.saurus-nav .brand-emoji { font-size: 5.6em; line-height: 1; }
.saurus-nav .brand-text { display: flex; flex-direction: column; gap: 3px; }
.saurus-nav .brand-name { font-weight: 800; font-size: 3.45em; letter-spacing: 1px; color: var(--gold); line-height: 1; }
.saurus-nav .brand-tagline { font-size: 1.0em; font-weight: 400; color: #94a3b8; line-height: 1.15; max-width: 520px; }
.saurus-nav .links { display: flex; gap: 2px; flex-wrap: wrap; }
.saurus-nav .links a { color: #cbd5e1; text-decoration: none; padding: 6px 10px; border-radius: 6px; font-size: 0.85em; font-weight: 500; }
.saurus-nav .links a:hover { background: rgba(255,255,255,0.08); color: white; }
.saurus-nav .links a.active { background: var(--gold); color: var(--navy); font-weight: 600; }

.page-header { background: linear-gradient(135deg, #4c1d95 0%, var(--navy) 100%); color: white; padding: 40px 32px 32px; }
.page-header h1 { font-size: 2.2em; margin-bottom: 6px; font-weight: 700; }
.page-header .subtitle { color: #ddd6fe; font-size: 1.05em; margin-bottom: 20px; }
.stat-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 14px; max-width: 1400px; }
.stat-card { background: rgba(255,255,255,0.06); border: 1px solid rgba(255,255,255,0.1); border-radius: 10px; padding: 14px 16px; }
.stat-card .value { font-size: 1.7em; font-weight: 800; color: var(--gold); line-height: 1.1; }
.stat-card .label { font-size: 0.78em; color: #cbd5e1; text-transform: uppercase; letter-spacing: 0.5px; margin-top: 4px; }

main { max-width: 1500px; margin: 0 auto; padding: 28px 32px 60px; }

/* Controls */
.controls {
    background: var(--card); border-radius: 12px; padding: 16px 20px;
    border: 1px solid var(--border); box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    margin-bottom: 20px; display: flex; flex-wrap: wrap; gap: 12px; align-items: center;
}
.search-wrap { position: relative; flex: 1; min-width: 260px; }
.search-wrap input {
    width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none;
}
.search-wrap input:focus { border-color: var(--accent); box-shadow: 0 0 0 3px __ACCENT__22; }
.search-wrap::before { content: '🔍'; position: absolute; left: 14px; top: 50%; transform: translateY(-50%); opacity: 0.6; }
.filter-label { display: flex; flex-direction: column; gap: 2px;
    font-size: 0.78em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.3px; }
.filter-select {
    padding: 9px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.9em; font-family: inherit; color: var(--text);
    min-width: 140px; cursor: pointer; outline: none;
}
.filter-select:focus { border-color: var(--accent); }
.toggle-wrap { display: flex; align-items: center; gap: 8px; font-size: 0.88em;
    font-weight: 600; color: var(--text); padding: 8px 12px;
    background: #f1f5f9; border-radius: 8px; cursor: pointer; }
.toggle-wrap input { cursor: pointer; }
.result-count { font-size: 0.88em; color: var(--muted); font-weight: 700; margin-left: auto; }

/* Grid */
.lineage-grid {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(380px, 1fr));
    gap: 18px;
}
.card {
    background: var(--card); border-radius: 14px;
    border: 1px solid var(--border); overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    transition: all 0.2s;
}
.card:hover { box-shadow: 0 8px 24px rgba(0,0,0,0.1); transform: translateY(-2px); }
.card.no-samples { opacity: 0.7; }
.card.no-samples:hover { opacity: 1; }

.card-head {
    padding: 16px 18px; display: flex; align-items: flex-start; gap: 12px;
    border-bottom: 1px solid var(--border);
    background: linear-gradient(135deg, #faf5ff 0%, #ffffff 100%);
}
.card-head.clickable { cursor: pointer; user-select: none; }
.card-head.clickable:hover { background: linear-gradient(135deg, #f3e8ff 0%, #faf5ff 100%); }
.cc-badge {
    display: inline-flex; align-items: center; justify-content: center;
    padding: 6px 12px; border-radius: 8px; font-weight: 900; font-size: 0.95em;
    font-family: 'SF Mono', Monaco, monospace; white-space: nowrap;
    background: #4c1d95; color: #ddd6fe; flex-shrink: 0;
}
.cc-badge.ha { background: #991b1b; color: #fee2e2; }
.cc-badge.ca { background: #1e40af; color: #dbeafe; }
.cc-badge.la { background: #92400e; color: #fef3c7; }
.cc-badge.unk { background: #64748b; color: #e2e8f0; }
.card-title { flex: 1; }
.card-name { font-weight: 800; color: var(--navy); font-size: 1.05em; line-height: 1.2; }
.card-sub { font-size: 0.82em; color: var(--muted); margin-top: 3px; font-weight: 600; }
.card-n {
    font-size: 1.35em; font-weight: 900; color: var(--accent);
    font-family: 'SF Mono', Monaco, monospace; text-align: right; flex-shrink: 0;
    line-height: 1;
}
.card-n-lbl { font-size: 0.65em; color: var(--muted); text-transform: uppercase;
    letter-spacing: 0.5px; font-weight: 700; text-align: right; margin-top: 2px; }

.card-body { padding: 14px 18px; }
.badges { display: flex; flex-wrap: wrap; gap: 5px; margin-bottom: 12px; }
.badge {
    display: inline-block; padding: 3px 10px; border-radius: 10px;
    font-size: 0.75em; font-weight: 700; letter-spacing: 0.2px;
}
.badge.risk-high { background: #fee2e2; color: #991b1b; }
.badge.risk-medium { background: #fef3c7; color: #92400e; }
.badge.risk-low { background: #d1fae5; color: #065f46; }
.badge.risk-unknown { background: #f1f5f9; color: #64748b; }
.badge.obp-veryhigh { background: #dc2626; color: white; }
.badge.obp-high { background: #ea580c; color: white; }
.badge.obp-medium { background: #f59e0b; color: white; }
.badge.obp-low { background: #10b981; color: white; }
.badge.type { background: #ede9fe; color: #5b21b6; }

.st-list { display: flex; flex-wrap: wrap; gap: 2px; margin-bottom: 10px; }
.st-chip {
    display: inline-block; padding: 2px 8px; border-radius: 8px;
    background: #dbeafe; color: #1e40af;
    font-family: 'SF Mono', Monaco, monospace;
    font-weight: 700; font-size: 0.75em;
}
.st-chip .n { color: #1e40af; opacity: 0.7; margin-left: 3px; }

.detail-section { margin: 12px 0; padding-top: 10px; border-top: 1px dashed var(--border); }
.detail-label {
    font-size: 0.72em; font-weight: 800; color: var(--muted);
    text-transform: uppercase; letter-spacing: 0.5px; margin-bottom: 6px;
}
.detail-text { font-size: 0.88em; color: #475569; line-height: 1.55; }
.tag-list { display: flex; flex-wrap: wrap; gap: 2px; }
.tag {
    display: inline-block; padding: 2px 8px; border-radius: 8px;
    background: #f1f5f9; color: #334155;
    font-size: 0.75em; font-weight: 600;
    font-family: 'SF Mono', Monaco, monospace;
}
.tag.tox { background: #fee2e2; color: #991b1b; }
.tag.res { background: #ffedd5; color: #9a3412; }

.refs-list { font-size: 0.78em; color: var(--muted); line-height: 1.7; }
.refs-list a { color: var(--accent); text-decoration: none; font-weight: 600; }
.refs-list a:hover { text-decoration: underline; }

/* Expand/collapse toggle */
.expand-btn {
    display: block; width: 100%; padding: 8px;
    background: transparent; border: none; border-top: 1px solid var(--border);
    color: var(--accent); font-weight: 700; font-size: 0.82em;
    cursor: pointer; font-family: inherit;
    transition: background 0.15s;
}
.expand-btn:hover { background: #faf5ff; }
.card-expanded { display: none; }
.card.expanded .card-expanded { display: block; }
.card.expanded .expand-btn::after { content: ' ▲'; }
.card:not(.expanded) .expand-btn::after { content: ' ▼'; }

/* Export button */
.export-btn {
    display: inline-block; padding: 6px 14px; border-radius: 8px;
    background: var(--accent); color: white; text-decoration: none;
    font-size: 0.82em; font-weight: 700; border: none; cursor: pointer;
    font-family: inherit; transition: all 0.15s; margin-top: 8px;
}
.export-btn:hover { transform: translateY(-1px); box-shadow: 0 4px 12px __ACCENT__55; }
.export-btn:disabled { opacity: 0.4; cursor: not-allowed; }

.empty-state { text-align: center; padding: 60px 20px; color: var(--muted); grid-column: 1/-1; }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }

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
    .lineage-grid { grid-template-columns: 1fr; }
}
"""


JS = """
const LINEAGES = __LINEAGES__;
const STATS = __STATS__;

const searchInput = document.getElementById('search');
const typeFilter = document.getElementById('type-filter');
const sortSelect = document.getElementById('sort');
const showAllToggle = document.getElementById('show-all');
const grid = document.getElementById('grid');
const resultCount = document.getElementById('result-count');

function esc(s) {
    return String(s == null ? '' : s)
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

function typeClass(t) {
    const u = (t || '').toUpperCase();
    if (u.includes('HA') || u.includes('HEALTHCARE')) return 'ha';
    if (u.includes('CA') || u.includes('COMMUNITY')) return 'ca';
    if (u.includes('LA') || u.includes('LIVESTOCK')) return 'la';
    if (u.includes('ANIMAL')) return 'la';
    return 'unk';
}
function riskClass(r) {
    const u = (r || '').toUpperCase();
    if (u === 'HIGH' || u === 'VERY HIGH') return 'risk-high';
    if (u === 'MEDIUM') return 'risk-medium';
    if (u === 'LOW') return 'risk-low';
    return 'risk-unknown';
}
function obpClass(o) {
    const u = (o || '').toUpperCase().replace(/\\s+/g, '');
    if (u.startsWith('VERYHIGH')) return 'obp-veryhigh';
    if (u.startsWith('HIGH')) return 'obp-high';
    if (u.startsWith('MEDIUM')) return 'obp-medium';
    if (u.startsWith('LOW')) return 'obp-low';
    return '';
}

function renderCard(e) {
    const tCls = typeClass(e.type);
    const risk = riskClass(e.risk_level);
    const obp = obpClass(e.outbreak_potential);
    const subtypes = (e.subtypes || []).length
        ? '<span class="badge type">' + e.subtypes.slice(0,3).map(esc).join(' · ') + '</span>'
        : '';
    const topSts = (e.top_sts || []).slice(0, 8).map(
        ([st, n]) => '<span class="st-chip">' + esc(st) + '<span class="n">' + n + '</span></span>'
    ).join('');
    const spaTags = (e.spa_types || []).map(s => '<span class="tag">' + esc(s) + '</span>').join('');
    const sccTags = (e.sccmec_types || []).map(s => '<span class="tag">' + esc(s) + '</span>').join('');

    const vir = e.virulence || {};
    const virTags = []
        .concat((vir.toxins || []).map(x => '<span class="tag tox">' + esc(x) + '</span>'))
        .concat((vir.adhesins || []).map(x => '<span class="tag">' + esc(x) + '</span>'))
        .concat((vir.immune_evasion || []).map(x => '<span class="tag">' + esc(x) + '</span>'))
        .concat((vir.enzymes || []).map(x => '<span class="tag">' + esc(x) + '</span>'))
        .concat((vir.other || []).map(x => '<span class="tag">' + esc(x) + '</span>'))
        .concat((vir.clinical ? [vir.clinical] : []).map(x => '<span class="tag">' + esc(x) + '</span>'))
        .join('');

    const res = e.resistance || {};
    const resTags = []
        .concat((res.antimicrobial_classes || []).map(x => '<span class="tag res">' + esc(x) + '</span>'))
        .concat((res.common_genes || []).map(x => '<span class="tag">' + esc(x) + '</span>'))
        .join('');

    const regions = (e.regions || []).map(r => '<span class="tag">' + esc(r) + '</span>').join('');

    const refs = (e.refs || [])
        .map(r => {
            const s = String(r);
            if (s.startsWith('PMID:')) {
                const id = s.replace('PMID:', '').trim();
                return '<a href="https://pubmed.ncbi.nlm.nih.gov/' + id + '/" target="_blank">PMID:' + id + '</a>';
            }
            if (s.startsWith('http')) {
                return '<a href="' + esc(s) + '" target="_blank">' + esc(s.slice(0, 60)) + '</a>';
            }
            return esc(s);
        }).join(' · ');

    const nSamples = e.n_samples || 0;
    const hasSamples = nSamples > 0;
    const exportBtn = hasSamples
        ? '<button class="export-btn" data-cc="' + esc(e.cc) + '">🧬 Export ' + nSamples.toLocaleString() + ' accessions</button>'
        : '<button class="export-btn" disabled>No samples in current dataset</button>';

    return '<div class="card ' + (hasSamples ? '' : 'no-samples') + '" data-cc="' + esc(e.cc) + '" data-type="' + esc(e.type) + '" data-n="' + nSamples + '">' +
        '<div class="card-head clickable" onclick="toggleCard(this)">' +
            '<span class="cc-badge ' + tCls + '">' + esc(e.cc) + '</span>' +
            '<div class="card-title">' +
                '<div class="card-name">' + esc(e.name) + '</div>' +
                '<div class="card-sub">' + esc(e.type) + '</div>' +
            '</div>' +
            '<div>' +
                '<div class="card-n">' + nSamples.toLocaleString() + '</div>' +
                '<div class="card-n-lbl">samples</div>' +
            '</div>' +
        '</div>' +
        '<div class="card-body">' +
            '<div class="badges">' +
                (obp ? '<span class="badge ' + obp + '">Outbreak: ' + esc(e.outbreak_potential) + '</span>' : '') +
                '<span class="badge ' + risk + '">Risk: ' + esc(e.risk_level) + '</span>' +
                subtypes +
            '</div>' +
            (topSts ? '<div class="detail-label">Top STs in SAURUS</div><div class="st-list">' + topSts + '</div>' : '') +
            (spaTags ? '<div class="detail-label">Common spa types</div><div class="tag-list">' + spaTags + '</div>' : '') +
            '<div class="card-expanded">' +
                (sccTags ? '<div class="detail-section"><div class="detail-label">SCCmec types</div><div class="tag-list">' + sccTags + '</div></div>' : '') +
                (virTags ? '<div class="detail-section"><div class="detail-label">Virulence profile</div><div class="tag-list">' + virTags + '</div></div>' : '') +
                (resTags ? '<div class="detail-section"><div class="detail-label">Resistance profile</div><div class="tag-list">' + resTags + '</div></div>' : '') +
                (regions ? '<div class="detail-section"><div class="detail-label">Geographic distribution</div><div class="tag-list">' + regions + '</div></div>' : '') +
                (e.geo_notes ? '<div class="detail-section"><div class="detail-label">Notes</div><div class="detail-text">' + esc(e.geo_notes) + '</div></div>' : '') +
                (e.clinical ? '<div class="detail-section"><div class="detail-label">Clinical significance</div><div class="detail-text">' + esc(e.clinical) + '</div></div>' : '') +
                (refs ? '<div class="detail-section"><div class="detail-label">References</div><div class="refs-list">' + refs + '</div></div>' : '') +
                (hasSamples ? '<div class="detail-section">' + exportBtn + '</div>' : '') +
            '</div>' +
        '</div>' +
        '<button class="expand-btn" onclick="toggleCard(this.parentNode.querySelector(\\'.card-head\\'))">Details</button>' +
    '</div>';
}

window.toggleCard = function(head) {
    const card = head.parentNode;
    card.classList.toggle('expanded');
    const btn = card.querySelector('.expand-btn');
    btn.textContent = card.classList.contains('expanded') ? 'Hide' : 'Details';
};

function renderStats() {
    const statRow = document.getElementById('stat-row');
    const cards = [
        { v: STATS.total_lineages.toLocaleString(), l: 'Total lineages' },
        { v: STATS.in_dataset.toLocaleString(), l: 'In current dataset' },
        { v: STATS.total_samples.toLocaleString(), l: 'Samples with CC' },
        { v: STATS.unique_sts.toLocaleString(), l: 'Unique STs' },
        { v: STATS.top_cc, l: 'Most common CC' },
        { v: STATS.top_cc_n.toLocaleString(), l: 'Samples in top CC' },
    ];
    statRow.innerHTML = cards.map(c =>
        '<div class="stat-card"><div class="value">' + c.v + '</div><div class="label">' + c.l + '</div></div>'
    ).join('');
}

function applyFilters() {
    const term = (searchInput.value || '').toLowerCase().trim();
    const type = typeFilter.value;
    const sort = sortSelect.value;
    const showAll = showAllToggle.checked;

    let list = LINEAGES.filter(e => {
        if (!showAll && !e.in_dataset) return false;
        if (type && typeClass(e.type) !== type) return false;
        if (term) {
            const hay = (e.cc + ' ' + e.name + ' ' + (e.sequence_types || []).join(' ')).toLowerCase();
            if (!hay.includes(term)) return false;
        }
        return true;
    });

    list.sort((a, b) => {
        if (sort === 'name') return a.cc.localeCompare(b.cc);
        if (sort === 'samples') return b.n_samples - a.n_samples;
        if (sort === 'risk') {
            const order = { 'VERY HIGH': 0, 'HIGH': 1, 'MEDIUM': 2, 'LOW': 3, 'UNKNOWN': 4 };
            return (order[a.risk_level] || 9) - (order[b.risk_level] || 9);
        }
        return a.cc.localeCompare(b.cc);
    });

    if (list.length === 0) {
        grid.innerHTML = '<div class="empty-state"><div class="icon">🔍</div><div>No lineages match your filters</div></div>';
    } else {
        grid.innerHTML = list.map(renderCard).join('');
        grid.querySelectorAll('.export-btn[data-cc]').forEach(b => {
            b.addEventListener('click', e => {
                e.stopPropagation();
                const cc = b.dataset.cc;
                const accs = window.__CC_ACCESSIONS__ ? window.__CC_ACCESSIONS__[cc] : null;
                if (!accs || accs.length === 0) return;
                const blob = new Blob([accs.join('\\n')], { type: 'text/plain' });
                const url = URL.createObjectURL(blob);
                const a = document.createElement('a');
                a.href = url;
                a.download = 'saurus_' + cc + '_accessions.txt';
                a.click();
                URL.revokeObjectURL(url);
            });
        });
    }
    resultCount.textContent = list.length + ' of ' + LINEAGES.length + ' lineages shown';
}

searchInput.addEventListener('input', () => {
    clearTimeout(window._t);
    window._t = setTimeout(applyFilters, 150);
});
typeFilter.addEventListener('change', applyFilters);
sortSelect.addEventListener('change', applyFilters);
showAllToggle.addEventListener('change', applyFilters);

renderStats();
applyFilters();
"""


def build_html(enriched, stats, cc_accessions, out_path):
    css = CSS.replace("__ACCENT__", ACCENT)
    js = (JS.replace("__LINEAGES__", json.dumps(enriched, ensure_ascii=False))
            .replace("__STATS__", json.dumps(stats, ensure_ascii=False))
            + "\nwindow.__CC_ACCESSIONS__ = "
            + json.dumps(cc_accessions, ensure_ascii=False)
            + ";\n")

    nav = "".join(
        f'<a href="{href}"{" class=\'active\'" if label == "Lineages" else ""}>{label}</a>'
        for href, label in [
            ("index.html", "Home"),
            ("pages/mlst.html", "MLST"),
            ("pages/spa.html", "spa"),
            ("pages/sccmec.html", "SCCmec"),
            ("pages/capsule.html", "Capsule"),
            ("pages/agr.html", "agr"),
            ("pages/mrsa.html", "MRSA"),
            ("pages/amr.html", "AMR"),
            ("pages/vfdb.html", "Virulence"),
            ("pages/plasmid.html", "Plasmid"),
            ("statistics.html", "Statistics"), ("lineages.html", "Lineages"),
            ("downloads.html", "Downloads"),
            ("statistics.html", "Statistics"), ("lineages.html", "Lineages"), ("downloads.html", "Downloads"),
        ("about.html", "About"),
        ]
    )

    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Lineage Reference — SAURUS</title>
<style>{css}</style>
</head>
<body>

<nav class="saurus-nav">
    <a class="brand" href="index.html">
        <span class="brand-emoji">🦖</span>
        <span class="brand-text">
            <span class="brand-name">SAURUS</span>
            <span class="brand-tagline">Staphylococcus aureus Unified Resource for Universal Surveillance</span>
        </span>
    </a>
    <div class="links">
        <a href="index.html">Home</a>
        <a href="pages/mlst.html">MLST</a>
        <a href="pages/spa.html">spa</a>
        <a href="pages/sccmec.html">SCCmec</a>
        <a href="pages/capsule.html">Capsule</a>
        <a href="pages/agr.html">agr</a>
        <a href="pages/mrsa.html">MRSA</a>
        <a href="pages/amr.html">AMR</a>
        <a href="pages/vfdb.html">Virulence</a>
        <a href="pages/plasmid.html">Plasmid</a>
        <a href="statistics.html">Statistics</a>
        <a href="trends.html">Trends</a>
        <a href="compare.html">Compare</a>
        <a href="geography.html">Geography</a>
        <a href="lineages.html" class="active">Lineages</a>
        <a href="downloads.html">Downloads</a>
        <a href="manual.html">CLI Manual</a>
        <a href="about.html">About</a>
    </div>
</nav>

<header class="page-header">
    <h1>🧬 Lineage Reference</h1>
    <div class="subtitle">Curated catalogue of major <em>S. aureus</em> clonal complexes with live SAURUS sample counts</div>
    <div class="stat-row" id="stat-row"></div>
</header>

<main>
    <div class="controls">
        <div class="search-wrap">
            <input type="text" id="search" placeholder="Search by CC code, name, or ST...">
        </div>
        <label class="filter-label">
            <span>Type</span>
            <select class="filter-select" id="type-filter">
                <option value="">All types</option>
                <option value="ha">Healthcare (HA-MRSA)</option>
                <option value="ca">Community (CA-MRSA)</option>
                <option value="la">Livestock (LA-MRSA)</option>
            </select>
        </label>
        <label class="filter-label">
            <span>Sort</span>
            <select class="filter-select" id="sort">
                <option value="samples">By sample count</option>
                <option value="name">Alphabetically (CC)</option>
                <option value="risk">By risk level</option>
            </select>
        </label>
        <label class="toggle-wrap">
            <input type="checkbox" id="show-all">
            Show reference-only lineages (no samples)
        </label>
        <span class="result-count" id="result-count"></span>
    </div>

    <div class="lineage-grid" id="grid"></div>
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
          <li><a href="manual.html">CLI manual</a> · <a href="about.html">About</a></li>
        </ul>
      </div>
    </div>
    <div class="sf-band"><strong>Acknowledgements</strong> — The authors wish to acknowledge the University of Ghana for providing the computing resource for this work. Typing was performed on the <a href="https://www.waccbip.org/research/scientific-technology-systems/high-performance-computing">WACCBIP High-Performance Computing facility (cluster Zuputo)</a>. Genome assemblies and metadata were retrieved from NCBI (GenBank/RefSeq).</div>
    <div class="sf-band"><strong>Funding</strong> — SAURUS is an independent, unfunded project, developed and maintained by a single author.</div>
    <div class="sf-bottom">
      <span class="sf-legal">© 2026 Brown Beckley · <a href="https://github.com/bbeckley-hub/saurus/blob/main/LICENSE">MIT License</a></span>
      <span class="sf-legal">Data bundle v1.1.0 · Updated Updated {_GENERATED_AT}</span>
      <span class="sf-legal">Web figures may differ slightly from the shipped data bundle.</span>
    </div>
  </div>
</footer>

<script>{js}</script>
</body>
</html>'''

    out_path.write_text(html, encoding="utf-8")
    return out_path


def load_cc_accessions(cc_path):
    """Build {cc: [accession, ...]} from cc.txt.

    NOTE: prefer load_cc_accessions_from_mlst() for the full set, which
    includes accessions that map to a CC via their ST but aren't in cc.txt.
    This function is kept for backwards compatibility.
    """
    from collections import defaultdict
    d = defaultdict(list)
    if not cc_path.exists():
        return {}
    with open(cc_path, encoding="utf-8") as f:
        f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            acc = parts[0].split("_ASM")[0] if "_ASM" in parts[0] else parts[0].strip()
            # normalize GCA_000009005.1_ASM900v1 → GCA_000009005.1
            import re
            m = re.match(r"^(GCA_\\d+\\.\\d+)", parts[0])
            if m:
                acc = m.group(1)
            cc = parts[1].strip()
            if cc and cc != "NA":
                d[cc].append(acc)
    return dict(d)


def main():
    ap = argparse.ArgumentParser(description="Generate SAURUS lineage reference page")
    ap.add_argument("--db", default="staphscope_lineage_db.py")
    ap.add_argument("--analysis", default="cc_analysis.json")
    ap.add_argument("--cc", default="cc.txt")
    ap.add_argument("-o", "--output", default="lineages.html")
    args = ap.parse_args()

    print("=" * 60)
    print("SAURUS LINEAGE PAGE GENERATOR")
    print("=" * 60)

    print(f"\n📖 Loading lineage DB: {args.db}")
    db = load_lineage_db(Path(args.db))
    print(f"   {len(db)} CCs in reference DB")

    print(f"📖 Loading analysis: {args.analysis}")
    # Load the Shelenkov-based analysis for the "top STs" summary
    try:
        analysis_json = json.loads(Path(args.analysis).read_text())
        print(f"   {analysis_json['total_samples']:,} total samples (Shelenkov analysis)")
    except Exception as e:
        print(f"   ⚠️  Could not load {args.analysis}: {e}")
        analysis_json = {"total_samples": 0}

    # Build the authoritative CC counts from mlst_all.tsv via ST->CC lookup
    print("🧬 Building CC index from mlst_all.tsv ...")
    st_to_cc, cc_to_acc, cc_to_count = load_lineage_counts(Path("."))

    print("🧬 Enriching with SAURUS sample counts...")
    enriched = enrich(db, cc_to_count)
    in_dataset = sum(1 for e in enriched if e["in_dataset"])
    print(f"   {in_dataset} lineages have samples in dataset")
    print(f"   {len(enriched) - in_dataset} reference-only")

    print("📇 Building accession index...")
    # Prefer the mlst_all-derived accessions (includes samples not in cc.txt)
    if cc_to_acc:
        cc_accs = cc_to_acc
        source = "mlst_all.tsv (via ST->CC)"
    else:
        cc_accs = load_cc_accessions(Path(args.cc))
        source = "cc.txt (fallback)"
    total_accs = sum(len(v) for v in cc_accs.values())
    print(f"   {len(cc_accs)} CCs, {total_accs:,} accessions indexed via {source}")

    # Top CC stats
    top = max(enriched, key=lambda e: e["n_samples"])
    stats = {
        "total_lineages": len(enriched),
        "in_dataset": in_dataset,
        "total_samples": sum(cc_to_count.values()),
        "unique_sts": len(st_to_cc),
        "top_cc": top["cc"],
        "top_cc_n": top["n_samples"],
    }

    out_path = Path(args.output).resolve()
    build_html(enriched, stats, cc_accs, out_path)
    print(f"\n✅ Written: {out_path} ({out_path.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
