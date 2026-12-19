#!/usr/bin/env bash
#
# Regenerate_all.sh — Rebuild every SAURUS page from the current merged TSVs.
#
# Run from ~/saurus/merged/  (or pass that path as $1)
#
# v0.3.0 (2026-11-09): adds manual.html (CLI Manual page), updates nav to 18 links.
#
# Author: Brown Beckley
#

set -euo pipefail

# ─── Where we are ──────────────────────────────────────────────────────
MERGED_DIR="${1:-$(pwd)}"
SITE_DIR="$(cd "$MERGED_DIR/../docs" && pwd)"
SCRIPTS_DIR="$(cd "$MERGED_DIR/../scripts" && pwd)"
FIX_NAV_PY="$MERGED_DIR/fix_nav.py"
[ -f "$FIX_NAV_PY" ] || FIX_NAV_PY="$SCRIPTS_DIR/fix_nav.py"

GEN_MANUAL_PY="$MERGED_DIR/generate_manual.py"
[ -f "$GEN_MANUAL_PY" ] || GEN_MANUAL_PY="$SCRIPTS_DIR/generate_manual.py"

if [ ! -d "$MERGED_DIR" ] || [ ! -d "$SITE_DIR" ]; then
    echo "❌ Usage: bash Regenerate_all.sh [path-to-merged-dir]"
    echo "   merged: $MERGED_DIR"
    echo "   site:   $SITE_DIR"
    exit 1
fi

cd "$MERGED_DIR"

echo "════════════════════════════════════════════════════════════════"
echo "  SAURUS — full site regeneration (v0.3.0)"
echo "  Merged:  $MERGED_DIR"
echo "  Site:    $SITE_DIR"
echo "  Scripts: $SCRIPTS_DIR"
echo "  fix_nav: $FIX_NAV_PY"
echo "════════════════════════════════════════════════════════════════"
echo

# ─── 0. Sanity check required files ────────────────────────────────────
REQUIRED_TSVS=(
    mlst_all.tsv
    spa_all.tsv
    sccmec_cge_all.tsv
    sccmec_rpet_all.tsv
    capsule_all.tsv
    agr_all.tsv
    amr_all.tsv
    amr_gene_freq.tsv
    vfdb_all.tsv
    vfdb_gene_freq.tsv
    plasmid_all.tsv
    plasmid_gene_freq.tsv
    cc.txt
    metadata.tsv
)

echo "▶ Checking required files..."
for f in "${REQUIRED_TSVS[@]}"; do
    if [ ! -f "$f" ]; then
        echo "   ❌ Missing: $f"
        exit 1
    fi
done
echo "   ✓ All required TSVs present"
echo

# ─── 1. Refresh metadata.tsv.gz in docs/data/ ──────────────────────────
echo "▶ Refreshing metadata.tsv.gz..."
gzip -c metadata.tsv > "$SITE_DIR/data/metadata.tsv.gz"
SIZE=$(du -h "$SITE_DIR/data/metadata.tsv.gz" | cut -f1)
echo "   ✓ docs/data/metadata.tsv.gz ($SIZE)"
echo

# ─── 2. Refresh lineage coverage analysis (optional) ───────────────────
if [ -f "analyze_lineages.py" ]; then
    echo "▶ Refreshing lineage coverage analysis..."
    python3 analyze_lineages.py --cc cc.txt --db staphscope_lineage_db.py \
        > /dev/null 2>&1 || python3 analyze_lineages.py --cc cc.txt || true
    echo "   ✓ cc_analysis.json updated"
    echo
fi

# ─── 3. Typing pages ───────────────────────────────────────────────────
echo "▶ Typing pages..."

python3 generate_mlst.py \
    -i mlst_all.tsv --cc cc.txt \
    -o "$SITE_DIR/pages/mlst.html"

python3 generate_spa.py \
    -i spa_all.tsv \
    -o "$SITE_DIR/pages/spa.html"

python3 generate_agr.py \
    -i agr_all.tsv \
    -o "$SITE_DIR/pages/agr.html"

python3 generate_capsule.py \
    -i capsule_all.tsv \
    -o "$SITE_DIR/pages/capsule.html"

python3 generate_sccmec.py \
    -c sccmec_cge_all.tsv \
    -r sccmec_rpet_all.tsv \
    -o "$SITE_DIR/pages/sccmec.html"

python3 generate_mrsa.py \
    --mlst mlst_all.tsv \
    --spa spa_all.tsv \
    --cge sccmec_cge_all.tsv \
    --rpet sccmec_rpet_all.tsv \
    --capsule capsule_all.tsv \
    --agr agr_all.tsv \
    --cc cc.txt \
    -o "$SITE_DIR/pages/mrsa.html"

# ─── 4. Gene retrieval pages ──────────────────────────────────────────
echo
echo "▶ Gene retrieval pages..."

python3 generate_gene_page.py --db all --dir . \
    --outdir "$SITE_DIR/pages/" \
    --datadir "$SITE_DIR/pages/data/"

# ─── 5. Statistics ────────────────────────────────────────────────────
echo
echo "▶ Statistics page..."
python3 generate_statistics.py \
    --dir . \
    -o "$SITE_DIR/statistics.html"

# ─── 6. Geography ─────────────────────────────────────────────────────
echo
echo "▶ Geography page..."
python3 generate_geography.py \
    -i metadata.tsv \
    -o "$SITE_DIR/geography.html"

# ─── 7. Trends ────────────────────────────────────────────────────────
echo
echo "▶ Trends page..."
python3 generate_trends.py \
    --dir . \
    -o "$SITE_DIR/trends.html"

# ─── 8. Compare (data + page) ─────────────────────────────────────────
echo
echo "▶ Compare page (data + HTML)..."
python3 build_compare_data.py \
    . \
    "$SITE_DIR/data/compare_data.json"

python3 generate_compare.py \
    -o "$SITE_DIR/compare.html"

# ─── 9. Supporting pages ──────────────────────────────────────────────
echo
echo "▶ Supporting pages..."

python3 generate_index.py \
    --dir . \
    -o "$SITE_DIR/index.html"

python3 generate_about.py \
    -o "$SITE_DIR/about.html"

python3 generate_lineages.py \
    --db staphscope_lineage_db.py \
    --analysis cc_analysis.json \
    --cc cc.txt \
    -o "$SITE_DIR/lineages.html"

python3 generate_downloads.py \
    --dir . \
    --data-dir "$SITE_DIR/data" \
    -o "$SITE_DIR/downloads.html"

if [ -f "$GEN_MANUAL_PY" ]; then
    python3 "$GEN_MANUAL_PY" -o "$SITE_DIR/manual.html"
else
    echo "   ⚠️  generate_manual.py not found — skipping manual.html generation"
fi

# ─── 10. Fix navigation on every page (MUST be last) ──────────────────
echo
echo "▶ Fixing navigation across all pages..."
python3 "$FIX_NAV_PY" "$SITE_DIR"

# ─── 11. Final summary ────────────────────────────────────────────────
echo
echo "════════════════════════════════════════════════════════════════"
echo "  ✅ Regeneration complete"
echo "════════════════════════════════════════════════════════════════"
echo
echo "Root pages:"
ls -lh "$SITE_DIR"/*.html | awk '{print "   " $9 "  (" $5 ")"}'
echo
echo "Nested pages:"
ls -lh "$SITE_DIR/pages"/*.html | awk '{print "   " $9 "  (" $5 ")"}'
echo
echo "Data files:"
ls -lh "$SITE_DIR/data"/*.gz 2>/dev/null | awk '{print "   " $9 "  (" $5 ")"}'
ls -lh "$SITE_DIR/data"/*.json 2>/dev/null | awk '{print "   " $9 "  (" $5 ")"}'
echo
echo "▶ To test locally:"
echo "    cd $SITE_DIR && python3 -m http.server 8000"
echo
