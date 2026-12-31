r"""Retrieval section blocks for the ECLIPSE geography page.

All content is stored as raw strings so that JavaScript escape sequences
(\n, \t, \s) and CSS unicode escapes (\1F50D) pass through unchanged.
"""

RETRIEVAL_CSS = r"""
/* ---------- Retrieval section ---------- */
.controls {
    background: var(--card); border-radius: 12px;
    padding: 16px 20px;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
    border: 1px solid var(--border);
    margin-bottom: 20px;
    display: flex; flex-wrap: wrap; gap: 12px; align-items: center;
}
.search-wrapper { position: relative; flex: 1; min-width: 260px; }
.search-wrapper input {
    width: 100%; padding: 10px 14px 10px 40px;
    border: 2px solid var(--border); border-radius: 8px;
    font-size: 0.95em; font-family: inherit; outline: none;
    transition: border 0.15s;
}
.search-wrapper input:focus {
    border-color: var(--accent);
    box-shadow: 0 0 0 3px rgba(14,165,233,0.13);
}
.search-wrapper::before {
    content: '\1F50D'; position: absolute; left: 14px; top: 50%;
    transform: translateY(-50%); font-size: 14px; opacity: 0.6;
}
.search-hint { font-size: 0.72em; color: var(--muted); margin-top: 4px; padding-left: 4px; }
.search-hint code { background: #f1f5f9; padding: 1px 5px; border-radius: 3px; }

.filter-label {
    display: flex; flex-direction: column; gap: 4px;
    font-size: 0.75em; color: var(--muted); font-weight: 700;
    text-transform: uppercase; letter-spacing: 0.4px;
}
.filter-select {
    padding: 9px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.9em; font-family: inherit;
    color: var(--text); min-width: 130px; cursor: pointer; outline: none;
    transition: border 0.15s;
}
.filter-select:focus { border-color: var(--accent); }
#rt-filters { display: flex; gap: 10px; flex-wrap: wrap; }

.col-toggle-wrap { position: relative; }
.col-toggle-btn {
    padding: 9px 14px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-family: inherit; font-size: 0.88em; font-weight: 700;
    color: var(--muted); cursor: pointer; transition: all 0.15s;
}
.col-toggle-btn:hover { border-color: var(--accent); color: var(--accent); }
.col-panel {
    position: absolute; right: 0; top: calc(100% + 6px);
    background: white; border: 1px solid var(--border); border-radius: 10px;
    box-shadow: 0 10px 30px rgba(0,0,0,0.12);
    padding: 10px 14px; min-width: 220px; max-height: 340px; overflow-y: auto;
    z-index: 50; display: none;
}
.col-panel.open { display: block; }
.col-panel label {
    display: flex; align-items: center; gap: 8px;
    padding: 6px 4px; font-size: 0.88em; cursor: pointer; border-radius: 4px;
}
.col-panel label:hover { background: #f8fafc; }

.export-bar {
    display: flex; gap: 6px; align-items: center;
    flex-wrap: wrap; margin-left: auto;
}
.scope-select {
    padding: 8px 12px; border: 2px solid var(--border); border-radius: 8px;
    background: white; font-size: 0.85em; font-family: inherit;
    cursor: pointer; font-weight: 600; color: var(--muted);
}
.export-btn {
    padding: 9px 14px; border: none; border-radius: 8px;
    font-size: 0.85em; font-weight: 700; cursor: pointer;
    transition: all 0.15s; color: white;
    background: var(--accent); font-family: inherit;
}
.export-btn:hover { transform: translateY(-1px); box-shadow: 0 4px 12px rgba(14,165,233,0.4); }
.export-btn.secondary { background: #64748b; }
.sel-counter {
    padding: 6px 12px; background: var(--accent-light); color: var(--accent-dark);
    border-radius: 20px; font-size: 0.78em; font-weight: 800; white-space: nowrap;
}

.table-wrap {
    background: var(--card); border-radius: 12px;
    border: 1px solid var(--border); overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.04);
}
.table-scroll { max-height: 72vh; overflow: auto; }
#rt-table { width: 100%; border-collapse: collapse; font-size: 0.88em; }
#rt-table thead th {
    background: #f1f5f9; padding: 11px 13px; text-align: left;
    font-weight: 800; color: #334155; font-size: 0.78em;
    text-transform: uppercase; letter-spacing: 0.5px;
    position: sticky; top: 0; z-index: 5;
    cursor: pointer; user-select: none;
    border-bottom: 2px solid var(--border); white-space: nowrap;
}
#rt-table thead th:hover { background: #e2e8f0; }
#rt-table thead th.sortable::after { content: ' \21C5'; opacity: 0.35; font-size: 0.85em; }
#rt-table thead th.sorted-asc::after { content: ' \25B2'; opacity: 1; color: var(--accent); }
#rt-table thead th.sorted-desc::after { content: ' \25BC'; opacity: 1; color: var(--accent); }
#rt-table thead th.checkbox-col,
#rt-table tbody td.checkbox-col { width: 38px; text-align: center; padding: 8px; }
#rt-table tbody td {
    padding: 10px 13px;
    border-bottom: 1px solid #f1f5f9; vertical-align: middle;
}
#rt-table tbody tr:hover td { background: #f8fafc; }
#rt-table tbody tr.selected td { background: var(--accent-light) !important; }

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
.pagination button:hover:not(:disabled) {
    background: var(--accent); color: white; border-color: var(--accent);
}
.pagination button:disabled { opacity: 0.4; cursor: not-allowed; }
.pagination .page-info { color: var(--muted); font-weight: 600; }
.page-size-label {
    display: flex; align-items: center; gap: 6px;
    font-size: 0.85em; color: var(--muted); font-weight: 700;
    margin-left: auto; white-space: nowrap;
}
.page-size-label select {
    padding: 5px 8px; border: 1px solid var(--border); border-radius: 6px;
    background: white; font-family: inherit; font-size: 1em;
    cursor: pointer; font-weight: 700; color: var(--text);
}
.empty-state { text-align: center; padding: 60px 20px; color: var(--muted); }
.empty-state .icon { font-size: 3em; opacity: 0.4; margin-bottom: 12px; }
"""


RETRIEVAL_HTML = r"""
    <h2 class="section-title" style="margin-top:36px;">🧬 Genome retrieval</h2>
    <p class="section-desc">
        Filter by country, source, or host — then export a clean accession list ready for
        <code>datasets download genome accession --inputfile list.txt</code>.
    </p>

    <div class="controls">
        <div style="flex:1;min-width:260px;">
            <div class="search-wrapper">
                <input type="text" id="rt-search" placeholder="Search accession, country, source, host...">
            </div>
            <div class="search-hint">
                Tip: type <code>GCA_000713235</code> or <code>blood</code> — search matches any visible field
            </div>
        </div>
        <div id="rt-filters"></div>
        <div class="col-toggle-wrap">
            <button class="col-toggle-btn" id="rt-col-toggle">&#9881; Columns</button>
            <div class="col-panel" id="rt-col-panel"></div>
        </div>
        <div class="export-bar">
            <span class="sel-counter" id="rt-sel-counter">0 selected</span>
            <select class="scope-select" id="rt-export-scope">
                <option value="visible">Visible rows</option>
                <option value="selected">Selected rows</option>
            </select>
            <button class="export-btn" data-fmt="tsv">&#8681; TSV</button>
            <button class="export-btn" data-fmt="csv">&#8681; CSV</button>
            <button class="export-btn" data-fmt="json">&#8681; JSON</button>
            <button class="export-btn secondary" data-fmt="accessions">&#129514; Accessions</button>
        </div>
    </div>

    <div class="table-wrap">
        <div class="table-scroll">
            <table id="rt-table">
                <thead id="rt-thead"></thead>
                <tbody id="rt-tbody"></tbody>
            </table>
        </div>
        <div class="pagination" id="rt-pagination"></div>
    </div>
"""


RETRIEVAL_JS = r"""
// =========================================================================
// Genome retrieval table
// =========================================================================
const GENOMES     = __GENOMES__;
const GEN_COLS    = __GEN_COLS__;
const GEN_FILTERS = __GEN_FILTERS__;

let genFiltered  = GENOMES.slice();
let genPage      = 1;
let genPageSize  = 100;
let genSortKey   = null;
let genSortAsc   = true;
const genSelected = new Set();

const rtTbody    = document.getElementById('rt-tbody');
const rtThead    = document.getElementById('rt-thead');
const rtSearch   = document.getElementById('rt-search');
const rtPagin    = document.getElementById('rt-pagination');
const rtCounter  = document.getElementById('rt-sel-counter');
const rtColPanel = document.getElementById('rt-col-panel');
const rtColBtn   = document.getElementById('rt-col-toggle');
const rtFilters  = document.getElementById('rt-filters');

(function() {
    const html = GEN_FILTERS.map(function(f) {
        const opts = f.values.map(function(v) {
            return '<option value="' + v + '">' + v + '</option>';
        }).join('');
        return '<label class="filter-label"><span>' + f.label + '</span>' +
               '<select class="filter-select" data-filter-key="' + f.key + '">' +
               '<option value="">All</option>' + opts + '</select></label>';
    }).join('');
    rtFilters.innerHTML = html;
    rtFilters.querySelectorAll('.filter-select').forEach(function(sel) {
        sel.addEventListener('change', applyGenFilters);
    });
})();

function getGenColState() {
    const KEY = 'eclipse_geo_cols_v1';
    const saved = localStorage.getItem(KEY);
    if (saved) {
        try {
            const arr = JSON.parse(saved);
            if (Array.isArray(arr) && arr.length === GEN_COLS.length) return arr;
        } catch (e) {}
    }
    return GEN_COLS.map(function(c) { return c.default_visible; });
}
function saveGenColState(state) {
    localStorage.setItem('eclipse_geo_cols_v1', JSON.stringify(state));
}
function getGenVisibleCols() {
    const st = getGenColState();
    return GEN_COLS.filter(function(c, i) { return st[i]; });
}

function renderGenHead() {
    const cols = getGenVisibleCols();
    let html = '<tr><th class="checkbox-col"><input type="checkbox" id="rt-select-all"></th>';
    for (const c of cols) {
        html += '<th class="sortable" data-key="' + c.key + '">' + c.label + '</th>';
    }
    html += '</tr>';
    rtThead.innerHTML = html;

    rtThead.querySelectorAll('th.sortable').forEach(function(th) {
        th.addEventListener('click', function() {
            const k = th.dataset.key;
            if (genSortKey === k) genSortAsc = !genSortAsc;
            else { genSortKey = k; genSortAsc = true; }
            applyGenSort();
            renderGenBody();
        });
    });

    document.getElementById('rt-select-all').addEventListener('change', function(e) {
        if (e.target.checked) genFiltered.forEach(function(r) { genSelected.add(r.accession); });
        else genFiltered.forEach(function(r) { genSelected.delete(r.accession); });
        renderGenBody();
    });
}

function genRowMatches(row, term) {
    if (!term) return true;
    const tokens = term.toLowerCase().trim().split(/\s+/).filter(Boolean);
    for (const tok of tokens) {
        let found = false;
        for (const c of GEN_COLS) {
            if (String(row[c.key] || '').toLowerCase().indexOf(tok) !== -1) { found = true; break; }
        }
        if (!found) return false;
    }
    return true;
}

function applyGenSort() {
    if (!genSortKey) return;
    genFiltered.sort(function(a, b) {
        const av = a[genSortKey] || '';
        const bv = b[genSortKey] || '';
        if (genSortKey === 'year') {
            const an = parseInt(av) || 0, bn = parseInt(bv) || 0;
            return genSortAsc ? an - bn : bn - an;
        }
        return genSortAsc
            ? String(av).localeCompare(String(bv))
            : String(bv).localeCompare(String(av));
    });
}

function applyGenFilters() {
    const term = rtSearch.value.trim();
    const active = {};
    rtFilters.querySelectorAll('.filter-select').forEach(function(sel) {
        if (sel.value) active[sel.dataset.filterKey] = sel.value;
    });

    genFiltered = GENOMES.filter(function(row) {
        if (!genRowMatches(row, term)) return false;
        for (const k in active) {
            if (String(row[k] || '') !== active[k]) return false;
        }
        return true;
    });

    applyGenSort();
    genPage = 1;
    renderGenBody();
    renderGenPagination();
}

function getGenVisibleRows() {
    const start = (genPage - 1) * genPageSize;
    return genFiltered.slice(start, start + genPageSize);
}

function renderGenBody() {
    const cols = getGenVisibleCols();
    const rows = getGenVisibleRows();
    if (rows.length === 0) {
        rtTbody.innerHTML = '<tr><td colspan="' + (cols.length + 1) + '"><div class="empty-state"><div class="icon">&#128269;</div><div>No matching rows</div></div></td></tr>';
        updateGenCounter(); updateGenSelectAll(); return;
    }
    rtTbody.innerHTML = rows.map(function(row) {
        const isSel = genSelected.has(row.accession);
        let cells = '<td class="checkbox-col"><input type="checkbox" class="rt-row-check" data-acc="' + escGen(row.accession) + '"' + (isSel ? ' checked' : '') + '></td>';
        for (const c of cols) cells += '<td>' + escGen(row[c.key]) + '</td>';
        return '<tr class="' + (isSel ? 'selected' : '') + '" data-acc="' + escGen(row.accession) + '">' + cells + '</tr>';
    }).join('');

    rtTbody.querySelectorAll('.rt-row-check').forEach(function(cb) {
        cb.addEventListener('change', function(e) {
            const a = e.target.dataset.acc;
            if (e.target.checked) genSelected.add(a);
            else genSelected.delete(a);
            e.target.closest('tr').classList.toggle('selected', e.target.checked);
            updateGenCounter(); updateGenSelectAll();
        });
    });
    updateGenCounter(); updateGenSelectAll();
}

function updateGenSelectAll() {
    const cb = document.getElementById('rt-select-all');
    if (!cb) return;
    const allSel = genFiltered.length > 0 && genFiltered.every(function(r) { return genSelected.has(r.accession); });
    const anySel = genFiltered.some(function(r) { return genSelected.has(r.accession); });
    cb.checked = allSel;
    cb.indeterminate = anySel && !allSel;
}

function updateGenCounter() {
    rtCounter.textContent = genSelected.size.toLocaleString() + ' selected';
}

function renderGenPagination() {
    const totalPages = Math.max(1, Math.ceil(genFiltered.length / genPageSize));
    rtPagin.innerHTML =
        '<button id="rt-prev"' + (genPage === 1 ? ' disabled' : '') + '>&#8592; Prev</button>' +
        '<span class="page-info">Page ' + genPage + ' / ' + totalPages + ' &middot; ' + genFiltered.length.toLocaleString() + ' rows</span>' +
        '<button id="rt-next"' + (genPage === totalPages ? ' disabled' : '') + '>Next &#8594;</button>' +
        '<label class="page-size-label">Show <select id="rt-page-size">' +
        '<option value="20"'  + (genPageSize === 20  ? ' selected' : '') + '>20</option>' +
        '<option value="50"'  + (genPageSize === 50  ? ' selected' : '') + '>50</option>' +
        '<option value="100"' + (genPageSize === 100 ? ' selected' : '') + '>100</option>' +
        '<option value="500"' + (genPageSize === 500 ? ' selected' : '') + '>500</option>' +
        '</select> per page</label>';

    document.getElementById('rt-prev').addEventListener('click', function() {
        if (genPage > 1) { genPage--; renderGenBody(); renderGenPagination(); }
    });
    document.getElementById('rt-next').addEventListener('click', function() {
        if (genPage < totalPages) { genPage++; renderGenBody(); renderGenPagination(); }
    });
    document.getElementById('rt-page-size').addEventListener('change', function(e) {
        genPageSize = parseInt(e.target.value);
        genPage = 1;
        renderGenBody(); renderGenPagination();
    });
}

function renderGenColPanel() {
    const st = getGenColState();
    rtColPanel.innerHTML = GEN_COLS.map(function(c, i) {
        return '<label><input type="checkbox" data-col-idx="' + i + '"' + (st[i] ? ' checked' : '') + '><span>' + c.label + '</span></label>';
    }).join('');
    rtColPanel.querySelectorAll('input[type=checkbox]').forEach(function(cb) {
        cb.addEventListener('change', function(e) {
            const idx = parseInt(e.target.dataset.colIdx);
            const s = getGenColState();
            s[idx] = e.target.checked;
            saveGenColState(s);
            renderGenHead(); renderGenBody();
        });
    });
}
rtColBtn.addEventListener('click', function(e) {
    e.stopPropagation();
    rtColPanel.classList.toggle('open');
});
document.addEventListener('click', function(e) {
    if (!rtColPanel.contains(e.target) && e.target !== rtColBtn) rtColPanel.classList.remove('open');
});

function getGenExportRows() {
    const scope = document.getElementById('rt-export-scope').value;
    if (scope === 'selected') return GENOMES.filter(function(r) { return genSelected.has(r.accession); });
    return genFiltered;
}
function downloadGen(filename, content, mime) {
    const blob = new Blob([content], { type: mime + ';charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    URL.revokeObjectURL(url);
}
document.querySelectorAll('.export-bar .export-btn').forEach(function(btn) {
    btn.addEventListener('click', function() {
        const fmt = btn.dataset.fmt;
        const rows = getGenExportRows();
        const stamp = new Date().toISOString().slice(0, 10);
        const base = 'eclipse_metadata_' + stamp;
        const cols = getGenVisibleCols();

        if (fmt === 'tsv' || fmt === 'csv') {
            const sep = fmt === 'tsv' ? '\t' : ',';
            const q = fmt === 'csv';
            const hdr = cols.map(function(c) { return q ? '"' + c.label + '"' : c.label; }).join(sep);
            const lines = [hdr];
            for (const r of rows) {
                const vals = cols.map(function(c) {
                    const v = String(r[c.key] == null ? '' : r[c.key]);
                    if (q) return '"' + v.replace(/"/g, '""') + '"';
                    return v.replace(/\t/g, ' ');
                });
                lines.push(vals.join(sep));
            }
            downloadGen(base + '.' + fmt, lines.join('\n'),
                       fmt === 'tsv' ? 'text/tab-separated-values' : 'text/csv');
        } else if (fmt === 'json') {
            const out = rows.map(function(r) {
                const o = {};
                for (const c of cols) o[c.key] = r[c.key];
                return o;
            });
            downloadGen(base + '.json', JSON.stringify(out, null, 2), 'application/json');
        } else if (fmt === 'accessions') {
            downloadGen(base + '_accessions.txt', rows.map(function(r) { return r.accession; }).join('\n'), 'text/plain');
        }
    });
});

function escGen(s) {
    return String(s == null ? '' : s)
        .replace(/&/g, '&amp;').replace(/</g, '&lt;')
        .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

rtSearch.addEventListener('input', function() {
    clearTimeout(window._rtSearchTimer);
    window._rtSearchTimer = setTimeout(applyGenFilters, 180);
});

renderGenHead();
renderGenColPanel();
applyGenFilters();
"""


GEN_COLS = [
    {"key": "accession", "label": "Accession", "default_visible": True},
    {"key": "country",   "label": "Country",   "default_visible": True},
    {"key": "source",    "label": "Source",    "default_visible": True},
    {"key": "year",      "label": "Year",      "default_visible": True},
    {"key": "host",      "label": "Host",      "default_visible": True},
    {"key": "strain",    "label": "Strain",    "default_visible": False},
    {"key": "region",    "label": "Region",    "default_visible": False},
]


def build_gen_filters(rows):
    """All distinct values, sorted by frequency descending. No cap."""
    from collections import Counter
    def all_vals(vals):
        c = Counter(v for v in vals if v and v != "—")
        return [v for v, _ in c.most_common()]
    return [
        {"key": "country", "label": "Country",
         "values": all_vals([r.get("country", "") for r in rows])},
        {"key": "source",  "label": "Source",
         "values": all_vals([r.get("source", "")  for r in rows])},
        {"key": "host",    "label": "Host",
         "values": all_vals([r.get("host", "")    for r in rows])},
    ]
