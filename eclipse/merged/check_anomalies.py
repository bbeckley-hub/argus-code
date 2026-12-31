#!/usr/bin/env python3
import csv
from collections import defaultdict, Counter

rows = defaultdict(list)
with open('ncbi_dataset.tsv', newline='') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        rows[r['Assembly Name'].strip()].append(r)

# (a) duplicate names within same prefix
dupe_gcf, dupe_gca = [], []
for name, rs in rows.items():
    accs = [x['Assembly Accession'].strip() for x in rs]
    gcf = [a for a in accs if a.startswith('GCF_')]
    gca = [a for a in accs if a.startswith('GCA_')]
    if len(gcf) > 1: dupe_gcf.append((name, gcf))
    if len(gca) > 1: dupe_gca.append((name, gca))

print(f"Names with >1 GCF accession: {len(dupe_gcf)}")
for n, a in dupe_gcf[:5]: print(f"  {n}: {a}")
print(f"Names with >1 GCA accession: {len(dupe_gca)}")
for n, a in dupe_gca[:5]: print(f"  {n}: {a}")

# (b) GCF-only
gcf_only = [n for n, rs in rows.items()
            if all(x['Assembly Accession'].startswith('GCF_') for x in rs)]
print(f"\nGCF-only assemblies: {len(gcf_only)}")
for n in gcf_only:
    r = rows[n][0]
    print(f"  {n}  {r['Assembly Accession']}  {r['Organism Name']}  {r['Assembly Level']}")

# (c) confirm high-quality counts on deduped set
keep = {}
for name, rs in rows.items():
    accs = [x['Assembly Accession'].strip() for x in rs]
    gcf = next((a for a in accs if a.startswith('GCF_')), None)
    gca = next((a for a in accs if a.startswith('GCA_')), None)
    chosen = gcf or gca
    lvl = next(x['Assembly Level'].strip() for x in rs if x['Assembly Accession'].strip() == chosen)
    keep[name] = (chosen, lvl)

lvl_counter = Counter(v[1] for v in keep.values())
print(f"\nDeduped set ({len(keep)} unique names) by level:")
for lvl, n in lvl_counter.most_common():
    print(f"  {lvl:22s} {n}")
