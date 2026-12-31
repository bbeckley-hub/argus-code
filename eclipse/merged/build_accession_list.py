#!/usr/bin/env python3
"""Build deduped assembly accession list for ECLIPSE metadata retrieval.
Rule: one accession per Assembly Name, GCF preferred over GCA.
Tiebreak within prefix: latest Assembly Release Date.
"""
import csv
from collections import defaultdict, Counter

TSV = 'ncbi_dataset.tsv'
OUT = 'eclipse_assemblies.txt'

rows = defaultdict(list)
with open(TSV, newline='') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        rows[r['Assembly Name'].strip()].append(r)

picked = {}
for name, rs in rows.items():
    gcf = [x for x in rs if x['Assembly Accession'].strip().startswith('GCF_')]
    gca = [x for x in rs if x['Assembly Accession'].strip().startswith('GCA_')]
    pool = gcf if gcf else gca
    pool.sort(key=lambda x: (x.get('Assembly Release Date') or '').strip(),
              reverse=True)
    picked[name] = pool[0]

lvl = Counter(p['Assembly Level'].strip() for p in picked.values())
src = Counter(p['Assembly Accession'][:3] for p in picked.values())

with open(OUT, 'w') as f:
    for name in sorted(picked):
        f.write(picked[name]['Assembly Accession'].strip() + '\n')

print(f"Unique assemblies written to {OUT}: {len(picked)}")
print(f"  GCF: {src['GCF']}   GCA: {src['GCA']}")
print("Level breakdown:")
for l, n in lvl.most_common():
    print(f"  {l:22s} {n}")
