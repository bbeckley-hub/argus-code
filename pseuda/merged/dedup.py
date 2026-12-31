import pandas as pd

df = pd.read_csv('ncbi_dataset.tsv', sep='\t', dtype=str)

# 1. Normalize blank strings
df = df.replace({'': pd.NA})

# 2. One row per BioSample. Prefer GCA for the primary accession,
#    keep GCF as a sibling.
def pick(row, col_a, col_b):
    a, b = row.get(col_a), row.get(col_b)
    return a if pd.notna(a) else b

# Extract GCA and GCF from the paired-accession columns
df['gca_accession'] = df.apply(lambda r: r['Assembly Accession'] if r['Assembly Accession'].startswith('GCA_') else r['Assembly Paired Assembly Accession'], axis=1)
df['gcf_accession'] = df.apply(lambda r: r['Assembly Accession'] if r['Assembly Accession'].startswith('GCF_') else r['Assembly Paired Assembly Accession'], axis=1)

# 3. Dedup by BioSample, keeping first GCA-preferred row per BioSample
df = df.dropna(subset=['Assembly BioSample Accession'])
df = df.sort_values(by=['Assembly BioSample Accession', 'Assembly Accession'])
df = df.drop_duplicates(subset=['Assembly BioSample Accession'], keep='first')

# 4. Primary accession = GCA if present, else GCF
df['accession'] = df['gca_accession'].fillna(df['gcf_accession'])

print(f"Unique BioSamples: {len(df):,}")
print(f"  with GCA: {df['gca_accession'].notna().sum():,}")
print(f"  with GCF: {df['gcf_accession'].notna().sum():,}")
print(f"  GCA only: {(df['gca_accession'].notna() & df['gcf_accession'].isna()).sum():,}")
print(f"  GCF only: {(df['gca_accession'].isna() & df['gcf_accession'].notna()).sum():,}")
print(f"  both:     {(df['gca_accession'].notna() & df['gcf_accession'].notna()).sum():,}")
