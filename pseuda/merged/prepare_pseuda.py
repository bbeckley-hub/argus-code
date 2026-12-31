#!/usr/bin/env python3
"""
prepare_pseuda.py — Phase 0: dedup + extract assembly metadata.

Handles the actual input shape: each assembly is on its own row, with the
sibling in 'Assembly Paired Assembly Accession'. GCA-only rows have NaN
in the paired column.

Writes:
    accessions.txt      — GCA accessions, one per line (for BioSample fetch)
    assembly_meta.tsv   — 26 assembly-level columns, keyed by GCA
"""
import pandas as pd
from pathlib import Path

INPUT   = Path("ncbi_dataset.tsv")
ACC_OUT = Path("accessions.txt")
ASM_OUT = Path("assembly_meta.tsv")

ASSEMBLY_COLS = {
    'Assembly BioSample Accession':          'biosample',
    'Assembly BioProject Accession':         'bioproject',
    'Assembly Level':                        'assembly_level',
    'Assembly Release Date':                 'seq_rel_date',
    'Assembly Sequencing Tech':              'seq_tech',
    'Assembly Submitter':                    'submitter',
    'Assembly Stats Total Sequence Length':  'total_length',
    'Assembly Stats Number of Contigs':      'n_contigs',
    'Assembly Stats Number of Scaffolds':    'n_scaffolds',
    'Assembly Stats Contig N50':             'n50_contig',
    'Assembly Stats Scaffold N50':           'n50_scaffold',
    'Assembly Stats GC Percent':             'gc_percent',
    'CheckM marker set':                     'checkm_marker_set',
    'CheckM completeness':                   'checkm_completeness',
    'CheckM contamination':                  'checkm_contamination',
    'Annotation BUSCO Complete':             'busco_complete',
    'Annotation BUSCO Single Copy':          'busco_single',
    'Annotation BUSCO Duplicated':           'busco_duplicated',
    'Annotation BUSCO Fragmented':           'busco_fragmented',
    'Annotation BUSCO Missing':              'busco_missing',
    'Annotation BUSCO Lineage':              'busco_lineage',
    'WGS project accession':                 'wgs_project',
    'Organism Infraspecific Names Strain':   'strain',
}


def main():
    print("Loading ncbi_dataset.tsv...")
    df = pd.read_csv(INPUT, sep='\t', dtype=str)
    print(f"  Raw rows: {len(df):,}")

    # Normalize NaN to empty strings BEFORE any startswith() work
    df['Assembly Accession'] = df['Assembly Accession'].fillna('').astype(str)
    df['Assembly Paired Assembly Accession'] = (
        df['Assembly Paired Assembly Accession'].fillna('').astype(str)
    )

    # Vectorized GCA/GCF extraction: try own-accession first, then paired
    acc    = df['Assembly Accession']
    paired = df['Assembly Paired Assembly Accession']

    df['gca_accession'] = acc.where(
        acc.str.startswith('GCA_'),
        paired.where(paired.str.startswith('GCA_'), '')
    )
    df['gcf_accession'] = acc.where(
        acc.str.startswith('GCF_'),
        paired.where(paired.str.startswith('GCF_'), '')
    )

    # Drop rows without a BioSample (can't dedup without it)
    df = df[df['Assembly BioSample Accession'].fillna('').astype(str).str.strip() != ''].copy()

    # Sort so GCA rows come before GCF rows within each BioSample
    # (GCA_ < GCF_ alphabetically)
    df = df.sort_values(by=['Assembly BioSample Accession', 'Assembly Accession'])

    # One row per BioSample — GCA row wins
    df = df.drop_duplicates(subset=['Assembly BioSample Accession'], keep='first').copy()

    # Safety net: if a row somehow has gcf but no gca, swap them
    swap = (df['gca_accession'] == '') & (df['gcf_accession'] != '')
    df.loc[swap, 'gca_accession'] = df.loc[swap, 'gcf_accession']
    df.loc[swap, 'gcf_accession'] = ''

    # Drop any remaining rows without a GCA (shouldn't happen)
    df = df[df['gca_accession'] != ''].copy()

    n_gca_only = ((df['gca_accession'] != '') & (df['gcf_accession'] == '')).sum()
    n_both     = ((df['gca_accession'] != '') & (df['gcf_accession'] != '')).sum()

    print(f"  Unique BioSamples: {len(df):,}")
    print(f"    GCA only: {n_gca_only:,}")
    print(f"    GCA + GCF: {n_both:,}")
    print(f"    GCF only: {((df['gca_accession'] == '') & (df['gcf_accession'] != '')).sum():,}")

    # Write accessions (GCA only)
    accessions = df['gca_accession'].tolist()
    ACC_OUT.write_text("\n".join(accessions) + "\n", encoding='utf-8')
    print(f"  Wrote {ACC_OUT} ({len(accessions):,} lines)")

    # Build assembly_meta.tsv
    asm = df[list(ASSEMBLY_COLS.keys())].copy()
    asm.columns = [ASSEMBLY_COLS[c] for c in asm.columns]
    asm['accession']     = df['gca_accession'].values
    asm['gca_accession'] = df['gca_accession'].values
    asm['gcf_accession'] = df['gcf_accession'].values
    cols = ['accession', 'gca_accession', 'gcf_accession'] + \
           [c for c in asm.columns if c not in ('accession', 'gca_accession', 'gcf_accession')]
    asm = asm[cols].fillna('')
    asm.to_csv(ASM_OUT, sep='\t', index=False)
    print(f"  Wrote {ASM_OUT} ({len(asm):,} rows, {len(asm.columns)} columns)")


if __name__ == "__main__":
    main()
