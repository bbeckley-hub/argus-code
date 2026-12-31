#!/usr/bin/env python3
"""merge_metadata.py — join assembly_meta.tsv + biosample_meta.tsv into metadata.tsv."""
import pandas as pd
from pathlib import Path

ASM = Path("assembly_meta.tsv")
BIO = Path("biosample_meta.tsv")
OUT = Path("metadata.tsv")

BIO_COLS = ['country', 'country_raw', 'region',
            'source', 'source_raw', 'host', 'year',
            'refseq_category']


def main():
    asm = pd.read_csv(ASM, sep='\t', dtype=str).fillna('')
    bio = (pd.read_csv(BIO, sep='\t', dtype=str)
             .fillna('')
             .drop_duplicates(subset=['accession']))

    bio_subset = bio[['accession'] + [c for c in BIO_COLS if c in bio.columns]]
    merged = asm.merge(bio_subset, on='accession', how='left').fillna('')

    # Column order: identity → epidemiology → strain → assembly → QC
    first = ['accession', 'gca_accession', 'gcf_accession',
             'biosample', 'bioproject',
             'country', 'country_raw', 'region',
             'source', 'source_raw', 'host', 'year',
             'strain',
             'assembly_level', 'seq_rel_date', 'seq_tech', 'submitter',
             'wgs_project', 'refseq_category',
             'total_length', 'n_contigs', 'n_scaffolds',
             'n50_contig', 'n50_scaffold', 'gc_percent',
             'checkm_completeness', 'checkm_contamination', 'checkm_marker_set',
             'busco_complete', 'busco_single', 'busco_duplicated',
             'busco_fragmented', 'busco_missing', 'busco_lineage']
    cols = [c for c in first if c in merged.columns] + \
           [c for c in merged.columns if c not in first]
    merged = merged[cols]

    merged.to_csv(OUT, sep='\t', index=False)

    print(f"Wrote {OUT}: {len(merged):,} rows, {len(merged.columns)} columns")
    print()
    print("Coverage:")
    for col in ['country', 'source', 'host', 'year',
                'assembly_level', 'seq_tech',
                'checkm_completeness', 'checkm_contamination',
                'gc_percent', 'gcf_accession']:
        if col in merged.columns:
            filled = (merged[col] != '').sum()
            print(f"  {col:<22s} {filled:>7,} / {len(merged):,} ({100*filled/len(merged):.1f}%)")

    # High-quality threshold
    try:
        c = pd.to_numeric(merged['checkm_completeness'], errors='coerce')
        x = pd.to_numeric(merged['checkm_contamination'], errors='coerce')
        hq = (c >= 95) & (x <= 5)
        print()
        print(f"High-quality genomes (CheckM ≥95%, contam ≤5%):")
        print(f"  {hq.sum():,} / {len(merged):,} ({100*hq.sum()/len(merged):.1f}%)")

        # Distribution by assembly level
        print()
        print("High-quality by assembly level:")
        print(merged[hq]['assembly_level'].value_counts().to_dict())
    except (ValueError, KeyError):
        pass


if __name__ == "__main__":
    main()
