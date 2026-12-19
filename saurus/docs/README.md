# docs/ — generated site (GitHub Pages root)

This directory IS the deployed site (CNAME at docs/CNAME, hand-maintained,
as is assets/chart.min.js). Everything else is generated.

## What ships in this repo vs what regenerates

Shipped plain (needed by the browser): *.html at root and pages/,
aggregates (pages/data/*.json, manifests, geography.json,
compare_data.json, pages/data/*_samples.json).
Shipped gzipped (data downloads): data/*.tsv.gz, *.json.gz.
NOT shipped (regenerable, ~700 MB): pages/data/*_genomes.*.json chunks,
data/geography_genomes.*.json chunks, data/saurus_data_all.zip.

After restore_seeds.sh, a full regen rebuilds everything:

    bash scripts/gen_all.sh && bash scripts/Regenerate_gzipped.sh \
        && bash scripts/rebuild_bulk_zip.sh

Test locally: cd docs && python3 -m http.server 8000
(file:// will not work — fetch() needs HTTP).

## Data-quality tripwire (v1.1.0 data, v0.8.2 site)

- Gene downloads: 351,692 / 1,136,550 / 224,924 data rows
- Curated genes: 174 AMR / 26 VFDB / 177 plasmid
- Gene-page chips: 83 / 36 / 92; samples indexed 90,264 / 98,948 / 86,299
- Stale signatures (FAIL if you see these): 1,048,575 rows, 13,978
  samples, 351,938, 225,244, 90,202/83,920 samples indexed
- MRSA: 80,224 (SCCmec page) / 80,220 (consensus pages)
- fix_nav must report 18 links, 0 errors, and run LAST
