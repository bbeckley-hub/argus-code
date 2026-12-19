cd ~/saurus/merged/
for f in mlst_all.tsv spa_all.tsv sccmec_cge_all.tsv sccmec_rpet_all.tsv \
         capsule_all.tsv agr_all.tsv \
         amr_all.tsv amr_gene_freq.tsv \
         vfdb_all.tsv vfdb_gene_freq.tsv \
         plasmid_all.tsv plasmid_gene_freq.tsv \
         cc.txt cc_analysis.json; do
    [ -f "$f" ] && gzip -c "$f" > "../docs/data/${f}.gz"
done
