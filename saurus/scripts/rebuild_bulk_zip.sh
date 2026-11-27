cd ~/saurus/docs/data/
rm -f saurus_data_all.zip
cd ~/saurus
python3 merged/generate_downloads.py \
    --dir merged \
    --data-dir docs/data \
    -o docs/downloads.html
