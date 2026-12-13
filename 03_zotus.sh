#!/usr/bin/env bash
# Step 3: UNOISE3 denoising (vsearch) -> de novo chimera removal -> zOTU table.
# Usage: 03_zotus.sh <input_fasta with ;sample= labels> <out_dir> <log_dir>
set -euo pipefail
IN=$1; OUT=$2; LOG=$3; T=8
mkdir -p "$OUT" "$LOG"
vsearch --derep_fulllength "$IN" --sizeout --minuniquesize 2 --output "$OUT/uniques.fa" --threads $T 2> "$LOG/derep.log"
vsearch --cluster_unoise "$OUT/uniques.fa" --minsize 8 --unoise_alpha 2 --centroids "$OUT/zotus_raw.fa" --threads $T 2> "$LOG/unoise.log"
vsearch --uchime3_denovo "$OUT/zotus_raw.fa" --nonchimeras "$OUT/zotus_nonchim.fa" 2> "$LOG/uchime.log"
vsearch --fastx_filter "$OUT/zotus_nonchim.fa" --relabel Zotu --fastaout "$OUT/zotus.fa" 2> /dev/null
# map every quality-filtered read back to zOTUs (97% identity, usearch "otutab" convention)
vsearch --usearch_global "$IN" --db "$OUT/zotus.fa" --id 0.97 --strand plus \
        --otutabout "$OUT/zotu_table.tsv" --threads $T 2> "$LOG/map.log"
rm -f "$OUT/uniques.fa" "$OUT/zotus_raw.fa" "$OUT/zotus_nonchim.fa"
echo "$(basename "$OUT"): $(grep -c '>' "$OUT/zotus.fa") zOTUs; $(grep 'Matching unique query' "$LOG/map.log")"
