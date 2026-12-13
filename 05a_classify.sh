#!/usr/bin/env bash
# Step 5a: taxonomy with vsearch SINTAX against SILVA 138.2 (DADA2 'toGenus' training set, Zenodo 14169026).
# Usage: 05a_classify.sh   (run from analysis/; downloads the reference once into refdb/)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); REF=$HERE/refdb
mkdir -p "$REF"
SRC=$REF/silva_nr99_v138.2_toGenus_trainset.fa.gz
[ -s "$SRC" ] || curl -sL -C - -o "$SRC" "https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz?download=1"
[ "$(md5 -q "$SRC" 2>/dev/null || md5sum "$SRC" | cut -d' ' -f1)" = 1764e2a36b4500ccb1c7d5261948a414 ] || { echo "checksum mismatch"; exit 1; }
DB=$REF/silva_138.2_sintax.fa
if [ ! -s "$DB" ]; then
  # ">Bacteria;Bacillota;...;Genus;"  ->  ">refN;tax=d:Bacteria,p:Bacillota,...,g:Genus;"
  gzip -dc "$SRC" | awk 'BEGIN{split("d p c o f g",R," ")}
    /^>/{h=substr($0,2); sub(/;$/,"",h); n=split(h,T,";"); s="";
         for(i=1;i<=n&&i<=6;i++){t=T[i]; gsub(/[,:; ]/,"_",t); if(t!="") s=s (s==""?"":",") R[i] ":" t}
         print ">ref" ++k ";tax=" s ";"; next} {print}' > "$DB"
fi
for d in forward_V3 reverse_V4; do
  vsearch --sintax "$HERE/results/$d/zotus.fa" --db "$DB" --sintax_cutoff 0.8 --strand plus \
          --tabbedout "$HERE/results/$d/sintax.tsv" --threads 8 --quiet
  echo "$d: $(wc -l < "$HERE/results/$d/sintax.tsv") zOTUs classified"
done
