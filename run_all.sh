#!/usr/bin/env bash
# Full analysis: raw FASTQ -> zOTU tables -> figures + statistics.
# Needs vsearch on PATH (brew install vsearch). Run: bash run_all.sh  (from the analysis/ folder)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); RAW=$(dirname "$HERE"); WORK=$HERE/work; PY=$HERE/.venv/bin/python
[ -x "$PY" ] || { python3 -m venv "$HERE/.venv"; "$HERE/.venv/bin/pip" install -q --upgrade pip; "$HERE/.venv/bin/pip" install -q -r "$HERE/requirements.txt"; }
bash "$HERE/01_trim_primers.sh" "$RAW" "$WORK" "$HERE/.venv/bin/cutadapt"     # orient pairs, remove adapters+primers
"$PY" -I "$HERE/02_filter_join.py" "$WORK"                                    # truncate, EE filter -> all_joined.fa
mkdir -p "$HERE/results"; cp "$WORK/filter_stats.tsv" "$HERE/results/read_filtering_stats.tsv"
# Reads do not overlap and concatenated pairs carry undetectable mid-amplicon chimeras, so each half is
# denoised separately: forward (V3, 100 nt) = primary dataset, reverse (end of V4, 93 nt) = sensitivity check.
awk 'NR%2==1{print; next}{print substr($0,1,100)}' "$WORK/all_joined.fa" > "$WORK/fwd_only.fa"
awk 'NR%2==1{print; next}{print substr($0,101)}'   "$WORK/all_joined.fa" > "$WORK/rev_only.fa"
bash "$HERE/03_zotus.sh" "$WORK/fwd_only.fa" "$HERE/results/forward_V3" "$WORK/logs/fwd"
bash "$HERE/03_zotus.sh" "$WORK/rev_only.fa" "$HERE/results/reverse_V4" "$WORK/logs/rev"
"$PY" "$HERE/04_diversity_stats.py" "$HERE/results/forward_V3/zotu_table.tsv" "$HERE/results/forward_V3/zotus.fa" \
      "$HERE/results/forward_V3" "Forward reads, V3 region (100 nt)"
"$PY" "$HERE/04_diversity_stats.py" "$HERE/results/reverse_V4/zotu_table.tsv" "$HERE/results/reverse_V4/zotus.fa" \
      "$HERE/results/reverse_V4" "Reverse reads, end of V4 region (93 nt)"
bash "$HERE/05a_classify.sh"                                                   # SINTAX vs SILVA 138.2
"$PY" "$HERE/05_taxonomy.py" "$HERE/results/forward_V3" "$HERE/results/forward_V3/sintax.tsv" "Forward reads, V3 region (100 nt)"
"$PY" "$HERE/05_taxonomy.py" "$HERE/results/reverse_V4" "$HERE/results/reverse_V4/sintax.tsv" "Reverse reads, end of V4 region (93 nt)"
mkdir -p "$HERE/share"; "$PY" "$HERE/06_make_report.py" "$HERE" "$HERE/share/micr16S_report.pdf"   # PDF report
echo DONE
