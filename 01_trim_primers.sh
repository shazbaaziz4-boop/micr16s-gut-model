#!/usr/bin/env bash
# Step 1: orient read pairs and remove Nextera overhang + 16S primers (V3-V4, 341F / 805R-like).
# Library has mixed orientation: in ~half the pairs R1 carries the forward primer, in the other half R2 does.
# We run cutadapt twice (R1/R2 and R2/R1) and keep only pairs where BOTH primers are found,
# so every output pair is oriented: *_F.fq = forward (341F) read, *_R.fq = reverse read.
# Usage: 01_trim_primers.sh <raw_dir> <work_dir> <cutadapt_binary>
set -euo pipefail
RAW=$1; WORK=$2; CUTADAPT=${3:-cutadapt}
FWD=CCTACGGGNGGCWGCAG            # 341F
REV=GACTAAACNNGGGTATCTAATCC      # reverse primer as observed in the reads (805R family)
mkdir -p "$WORK/trim" "$WORK/logs"
for r1 in "$RAW"/*_R1.fq.gz; do
  s=$(basename "$r1" _R1.fq.gz); r2="$RAW/${s}_R2.fq.gz"
  for o in A B; do
    if [ $o = A ]; then in1=$r1; in2=$r2; else in1=$r2; in2=$r1; fi
    "$CUTADAPT" -j 0 -e 0.15 -O 12 -g "$FWD" -G "$REV" \
      --discard-untrimmed --pair-filter=any -m 70 \
      -o "$WORK/trim/${s}_$o.F.fq.gz" -p "$WORK/trim/${s}_$o.R.fq.gz" \
      "$in1" "$in2" > "$WORK/logs/${s}_$o.cutadapt.log"
  done
  echo "$s done: $(grep -m1 'Pairs written' $WORK/logs/${s}_A.cutadapt.log | tr -s ' ') | $(grep -m1 'Pairs written' $WORK/logs/${s}_B.cutadapt.log | tr -s ' ')"
done
