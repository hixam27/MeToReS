#!/usr/bin/env bash
# MeToReS test dataset from the ForHot reads (Söllinger et al. 2022; SRA
# BioProject PRJNA663238): 6 samples (site LTW, gradients 1-3, AT and ET),
# each subsampled to N read pairs with seqtk 1.4 (seed 11; the same seed for
# both mates keeps the pairs matched). Writes <out>/<sample>_1/_2.fastq.gz
# (gzip -n, so re-created files are byte-identical), MD5SUMS for the files and
# MD5SUMS_content for their uncompressed content.
#
# Input: the fastq/ folder written by examples/forhot/download_forhot.sh.
# seqtk is not in the metores environment:
#   conda create -n seqtk -c conda-forge -c bioconda seqtk=1.4
#
# Usage: bash examples/forhot_test/make_test_subset.sh /path/to/forhot/fastq /path/to/test/fastq [N]
#        N = 10000000 by default; SEQTK=/path/to/seqtk chooses the binary;
#        SAMPLES="..." makes only the samples named.
set -euo pipefail
export LC_ALL=C
IN=$1; OUT=$2; N=${3:-10000000}; SEED=11
SEQTK=${SEQTK:-seqtk}
SAMPLES=${SAMPLES:-"LTW_AT_G1 LTW_AT_G2 LTW_AT_G3 LTW_ET_G1 LTW_ET_G2 LTW_ET_G3"}
"$SEQTK" 2>&1 | grep -i version || true
for s in $SAMPLES; do for m in 1 2; do
  [ -s "$IN/${s}_${m}.fastq.gz" ] || { echo "not found: $IN/${s}_${m}.fastq.gz" >&2; exit 1; }
done; done
mkdir -p "$OUT"
pids=()
for s in $SAMPLES; do for m in 1 2; do
  ( "$SEQTK" sample -s "$SEED" "$IN/${s}_${m}.fastq.gz" "$N" | gzip -n > "$OUT/${s}_${m}.fastq.gz" ) &
  pids+=($!)
done; done
for p in "${pids[@]}"; do wait "$p"; done
names() { zcat "$1" | awk 'NR%4==1 {sub(/\/[12]$/, "", $1); print $1}'; }
for s in $SAMPLES; do
  n=$(zcat "$OUT/${s}_1.fastq.gz" | awk 'END {print NR/4}')
  bad=$(paste <(names "$OUT/${s}_1.fastq.gz") <(names "$OUT/${s}_2.fastq.gz") | awk '$1 != $2' | wc -l)
  echo "$s: $n pairs, $bad unmatched read names"
  [ "$bad" -eq 0 ] || { echo "pairs not matched in $s" >&2; exit 1; }
done
cd "$OUT"
md5sum *_[12].fastq.gz > MD5SUMS
for f in *_[12].fastq.gz; do printf '%s  %s\n' "$(zcat "$f" | md5sum | cut -d' ' -f1)" "${f%.gz}"; done > MD5SUMS_content
cat MD5SUMS; du -sh "$OUT"
