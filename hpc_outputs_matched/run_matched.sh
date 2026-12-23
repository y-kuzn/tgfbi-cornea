#!/usr/bin/env bash
# Compare TGFBI and POSTN in the same 62 species.
set -euo pipefail
THREADS=${THREADS:-8}
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)

for g in tgfbi postn; do
  "$IQ" -s "${g}_codon_m.fasta" -m GTR+G -T "$THREADS" -pre "${g}_m_tree"
done

for g in tgfbi postn; do
  for p in EMI-CROPT FAS1-1 FAS1-2 FAS1-3 FAS1-4; do
    hyphy busted --alignment "partitions/${g}_${p}.fasta" \
          --tree "${g}_m_tree.treefile" --output "busted_${g}_${p}.json" \
          > "busted_${g}_${p}.log" 2>&1 &
  done
done
wait || true  # Check the output files below.

for f in busted_*_*.json; do [ -s "$f" ] && echo "ok   $f" || echo "FAILED $f"; done
