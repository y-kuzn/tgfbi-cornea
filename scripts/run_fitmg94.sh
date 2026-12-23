#!/usr/bin/env bash
set -euo pipefail
HYPHY=${HYPHY:-$(command -v hyphy)}
cd "$(dirname "$0")"
mkdir -p out

for g in tgfbi postn; do
  for p in EMI-CROPT FAS1-1 FAS1-2 FAS1-3 FAS1-4; do
    echo "=== ${g}_${p}"
    "$HYPHY" FitMG94.bf \
        --alignment "partitions/${g}_${p}.fasta" \
        --tree      "${g}_m_tree.treefile" \
        --type      global \
        --code      Universal \
        --lrt       Yes \
        --output    "out/${g}_${p}.MG94.json" \
        > "out/${g}_${p}.log" 2>&1
  done
done

echo
for f in out/*.MG94.json; do [ -s "$f" ] && echo "ok     $f" || echo "FAILED $f"; done
grep -h "profile CI" out/*.log || true
