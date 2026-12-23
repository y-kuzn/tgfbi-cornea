#!/usr/bin/env bash
set -euo pipefail
THREADS=${THREADS:-8}
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
CODON=tgfbi_codon_masked.fasta
PARTDIR=partitions_masked
PARTS=(EMI FAS1-1 FAS1-2 FAS1-3 FAS1-4 core_611_633)

"$IQ" -s "$CODON" -m GTR+G -T "$THREADS" -pre tgfbi_codon_tree_masked
TREE=tgfbi_codon_tree_masked.treefile

for p in "${PARTS[@]}"; do
  hyphy busted --alignment "$PARTDIR/tgfbi_${p}.fasta" --tree "$TREE" \
        --output "busted_masked_${p}.json" > "busted_masked_${p}.log" 2>&1 &
done
hyphy fel --alignment "$CODON" --tree "$TREE" --branches All \
      --output fel_masked.json > fel_masked.log 2>&1 &
wait

for p in "${PARTS[@]}"; do
  [ -s "busted_masked_${p}.json" ] || { echo "FAILED: $p - see busted_masked_${p}.log"; exit 1; }
done
[ -s fel_masked.json ] || { echo "FAILED: fel - see fel_masked.log"; exit 1; }

python3 summarise_fel.py fel_masked.json codon_partitions.json
