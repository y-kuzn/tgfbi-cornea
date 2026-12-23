#!/usr/bin/env bash
set -euo pipefail
THREADS=${THREADS:-8}

IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)

PROT=tgfbi_orthologs.fasta           # 126 vertebrate TGFBI proteins
CODON=tgfbi_codon.fasta              # 76 species, 901 codons
DOMS=fas1_domains_expanded.fasta     # 194 FAS1 domains from nine taxonomic groups
PARTDIR=partitions                   # codon alignments by domain

mafft --localpair --maxiterate 1000 --thread "$THREADS" "$PROT" > tgfbi_linsi.fasta
python3 map_columns.py tgfbi_linsi.fasta
"$IQ" -s tgfbi_linsi.fasta -m MFP -B 1000 -alrt 1000 -T "$THREADS" -pre tgfbi_ml

MODEL=$(grep -m1 "Best-fit model" tgfbi_ml.iqtree | sed "s/.*: //; s/ chosen.*//")
"$IQ" -s tgfbi_linsi.fasta -te tgfbi_ml.treefile -m "$MODEL" -asr -T "$THREADS" -pre tgfbi_asr

"$IQ" -s "$CODON" -m GTR+G -T "$THREADS" -pre tgfbi_codon_tree

for p in EMI FAS1-1 FAS1-2 FAS1-3 FAS1-4 core_611_633; do
  hyphy busted --alignment "$PARTDIR/tgfbi_${p}.fasta" \
        --tree tgfbi_codon_tree.treefile --output "busted_${p}.json"
done
hyphy fel --alignment "$CODON" --tree tgfbi_codon_tree.treefile \
      --branches All --output fel_all.json


mafft --localpair --maxiterate 1000 --thread "$THREADS" "$DOMS" > fas1_domains_aln.fasta
"$IQ" -s fas1_domains_aln.fasta -m MFP -B 1000 -alrt 1000 -T "$THREADS" -pre fas1_ml

python3 summarise_fel.py fel_all.json codon_partitions.json
