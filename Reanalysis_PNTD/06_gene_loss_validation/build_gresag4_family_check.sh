#!/bin/bash
cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/06_gene_loss_validation

echo "=== Step 1: map each mRNA ID to its real protein (XP_) accession ==="
> gresag4_family_protein_ids.txt
while read -r mrna_id; do
  clean_id="${mrna_id#ID=rna-}"
  protein_id=$(grep "Parent=rna-${clean_id}" ../01_genomes_annotations/TREU927/TREU927.gff | \
    grep -oE "protein_id=[^;]+" | head -1 | cut -d= -f2)
  if [ -n "$protein_id" ]; then
    echo "$protein_id" >> gresag4_family_protein_ids.txt
  fi
done < gresag4_family_ids.txt

echo "Real protein IDs found: $(wc -l < gresag4_family_protein_ids.txt)"
cat gresag4_family_protein_ids.txt

echo ""
echo "=== Step 2: extract these protein sequences from the real TREU927 proteome ==="
> gresag4_family.faa
while read -r prot_id; do
  awk -v id="$prot_id" '
    /^>/{p = ($0 ~ id)} p' ../01_genomes_annotations/TREU927/TREU927.faa >> gresag4_family.faa
done < gresag4_family_protein_ids.txt

echo "Sequences extracted: $(grep -c '^>' gresag4_family.faa)"

echo ""
echo "=== Step 3: build a real BLAST database from the whole family ==="
makeblastdb -in gresag4_family.faa -dbtype prot -out gresag4_family_db

echo ""
echo "=== Step 4: test the IVM-t1 relocated-copy hit against the WHOLE family ==="
blastp -query structural_targets/XP_846372.1_IVM-t1_variant1.fasta -db gresag4_family_db \
  -outfmt "6 qseqid sseqid pident length evalue bitscore" -max_target_seqs 5
