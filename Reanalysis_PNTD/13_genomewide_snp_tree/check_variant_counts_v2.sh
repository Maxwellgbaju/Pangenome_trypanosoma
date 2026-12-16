#!/bin/bash
cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/13_genomewide_snp_tree

echo "=== Real variant counts, using the correct column layout ==="
printf "%-12s %-14s %-14s %-14s\n" "Genome" "Total_V_lines" "Substitutions" "Indels"
printf "%-12s %-14s %-14s %-14s\n" "------" "-------------" "-------------" "------"
for name in DAL972 IVM-t1 OVI EATRO1125 Lister427; do
  if [ -f "${name}_variants.vcf" ]; then
    total=$(awk '$1=="V"' "${name}_variants.vcf" | wc -l)
    subs=$(awk '$1=="V" && length($7)==1 && length($8)==1 && $7!="-" && $8!="-"' "${name}_variants.vcf" | wc -l)
    indels=$((total - subs))
    printf "%-12s %-14s %-14s %-14s\n" "$name" "$total" "$subs" "$indels"
  fi
done
