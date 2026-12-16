#!/bin/bash
cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/13_genomewide_snp_tree

echo "=== Confirming all 5 expected VCF files exist ==="
for name in DAL972 IVM-t1 OVI EATRO1125 Lister427; do
  if [ -f "${name}_variants.vcf" ]; then
    echo "  FOUND: ${name}_variants.vcf"
  else
    echo "  MISSING: ${name}_variants.vcf  <-- needs attention"
  fi
done

echo ""
echo "=== Real variant counts, direct from each file ==="
printf "%-12s %-12s %-14s %-14s\n" "Genome" "Total" "Substitutions" "Indels"
printf "%-12s %-12s %-14s %-14s\n" "------" "-----" "-------------" "------"
for name in DAL972 IVM-t1 OVI EATRO1125 Lister427; do
  if [ -f "${name}_variants.vcf" ]; then
    total=$(grep -vc '^#' "${name}_variants.vcf")
    subs=$(grep -v '^#' "${name}_variants.vcf" | awk 'length($4)==1 && length($5)==1' | wc -l)
    indels=$((total - subs))
    printf "%-12s %-12s %-14s %-14s\n" "$name" "$total" "$subs" "$indels"
  fi
done
