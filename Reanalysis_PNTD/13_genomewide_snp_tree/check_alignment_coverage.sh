#!/bin/bash
# Checks real total aligned/covered bases per genome, from the "R"
# (region) records already present in each output file -- to determine
# whether OVI's low variant count reflects genuine similarity or
# simply far less of the genome being alignable in the first place.

cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/13_genomewide_snp_tree

TREU927_SIZE=26991676

echo "=== Real total aligned coverage per genome ==="
printf "%-12s %-16s %-14s %-16s\n" "Genome" "Covered_bases" "%_of_TREU927" "Subs_per_Mb_aligned"
printf "%-12s %-16s %-14s %-16s\n" "------" "-------------" "------------" "-------------------"
for name in DAL972 IVM-t1 OVI EATRO1125 Lister427; do
  if [ -f "${name}_variants.vcf" ]; then
    covered=$(awk '$1=="R" {sum += $4-$3} END {print sum}' "${name}_variants.vcf")
    pct=$(echo "scale=1; 100*$covered/$TREU927_SIZE" | bc)
    subs=$(awk '$1=="V" && length($7)==1 && length($8)==1 && $7!="-" && $8!="-"' "${name}_variants.vcf" | wc -l)
    rate=$(echo "scale=1; $subs*1000000/$covered" | bc)
    printf "%-12s %-16s %-14s %-16s\n" "$name" "$covered" "${pct}%" "$rate"
  fi
done
