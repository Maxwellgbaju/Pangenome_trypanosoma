#!/bin/bash
# Usage: bash run_replication.sh accessions.txt   (each line: SRR label)
set -uo pipefail
BASE="/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
REF="$BASE/01_genomes_annotations/TREU927/TREU927.fna"
POISSON="$BASE/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
MAPENV="$HOME/my_conda/envs/cactus_env/bin"   # minimap2 + samtools (edit if different)
SRAENV="$HOME/my_conda/envs/sra_new/bin"      # prefetch + fasterq-dump (edit if different)
ACC="${1:-accessions.txt}"; T=8

for tool in "$MAPENV/minimap2" "$MAPENV/samtools" "$SRAENV/fasterq-dump"; do
  [ -x "$tool" ] || { echo "Not found: $tool. Fix the env paths at the top."; exit 1; }
done

# 20 confirmed TRUE_DELETION loci (classification is column 10)
awk -F'\t' 'NR>1 && $10=="TRUE_DELETION" {print $2"\t"$3-1"\t"$4"\t"$1}' "$POISSON" > loci20.bed
echo "Loci in BED: $(wc -l < loci20.bed) (expect 20)"
echo -e "isolate\tlocus\tdepth_all\tdepth_mapq10\tgenome_mean\tfrac_all\tfrac_mapq10" > replication_depth.tsv

while read -r srr label; do
  [ -z "$srr" ] && continue; label="${label:-$srr}"
  echo "=== $label ($srr) ==="
  "$SRAENV/prefetch" "$srr" -O raw && "$SRAENV/fasterq-dump" "raw/$srr" -O fastq -e $T --split-files \
    || { echo "Download failed: $srr (check run type on SRA)"; continue; }
  if [ -f "fastq/${srr}_2.fastq" ]; then
    "$MAPENV/minimap2" -ax sr -t $T "$REF" fastq/${srr}_1.fastq fastq/${srr}_2.fastq
  else
    "$MAPENV/minimap2" -ax sr -t $T "$REF" fastq/${srr}*.fastq
  fi | "$MAPENV/samtools" sort -@ $T -o "${label}.bam" -
  "$MAPENV/samtools" index "${label}.bam"
  GM=$("$MAPENV/samtools" coverage "${label}.bam" | awk 'NR>1 {s+=$7*$3; l+=$3} END {print s/l}')
  paste <("$MAPENV/samtools" bedcov loci20.bed "${label}.bam") \
        <("$MAPENV/samtools" bedcov -Q 10 loci20.bed "${label}.bam") | \
    awk -v iso="$label" -v gm="$GM" '{len=$3-$2; a=$5/len; q=$10/len; printf "%s\t%s\t%.2f\t%.2f\t%.2f\t%.4f\t%.4f\n", iso,$4,a,q,gm,a/gm,q/gm}' >> replication_depth.tsv
  rm -rf raw fastq
done < "$ACC"
echo "Done: replication_depth.tsv"
