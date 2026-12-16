cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/
for f in $(find . -name "full_table*.tsv" 2>/dev/null | head -40); do
awk -v F="$f" 'BEGIN{FS="\t"} !/^#/ {n[2]++} END{printf "%s  Complete(single)=%d Duplicated=%d Fragmented=%d Missing=%d\n", F, n["Complete"], n["Duplicated"], n["Fragmented"], n["Missing"]}' "f"
done
