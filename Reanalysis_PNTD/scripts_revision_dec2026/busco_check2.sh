cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/
echo "=== Complete (single-copy) ==="
find . -name "full_table*.tsv" | xargs grep -c -P "\tComplete\t"
echo "=== Duplicated ==="
find . -name "full_table*.tsv" | xargs grep -c -P "\tDuplicated\t"
echo "=== Fragmented ==="
find . -name "full_table*.tsv" | xargs grep -c -P "\tFragmented\t"
echo "=== Missing ==="
find . -name "full_table*.tsv" | xargs grep -c -P "\tMissing\t"
