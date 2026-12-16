sed -i 's#for base in (P + "T_Brucei_Data", R,#for base in (P + "Phase2", P + "T_Brucei_Data", R,#' /tmp/c7_orth.py
python3 /tmp/c7_orth.py
cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026
echo "--- sequence names in Phase2/IVM-t1.gff"
grep -v "^#" Phase2/IVM-t1.gff | cut -f1 | sort | uniq -c | sort -k1,1nr | head -6
echo "--- saved script: Manuscript_Scripts/find_ivm_chr7_location.py"
sed -n '1,70p' Manuscript_Scripts/find_ivm_chr7_location.py | cut -c1-180
