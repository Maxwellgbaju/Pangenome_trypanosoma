import csv, re
import numpy as np
from scipy.stats import mannwhitneyu
BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
MONO = {"OVI","Dodola943_OVItype","TeApND1_OVItype","BoTat","MU09_evansiA","RoTat1.2_evansiA","STIB805_evansiA","MU10_evansiB","IVM-t1"}
tags = {}
for line in open(GFF):
    c = line.rstrip("\n").split("\t")
    if len(c) > 8 and c[2] in ("mRNA", "CDS"):
        p = re.search(r"product=([^;]+)", c[8]); lt = re.search(r"locus_tag=([^;]+)", c[8])
        if p and lt and re.search(r"procyclin-associated|associated with differentiation", p.group(1), re.I):
            tags[lt.group(1)] = p.group(1)
rows = list(csv.reader(open("allgene_absence_matrix.tsv"), delimiter="\t"))
iso = rows[0][5:]; G = rows[1:]
print("A) PAG/PAD genes in the absence matrix:")
for r in G:
    if r[0] in tags:
        who = [i for i, v in zip(iso, r[5:]) if v == "1"]
        print(f"   {r[0]} ({tags[r[0]][:35]}): absent in {len(who)}/{len(iso)}: {', '.join(who) if who else '-'}")
mono = [sum(int(r[5 + k]) for r in G) for k, i in enumerate(iso) if i in MONO]
pleo = [sum(int(r[5 + k]) for r in G) for k, i in enumerate(iso) if i not in MONO]
print(f"\nB) Absent genes per isolate: monomorphic mean={np.mean(mono):.1f} (n={len(mono)}), pleomorphic mean={np.mean(pleo):.1f} (n={len(pleo)}), Mann-Whitney p={mannwhitneyu(mono, pleo)[1]:.3f}")
