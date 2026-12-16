import re
from collections import Counter

TREU_GFF = "../01_genomes_annotations/TREU927/TREU927.gff"
ORTHOGROUPS = "../03_orthology_orthofinder/input_proteomes/OrthoFinder/Results_core3_20260730/Orthogroups/Orthogroups.tsv"
IVM_GFF = "../01_genomes_annotations/IVM-t1/IVM-t1.gff"

chr7_proteins = set()
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[0] != "NC_007280.1" or cols[2] != "CDS": continue
        m = re.search(r"protein_id=([^;]+)", cols[8])
        if m:
            chr7_proteins.add(m.group(1))

ivm_pairs = []
with open(ORTHOGROUPS) as f:
    f.readline()
    for line in f:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 4: continue
        og, dal, ivm, treu = cols[0], cols[1], cols[2], cols[3]
        if not ivm.strip(): continue
        treu_ids = [x.strip() for x in treu.split(",")]
        if any(t in chr7_proteins for t in treu_ids):
            ivm_pairs.append((og, [x.strip() for x in ivm.split(",")][0]))

# Build IVM-t1 protein_id -> chromosome lookup ONCE (fast), not re-reading the GFF per gene
ivm_protein_to_chrom = {}
with open(IVM_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "CDS": continue
        m = re.search(r"protein_id=([^;]+)", cols[8])
        if m:
            ivm_protein_to_chrom[m.group(1)] = cols[0]

chrom_counts = Counter()
unmatched = 0
for og, ivm_id in ivm_pairs:
    chrom = ivm_protein_to_chrom.get(ivm_id)
    if chrom:
        chrom_counts[chrom] += 1
    else:
        unmatched += 1

print(f"Total chr7-derived orthogroups with IVM-t1 assignment: {len(ivm_pairs)}")
print(f"Unmatched (protein_id not found in IVM-t1 GFF): {unmatched}")
print("\nChromosome distribution:")
for chrom, count in chrom_counts.most_common():
    pct = 100 * count / len(ivm_pairs)
    print(f"  {chrom}: {count} ({pct:.1f}%)")
