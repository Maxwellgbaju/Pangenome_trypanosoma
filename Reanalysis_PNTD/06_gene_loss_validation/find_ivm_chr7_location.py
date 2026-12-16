import re

TREU_GFF = "../01_genomes_annotations/TREU927/TREU927.gff"
ORTHOGROUPS = "../03_orthology_orthofinder/input_proteomes/OrthoFinder/Results_core3_20260730/Orthogroups/Orthogroups.tsv"
IVM_GFF = "../01_genomes_annotations/IVM-t1/IVM-t1.gff"

# Step 1: get TREU927 protein IDs physically on chr7 (NC_007280.1)
chr7_proteins = set()
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[0] != "NC_007280.1" or cols[2] != "CDS": continue
        m = re.search(r"protein_id=([^;]+)", cols[8])
        if m:
            chr7_proteins.add(m.group(1))
print(f"TREU927 chr7 proteins found: {len(chr7_proteins)}")

# Step 2: find orthogroups where TREU927 column contains a chr7 protein
# AND IVM-t1 column is non-empty
found = []
with open(ORTHOGROUPS) as f:
    header = f.readline()
    for line in f:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 4: continue
        og, dal, ivm, treu = cols[0], cols[1], cols[2], cols[3]
        if not ivm.strip():
            continue
        treu_ids = [x.strip() for x in treu.split(",")]
        if any(t in chr7_proteins for t in treu_ids):
            ivm_ids = [x.strip() for x in ivm.split(",")]
            found.append((og, ivm_ids[0]))

print(f"Chr7 orthogroups WITH an IVM-t1 gene assigned: {len(found)}")
print("First 5 examples:", found[:5])

# Step 3: look up where those IVM-t1 genes actually sit
print("\n=== IVM-t1 chromosome locations ===")
for og, ivm_id in found[:5]:
    with open(IVM_GFF) as f:
        for line in f:
            if line.startswith("#"): continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "CDS": continue
            if f"protein_id={ivm_id}" in cols[8] or f"protein_id={ivm_id};" in cols[8]:
                print(f"{og} -> {ivm_id} -> {cols[0]}:{cols[3]}-{cols[4]}")
                break
