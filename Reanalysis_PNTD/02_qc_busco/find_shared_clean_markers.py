#!/usr/bin/env python3
"""
Identifies BUSCO marker genes that are single-copy AND free of internal
stop codons across all six genomes, as the basis for a concatenated
phylogenomic tree.
"""
import os, glob

RUNS = {
    "TREU927": "busco_TREU927",
    "DAL972": "busco_DAL972",
    "IVM-t1": "busco_IVM-t1",
    "OVI": "busco_OVI",
    "EATRO1125": "busco_EATRO1125",
    "Lister427": "busco_Lister427",
}

def get_single_copy_ids(run_dir):
    table_path = f"{run_dir}/run_euglenozoa_odb10/full_table.tsv"
    ids = set()
    with open(table_path) as f:
        for line in f:
            if line.startswith("#"): continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 2 and cols[1] == "Complete":
                ids.add(cols[0])
    return ids

def get_faa_path(run_dir, busco_id):
    matches = glob.glob(f"{run_dir}/run_euglenozoa_odb10/busco_sequences/single_copy_busco_sequences/{busco_id}.faa")
    return matches[0] if matches else None

def has_internal_stop(faa_path):
    seq = ""
    with open(faa_path) as f:
        for line in f:
            if not line.startswith(">"):
                seq += line.strip()
    return "*" in seq[:-1]  # ignore a trailing stop, only flag internal ones

# Step 1: single-copy in all six
shared_ids = None
for name, run_dir in RUNS.items():
    ids = get_single_copy_ids(run_dir)
    print(f"{name}: {len(ids)} single-copy BUSCOs")
    shared_ids = ids if shared_ids is None else (shared_ids & ids)

print(f"\nShared single-copy across all 6 genomes: {len(shared_ids)}")

# Step 2: drop any with an internal stop codon in ANY genome
clean_ids = []
for busco_id in sorted(shared_ids):
    clean = True
    for name, run_dir in RUNS.items():
        faa = get_faa_path(run_dir, busco_id)
        if faa is None or has_internal_stop(faa):
            clean = False
            break
    if clean:
        clean_ids.append(busco_id)

print(f"Remaining after removing any with internal stop codons in any genome: {len(clean_ids)}")

with open("clean_marker_ids.txt", "w") as out:
    for bid in clean_ids:
        out.write(bid + "\n")
print("\nMarker ID list saved to clean_marker_ids.txt")
