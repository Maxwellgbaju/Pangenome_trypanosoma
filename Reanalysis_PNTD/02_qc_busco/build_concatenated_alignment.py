#!/usr/bin/env python3
"""
For each clean shared marker gene, collects the sequence from all six
genomes into one file, labeled by genome name, ready for individual
alignment. Then concatenates all individually-aligned markers into one
supermatrix for tree building.
"""
import os, glob, subprocess

RUNS = {
    "TREU927": "busco_TREU927", "DAL972": "busco_DAL972", "IVM-t1": "busco_IVM-t1",
    "OVI": "busco_OVI", "EATRO1125": "busco_EATRO1125", "Lister427": "busco_Lister427",
}

os.makedirs("marker_raw", exist_ok=True)
os.makedirs("marker_aligned", exist_ok=True)

with open("clean_marker_ids.txt") as f:
    marker_ids = [l.strip() for l in f if l.strip()]

def read_single_seq(faa_path):
    header, seq = None, []
    with open(faa_path) as f:
        for line in f:
            if line.startswith(">"):
                header = line.strip()
            else:
                seq.append(line.strip())
    return "".join(seq)

print(f"Collecting {len(marker_ids)} marker genes across 6 genomes...")
for busco_id in marker_ids:
    out_path = f"marker_raw/{busco_id}.faa"
    with open(out_path, "w") as out:
        for genome_name, run_dir in RUNS.items():
            faa = glob.glob(f"{run_dir}/run_euglenozoa_odb10/busco_sequences/single_copy_busco_sequences/{busco_id}.faa")[0]
            seq = read_single_seq(faa).rstrip("*")
            out.write(f">{genome_name}\n{seq}\n")

print("Aligning each marker gene with MAFFT...")
for i, busco_id in enumerate(marker_ids):
    with open(f"marker_aligned/{busco_id}.aln", "w") as out:
        subprocess.run(["mafft", "--quiet", f"marker_raw/{busco_id}.faa"], stdout=out)
    if (i+1) % 20 == 0:
        print(f"  ...{i+1}/{len(marker_ids)} aligned")

print("\nConcatenating all aligned markers into one supermatrix...")
genome_names = list(RUNS.keys())
concatenated = {name: "" for name in genome_names}

for busco_id in marker_ids:
    seqs = {}
    header, seq = None, []
    with open(f"marker_aligned/{busco_id}.aln") as f:
        for line in f:
            if line.startswith(">"):
                if header:
                    seqs[header] = "".join(seq)
                header = line[1:].strip()
                seq = []
            else:
                seq.append(line.strip())
        if header:
            seqs[header] = "".join(seq)
    for name in genome_names:
        concatenated[name] += seqs.get(name, "")

with open("concatenated_supermatrix.fasta", "w") as out:
    for name in genome_names:
        out.write(f">{name}\n{concatenated[name]}\n")

total_len = len(next(iter(concatenated.values())))
print(f"Supermatrix built: {len(genome_names)} genomes x {total_len} aligned positions")
print("Saved to concatenated_supermatrix.fasta")
