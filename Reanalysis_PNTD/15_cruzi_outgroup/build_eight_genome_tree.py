#!/usr/bin/env python3
import os, subprocess

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
ORIGINAL_MARKER_RAW = f"{BASE}/02_qc_busco/marker_raw"
CONGOLENSE_SEQS = f"{BASE}/14_congolense_outgroup/congolense_marker_seqs"
CRUZI_SEQS = f"{BASE}/15_cruzi_outgroup/cruzi_marker_seqs"
SHARED_LIST = f"{BASE}/15_cruzi_outgroup/shared_markers_all_three.txt"

OUT_RAW = f"{BASE}/15_cruzi_outgroup/marker_raw_8genome"
OUT_ALIGNED = f"{BASE}/15_cruzi_outgroup/marker_aligned_8genome"
os.makedirs(OUT_RAW, exist_ok=True)
os.makedirs(OUT_ALIGNED, exist_ok=True)

with open(SHARED_LIST) as f:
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

print(f"Building 8-genome raw FASTA for {len(marker_ids)} shared markers...")
for busco_id in marker_ids:
    original_raw = f"{ORIGINAL_MARKER_RAW}/{busco_id}.faa"
    congolense_faa = f"{CONGOLENSE_SEQS}/{busco_id}.faa"
    cruzi_faa = f"{CRUZI_SEQS}/{busco_id}.faa"
    out_path = f"{OUT_RAW}/{busco_id}.faa"

    with open(out_path, "w") as out:
        with open(original_raw) as f:
            out.write(f.read())
        congo_seq = read_single_seq(congolense_faa).rstrip("*")
        out.write(f">Tcongolense\n{congo_seq}\n")
        cruzi_seq = read_single_seq(cruzi_faa).rstrip("*")
        out.write(f">Tcruzi\n{cruzi_seq}\n")

print("Aligning each marker (now 8 sequences) with MAFFT...")
for i, busco_id in enumerate(marker_ids):
    with open(f"{OUT_ALIGNED}/{busco_id}.aln", "w") as out:
        subprocess.run(["mafft", "--quiet", f"{OUT_RAW}/{busco_id}.faa"], stdout=out)
    if (i+1) % 20 == 0:
        print(f"  ...{i+1}/{len(marker_ids)} aligned")

print("\nConcatenating into the 8-genome supermatrix...")
genome_names = ["TREU927", "DAL972", "IVM-t1", "OVI", "EATRO1125", "Lister427", "Tcongolense", "Tcruzi"]
concatenated = {name: "" for name in genome_names}

for busco_id in marker_ids:
    seqs = {}
    header, seq = None, []
    with open(f"{OUT_ALIGNED}/{busco_id}.aln") as f:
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

out_fasta = f"{BASE}/15_cruzi_outgroup/concatenated_8genome_supermatrix.fasta"
with open(out_fasta, "w") as out:
    for name in genome_names:
        out.write(f">{name}\n{concatenated[name]}\n")

total_len = len(next(iter(concatenated.values())))
print(f"\nSupermatrix built: {len(genome_names)} genomes x {total_len} aligned positions")
print(f"Saved to: {out_fasta}")
