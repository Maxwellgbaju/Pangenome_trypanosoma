#!/usr/bin/env python3
from Bio import Align

def read_fasta(path):
    seqs = {}
    header, seq = None, []
    with open(path) as f:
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
    return seqs

FASTA = "all_structural_targets_confirmed.txt"
seqs = read_fasta(FASTA)
names = list(seqs.keys())

aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5
aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")

print(f"{'Sequence A':<45}{'Sequence B':<45}{'%identity':<12}Recommendation")
print("-"*140)

for i in range(len(names)):
    for j in range(i+1, len(names)):
        a, b = seqs[names[i]], seqs[names[j]]
        if abs(len(a) - len(b)) > max(len(a), len(b)) * 0.5:
            continue
        alignment = aligner.align(a, b)[0]
        aligned_a, aligned_b = str(alignment[0]), str(alignment[1])
        matches = sum(1 for x, y in zip(aligned_a, aligned_b) if x == y and x != '-')
        pct_id = 100 * matches / max(len(a), len(b))

        if pct_id >= 99.5:
            rec = "REDUNDANT -- consider skipping one"
        elif pct_id >= 95:
            rec = "Very similar -- both may still be worth running"
        else:
            rec = "Distinct -- run both"

        print(f"{names[i][:43]:<45}{names[j][:43]:<45}{pct_id:<12.2f}{rec}")
