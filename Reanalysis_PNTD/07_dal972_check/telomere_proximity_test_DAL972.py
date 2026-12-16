#!/usr/bin/env python3
"""
Directly tests the specific claim in the original (rejected) manuscript's
figure -- that DAL972 candidate loss loci are telomere-proximal ("telomeric
trimming") -- using the telomere-distance-stratified method already built
and validated for the RHS/DDE analysis. This is a more specific test than
the general nearest-neighbor clustering check performed earlier.
"""
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
DAL972_BED = f"{BASE}/07_dal972_check/dal972_candidate_loci.bed"
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
TREU_FNA = f"{BASE}/01_genomes_annotations/TREU927/TREU927.fna"
CHR11_FRAGMENTS = {"NT_165288.1", "NT_165287.1"}  # exclude, same as RHS/DDE fix

N_PERMUTATIONS = 1000
random.seed(42)

chrom_lengths = {}
with open(TREU_FNA) as f:
    chrom, length = None, 0
    for line in f:
        if line.startswith(">"):
            if chrom: chrom_lengths[chrom] = length
            chrom = line[1:].split()[0]; length = 0
        else:
            length += len(line.strip())
    if chrom: chrom_lengths[chrom] = length

def dist_from_telomere(chrom, pos):
    if chrom in CHR11_FRAGMENTS: return None
    L = chrom_lengths.get(chrom)
    if not L: return None
    return min(pos, L - pos)

# Real DAL972 candidate positions
dal_positions = []
with open(DAL972_BED) as f:
    for line in f:
        cols = line.strip().split("\t")
        chrom, pos = cols[0], int(cols[1])
        d = dist_from_telomere(chrom, pos)
        if d is not None:
            dal_positions.append((chrom, pos, d))

observed_mean_dist = sum(d for _,_,d in dal_positions) / len(dal_positions)
print(f"DAL972 candidates tested (chr11 excluded): {len(dal_positions)}")
print(f"Observed mean distance from nearest telomere: {observed_mean_dist:,.0f} bp")

# Null: random genes genome-wide, same chromosomes, same sample size
gene_pool = defaultdict(list)
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene" or cols[0] in CHR11_FRAGMENTS: continue
        gene_pool[cols[0]].append(int(cols[3]))

chroms_needed = defaultdict(int)
for chrom, pos, d in dal_positions:
    chroms_needed[chrom] += 1

null_means = []
for _ in range(N_PERMUTATIONS):
    sample_dists = []
    for chrom, n in chroms_needed.items():
        pool = gene_pool.get(chrom, [])
        if len(pool) >= n:
            sampled = random.sample(pool, n)
            for pos in sampled:
                d = dist_from_telomere(chrom, pos)
                if d is not None:
                    sample_dists.append(d)
    if sample_dists:
        null_means.append(sum(sample_dists)/len(sample_dists))

null_mean = sum(null_means)/len(null_means)
p_value = sum(1 for x in null_means if x <= observed_mean_dist) / len(null_means)

print(f"\nNull (random) mean distance from telomere: {null_mean:,.0f} bp")
print(f"Ratio (observed/null): {observed_mean_dist/null_mean:.3f}")
print(f"p-value (observed closer to telomere than random): {'<0.001' if p_value==0 else f'{p_value:.4f}'}")
if p_value < 0.05 and observed_mean_dist < null_mean:
    print("=> SIGNIFICANT telomere-proximal enrichment -- supports 'telomeric trimming' claim")
else:
    print("=> NOT significantly telomere-proximal -- does NOT support the original figure's claim")
