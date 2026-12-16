#!/usr/bin/env python3
"""
Identical telomere-distance test applied to IVM-t1's confirmed 20
TRUE_DELETION loci, for a fair, symmetric comparison against the
DAL972 result -- directly testing whether the original manuscript's
"systemic," non-telomeric framing for IVM-t1 (vs. "telomeric" DAL972)
holds up under the same method applied to both.
"""
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
IVM_POISSON_TSV = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
TREU_FNA = f"{BASE}/01_genomes_annotations/TREU927/TREU927.fna"
CHR11_FRAGMENTS = {"NT_165288.1", "NT_165287.1"}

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

ivm_positions = []
with open(IVM_POISSON_TSV) as f:
    next(f)
    for line in f:
        parts = line.strip().split("\t")
        if parts[9] == "TRUE_DELETION":
            chrom, pos = parts[1], int(parts[2])
            d = dist_from_telomere(chrom, pos)
            if d is not None:
                ivm_positions.append((chrom, pos, d))

observed_mean_dist = sum(d for _,_,d in ivm_positions) / len(ivm_positions)
print(f"IVM-t1 confirmed loci tested (chr11 excluded): {len(ivm_positions)}")
print(f"Observed mean distance from nearest telomere: {observed_mean_dist:,.0f} bp")

gene_pool = defaultdict(list)
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene" or cols[0] in CHR11_FRAGMENTS: continue
        gene_pool[cols[0]].append(int(cols[3]))

chroms_needed = defaultdict(int)
for chrom, pos, d in ivm_positions:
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
print(f"p-value: {'<0.001' if p_value==0 else f'{p_value:.4f}'}")
print("\n=== COMPARISON TO DAL972 ===")
print("DAL972: ratio=0.715, p<0.001 (significant telomere-proximal enrichment)")
print(f"IVM-t1: ratio={observed_mean_dist/null_mean:.3f}, p={'<0.001' if p_value==0 else f'{p_value:.4f}'}")
