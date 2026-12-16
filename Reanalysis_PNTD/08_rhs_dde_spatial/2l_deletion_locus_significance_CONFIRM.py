#!/usr/bin/env python3
"""
Independent confirmation of the corrected deletion-locus enrichment
result, using a fresh random seed and higher permutation count to rule
out a chance artifact of the specific seed/draw used in script 2k.
"""
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
IVM_POISSON_TSV = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
CHR11_FRAGMENTS = {"NT_165288.1", "NT_165287.1"}

N_PERMUTATIONS = 2000
random.seed(99)  # different seed than script 2k, deliberately

chrom_lengths = {}
with open(f"{BASE}/01_genomes_annotations/TREU927/TREU927.fna") as f:
    chrom, length = None, 0
    for line in f:
        if line.startswith(">"):
            if chrom: chrom_lengths[chrom] = length
            chrom = line[1:].split()[0]; length = 0
        else:
            length += len(line.strip())
    if chrom: chrom_lengths[chrom] = length

def rel_bin(chrom, pos, n_bins=10):
    if chrom in CHR11_FRAGMENTS: return None
    L = chrom_lengths.get(chrom)
    if not L: return None
    rel = min(pos, L - pos) / (L / 2)
    return min(int(rel * n_bins), n_bins - 1)

gene_pool_by_bin = defaultdict(lambda: defaultdict(list))
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        b = rel_bin(cols[0], int(cols[3]))
        if b is not None:
            gene_pool_by_bin[b][cols[0]].append(int(cols[3]))

mobile_entries = []
with open(MOBILE_BED) as f:
    for line in f:
        cols = line.strip().split("\t")
        if cols[0] in CHR11_FRAGMENTS: continue
        pos = (int(cols[1]) + int(cols[2])) // 2
        b = rel_bin(cols[0], pos)
        if b is not None:
            mobile_entries.append((cols[0], pos, b))

target_by_chrom = defaultdict(list)
with open(IVM_POISSON_TSV) as f:
    next(f)
    for line in f:
        parts = line.strip().split("\t")
        if parts[9] == "TRUE_DELETION":
            target_by_chrom[parts[1]].append((int(parts[2]) + int(parts[3])) // 2)

def nearest_dist(entries, target_map):
    dists = []
    for chrom, pos, _ in entries:
        pool = target_map.get(chrom, [])
        if pool:
            dists.append(min(abs(pos - p) for p in pool))
    return dists

observed = nearest_dist(mobile_entries, target_by_chrom)
observed_mean = sum(observed)/len(observed)

null_means = []
for _ in range(N_PERMUTATIONS):
    perm = []
    for chrom, pos, b in mobile_entries:
        pool = gene_pool_by_bin[b].get(chrom, [])
        if pool:
            perm.append((chrom, random.choice(pool), b))
    d = nearest_dist(perm, target_by_chrom)
    if d: null_means.append(sum(d)/len(d))

null_mean = sum(null_means)/len(null_means)
p = sum(1 for x in null_means if x <= observed_mean) / len(null_means)
print(f"n comparisons: {len(observed)}")
print(f"Observed mean: {observed_mean:,.0f} bp")
print(f"Null mean: {null_mean:,.0f} bp")
print(f"Ratio: {observed_mean/null_mean:.3f}")
print(f"p-value: {'<' + str(1/N_PERMUTATIONS) if p==0 else f'{p:.4f}'}")
