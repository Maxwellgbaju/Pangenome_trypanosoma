#!/usr/bin/env python3
import re
from scipy.stats import spearmanr

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
IVM_POISSON_TSV = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
TREU_FNA = f"{BASE}/01_genomes_annotations/TREU927/TREU927.fna"
CHR11_FRAGMENTS = {"NT_165288.1", "NT_165287.1"}
GENOME_MEAN_DEPTH = 494.09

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

loci = []
with open(IVM_POISSON_TSV) as f:
    header = f.readline()
    for line in f:
        parts = line.strip().split("\t")
        if parts[9] != "TRUE_DELETION":
            continue
        locus_name = parts[0]
        chrom = parts[1]
        start, end = int(parts[2]), int(parts[3])
        mean_depth = float(parts[5])
        depth_fraction = mean_depth / GENOME_MEAN_DEPTH
        mid = (start + end) // 2
        dist = dist_from_telomere(chrom, mid)
        if dist is not None:
            loci.append((locus_name, chrom, dist, depth_fraction))

print(f"{'Locus':<40}{'Chrom':<15}{'Dist_from_telomere':<20}Depth_fraction (lower=stronger)")
print("-"*105)
for name, chrom, dist, frac in sorted(loci, key=lambda x: x[2]):
    print(f"{name:<40}{chrom:<15}{dist:<20,}{frac:.4f}")

dists = [l[2] for l in loci]
fracs = [l[3] for l in loci]
rho, p_value = spearmanr(dists, fracs)

print(f"\n=== Spearman correlation: distance-from-telomere vs. depletion depth-fraction ===")
print(f"n = {len(loci)}")
print(f"Spearman rho = {rho:.3f}")
print(f"p-value = {p_value:.4f}")
if p_value < 0.05 and rho > 0:
    print("=> SIGNIFICANT POSITIVE correlation: closer to telomere = stronger depletion")
elif p_value < 0.05 and rho < 0:
    print("=> SIGNIFICANT correlation, but in the unexpected direction")
else:
    print("=> No significant correlation between telomere distance and depletion strength")
