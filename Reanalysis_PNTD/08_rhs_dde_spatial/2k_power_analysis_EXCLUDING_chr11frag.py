#!/usr/bin/env python3
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
IVM_POISSON_TSV = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
CHR11_FRAGMENTS = {"NT_165288.1", "NT_165287.1"}

N_NULL_DRAWS = 2000
random.seed(42)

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

def one_null_draw():
    perm = []
    for chrom, pos, b in mobile_entries:
        pool = gene_pool_by_bin[b].get(chrom, [])
        if pool:
            perm.append((chrom, random.choice(pool), b))
    d = nearest_dist(perm, target_by_chrom)
    return sum(d)/len(d) if d else None

print(f"Mobile elements (chr11 excluded): {len(mobile_entries)}")
null_draws = [v for v in (one_null_draw() for _ in range(N_NULL_DRAWS)) if v is not None]
null_draws.sort()
critical_value = null_draws[int(0.05 * len(null_draws))]
observed = nearest_dist(mobile_entries, target_by_chrom)
observed_mean = sum(observed)/len(observed)
null_mean = sum(null_draws)/len(null_draws)
print(f"Observed mean distance: {observed_mean:,.0f} bp")
print(f"Null mean: {null_mean:,.0f} bp")
print(f"Ratio: {observed_mean/null_mean:.3f}")
print(f"Critical value (alpha=0.05): {critical_value:,.0f} bp")
p = sum(1 for x in null_draws if x <= observed_mean) / len(null_draws)
print(f"p-value: {'<0.0005' if p==0 else f'{p:.4f}'}")
