#!/usr/bin/env python3
"""
Permutation-based spatial clustering test: are candidate loss loci
physically clustered (small gaps between neighbors) more than expected
by chance, given the same chromosomes' gene density? Compares DAL972's
candidate set against IVM-t1's already-confirmed real-deletion set as
a direct benchmark for what a genuine clustered signal looks like.
"""
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
DAL972_BED = f"{BASE}/07_dal972_check/dal972_candidate_loci.bed"
# IVM-t1's final confirmed TRUE_DELETION+RELOCATED loci (the 20-locus set),
# used here purely as a REFERENCE for what real clustering looks like
IVM_POISSON_TSV = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"

N_PERMUTATIONS = 1000
random.seed(42)

# Get all TREU927 gene positions per chromosome (the pool to permute within)
chrom_genes = defaultdict(list)
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        chrom_genes[cols[0]].append(int(cols[3]))
for c in chrom_genes:
    chrom_genes[c].sort()

def mean_nearest_neighbor_distance(positions_by_chrom):
    """Mean distance from each locus to its nearest OTHER candidate locus
    on the same chromosome. Lower = more clustered."""
    dists = []
    for chrom, positions in positions_by_chrom.items():
        positions = sorted(positions)
        if len(positions) < 2:
            continue
        for i, pos in enumerate(positions):
            candidates = []
            if i > 0: candidates.append(pos - positions[i-1])
            if i < len(positions)-1: candidates.append(positions[i+1] - pos)
            dists.append(min(candidates))
    return sum(dists)/len(dists) if dists else None

def load_bed_positions(path):
    positions = defaultdict(list)
    with open(path) as f:
        for line in f:
            cols = line.strip().split("\t")
            positions[cols[0]].append(int(cols[1]))
    return positions

def permutation_test(observed_positions, label):
    n_per_chrom = {c: len(v) for c, v in observed_positions.items()}
    observed_mnnd = mean_nearest_neighbor_distance(observed_positions)
    if observed_mnnd is None:
        print(f"{label}: insufficient data for clustering test")
        return

    null_mnnds = []
    for _ in range(N_PERMUTATIONS):
        perm_positions = defaultdict(list)
        for chrom, n in n_per_chrom.items():
            pool = chrom_genes.get(chrom, [])
            if len(pool) >= n:
                perm_positions[chrom] = random.sample(pool, n)
        mnnd = mean_nearest_neighbor_distance(perm_positions)
        if mnnd is not None:
            null_mnnds.append(mnnd)

    null_mean = sum(null_mnnds)/len(null_mnnds)
    p_value = sum(1 for x in null_mnnds if x <= observed_mnnd) / len(null_mnnds)

    print(f"\n=== {label} ===")
    print(f"n loci: {sum(n_per_chrom.values())}")
    print(f"Observed mean nearest-neighbor distance: {observed_mnnd:,.0f} bp")
    print(f"Null (random) mean nearest-neighbor distance: {null_mean:,.0f} bp")
    print(f"Permutation p-value (observed <= null, i.e. MORE clustered than random): {p_value:.4f}")
    if p_value < 0.05:
        print("=> SIGNIFICANTLY CLUSTERED (consistent with real structural signal)")
    else:
        print("=> NOT significantly clustered (consistent with scattered annotation noise)")

# Test 1: DAL972 candidate set (the actual question)
dal_positions = load_bed_positions(DAL972_BED)
permutation_test(dal_positions, "DAL972 candidate loss set")

# Test 2: IVM-t1's confirmed TRUE_DELETION+RELOCATED set, as a benchmark
ivm_positions = defaultdict(list)
with open(IVM_POISSON_TSV) as f:
    next(f)
    for line in f:
        parts = line.strip().split("\t")
        if parts[9] in ("TRUE_DELETION",):
            ivm_positions[parts[1]].append(int(parts[2]))
permutation_test(ivm_positions, "IVM-t1 confirmed TRUE_DELETION set (benchmark -- known to be real)")
