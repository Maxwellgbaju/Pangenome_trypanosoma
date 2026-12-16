#!/usr/bin/env python3
"""
Two permutation-based nearest-neighbor enrichment tests:
1. Are RHS/DDE loci spatially closer to VSG loci than random genomic
   positions would be? (Tests the proposed recombination-scaffold role.)
2. Are RHS/DDE loci spatially closer to the 20 confirmed real IVM-t1
   structural-change loci than random? (Generalizes today's chr7 finding.)
"""
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
RHS_BED = f"{BASE}/08_rhs_dde_spatial/rhs_dde_loci.bed"
VSG_BED = f"{BASE}/08_rhs_dde_spatial/vsg_loci.bed"
IVM_POISSON_TSV = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"

N_PERMUTATIONS = 1000
random.seed(42)

def load_bed(path):
    positions = defaultdict(list)
    with open(path) as f:
        for line in f:
            cols = line.strip().split("\t")
            positions[cols[0]].append((int(cols[1]) + int(cols[2])) // 2)
    return positions

def nearest_distance_set_to_set(set_a, set_b):
    """For each locus in set_a, distance to nearest locus in set_b
    (same chromosome only). Returns list of distances."""
    dists = []
    for chrom, positions_a in set_a.items():
        positions_b = sorted(set_b.get(chrom, []))
        if not positions_b:
            continue
        for pa in positions_a:
            best = min(abs(pa - pb) for pb in positions_b)
            dists.append(best)
    return dists

# Gene position pool per chromosome, for generating random null sets
chrom_genes = defaultdict(list)
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        chrom_genes[cols[0]].append(int(cols[3]))

def permutation_enrichment_test(set_a, set_b, label):
    observed_dists = nearest_distance_set_to_set(set_a, set_b)
    if not observed_dists:
        print(f"{label}: no same-chromosome pairs found, cannot test")
        return
    observed_mean = sum(observed_dists) / len(observed_dists)

    n_per_chrom = {c: len(v) for c, v in set_a.items()}
    null_means = []
    for _ in range(N_PERMUTATIONS):
        perm_a = defaultdict(list)
        for chrom, n in n_per_chrom.items():
            pool = chrom_genes.get(chrom, [])
            if len(pool) >= n:
                perm_a[chrom] = random.sample(pool, n)
        d = nearest_distance_set_to_set(perm_a, set_b)
        if d:
            null_means.append(sum(d)/len(d))

    null_mean = sum(null_means)/len(null_means)
    p_value = sum(1 for x in null_means if x <= observed_mean) / len(null_means)

    print(f"\n=== {label} ===")
    print(f"n comparisons: {len(observed_dists)}")
    print(f"Observed mean distance to nearest target: {observed_mean:,.0f} bp")
    print(f"Null (random) mean distance: {null_mean:,.0f} bp")
    print(f"Ratio (observed/null): {observed_mean/null_mean:.2f}")
    print(f"Permutation p-value (closer than random): {p_value:.4f}")
    if p_value < 0.05:
        print("=> SIGNIFICANT SPATIAL ENRICHMENT")
    else:
        print("=> No significant spatial enrichment detected")

rhs_positions = load_bed(RHS_BED)
vsg_positions = load_bed(VSG_BED)

# Test 1: RHS/DDE proximity to VSG loci (core AccuraScience hypothesis)
permutation_enrichment_test(rhs_positions, vsg_positions,
    "RHS/DDE loci -> nearest VSG locus")

# Test 2: RHS/DDE proximity to the 20 confirmed real structural-change loci
ivm_positions = defaultdict(list)
with open(IVM_POISSON_TSV) as f:
    next(f)
    for line in f:
        parts = line.strip().split("\t")
        if parts[9] == "TRUE_DELETION":
            ivm_positions[parts[1]].append((int(parts[2]) + int(parts[3])) // 2)

permutation_enrichment_test(rhs_positions, ivm_positions,
    "RHS/DDE loci -> nearest confirmed IVM-t1 TRUE_DELETION locus")
