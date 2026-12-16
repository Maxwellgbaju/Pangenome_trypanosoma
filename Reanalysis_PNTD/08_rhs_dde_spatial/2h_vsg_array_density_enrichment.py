#!/usr/bin/env python3
"""
Closes the "arrays" gap in the independent reviewer's original wording:
identifies actual VSG ARRAYS (tandem clusters of >=3 VSG genes within a
15kb gap threshold, single-linkage), distinct from isolated singleton
VSG genes, then tests whether mobile elements are specifically enriched
near dense arrays vs. near singletons -- a more precise test of the
proposed recombination-scaffold hypothesis than gene-level proximity.
"""
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
VSG_BED = f"{BASE}/08_rhs_dde_spatial/vsg_loci.bed"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"

GAP_THRESHOLD = 15000  # bp; VSGs within this gap are merged into one array
MIN_ARRAY_SIZE = 3     # >=3 VSGs required to call it a true "array"
N_PERMUTATIONS = 1000
random.seed(42)

# --- Load VSG loci, grouped by chromosome ---
vsg_by_chrom = defaultdict(list)
with open(VSG_BED) as f:
    for line in f:
        cols = line.strip().split("\t")
        vsg_by_chrom[cols[0]].append((int(cols[1]) + int(cols[2])) // 2)

# --- Single-linkage clustering into arrays ---
arrays = []  # (chrom, start, end, n_vsgs, midpoint)
for chrom, positions in vsg_by_chrom.items():
    positions = sorted(positions)
    cluster = [positions[0]]
    for pos in positions[1:]:
        if pos - cluster[-1] <= GAP_THRESHOLD:
            cluster.append(pos)
        else:
            arrays.append((chrom, cluster[0], cluster[-1], len(cluster), (cluster[0]+cluster[-1])//2))
            cluster = [pos]
    arrays.append((chrom, cluster[0], cluster[-1], len(cluster), (cluster[0]+cluster[-1])//2))

true_arrays = [a for a in arrays if a[3] >= MIN_ARRAY_SIZE]
singletons = [a for a in arrays if a[3] < MIN_ARRAY_SIZE]

print(f"Total VSG clusters identified: {len(arrays)}")
print(f"True arrays (>={MIN_ARRAY_SIZE} VSGs, gap<={GAP_THRESHOLD}bp): {len(true_arrays)}")
print(f"  Total VSGs in true arrays: {sum(a[3] for a in true_arrays)}")
print(f"  Array sizes: {sorted([a[3] for a in true_arrays], reverse=True)[:15]}")
print(f"Singleton/small clusters (<{MIN_ARRAY_SIZE} VSGs): {len(singletons)}")

# --- Chromosome lengths + telomere binning (same method as before) ---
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
    L = chrom_lengths.get(chrom)
    if not L: return None
    rel = min(pos, L - pos) / (L / 2)
    return min(int(rel * n_bins), n_bins - 1)

gene_pool_by_bin = defaultdict(lambda: defaultdict(list))
with open(f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff") as f:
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
        pos = (int(cols[1]) + int(cols[2])) // 2
        b = rel_bin(cols[0], pos)
        if b is not None:
            mobile_entries.append((cols[0], pos, b))

def nearest_dist(entries, target_by_chrom):
    dists = []
    for chrom, pos, _ in entries:
        pool = target_by_chrom.get(chrom, [])
        if pool:
            dists.append(min(abs(pos - p) for p in pool))
    return dists

def telomere_controlled_test(target_by_chrom, label):
    observed = nearest_dist(mobile_entries, target_by_chrom)
    if not observed:
        print(f"\n{label}: no same-chromosome pairs, cannot test"); return
    observed_mean = sum(observed) / len(observed)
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
    print(f"\n=== {label} ===")
    print(f"n comparisons: {len(observed)}")
    print(f"Observed mean distance: {observed_mean:,.0f} bp")
    print(f"Telomere-stratified null mean: {null_mean:,.0f} bp")
    print(f"Ratio: {observed_mean/null_mean:.2f}")
    print(f"p-value: {'<0.001' if p==0 else f'{p:.4f}'}")
    print("=> SIGNIFICANT" if p < 0.05 else "=> Not significant")
    return observed_mean/null_mean, p

true_array_by_chrom = defaultdict(list)
for chrom, start, end, n, mid in true_arrays:
    true_array_by_chrom[chrom].append(mid)

singleton_by_chrom = defaultdict(list)
for chrom, start, end, n, mid in singletons:
    singleton_by_chrom[chrom].append(mid)

print("\n" + "="*70)
print("COMPARISON: does enrichment differ between dense arrays and singletons?")
print("="*70)
array_ratio, array_p = telomere_controlled_test(true_array_by_chrom, "Mobile elements -> nearest TRUE ARRAY (>=3 VSGs)")
single_ratio, single_p = telomere_controlled_test(singleton_by_chrom, "Mobile elements -> nearest SINGLETON VSG (<3)")

print("\n" + "="*70)
print("SUMMARY")
print("="*70)
print(f"True arrays:  ratio={array_ratio:.2f}, p={'<0.001' if array_p==0 else array_p}")
print(f"Singletons:   ratio={single_ratio:.2f}, p={'<0.001' if single_p==0 else single_p}")
if array_ratio < single_ratio:
    print("=> Mobile elements are MORE enriched near dense arrays than near singleton VSGs")
    print("   (supports array-specific recombination-scaffold hypothesis)")
else:
    print("=> No evidence that dense arrays specifically drive the enrichment")
    print("   (original gene-level VSG signal is not array-size-dependent)")
