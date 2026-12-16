#!/usr/bin/env python3
"""
Sensitivity check: reruns the VSG array-density enrichment test (the
headline Stage 08 finding) EXCLUDING all loci on the chromosome-11
scaffold fragments (NT_165288.1, NT_165287.1), since 29.7% of VSG loci
and 14.2% of mobile elements sit on these fragments, where telomere-
distance calculations may be distorted by artificial scaffold-gap edges
rather than genuine chromosome ends.
"""
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
VSG_BED = f"{BASE}/08_rhs_dde_spatial/vsg_loci.bed"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"

CHR11_FRAGMENTS = {"NT_165288.1", "NT_165287.1"}
GAP_THRESHOLD = 15000
MIN_ARRAY_SIZE = 3
N_PERMUTATIONS = 1000
random.seed(42)

vsg_by_chrom = defaultdict(list)
n_excluded_vsg = 0
with open(VSG_BED) as f:
    for line in f:
        cols = line.strip().split("\t")
        if cols[0] in CHR11_FRAGMENTS:
            n_excluded_vsg += 1
            continue
        vsg_by_chrom[cols[0]].append((int(cols[1]) + int(cols[2])) // 2)
print(f"VSG loci excluded (chr11 fragments): {n_excluded_vsg}")
print(f"VSG loci retained: {sum(len(v) for v in vsg_by_chrom.values())}")

arrays = []
for chrom, positions in vsg_by_chrom.items():
    positions = sorted(positions)
    cluster = [positions[0]]
    for pos in positions[1:]:
        if pos - cluster[-1] <= GAP_THRESHOLD:
            cluster.append(pos)
        else:
            arrays.append((chrom, len(cluster), (cluster[0]+cluster[-1])//2))
            cluster = [pos]
    arrays.append((chrom, len(cluster), (cluster[0]+cluster[-1])//2))

true_arrays = [a for a in arrays if a[1] >= MIN_ARRAY_SIZE]
singletons = [a for a in arrays if a[1] < MIN_ARRAY_SIZE]
print(f"True arrays (excl. chr11 frags): {len(true_arrays)}  Singletons: {len(singletons)}")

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
with open(f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff") as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        b = rel_bin(cols[0], int(cols[3]))
        if b is not None:
            gene_pool_by_bin[b][cols[0]].append(int(cols[3]))

mobile_entries = []
n_excluded_mobile = 0
with open(MOBILE_BED) as f:
    for line in f:
        cols = line.strip().split("\t")
        if cols[0] in CHR11_FRAGMENTS:
            n_excluded_mobile += 1
            continue
        pos = (int(cols[1]) + int(cols[2])) // 2
        b = rel_bin(cols[0], pos)
        if b is not None:
            mobile_entries.append((cols[0], pos, b))
print(f"Mobile elements excluded (chr11 fragments): {n_excluded_mobile}")
print(f"Mobile elements retained: {len(mobile_entries)}")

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
        print(f"\n{label}: no same-chromosome pairs"); return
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
    ratio = observed_mean/null_mean
    print(f"\n=== {label} ===")
    print(f"n comparisons: {len(observed)}")
    print(f"Ratio: {ratio:.2f}")
    print(f"p-value: {'<0.001' if p==0 else f'{p:.4f}'}")
    return ratio, p

true_array_by_chrom = defaultdict(list)
for chrom, n, mid in true_arrays:
    true_array_by_chrom[chrom].append(mid)
singleton_by_chrom = defaultdict(list)
for chrom, n, mid in singletons:
    singleton_by_chrom[chrom].append(mid)

print("\n### RESULT EXCLUDING CHR11 FRAGMENTS (compare against original: arrays=0.54, singletons=0.83) ###")
array_ratio, array_p = telomere_controlled_test(true_array_by_chrom, "Mobile elements -> nearest TRUE ARRAY (chr11 frags excluded)")
single_ratio, single_p = telomere_controlled_test(singleton_by_chrom, "Mobile elements -> nearest SINGLETON VSG (chr11 frags excluded)")
