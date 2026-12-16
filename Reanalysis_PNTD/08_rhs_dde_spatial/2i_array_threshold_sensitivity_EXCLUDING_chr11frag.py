#!/usr/bin/env python3
"""
Reruns the full 9-combination array-threshold sensitivity check EXCLUDING
chromosome-11 scaffold fragments, to determine whether the dose-response
pattern (previously reported as robust across 9/9 combinations) was
itself an artifact of chr11-fragment telomere-distance distortion.
"""
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
VSG_BED = f"{BASE}/08_rhs_dde_spatial/vsg_loci.bed"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
CHR11_FRAGMENTS = {"NT_165288.1", "NT_165287.1"}

GAP_THRESHOLDS = [10000, 15000, 20000]
MIN_ARRAY_SIZES = [2, 3, 4]
N_PERMUTATIONS = 500
random.seed(42)

vsg_by_chrom = defaultdict(list)
with open(VSG_BED) as f:
    for line in f:
        cols = line.strip().split("\t")
        if cols[0] in CHR11_FRAGMENTS: continue
        vsg_by_chrom[cols[0]].append((int(cols[1]) + int(cols[2])) // 2)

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
with open(MOBILE_BED) as f:
    for line in f:
        cols = line.strip().split("\t")
        if cols[0] in CHR11_FRAGMENTS: continue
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

def telomere_controlled_test(target_by_chrom):
    observed = nearest_dist(mobile_entries, target_by_chrom)
    if not observed: return None, None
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
    return observed_mean/null_mean, p

def cluster_vsgs(gap_threshold):
    arrays = []
    for chrom, positions in vsg_by_chrom.items():
        positions = sorted(positions)
        cluster = [positions[0]]
        for pos in positions[1:]:
            if pos - cluster[-1] <= gap_threshold:
                cluster.append(pos)
            else:
                arrays.append((chrom, len(cluster), (cluster[0]+cluster[-1])//2))
                cluster = [pos]
        arrays.append((chrom, len(cluster), (cluster[0]+cluster[-1])//2))
    return arrays

print(f"{'Gap(kb)':<9}{'MinSize':<9}{'nArrays':<9}{'nSingle':<9}{'ArrRatio':<10}{'SingRatio':<11}DoseResponseHolds")
print("-"*70)
n_holds = 0
n_total = 0
for gap in GAP_THRESHOLDS:
    clusters = cluster_vsgs(gap)
    for min_size in MIN_ARRAY_SIZES:
        arrays = [c for c in clusters if c[1] >= min_size]
        singletons = [c for c in clusters if c[1] < min_size]
        array_by_chrom = defaultdict(list)
        for chrom, n, mid in arrays: array_by_chrom[chrom].append(mid)
        single_by_chrom = defaultdict(list)
        for chrom, n, mid in singletons: single_by_chrom[chrom].append(mid)

        arr_ratio, arr_p = telomere_controlled_test(array_by_chrom)
        sing_ratio, sing_p = telomere_controlled_test(single_by_chrom)
        if arr_ratio is None or sing_ratio is None: continue
        n_total += 1
        holds = "YES" if arr_ratio < sing_ratio else "NO"
        if holds == "YES": n_holds += 1
        print(f"{gap/1000:<9.0f}{min_size:<9}{len(arrays):<9}{len(singletons):<9}{arr_ratio:<10.2f}{sing_ratio:<11.2f}{holds}")

print(f"\n=== Dose-response held in {n_holds}/{n_total} combinations (chr11 fragments excluded) ===")
print(f"Compare against original claim: 9/9 (chr11-contaminated)")

# --- Added: real per-chromosome breakdown at one representative threshold ---
print("\n\n=== Per-chromosome VSG array/singleton breakdown (15kb gap, min size 2) ===")
from collections import defaultdict
rep_clusters = cluster_vsgs(15000)
rep_arrays = [c for c in rep_clusters if c[1] >= 2]
rep_singles = [c for c in rep_clusters if c[1] < 2]

arrays_by_chrom = defaultdict(int)
singles_by_chrom = defaultdict(int)
for chrom, size, mid in rep_arrays:
    arrays_by_chrom[chrom] += 1
for chrom, size, mid in rep_singles:
    singles_by_chrom[chrom] += 1

all_chroms = sorted(set(list(arrays_by_chrom.keys()) + list(singles_by_chrom.keys())))
print(f"{'Chromosome':<16}{'n arrays':<12}{'n singletons':<14}")
print("-"*42)
for chrom in all_chroms:
    print(f"{chrom:<16}{arrays_by_chrom.get(chrom,0):<12}{singles_by_chrom.get(chrom,0):<14}")

# --- Added: top chromosome by array count, for EVERY threshold combination ---
print("\n\n=== Top chromosome by array count, across all 9 threshold combinations ===")
print(f"{'Gap(kb)':<9}{'MinSize':<9}{'TopChrom':<16}{'nArraysThere'}")
print("-"*50)
for gap in GAP_THRESHOLDS:
    clusters_here = cluster_vsgs(gap)
    for min_size in MIN_ARRAY_SIZES:
        arrays_here = [c for c in clusters_here if c[1] >= min_size]
        by_chrom = defaultdict(int)
        for chrom, size, mid in arrays_here:
            by_chrom[chrom] += 1
        if by_chrom:
            top_chrom = max(by_chrom, key=by_chrom.get)
            print(f"{gap/1000:<9.0f}{min_size:<9}{top_chrom:<16}{by_chrom[top_chrom]}")

# --- Added: top chromosome by array count, for EVERY threshold combination ---
print("\n\n=== Top chromosome by array count, across all 9 threshold combinations ===")
print(f"{'Gap(kb)':<9}{'MinSize':<9}{'TopChrom':<16}{'nArraysThere'}")
print("-"*50)
for gap in GAP_THRESHOLDS:
    clusters_here = cluster_vsgs(gap)
    for min_size in MIN_ARRAY_SIZES:
        arrays_here = [c for c in clusters_here if c[1] >= min_size]
        by_chrom = defaultdict(int)
        for chrom, size, mid in arrays_here:
            by_chrom[chrom] += 1
        if by_chrom:
            top_chrom = max(by_chrom, key=by_chrom.get)
            print(f"{gap/1000:<9.0f}{min_size:<9}{top_chrom:<16}{by_chrom[top_chrom]}")
