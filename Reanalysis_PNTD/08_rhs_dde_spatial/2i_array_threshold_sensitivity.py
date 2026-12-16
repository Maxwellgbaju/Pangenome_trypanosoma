#!/usr/bin/env python3
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
VSG_BED = f"{BASE}/08_rhs_dde_spatial/vsg_loci.bed"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
OUTDIR = f"{BASE}/08_rhs_dde_spatial"

GAP_THRESHOLDS = [10000, 15000, 20000]
MIN_ARRAY_SIZES = [2, 3, 4]
N_PERMUTATIONS = 500

random.seed(42)

vsg_by_chrom = defaultdict(list)
with open(VSG_BED) as f:
    for line in f:
        cols = line.strip().split("\t")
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

def telomere_controlled_test(target_by_chrom):
    observed = nearest_dist(mobile_entries, target_by_chrom)
    if not observed:
        return None, None, 0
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
    ratio = observed_mean / null_mean
    return ratio, p, len(observed)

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

print(f"{'Gap(kb)':<9}{'MinSize':<9}{'nArrays':<9}{'ArrRatio':<10}{'ArrP':<10}{'SingRatio':<11}{'SingP':<10}DoseResponseHolds")
print("-"*95)

results = []
for gap in GAP_THRESHOLDS:
    clusters = cluster_vsgs(gap)
    for min_size in MIN_ARRAY_SIZES:
        arrays = [c for c in clusters if c[1] >= min_size]
        singletons = [c for c in clusters if c[1] < min_size]

        array_by_chrom = defaultdict(list)
        for chrom, n, mid in arrays:
            array_by_chrom[chrom].append(mid)
        single_by_chrom = defaultdict(list)
        for chrom, n, mid in singletons:
            single_by_chrom[chrom].append(mid)

        arr_ratio, arr_p, arr_n = telomere_controlled_test(array_by_chrom)
        sing_ratio, sing_p, sing_n = telomere_controlled_test(single_by_chrom)

        if arr_ratio is None or sing_ratio is None:
            print(f"{gap/1000:<9.0f}{min_size:<9}{'--':<9}insufficient data")
            continue

        holds = "YES" if arr_ratio < sing_ratio else "NO"
        arr_p_str = "<0.002" if arr_p == 0 else f"{arr_p:.3f}"
        sing_p_str = "<0.002" if sing_p == 0 else f"{sing_p:.3f}"

        print(f"{gap/1000:<9.0f}{min_size:<9}{len(arrays):<9}{arr_ratio:<10.2f}{arr_p_str:<10}{sing_ratio:<11.2f}{sing_p_str:<10}{holds}")
        results.append((gap, min_size, len(arrays), arr_ratio, arr_p, sing_ratio, sing_p, holds))

n_holds = sum(1 for r in results if r[7] == "YES")
print(f"\n=== Summary: dose-response pattern held in {n_holds}/{len(results)} threshold combinations ===")

with open(f"{OUTDIR}/array_threshold_sensitivity_results.tsv", "w") as f:
    f.write("gap_bp\tmin_array_size\tn_arrays\tarray_ratio\tarray_p\tsingleton_ratio\tsingleton_p\tdose_response_holds\n")
    for r in results:
        f.write("\t".join(str(x) for x in r) + "\n")
print(f"\nSaved to: {OUTDIR}/array_threshold_sensitivity_results.tsv")
