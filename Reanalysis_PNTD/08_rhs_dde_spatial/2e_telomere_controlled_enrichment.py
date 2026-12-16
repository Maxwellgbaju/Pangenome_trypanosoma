#!/usr/bin/env python3
"""
Refined version: controls for shared subtelomeric bias by stratifying the
permutation null by distance-from-chromosome-end, so "enrichment" can't be
explained purely by both categories independently favoring chromosome ends.
Also separately searches for VSG EXPRESSION SITE annotations (distinct from
VSG genes generally), per the independent reviewer's specific request.
"""
import random, re
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
VSG_BED = f"{BASE}/08_rhs_dde_spatial/vsg_loci.bed"

N_PERMUTATIONS = 1000
random.seed(42)
N_BINS = 10  # distance-from-telomere strata

# Chromosome lengths (needed to compute distance-from-nearest-telomere)
chrom_lengths = {}
with open(f"{BASE}/01_genomes_annotations/TREU927/TREU927.fna") as f:
    chrom, length = None, 0
    for line in f:
        if line.startswith(">"):
            if chrom: chrom_lengths[chrom] = length
            chrom = line[1:].split()[0]
            length = 0
        else:
            length += len(line.strip())
    if chrom: chrom_lengths[chrom] = length

def dist_from_telomere(chrom, pos):
    L = chrom_lengths.get(chrom)
    if not L: return None
    return min(pos, L - pos)

def load_bed_with_bins(path):
    """Loads positions, bins each by relative distance-from-telomere decile."""
    entries = []
    with open(path) as f:
        for line in f:
            cols = line.strip().split("\t")
            chrom = cols[0]
            pos = (int(cols[1]) + int(cols[2])) // 2
            L = chrom_lengths.get(chrom)
            if not L: continue
            rel_dist = dist_from_telomere(chrom, pos) / (L / 2)  # 0=telomere, 1=mid-chrom
            bin_id = min(int(rel_dist * N_BINS), N_BINS - 1)
            entries.append((chrom, pos, bin_id))
    return entries

# Build a genome-wide pool of ALL gene positions, pre-binned by telomere distance
gene_pool_by_bin = defaultdict(lambda: defaultdict(list))  # bin -> chrom -> [positions]
with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        chrom = cols[0]
        pos = int(cols[3])
        L = chrom_lengths.get(chrom)
        if not L: continue
        rel_dist = dist_from_telomere(chrom, pos) / (L / 2)
        bin_id = min(int(rel_dist * N_BINS), N_BINS - 1)
        gene_pool_by_bin[bin_id][chrom].append(pos)

def nearest_dist(a_entries, b_by_chrom):
    dists = []
    for chrom, pos, _ in a_entries:
        pool = b_by_chrom.get(chrom, [])
        if not pool: continue
        dists.append(min(abs(pos - p) for p in pool))
    return dists

vsg_entries = load_bed_with_bins(VSG_BED)
vsg_by_chrom = defaultdict(list)
for chrom, pos, _ in vsg_entries:
    vsg_by_chrom[chrom].append(pos)

mobile_entries = load_bed_with_bins(MOBILE_BED)

observed_dists = nearest_dist(mobile_entries, vsg_by_chrom)
observed_mean = sum(observed_dists) / len(observed_dists)

# TELOMERE-STRATIFIED null: resample each mobile element from genes in the
# SAME telomere-distance bin, preserving the shared subtelomeric bias
null_means = []
for _ in range(N_PERMUTATIONS):
    perm_entries = []
    for chrom, pos, bin_id in mobile_entries:
        pool = gene_pool_by_bin[bin_id].get(chrom, [])
        if pool:
            perm_entries.append((chrom, random.choice(pool), bin_id))
    d = nearest_dist(perm_entries, vsg_by_chrom)
    if d:
        null_means.append(sum(d)/len(d))

null_mean = sum(null_means) / len(null_means)
p_value = sum(1 for x in null_means if x <= observed_mean) / len(null_means)

print("=== TELOMERE-DISTANCE-CONTROLLED: mobile elements -> nearest VSG ===")
print(f"n comparisons: {len(observed_dists)}")
print(f"Observed mean distance: {observed_mean:,.0f} bp")
print(f"Telomere-stratified null mean: {null_mean:,.0f} bp")
print(f"Ratio: {observed_mean/null_mean:.2f}")
print(f"p-value: {'<0.001' if p_value==0 else f'{p_value:.4f}'}")
if p_value < 0.05:
    print("=> STILL SIGNIFICANT after controlling for shared telomere bias")
    print("   (supports a real, direct spatial relationship, not just shared chromosome-end preference)")
else:
    print("=> NOT significant after controlling for telomere bias")
    print("   (original 'enrichment' may be explained by shared subtelomeric preference alone)")

# Search specifically for VSG EXPRESSION SITE annotations (distinct feature)
print("\n=== Searching for VSG expression site (ES) annotations specifically ===")
es_keywords = ["expression site", "ESAG", "bloodstream expression site", "BES"]
es_hits = []
with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9: continue
        attrs = cols[8]
        if any(kw.lower() in attrs.lower() for kw in es_keywords):
            es_hits.append((cols[0], cols[3], cols[4], cols[2], attrs[:100]))
print(f"Expression-site-related features found: {len(es_hits)}")
for h in es_hits[:10]:
    print(f"  [{h[3]}] {h[0]}:{h[1]}-{h[2]}  {h[4]}")
if not es_hits:
    print("No ES-specific annotations found in this GFF -- TREU927's annotation may not")
    print("explicitly flag expression sites as a distinct feature type. This would need")
    print("either a different data source or literature-based ES coordinates.")
