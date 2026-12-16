#!/usr/bin/env python3
"""
Full unrestricted spatial enrichment test using ALL 759 mobile_genetic_
element/repeat_region features genome-wide, run against VSG loci and
against the 20 confirmed real IVM-t1 structural-change loci. Also runs
a transposon-only subset (229 mobile_genetic_element entries: VIPER,
RIME-A/B, DIRE, ingi) as a mechanistically-focused comparison, since
telomeric repeat hexamers dominate the full set and trivially co-locate
with VSGs regardless of any recombination-hotspot mechanism.
"""
import random, re
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
VSG_BED = f"{BASE}/08_rhs_dde_spatial/vsg_loci.bed"
IVM_POISSON_TSV = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"

N_PERMUTATIONS = 1000
random.seed(42)

def load_bed(path, filter_fn=None):
    positions = defaultdict(list)
    with open(path) as f:
        for line in f:
            cols = line.strip().split("\t")
            if filter_fn and not filter_fn(cols[3]):
                continue
            positions[cols[0]].append((int(cols[1]) + int(cols[2])) // 2)
    return positions

def nearest_distance_set_to_set(set_a, set_b):
    dists = []
    for chrom, positions_a in set_a.items():
        positions_b = sorted(set_b.get(chrom, []))
        if not positions_b: continue
        for pa in positions_a:
            dists.append(min(abs(pa - pb) for pb in positions_b))
    return dists

chrom_all_positions = defaultdict(list)
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9: continue
        chrom_all_positions[cols[0]].append(int(cols[3]))

def permutation_enrichment_test(set_a, set_b, label):
    observed_dists = nearest_distance_set_to_set(set_a, set_b)
    if not observed_dists:
        print(f"{label}: no same-chromosome pairs found"); return
    observed_mean = sum(observed_dists) / len(observed_dists)

    n_per_chrom = {c: len(v) for c, v in set_a.items()}
    null_means = []
    for _ in range(N_PERMUTATIONS):
        perm_a = defaultdict(list)
        for chrom, n in n_per_chrom.items():
            pool = chrom_all_positions.get(chrom, [])
            if len(pool) >= n:
                perm_a[chrom] = random.sample(pool, n)
        d = nearest_distance_set_to_set(perm_a, set_b)
        if d: null_means.append(sum(d)/len(d))

    null_mean = sum(null_means)/len(null_means)
    p_value = sum(1 for x in null_means if x <= observed_mean) / len(null_means)

    print(f"\n=== {label} ===")
    print(f"n comparisons: {len(observed_dists)}")
    print(f"Observed mean distance: {observed_mean:,.0f} bp")
    print(f"Null mean distance: {null_mean:,.0f} bp")
    print(f"Ratio (observed/null): {observed_mean/null_mean:.2f}")
    print(f"p-value: {p_value:.4f}  =>  {'SIGNIFICANT ENRICHMENT' if p_value < 0.05 else 'no significant enrichment'}")

vsg_positions = load_bed(VSG_BED)
ivm_positions = defaultdict(list)
with open(IVM_POISSON_TSV) as f:
    next(f)
    for line in f:
        parts = line.strip().split("\t")
        if parts[9] == "TRUE_DELETION":
            ivm_positions[parts[1]].append((int(parts[2]) + int(parts[3])) // 2)

print("############################################")
print("# FULLY UNRESTRICTED: all 759 mobile/repeat features")
print("############################################")
all_mobile = load_bed(MOBILE_BED)
permutation_enrichment_test(all_mobile, vsg_positions, "ALL mobile/repeat elements -> nearest VSG")
permutation_enrichment_test(all_mobile, ivm_positions, "ALL mobile/repeat elements -> nearest confirmed TRUE_DELETION locus")

print("\n############################################")
print("# TRANSPOSON-ONLY SUBSET: 229 mobile_genetic_element entries")
print("############################################")
transposons_only = load_bed(MOBILE_BED, filter_fn=lambda label: label.startswith("mobile_genetic_element"))
permutation_enrichment_test(transposons_only, vsg_positions, "Transposons only -> nearest VSG")
permutation_enrichment_test(transposons_only, ivm_positions, "Transposons only -> nearest confirmed TRUE_DELETION locus")
