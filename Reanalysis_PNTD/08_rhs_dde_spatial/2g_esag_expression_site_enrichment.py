#!/usr/bin/env python3
"""
Extracts unique, deduplicated ESAG (Expression Site-Associated Gene) loci
and VSG expression site promoter/regulatory annotations, then runs the
same telomere-distance-controlled permutation enrichment test used for
VSGs -- this is the specific "expression sites" comparison the
independent reviewer asked for, distinct from generic VSG genes.
"""
import re, random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"

N_PERMUTATIONS = 1000
random.seed(42)

# --- Extract unique ESAG gene loci (dedupe by locus_tag) ---
esag_pattern = re.compile(r"\bESAG\d*\b")
es_regulatory_pattern = re.compile(r"expression site", re.IGNORECASE)

esag_loci = {}  # locus_tag -> (chrom, start, end)
es_regulatory = []  # promoter/regulatory features, not genes

with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9: continue
        attrs = cols[8]

        if cols[2] == "gene" and esag_pattern.search(attrs):
            m = re.search(r"locus_tag=([^;]+)", attrs)
            if m:
                esag_loci[m.group(1)] = (cols[0], int(cols[3]), int(cols[4]))

        if cols[2] in ("regulatory", "promoter") and es_regulatory_pattern.search(attrs):
            es_regulatory.append((cols[0], int(cols[3]), int(cols[4])))

print(f"Unique ESAG gene loci (deduplicated): {len(esag_loci)}")
print(f"VSG expression site regulatory/promoter features: {len(es_regulatory)}")

if len(esag_loci) == 0:
    print("WARNING: zero unique ESAG genes found via 'gene' feature type --")
    print("ESAG annotations may only exist on mRNA/CDS lines, not gene lines.")
    print("Falling back to CDS-line extraction instead.")
    with open(GFF) as f:
        for line in f:
            if line.startswith("#"): continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "CDS": continue
            attrs = cols[8]
            if esag_pattern.search(attrs):
                m_locus = re.search(r"locus_tag=([^;]+)", attrs)
                locus = m_locus.group(1) if m_locus else f"{cols[0]}_{cols[3]}"
                esag_loci[locus] = (cols[0], int(cols[3]), int(cols[4]))
    print(f"Unique ESAG loci from CDS fallback: {len(esag_loci)}")

# --- Chromosome lengths for telomere-distance stratification ---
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

def rel_telomere_bin(chrom, pos, n_bins=10):
    L = chrom_lengths.get(chrom)
    if not L: return None
    rel = min(pos, L - pos) / (L / 2)
    return min(int(rel * n_bins), n_bins - 1)

gene_pool_by_bin = defaultdict(lambda: defaultdict(list))
with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        b = rel_telomere_bin(cols[0], int(cols[3]))
        if b is not None:
            gene_pool_by_bin[b][cols[0]].append(int(cols[3]))

def load_mobile_with_bins():
    entries = []
    with open(MOBILE_BED) as f:
        for line in f:
            cols = line.strip().split("\t")
            pos = (int(cols[1]) + int(cols[2])) // 2
            b = rel_telomere_bin(cols[0], pos)
            if b is not None:
                entries.append((cols[0], pos, b))
    return entries

esag_by_chrom = defaultdict(list)
for locus, (chrom, start, end) in esag_loci.items():
    esag_by_chrom[chrom].append((start + end) // 2)

def nearest_dist(entries, target_by_chrom):
    dists = []
    for chrom, pos, _ in entries:
        pool = target_by_chrom.get(chrom, [])
        if pool:
            dists.append(min(abs(pos - p) for p in pool))
    return dists

mobile_entries = load_mobile_with_bins()
observed = nearest_dist(mobile_entries, esag_by_chrom)
if not observed:
    print("No same-chromosome mobile-element/ESAG pairs found -- cannot test.")
else:
    observed_mean = sum(observed) / len(observed)
    null_means = []
    for _ in range(N_PERMUTATIONS):
        perm = []
        for chrom, pos, b in mobile_entries:
            pool = gene_pool_by_bin[b].get(chrom, [])
            if pool:
                perm.append((chrom, random.choice(pool), b))
        d = nearest_dist(perm, esag_by_chrom)
        if d: null_means.append(sum(d)/len(d))
    null_mean = sum(null_means)/len(null_means)
    p = sum(1 for x in null_means if x <= observed_mean) / len(null_means)

    print(f"\n=== TELOMERE-CONTROLLED: mobile elements -> nearest ESAG (expression site gene) ===")
    print(f"n comparisons: {len(observed)}")
    print(f"Observed mean distance: {observed_mean:,.0f} bp")
    print(f"Telomere-stratified null mean: {null_mean:,.0f} bp")
    print(f"Ratio: {observed_mean/null_mean:.2f}")
    print(f"p-value: {'<0.001' if p==0 else f'{p:.4f}'}")
    print("=> SIGNIFICANT after telomere control" if p < 0.05 else "=> Not significant after telomere control")
