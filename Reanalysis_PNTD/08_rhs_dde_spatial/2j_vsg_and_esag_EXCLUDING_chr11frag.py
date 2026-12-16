#!/usr/bin/env python3
"""
Reruns the two remaining RHS/DDE table rows -- VSG genes (all) and
ESAG/expression-site genes -- excluding chromosome-11 scaffold fragments,
completing the cleanup of every row in the Stage 08 results table.
"""
import re, random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
VSG_BED = f"{BASE}/08_rhs_dde_spatial/vsg_loci.bed"
CHR11_FRAGMENTS = {"NT_165288.1", "NT_165287.1"}

N_PERMUTATIONS = 1000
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
with open(GFF) as f:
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
print(f"Mobile elements retained (chr11 excluded): {len(mobile_entries)}")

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
    print(f"\n=== {label} ===")
    print(f"n comparisons: {len(observed)}")
    print(f"Ratio: {observed_mean/null_mean:.2f}")
    print(f"p-value: {'<0.001' if p==0 else f'{p:.4f}'}")

# --- VSG genes (all), chr11 excluded ---
vsg_by_chrom = defaultdict(list)
n_excl = 0
with open(VSG_BED) as f:
    for line in f:
        cols = line.strip().split("\t")
        if cols[0] in CHR11_FRAGMENTS:
            n_excl += 1
            continue
        vsg_by_chrom[cols[0]].append((int(cols[1]) + int(cols[2])) // 2)
print(f"VSG loci retained: {sum(len(v) for v in vsg_by_chrom.values())} (excluded: {n_excl})")
telomere_controlled_test(vsg_by_chrom, "VSG genes (all), chr11 fragments excluded")

# --- ESAG, chr11 excluded ---
esag_pattern = re.compile(r"\bESAG\d*\b")
esag_loci = {}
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

esag_by_chrom = defaultdict(list)
n_esag_excl = 0
for locus, (chrom, start, end) in esag_loci.items():
    if chrom in CHR11_FRAGMENTS:
        n_esag_excl += 1
        continue
    esag_by_chrom[chrom].append((start + end) // 2)
print(f"\nESAG loci retained: {sum(len(v) for v in esag_by_chrom.values())} (excluded: {n_esag_excl})")
telomere_controlled_test(esag_by_chrom, "ESAG/expression-site genes, chr11 fragments excluded")
