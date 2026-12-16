#!/usr/bin/env python3
import random
from collections import defaultdict

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
IVM_POISSON_TSV = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
OUTDIR = f"{BASE}/08_rhs_dde_spatial"

N_NULL_DRAWS = 2000
N_POWER_SIMS = 2000
CANDIDATE_RATIOS = [0.50, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00]
ALPHA = 0.05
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
    L = chrom_lengths.get(chrom)
    if not L: return None
    rel = min(pos, L - pos) / (L / 2)
    return min(int(rel * n_bins), n_bins - 1)

gene_pool_by_bin = defaultdict(lambda: defaultdict(list))
with open(TREU_GFF) as f:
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

target_by_chrom = defaultdict(list)
with open(IVM_POISSON_TSV) as f:
    next(f)
    for line in f:
        parts = line.strip().split("\t")
        if parts[9] == "TRUE_DELETION":
            target_by_chrom[parts[1]].append((int(parts[2]) + int(parts[3])) // 2)

n_targets = sum(len(v) for v in target_by_chrom.values())
print(f"Fixed target set size (n): {n_targets}")
print(f"Mobile elements tested against this target: {len(mobile_entries)}")

def nearest_dist(entries, target_map):
    dists = []
    for chrom, pos, _ in entries:
        pool = target_map.get(chrom, [])
        if pool:
            dists.append(min(abs(pos - p) for p in pool))
    return dists

def one_null_draw():
    perm = []
    for chrom, pos, b in mobile_entries:
        pool = gene_pool_by_bin[b].get(chrom, [])
        if pool:
            perm.append((chrom, random.choice(pool), b))
    d = nearest_dist(perm, target_by_chrom)
    return sum(d)/len(d) if d else None

print(f"\nGenerating reference null distribution ({N_NULL_DRAWS} draws)...")
null_draws = []
for i in range(N_NULL_DRAWS):
    v = one_null_draw()
    if v is not None:
        null_draws.append(v)
    if (i+1) % 500 == 0:
        print(f"  ...{i+1}/{N_NULL_DRAWS}")

null_draws.sort()
critical_value = null_draws[int(ALPHA * len(null_draws))]
null_mean = sum(null_draws)/len(null_draws)

print(f"\nReference null mean: {null_mean:,.0f} bp")
print(f"Critical value (alpha=0.05, one-tailed): {critical_value:,.0f} bp")

print(f"\n{'True ratio':<12}{'Simulated H1 mean':<20}{'Power':<10}")
print("-"*45)

power_results = []
for r in CANDIDATE_RATIOS:
    sim_h1_draws = [random.choice(null_draws) * r for _ in range(N_POWER_SIMS)]
    n_sig = sum(1 for x in sim_h1_draws if x <= critical_value)
    power = n_sig / N_POWER_SIMS
    sim_mean = sum(sim_h1_draws)/len(sim_h1_draws)
    print(f"{r:<12.2f}{sim_mean:<20,.0f}{power:<10.3f}")
    power_results.append((r, sim_mean, power))

min_detectable_ratio = None
for i in range(len(power_results)-1):
    r1, _, p1 = power_results[i]
    r2, _, p2 = power_results[i+1]
    if p1 < 0.80 <= p2:
        min_detectable_ratio = r2 - (p2-0.80)/(p2-p1)*(r2-r1) if p2!=p1 else r2
        break
if min_detectable_ratio is None:
    achieved = [r for r,_,p in power_results if p >= 0.80]
    min_detectable_ratio = min(achieved) if achieved else None

print(f"\n=== Minimum detectable effect (80% power): ratio ~= {min_detectable_ratio} ===")

with open(f"{OUTDIR}/power_analysis_results.tsv", "w") as f:
    f.write("true_ratio\tsimulated_h1_mean_bp\tpower\n")
    for r, m, p in power_results:
        f.write(f"{r}\t{m:.1f}\t{p}\n")
print(f"\nSaved to: {OUTDIR}/power_analysis_results.tsv")
