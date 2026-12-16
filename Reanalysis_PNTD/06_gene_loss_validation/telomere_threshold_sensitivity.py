#!/usr/bin/env python3
from scipy import stats

LOCI_FILE = "gene_loss_classification_POISSON.tsv"
GENOME_WIDE_MEAN_DEPTH = 494.09

chrom_lengths = {
    "NC_007280.1": 2205233, "NC_007281.1": 2481190, "NC_007282.1": 3057547,
    "NC_007276.1": 1653225, "NC_007277.1": 1590432, "NC_007279.1": 1618915,
}

def get_true_deletion_loci(path):
    loci = []
    with open(path) as f:
        header = f.readline().strip().split("\t")
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if cols[-1] == "TRUE_DELETION":
                chrom, start, end, mean_depth = cols[1], int(cols[2]), int(cols[3]), float(cols[5])
                clen = chrom_lengths.get(chrom)
                if clen is None:
                    continue
                dist = min(start, clen - end)
                depth_fraction = mean_depth / GENOME_WIDE_MEAN_DEPTH
                loci.append((cols[0], dist, depth_fraction))
    return loci

loci = get_true_deletion_loci(LOCI_FILE)
print(f"Loaded {len(loci)} confirmed TRUE_DELETION loci with real distance and depth data.\n")

print(f"{'Threshold (kb)':<16}{'n near':<10}{'n far':<10}{'Mann-Whitney p':<18}Result")
print("-"*70)

for threshold_kb in [150, 200, 250, 300, 350, 400]:
    threshold = threshold_kb * 1000
    near = [d for name, dist, d in loci if dist < threshold]
    far = [d for name, dist, d in loci if dist >= threshold]
    if len(near) < 3 or len(far) < 3:
        print(f"{threshold_kb:<16}{len(near):<10}{len(far):<10}{'--':<18}Too few in one group")
        continue
    stat, p = stats.mannwhitneyu(near, far, alternative='less')
    sig = "SIGNIFICANT" if p < 0.05 else "not significant"
    print(f"{threshold_kb:<16}{len(near):<10}{len(far):<10}{p:<18.4f}{sig}")
