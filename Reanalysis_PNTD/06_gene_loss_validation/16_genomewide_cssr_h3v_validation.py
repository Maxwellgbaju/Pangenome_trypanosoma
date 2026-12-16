#!/usr/bin/env python3
"""
Identifies ALL convergent strand-switch regions (cSSRs) genome-wide in
TREU927 (same gene-orientation logic as the single-locus check), then
computes real H3.V ChIP/Input depth ratio at each one, using the TREU927
alignment already generated. This provides a proper aggregate positive-
control test (does the cSSR class show enrichment on average?) and
places our specific GRESAG4-region cSSR within that distribution.
"""
import re, subprocess

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
CHIP_BAM = f"{BASE}/11_chromatin_validation/raw_reads/h3v_chip_to_TREU927.sorted.bam"
INPUT_BAM = f"{BASE}/11_chromatin_validation/raw_reads/h3v_input_to_TREU927.sorted.bam"

WINDOW = 2000  # +/- bp around each predicted cSSR

genes_by_chrom = {}
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        genes_by_chrom.setdefault(cols[0], []).append((int(cols[3]), int(cols[4]), cols[6]))

cssrs = []
for chrom, genes in genes_by_chrom.items():
    genes.sort()
    for i in range(len(genes)-1):
        g1, g2 = genes[i], genes[i+1]
        if g1[2] == "+" and g2[2] == "-":
            gap_mid = (g1[1] + g2[0]) // 2
            cssrs.append((chrom, max(0, gap_mid - WINDOW), gap_mid + WINDOW))

print(f"Total predicted cSSRs genome-wide: {len(cssrs)}")

def mean_depth(bam, chrom, start, end):
    result = subprocess.run(
        ["samtools", "depth", "-a", "-r", f"{chrom}:{start}-{end}", bam],
        capture_output=True, text=True
    )
    depths = [int(l.split("\t")[2]) for l in result.stdout.strip().split("\n") if l]
    return sum(depths)/len(depths) if depths else 0

ratios = []
our_locus_ratio = None
for chrom, start, end in cssrs:
    chip_d = mean_depth(CHIP_BAM, chrom, start, end)
    input_d = mean_depth(INPUT_BAM, chrom, start, end)
    if input_d > 0:
        ratio = chip_d / input_d
        ratios.append(ratio)
        if chrom == "NC_007280.1" and 2195000 <= (start+end)/2 <= 2199000:
            our_locus_ratio = ratio

ratios.sort()
n = len(ratios)
mean_ratio = sum(ratios)/n
median_ratio = ratios[n//2]

print(f"\n=== Genome-wide cSSR ChIP/Input ratio distribution (n={n}) ===")
print(f"Mean ratio across all cSSRs: {mean_ratio:.3f}")
print(f"Median ratio: {median_ratio:.3f}")
print(f"Min: {ratios[0]:.3f}, Max: {ratios[-1]:.3f}")
print(f"25th percentile: {ratios[n//4]:.3f}")
print(f"75th percentile: {ratios[3*n//4]:.3f}")

if our_locus_ratio:
    percentile = sum(1 for r in ratios if r <= our_locus_ratio) / n * 100
    print(f"\nOur GRESAG4-region cSSR ratio: {our_locus_ratio:.3f}")
    print(f"This falls at the {percentile:.1f}th percentile of the genome-wide cSSR distribution")
else:
    print("\nOur specific locus was not found in the auto-generated cSSR list (may need manual check)")

# --- Histogram binning for Figure 3B (real data, not estimated) ---
print("\n=== Histogram bins (for Figure 3B) ===")
n_bins = 16
bin_width = (ratios[-1] - ratios[0]) / n_bins
for i in range(n_bins):
    lo = ratios[0] + i*bin_width
    hi = lo + bin_width
    count = sum(1 for r in ratios if lo <= r < hi)
    print(f"{lo:.3f}-{hi:.3f}\t{count}")
