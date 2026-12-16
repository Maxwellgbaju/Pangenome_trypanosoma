#!/usr/bin/env python3
"""
Formal statistical test per locus, run across ALL 1538 candidate loci,
using real GENE-BODY coordinates only (not padded +/-10kb windows).

Test: one-tailed Poisson test. Under the null that a locus is genuinely
present at normal single-copy depth, per-base read depth is modeled as
Poisson(genome-wide mean depth). We test whether OBSERVED total depth
across the gene body is significantly LOWER than expected.

P-values corrected via Benjamini-Hochberg FDR across all 1538 tests.

Classification combines significance with an effect-size floor:
  TRUE_DELETION       : q < 0.05 AND mean_depth < 5% of genome mean
  PARTIAL_DISRUPTION   : q < 0.05 AND 5%-50% of genome mean
  PRESENT (artifact)   : q >= 0.05 OR mean_depth >= 50% of genome mean
"""

import re
import subprocess
import math
from concurrent.futures import ThreadPoolExecutor, as_completed

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
OUTDIR = f"{BASE}/06_gene_loss_validation"
BAM = f"{OUTDIR}/ivm_t1_vs_TREU927.sorted.bam"
LOCI_FILE = f"{OUTDIR}/candidate_lost_loci_flanked.bed"
GENOME_DEPTH_FILE = f"{OUTDIR}/genome_wide_mean_depth.txt"
OUTPUT_TABLE = f"{OUTDIR}/gene_loss_classification_POISSON.tsv"

N_WORKERS = 16

with open(GENOME_DEPTH_FILE) as f:
    genome_mean_depth = float(f.readline().strip().split(":")[-1].strip())
print(f"Genome-wide mean depth (lambda): {genome_mean_depth:.3f}")

locus_coords = {}
with open(GFF) as f:
    for line in f:
        if line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene":
            continue
        m = re.search(r"locus_tag=([^;]+)", cols[8])
        if m:
            locus_coords[m.group(1)] = (cols[0], int(cols[3]), int(cols[4]))

loci = []
with open(LOCI_FILE) as f:
    for line in f:
        parts = line.strip().split("\t")
        name = parts[3]
        locus_tag = name.split("|")[-1]
        if locus_tag not in locus_coords:
            continue
        gchrom, gstart, gend = locus_coords[locus_tag]
        loci.append((name, gchrom, gstart, gend))

print(f"Testing {len(loci)} loci (gene-body coordinates)...")

def poisson_lower_tail_pvalue(observed_sum, expected_mean):
    if expected_mean <= 0:
        return 1.0
    try:
        from scipy.stats import poisson
        return float(poisson.cdf(observed_sum, expected_mean))
    except ImportError:
        log_p = -expected_mean
        cumulative = math.exp(log_p) if log_p > -700 else 0.0
        term = cumulative
        k = 0
        total = cumulative
        while k < observed_sum:
            k += 1
            term *= expected_mean / k
            total += term
        return min(total, 1.0)

def test_locus(item):
    name, chrom, start, end = item
    gene_len = end - start + 1
    result = subprocess.run(
        ["samtools", "depth", "-a", "-r", f"{chrom}:{start}-{end}", BAM],
        capture_output=True, text=True
    )
    depths = [int(l.split("\t")[2]) for l in result.stdout.strip().split("\n") if l]
    if not depths:
        return (name, chrom, start, end, gene_len, 0.0, 0, 1.0)
    observed_sum = sum(depths)
    mean_depth = observed_sum / len(depths)
    expected_sum = genome_mean_depth * len(depths)
    pval = poisson_lower_tail_pvalue(observed_sum, expected_sum)
    return (name, chrom, start, end, gene_len, mean_depth, observed_sum, pval)

results = []
with ThreadPoolExecutor(max_workers=N_WORKERS) as executor:
    futures = {executor.submit(test_locus, item): item for item in loci}
    completed = 0
    for future in as_completed(futures):
        results.append(future.result())
        completed += 1
        if completed % 200 == 0:
            print(f"  ...{completed}/{len(loci)} tested")

print(f"All {len(results)} loci tested. Applying Benjamini-Hochberg FDR correction...")

results.sort(key=lambda r: r[7])
m = len(results)
q_values = [0.0] * m
prev_q = 1.0
for i in range(m - 1, -1, -1):
    pval = results[i][7]
    rank = i + 1
    q = pval * m / rank
    q = min(q, prev_q)
    q_values[i] = q
    prev_q = q

counts = {"TRUE_DELETION": 0, "PARTIAL_DISRUPTION": 0, "PRESENT": 0}
with open(OUTPUT_TABLE, "w") as out:
    out.write("locus_name\tchrom\tgene_start\tgene_end\tgene_length\tmean_depth\tobserved_sum\tp_value\tq_value\tclassification\n")
    for (name, chrom, start, end, gene_len, mean_depth, obs_sum, pval), q in zip(results, q_values):
        depth_frac = mean_depth / genome_mean_depth if genome_mean_depth > 0 else 0
        if q < 0.05 and depth_frac < 0.05:
            cls = "TRUE_DELETION"
        elif q < 0.05 and depth_frac < 0.50:
            cls = "PARTIAL_DISRUPTION"
        else:
            cls = "PRESENT"
        counts[cls] += 1
        out.write(f"{name}\t{chrom}\t{start}\t{end}\t{gene_len}\t{mean_depth:.2f}\t{obs_sum}\t{pval:.3e}\t{q:.3e}\t{cls}\n")

print(f"\n=== Poisson-test classification summary (n={m}) ===")
for cls, n in counts.items():
    pct = 100 * n / m if m else 0
    print(f"  {cls}: {n} ({pct:.1f}%)")
print(f"\nOutput written to: {OUTPUT_TABLE}")
