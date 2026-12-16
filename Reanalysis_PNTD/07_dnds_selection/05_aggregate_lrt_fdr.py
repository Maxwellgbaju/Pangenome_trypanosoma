#!/usr/bin/env python3
"""
Collects M1a/M2a log-likelihoods across all completed genes, computes the
likelihood-ratio test (LRT) and Benjamini-Hochberg FDR-corrected q-value
for each, and writes the final dN/dS selection results table.
"""
import os, re, glob
from scipy.stats import chi2

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/07_dnds_selection"
PAML_DIR = f"{BASE}/paml_runs"

def extract_lnL(out_file):
    if not os.path.exists(out_file):
        return None
    with open(out_file) as f:
        for line in f:
            m = re.search(r"lnL\(.*?\):\s*(-?\d+\.\d+)|lnL\s*=\s*(-?\d+\.\d+)", line)
            if m:
                return float(m.group(1) or m.group(2))
    return None

gene_dirs = sorted(os.listdir(PAML_DIR))
print(f"Total gene directories found: {len(gene_dirs)}")

results = []
n_missing = 0
for gene in gene_dirs:
    m1a_out = f"{PAML_DIR}/{gene}/m1a.out"
    m2a_out = f"{PAML_DIR}/{gene}/m2a.out"
    lnl_m1a = extract_lnL(m1a_out)
    lnl_m2a = extract_lnL(m2a_out)
    if lnl_m1a is None or lnl_m2a is None:
        n_missing += 1
        continue
    lrt = 2 * (lnl_m2a - lnl_m1a)
    lrt = max(lrt, 0)  # LRT statistic cannot be negative under the null
    p = 1 - chi2.cdf(lrt, df=2)
    results.append((gene, lnl_m1a, lnl_m2a, lrt, p))

print(f"Genes with complete M1a+M2a output: {len(results)}")
print(f"Genes missing output (still running or failed): {n_missing}")

# Benjamini-Hochberg FDR correction
results.sort(key=lambda r: r[4])  # sort by raw p-value
m = len(results)
q_values = [0.0] * m
prev_q = 1.0
for i in range(m - 1, -1, -1):
    p = results[i][4]
    rank = i + 1
    q = p * m / rank
    q = min(q, prev_q)
    q_values[i] = q
    prev_q = q

n_significant_raw = sum(1 for r in results if r[4] < 0.05)
n_significant_fdr = sum(1 for q in q_values if q < 0.05)

with open(f"{BASE}/dnds_selection_results_FINAL.tsv", "w") as out:
    out.write("orthogroup\tlnL_M1a\tlnL_M2a\tLRT\tp_value\tq_value\tsignificant_after_FDR\n")
    for (gene, lnl1, lnl2, lrt, p), q in zip(results, q_values):
        sig = "YES" if q < 0.05 else "no"
        out.write(f"{gene}\t{lnl1:.4f}\t{lnl2:.4f}\t{lrt:.4f}\t{p:.4e}\t{q:.4e}\t{sig}\n")

print(f"\n=== FINAL SUMMARY ===")
print(f"Total genes tested: {m}")
print(f"Significant at raw p<0.05 (uncorrected): {n_significant_raw} ({100*n_significant_raw/m:.1f}%)")
print(f"Significant after Benjamini-Hochberg FDR (q<0.05): {n_significant_fdr} ({100*n_significant_fdr/m:.1f}%)")
print(f"\nFull results: {BASE}/dnds_selection_results_FINAL.tsv")
