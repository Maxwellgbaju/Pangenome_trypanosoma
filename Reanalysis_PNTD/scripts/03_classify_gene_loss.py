#!/usr/bin/env python3
import csv

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
OUTDIR = f"{BASE}/06_gene_loss_validation"

COVERAGE_TSV = f"{OUTDIR}/per_locus_mean_coverage.tsv"
GENOME_DEPTH_FILE = f"{OUTDIR}/genome_wide_mean_depth.txt"
OUTPUT_TABLE = f"{OUTDIR}/gene_loss_classification_FINAL.tsv"

ARTIFACT_FRACTION = 0.20
DELETION_FRACTION = 0.02

with open(GENOME_DEPTH_FILE) as f:
    line = f.readline().strip()
    genome_mean_depth = float(line.split(":")[-1].strip())

artifact_cutoff = ARTIFACT_FRACTION * genome_mean_depth
deletion_cutoff = DELETION_FRACTION * genome_mean_depth

print(f"Genome-wide mean depth: {genome_mean_depth:.2f}")
print(f"ASSEMBLY_ARTIFACT cutoff (>= {ARTIFACT_FRACTION*100:.0f}% of mean): coverage >= {artifact_cutoff:.2f}")
print(f"TRUE_DELETION cutoff (< {DELETION_FRACTION*100:.0f}% of mean): coverage < {deletion_cutoff:.2f}")
print(f"AMBIGUOUS: {deletion_cutoff:.2f} <= coverage < {artifact_cutoff:.2f}")
print()

counts = {"TRUE_DELETION": 0, "ASSEMBLY_ARTIFACT": 0, "AMBIGUOUS": 0}
depths_seen = []

with open(COVERAGE_TSV) as f, open(OUTPUT_TABLE, "w", newline="") as out:
    reader = csv.reader(f, delimiter="\t")
    writer = csv.writer(out, delimiter="\t")
    writer.writerow(["chrom", "flank_start", "flank_end", "name", "score", "strand",
                      "mean_coverage", "classification"])

    for row in reader:
        chrom, start, end, name, score, strand, mean_cov = row[:7]
        mean_cov = float(mean_cov)
        depths_seen.append(mean_cov)

        if mean_cov >= artifact_cutoff:
            classification = "ASSEMBLY_ARTIFACT"
        elif mean_cov < deletion_cutoff:
            classification = "TRUE_DELETION"
        else:
            classification = "AMBIGUOUS"

        counts[classification] += 1
        writer.writerow([chrom, start, end, name, score, strand, mean_cov, classification])

n_total = sum(counts.values())
print(f"=== Classification summary (n={n_total} candidate loci) ===")
for cls, n in counts.items():
    pct = 100 * n / n_total if n_total else 0
    print(f"  {cls}: {n} ({pct:.1f}%)")

print()
print(f"Output table written to: {OUTPUT_TABLE}")
