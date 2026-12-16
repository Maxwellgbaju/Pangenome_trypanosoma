#!/usr/bin/env python3
BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
OUTDIR = f"{BASE}/06_gene_loss_validation"
COVERAGE_TSV = f"{OUTDIR}/per_locus_mean_coverage.tsv"
GENOME_DEPTH_FILE = f"{OUTDIR}/genome_wide_mean_depth.txt"
OUTPUT_TABLE = f"{OUTDIR}/threshold_sensitivity_results.tsv"

with open(GENOME_DEPTH_FILE) as f:
    genome_mean_depth = float(f.readline().strip().split(":")[-1].strip())

THRESHOLD_SETS = [
    ("strict",   0.01, 0.10),
    ("original", 0.02, 0.20),
    ("relaxed",  0.05, 0.30),
]

loci = []
with open(COVERAGE_TSV) as f:
    for line in f:
        parts = line.strip().split("\t")
        name, mean_cov = parts[3], float(parts[6])
        loci.append((name, mean_cov))

def classify(mean_cov, del_frac, art_frac):
    deletion_cutoff = del_frac * genome_mean_depth
    artifact_cutoff = art_frac * genome_mean_depth
    if mean_cov >= artifact_cutoff:
        return "ASSEMBLY_ARTIFACT"
    elif mean_cov < deletion_cutoff:
        return "TRUE_DELETION"
    else:
        return "AMBIGUOUS"

all_results = {}
for name, mean_cov in loci:
    all_results[name] = {}
    for label, del_f, art_f in THRESHOLD_SETS:
        all_results[name][label] = classify(mean_cov, del_f, art_f)

print("=== Classification counts under each threshold set ===")
for label, del_f, art_f in THRESHOLD_SETS:
    counts = {"TRUE_DELETION": 0, "ASSEMBLY_ARTIFACT": 0, "AMBIGUOUS": 0}
    for name in all_results:
        counts[all_results[name][label]] += 1
    print(f"\n{label} (deletion<{del_f*100:.0f}%, artifact>={art_f*100:.0f}%):")
    for cls, n in counts.items():
        print(f"  {cls}: {n} ({100*n/len(loci):.1f}%)")

flips = []
stable = []
for name, mean_cov in loci:
    labels = [all_results[name][s[0]] for s in THRESHOLD_SETS]
    if len(set(labels)) > 1:
        flips.append((name, mean_cov, labels))
    else:
        stable.append((name, mean_cov, labels[0]))

print(f"\n=== Stability summary ===")
print(f"Stable across all 3 threshold sets: {len(stable)} ({100*len(stable)/len(loci):.1f}%)")
print(f"Flip category depending on threshold: {len(flips)} ({100*len(flips)/len(loci):.1f}%)")

with open(OUTPUT_TABLE, "w") as out:
    out.write("locus_name\tmean_coverage\tstrict_call\toriginal_call\trelaxed_call\tstable\n")
    for name, mean_cov in loci:
        labels = [all_results[name][s[0]] for s in THRESHOLD_SETS]
        is_stable = "YES" if len(set(labels)) == 1 else "NO"
        out.write(f"{name}\t{mean_cov:.2f}\t{labels[0]}\t{labels[1]}\t{labels[2]}\t{is_stable}\n")

print(f"\nFull results written to: {OUTPUT_TABLE}")

if flips:
    print(f"\n=== Loci that flip classification (first 20) ===")
    for name, mean_cov, labels in flips[:20]:
        print(f"  {name}: coverage={mean_cov:.2f}  strict={labels[0]} original={labels[1]} relaxed={labels[2]}")
