#!/usr/bin/env python3
"""
Zooms in from the padded +/-10kb window to the ACTUAL gene body only,
for the 12 TRUE_DELETION/AMBIGUOUS loci, and reports where zero-coverage
stretches actually fall -- inside the real gene, or just in the flanks.
"""
import re
import subprocess

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
BAM = "ivm_t1_vs_TREU927.sorted.bam"
LOCI_FILE = "twelve_loci.bed"

# Build locus_tag -> (chrom, start, end) from GFF gene lines (real gene span only)
locus_coords = {}
with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        m = re.search(r"locus_tag=([^;]+)", cols[8])
        if m:
            locus_coords[m.group(1)] = (cols[0], int(cols[3]), int(cols[4]))

with open(LOCI_FILE) as f:
    for line in f:
        chrom, wstart, wend, name = line.strip().split("\t")
        locus_tag = name.split("|")[-1]
        if locus_tag not in locus_coords:
            print(f"{name}: locus_tag not found in GFF, skipping")
            continue
        gchrom, gstart, gend = locus_coords[locus_tag]
        gene_len = gend - gstart + 1

        result = subprocess.run(
            ["samtools", "depth", "-a", "-r", f"{gchrom}:{gstart}-{gend}", BAM],
            capture_output=True, text=True
        )
        depths = [int(l.split("\t")[2]) for l in result.stdout.strip().split("\n") if l]
        zero_count = sum(1 for d in depths if d == 0)
        zero_pct = 100 * zero_count / len(depths) if depths else 0
        mean_depth = sum(depths) / len(depths) if depths else 0

        # find longest contiguous zero-coverage run
        longest_run = 0
        current_run = 0
        for d in depths:
            if d == 0:
                current_run += 1
                longest_run = max(longest_run, current_run)
            else:
                current_run = 0

        print(f"{name}")
        print(f"  GENE BODY ONLY: {gchrom}:{gstart}-{gend} (length {gene_len} bp)")
        print(f"  Zero-coverage: {zero_pct:.1f}% of gene body, longest zero-run: {longest_run} bp")
        print(f"  Mean depth across gene body: {mean_depth:.1f}")
        print()
