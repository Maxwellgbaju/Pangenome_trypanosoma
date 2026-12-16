#!/usr/bin/env python3
"""
Identifies strand-switch regions (SSRs) -- polycistronic transcription unit
(PTU) boundaries -- within the chr7 departure site (TREU927) and chr4
arrival site (IVM-t1), and reports their proximity to the actual
translocated gene pair / breakpoint. dSSR = divergent (transcription
START); cSSR = convergent (transcription TERMINATION).
"""
import re

BASE = "."
TREU_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
IVM_GFF = f"{BASE}/01_genomes_annotations/IVM-t1/IVM-t1.gff"

# Windows matching the earlier repeat-element scan
DEP_CHROM, DEP_START, DEP_END = "NC_007280.1", 2140000, 2210000
ARR_CHROM, ARR_START, ARR_END = "CM010675.1", 1800000, 1870000

# The actual translocated genes / breakpoint anchor points
DEP_BREAKPOINT_MID = (2180395 + 2191514) // 2  # Tb927.7.7520/7530 midpoint
ARR_BREAKPOINT_MID = (1826576 + 1849201) // 2  # observed IVM-t1 hit range midpoint

def get_genes_in_window(gff_path, chrom, start, end):
    genes = []
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"): continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[0] != chrom or cols[2] != "gene": continue
            gstart, gend, strand = int(cols[3]), int(cols[4]), cols[6]
            if gend < start or gstart > end: continue
            m = re.search(r"locus_tag=([^;]+)", cols[8])
            locus = m.group(1) if m else "unknown"
            genes.append((gstart, gend, strand, locus))
    return sorted(genes)

def find_ssrs(genes, breakpoint_mid, label):
    print(f"\n=== {label}: {len(genes)} genes in window ===")
    ssrs = []
    for i in range(len(genes) - 1):
        g1 = genes[i]
        g2 = genes[i+1]
        if g1[2] != g2[2]:  # strand differs -> a switch
            gap_start, gap_end = g1[1], g2[0]
            gap_mid = (gap_start + gap_end) // 2
            if g1[2] == "-" and g2[2] == "+":
                ssr_type = "dSSR (divergent, transcription START)"
            elif g1[2] == "+" and g2[2] == "-":
                ssr_type = "cSSR (convergent, transcription TERMINATION)"
            else:
                continue
            dist_to_breakpoint = abs(gap_mid - breakpoint_mid)
            ssrs.append((gap_mid, ssr_type, dist_to_breakpoint, g1[3], g2[3]))
            print(f"  {ssr_type} at ~{gap_mid:,} bp (between {g1[3]} and {g2[3]}) "
                  f"-- {dist_to_breakpoint:,} bp from breakpoint")
    if not ssrs:
        print("  No strand-switch regions found in this window.")
    else:
        nearest = min(ssrs, key=lambda x: x[2])
        print(f"\n  NEAREST SSR TO BREAKPOINT: {nearest[1]} at {nearest[2]:,} bp away")
    return ssrs

dep_genes = get_genes_in_window(TREU_GFF, DEP_CHROM, DEP_START, DEP_END)
arr_genes = get_genes_in_window(IVM_GFF, ARR_CHROM, ARR_START, ARR_END)

dep_ssrs = find_ssrs(dep_genes, DEP_BREAKPOINT_MID, "DEPARTURE SITE (TREU927 chr7)")
arr_ssrs = find_ssrs(arr_genes, ARR_BREAKPOINT_MID, "ARRIVAL SITE (IVM-t1 chr4 / CM010675.1)")

print(f"\n=== Summary ===")
print(f"Departure site: {len(dep_ssrs)} SSR(s) found")
print(f"Arrival site: {len(arr_ssrs)} SSR(s) found")
