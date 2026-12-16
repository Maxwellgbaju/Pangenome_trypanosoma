#!/usr/bin/env python3
"""
Full-scale version: scans mobile_genetic_element and repeat_region feature
TYPES directly (the class that actually captured VIPER at the chr7
breakpoint), genome-wide -- not CDS product= text. This is the correct
entity class for testing the recombination-scaffold hypothesis.
"""
import re

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
OUTDIR = f"{BASE}/08_rhs_dde_spatial"

mobile_hits = []
with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9: continue
        if cols[2] not in ("mobile_genetic_element", "repeat_region"): continue
        attrs = cols[8]
        m_type = re.search(r"mobile_element_type=([^;]+)", attrs)
        m_note = re.search(r"Note=([^;]+)", attrs)
        label = m_type.group(1) if m_type else (m_note.group(1) if m_note else cols[2])
        mobile_hits.append((cols[0], cols[3], cols[4], cols[2], label[:60]))

print(f"Total mobile_genetic_element / repeat_region features found: {len(mobile_hits)}")

from collections import Counter
feature_type_counts = Counter(h[3] for h in mobile_hits)
print(f"By feature type: {dict(feature_type_counts)}")

# Breakdown by element type label (VIPER, INGI, satellite, telomere, etc.)
label_counts = Counter(h[4].split(":")[0] if ":" in h[4] else h[4] for h in mobile_hits)
print(f"\nBy element type/label:")
for label, n in label_counts.most_common(15):
    print(f"  {label}: {n}")

with open(f"{OUTDIR}/mobile_elements_genomewide.bed", "w") as f:
    for chrom, start, end, ftype, label in mobile_hits:
        f.write(f"{chrom}\t{int(start)-1}\t{end}\t{ftype}:{label}\n")

print(f"\nOutput: {OUTDIR}/mobile_elements_genomewide.bed")
