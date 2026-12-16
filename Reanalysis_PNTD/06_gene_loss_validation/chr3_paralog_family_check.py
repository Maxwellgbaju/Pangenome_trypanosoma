#!/usr/bin/env python3
import re

TREU_GFF = "../01_genomes_annotations/TREU927/TREU927.gff"

TARGET_PID = "XP_844160.1"
CHROM = "NC_007276.1"
# The 4 miniprot hits landed at these IVM-t1-relative positions; on TREU927
# itself we check a wide flank around the gene's own position for any
# annotated paralogs already recognized by NCBI's own annotation.
FLANK_START, FLANK_END = 1400000, 1800000

# Get the target's own product annotation
target_product = None
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "CDS": continue
        if f"protein_id={TARGET_PID}" in cols[8]:
            m = re.search(r"product=([^;]+)", cols[8])
            if m:
                target_product = m.group(1).replace("%2C", ",")
            break

print(f"Target gene product ({TARGET_PID} / Tb927.3.5700): {target_product}")

# Scan the surrounding region for other CDS features and print their products,
# to see if there's a visible tandem family already annotated nearby
print(f"\n=== Other annotated genes within {CHROM}:{FLANK_START}-{FLANK_END} ===")
seen = set()
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[0] != CHROM or cols[2] != "CDS": continue
        try:
            fstart = int(cols[3])
        except ValueError:
            continue
        if not (FLANK_START <= fstart <= FLANK_END):
            continue
        m_pid = re.search(r"protein_id=([^;]+)", cols[8])
        m_prod = re.search(r"product=([^;]+)", cols[8])
        if m_pid and m_prod and m_pid.group(1) not in seen:
            seen.add(m_pid.group(1))
            print(f"  {m_pid.group(1)}  {cols[3]}-{cols[4]}  {m_prod.group(1).replace('%2C',',')}")
