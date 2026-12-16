#!/usr/bin/env python3
import re

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"

keywords = {
    "expression site": re.compile(r"\bexpression site\b", re.IGNORECASE),
    "ESAG": re.compile(r"\bESAG\d*\b"),
    "BES": re.compile(r"\bBES\b"),
}

counts = {k: 0 for k in keywords}
examples = {k: [] for k in keywords}

with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9: continue
        attrs = cols[8]
        for kw, pattern in keywords.items():
            if pattern.search(attrs):
                counts[kw] += 1
                if len(examples[kw]) < 5:
                    examples[kw].append((cols[0], cols[3], cols[4], cols[2], attrs))

print("=== Match counts by keyword, WORD-BOUNDARY anchored ===")
for kw, n in counts.items():
    print(f"  '{kw}': {n} matches")

for kw in keywords:
    print(f"\n=== Full context for '{kw}' (up to 5 examples) ===")
    for chrom, start, end, ftype, attrs in examples[kw]:
        print(f"  [{ftype}] {chrom}:{start}-{end}")
        print(f"    {attrs}")
