#!/usr/bin/env python3
import re

TREU_GFF = "../01_genomes_annotations/TREU927/TREU927.gff"
IVM_GFF = "../01_genomes_annotations/IVM-t1/IVM-t1.gff"

# Departure site: TREU927 chr7, spanning Tb927.7.7520 + Tb927.7.7530, +/-15kb flank
DEP_CHROM, DEP_START, DEP_END = "NC_007280.1", 2165000, 2206000

# Arrival site: IVM-t1 CM010675.1, spanning all miniprot hit ranks, +/-15kb flank
ARR_CHROM, ARR_START, ARR_END = "CM010675.1", 1811000, 1865000

KEYWORDS = ["retrotransposon", "RHS", "ingi", "RIME", "SLACS", "transpos",
            "reverse transcriptase", "mobile element", "repeat", "integrase"]

def scan_region(gff_path, chrom, start, end, label):
    print(f"\n=== {label}: {chrom}:{start}-{end} ===")
    hits = []
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"): continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[0] != chrom: continue
            try:
                fstart, fend = int(cols[3]), int(cols[4])
            except ValueError:
                continue
            if fend < start or fstart > end:
                continue
            attrs = cols[8].lower()
            for kw in KEYWORDS:
                if kw.lower() in attrs:
                    hits.append((cols[2], fstart, fend, kw, cols[8][:150]))
                    break
    if not hits:
        print("  No repeat/mobile-element keyword matches found in annotated features in this window.")
    else:
        for feature, fs, fe, kw, attrs in hits:
            print(f"  [{feature}] {fs}-{fe}  matched '{kw}'  |  {attrs}")
    return hits

dep_hits = scan_region(TREU_GFF, DEP_CHROM, DEP_START, DEP_END, "DEPARTURE SITE (TREU927, pre-translocation)")
arr_hits = scan_region(IVM_GFF, ARR_CHROM, ARR_START, ARR_END, "ARRIVAL SITE (IVM-t1, post-translocation)")

print(f"\n=== Summary ===")
print(f"Departure site repeat/mobile-element annotations: {len(dep_hits)}")
print(f"Arrival site repeat/mobile-element annotations: {len(arr_hits)}")
if not dep_hits and not arr_hits:
    print("No annotated repeat/transposon signature at either site based on existing GFF annotation.")
    print("This does NOT rule out a repeat-mediated mechanism -- it only means neither genome's")
    print("annotation pipeline flagged one. A de novo repeat scan (e.g. RepeatMasker) would be")
    print("needed for a conclusive answer.")
