#!/usr/bin/env python3
"""
Collates all confirmed, validated sequences for structural analysis into
a single multi-FASTA text file with clear, descriptive headers -- one
file to download to Windows instead of several separate ones. Only
includes sequences already confirmed correct (e.g., variant1 for the
GRESAG4 loci, verified against real genomic coordinates), not every
raw candidate hit.
"""
import os

BASE = "structural_targets"
OUTPUT = "all_structural_targets_confirmed.txt"

# Each entry: (real filename in structural_targets/, descriptive header to use)
CONFIRMED_FILES = [
    ("XP_846372.1.fasta", "GRESAG4_Tb927.7.7520_TREU927_reference"),
    ("XP_846373.1.fasta", "GRESAG4_Tb927.7.7530_TREU927_reference"),
    ("XP_846372.1_IVM-t1_variant1.fasta", "GRESAG4_Tb927.7.7520_IVMt1_relocated_86pct_identity"),
    ("XP_846373.1_IVM-t1_variant1.fasta", "GRESAG4_Tb927.7.7530_IVMt1_relocated_86pct_identity"),
    ("XP_844160.1.fasta", "Chr3pseudogene_Tb927.3.5700_TREU927_reference"),
    ("XP_844160.1_IVM-t1_variant1.fasta", "Chr3pseudogene_Tb927.3.5700_IVMt1_degraded_4copies"),
]

def read_sequence(path):
    with open(path) as f:
        lines = f.readlines()
    seq = "".join(l.strip() for l in lines if not l.startswith(">"))
    return seq

n_written, n_missing = 0, 0
with open(OUTPUT, "w") as out:
    for filename, descriptive_header in CONFIRMED_FILES:
        path = os.path.join(BASE, filename)
        if not os.path.exists(path):
            print(f"MISSING (skipped): {path}")
            n_missing += 1
            continue
        seq = read_sequence(path)
        out.write(f">{descriptive_header}\n{seq}\n")
        print(f"Added: {descriptive_header}  ({len(seq)} aa)  <- from {filename}")
        n_written += 1

print(f"\n=== Summary ===")
print(f"Sequences written: {n_written}")
print(f"Missing/skipped: {n_missing}")
print(f"Combined file saved to: {OUTPUT}")
