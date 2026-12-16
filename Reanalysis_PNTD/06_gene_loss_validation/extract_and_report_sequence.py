#!/usr/bin/env python3
"""
Extracts a complete protein sequence from a (possibly multi-line-wrapped)
FASTA file, saves it to its own file, and prints a detailed diagnostic
report WITHOUT printing the full sequence -- length, checksum, terminal
previews, and a scan for internal stop codons or non-standard residues.
"""
import sys
import hashlib

def extract_and_report(fasta_path, target_id, outdir="."):
    header = None
    seq_lines = []
    with open(fasta_path) as f:
        capturing = False
        for line in f:
            if line.startswith(">"):
                if capturing:
                    break
                if line[1:].split()[0] == target_id:
                    capturing = True
                    header = line.strip()
            elif capturing:
                seq_lines.append(line.strip())

    if not header:
        print(f"NOT FOUND: {target_id}")
        return None

    seq = "".join(seq_lines)
    out_path = f"{outdir}/{target_id}.fasta"
    with open(out_path, "w") as out:
        out.write(f"{header}\n{seq}\n")

    md5 = hashlib.md5(seq.encode()).hexdigest()
    internal_stops = [i+1 for i, aa in enumerate(seq[:-1]) if aa == "*"]
    trailing_stop = seq.endswith("*")
    standard_aa = set("ACDEFGHIKLMNPQRSTVWY*")
    nonstandard = sorted(set(seq) - standard_aa)

    print(f"=== {target_id} ===")
    print(f"Header: {header}")
    print(f"Saved to: {out_path}")
    print(f"Length: {len(seq)} aa")
    print(f"MD5 checksum: {md5}")
    print(f"First 20 aa: {seq[:20]}")
    print(f"Last 20 aa:  {seq[-20:]}")
    print(f"Trailing stop codon (*): {'Yes' if trailing_stop else 'No'}")
    print(f"Internal stop codons (premature, excluding final position): {len(internal_stops)}"
          + (f" at positions {internal_stops}" if internal_stops else ""))
    print(f"Non-standard residues present: {nonstandard if nonstandard else 'None'}")
    print()
    return seq

if __name__ == "__main__":
    fasta_path, target_id = sys.argv[1], sys.argv[2]
    outdir = sys.argv[3] if len(sys.argv) > 3 else "."
    extract_and_report(fasta_path, target_id, outdir)
