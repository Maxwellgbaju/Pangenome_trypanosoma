#!/usr/bin/env python3
"""
Extracts a translated hit sequence from miniprot's raw GFF output
(the ##STA line following the matching ##PAF record), saves it, and
prints the same diagnostic report used for reference sequences --
no full sequence printed to screen.
"""
import sys, hashlib

def extract_gff_hits(gff_path, target_id, outdir="."):
    hits = []
    with open(gff_path) as f:
        current_target = None
        for line in f:
            if line.startswith("##PAF"):
                current_target = line.strip().split("\t")[1]
            elif line.startswith("##STA") and current_target == target_id:
                hits.append(line.strip().split("\t")[1])

    if not hits:
        print(f"NO HITS FOUND: {target_id}")
        return

    unique_seqs = {}
    for seq in hits:
        md5 = hashlib.md5(seq.encode()).hexdigest()
        unique_seqs.setdefault(md5, []).append(seq)

    print(f"=== {target_id}: IVM-t1 hit(s) ===")
    print(f"Total hits found: {len(hits)}")
    print(f"Unique sequences among hits: {len(unique_seqs)}")

    for i, (md5, seqs) in enumerate(unique_seqs.items(), 1):
        seq = seqs[0]
        n_copies = len(seqs)
        out_path = f"{outdir}/{target_id}_IVM-t1_variant{i}.fasta"
        with open(out_path, "w") as out:
            out.write(f">{target_id}_IVM-t1_variant{i}\n{seq}\n")
        internal_stops = [j+1 for j, aa in enumerate(seq[:-1]) if aa == "*"]
        print(f"\n  Variant {i} (appears {n_copies}x among hits):")
        print(f"    Saved to: {out_path}")
        print(f"    Length: {len(seq)} aa")
        print(f"    MD5: {md5}")
        print(f"    First 20 aa: {seq[:20]}")
        print(f"    Last 20 aa:  {seq[-20:]}")
        print(f"    Internal stop codons: {len(internal_stops)}"
              + (f" at {internal_stops}" if internal_stops else ""))

if __name__ == "__main__":
    extract_gff_hits(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else ".")
