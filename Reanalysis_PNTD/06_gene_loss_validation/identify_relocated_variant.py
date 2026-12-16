#!/usr/bin/env python3
"""
For each hit sequence already extracted, reports the real genomic
coordinates from the GFF's mRNA records, so we can identify which
variant(s) correspond to the confirmed, validated relocation site
(CM010675.1, ~1,826,576-1,849,201) versus an unrelated paralog.
"""
import re, sys

def report_coordinates(gff_path, target_id):
    print(f"=== {target_id}: genomic locations of all hits ===")
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "mRNA":
                continue
            attrs = cols[8]
            m_target = re.search(r"Target=(\S+)", attrs)
            if m_target and m_target.group(1) == target_id:
                m_id = re.search(r"ID=([^;]+)", attrs)
                m_identity = re.search(r"Identity=([\d.]+)", attrs)
                print(f"  {m_id.group(1) if m_id else '?'}: {cols[0]}:{cols[3]}-{cols[4]} "
                      f"(strand {cols[6]}, identity {m_identity.group(1) if m_identity else '?'})")

if __name__ == "__main__":
    report_coordinates(sys.argv[1], sys.argv[2])
