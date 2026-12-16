#!/usr/bin/env python3
import re
from collections import defaultdict

GFF = "synteny_search_raw.gff"

# Which 20 targets did we actually search for?
targets = set()
with open("candidate_deletion_proteins.faa") as f:
    for line in f:
        if line.startswith(">"):
            targets.add(line[1:].split()[0])

# Parse every mRNA hit (one per genomic locus found for a given target)
hits = defaultdict(list)  # target_id -> list of hit dicts
current_mrna_id = None
mrna_info = {}

with open(GFF) as f:
    for line in f:
        if line.startswith("##PAF"):
            parts = line.strip().split("\t")
            target = parts[1]
            chrom = parts[5]
            if chrom == "*":
                # Explicit zero-hit record from miniprot
                hits[target].append({"chrom": None, "identity": 0.0,
                                      "frameshift": False, "stop_codon": False,
                                      "start": None, "end": None})
            continue
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9:
            continue
        chrom, source, feature, start, end, score, strand, frame, attrs = cols
        if feature == "mRNA":
            m_id = re.search(r"ID=([^;]+)", attrs).group(1)
            target = re.search(r"Target=(\S+)", attrs).group(1)
            identity = float(re.search(r"Identity=([\d.]+)", attrs).group(1))
            frameshift = "Frameshift=" in attrs
            mrna_info[m_id] = {
                "target": target, "chrom": chrom, "start": int(start), "end": int(end),
                "identity": identity, "frameshift": frameshift, "stop_codon": False
            }
        elif feature == "stop_codon":
            parent = re.search(r"Parent=([^;]+)", attrs).group(1)
            if parent in mrna_info:
                mrna_info[parent]["stop_codon"] = True

for m_id, info in mrna_info.items():
    hits[info["target"]].append(info)

# Classify each of the 20 targets
print(f"{'Target':<15}{'BestChrom':<15}{'BestIdentity':<13}{'Frameshift':<12}{'StopCodon':<11}{'nHits':<7}Classification")
print("-" * 110)

results = []
for target in sorted(targets):
    target_hits = [h for h in hits.get(target, []) if h.get("chrom")]
    if not target_hits:
        cls = "NO_HIT_ANYWHERE (strong true deletion)"
        results.append((target, "-", 0.0, False, False, 0, cls))
        continue

    best = max(target_hits, key=lambda h: h["identity"])
    n_hits = len(target_hits)
    is_unplaced = best["chrom"].startswith("QSBY") or not best["chrom"].startswith("CM")

    if best["identity"] >= 0.90 and best["stop_codon"] and not best["frameshift"]:
        cls = "INTACT_ELSEWHERE (relocated, not deleted)"
    elif best["identity"] >= 0.90 and best["frameshift"]:
        cls = "PSEUDOGENIZED (high identity, frameshifted)"
    elif is_unplaced:
        cls = "UNPLACED_SCAFFOLD (assembly fragmentation)"
    elif best["identity"] < 0.60:
        cls = "DIVERGED_PARALOG_ONLY (weak match, true ortholog likely absent)"
    else:
        cls = "PARTIAL_MATCH (needs manual review)"

    results.append((target, best["chrom"], best["identity"], best["frameshift"], best["stop_codon"], n_hits, cls))
    print(f"{target:<15}{best['chrom']:<15}{best['identity']:<13.4f}{str(best['frameshift']):<12}{str(best['stop_codon']):<11}{n_hits:<7}{cls}")

# Print the zero-hit ones too
for target, chrom, ident, fs, sc, n, cls in results:
    if chrom == "-":
        print(f"{target:<15}{'NONE':<15}{'0.0000':<13}{'-':<12}{'-':<11}{'0':<7}{cls}")

print(f"\n=== Summary ===")
from collections import Counter
cls_counts = Counter(r[6] for r in results)
for cls, n in cls_counts.items():
    print(f"  {cls}: {n}")
print(f"\nTotal targets classified: {len(results)} / 20 expected")
