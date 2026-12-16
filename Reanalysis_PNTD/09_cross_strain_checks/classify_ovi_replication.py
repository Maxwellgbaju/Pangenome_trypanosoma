#!/usr/bin/env python3
import re
from collections import defaultdict

GFF = "ovi_synteny_search_raw.gff"

targets = set()
with open("../06_gene_loss_validation/candidate_deletion_proteins.faa") as f:
    for line in f:
        if line.startswith(">"):
            targets.add(line[1:].split()[0])

hits = defaultdict(list)
mrna_info = {}

with open(GFF) as f:
    for line in f:
        if line.startswith("##PAF"):
            parts = line.strip().split("\t")
            target = parts[1]
            chrom = parts[5]
            if chrom == "*":
                hits[target].append({"chrom": None, "identity": 0.0, "frameshift": False, "stop_codon": False})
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
            mrna_info[m_id] = {"target": target, "chrom": chrom, "identity": identity,
                                "frameshift": frameshift, "stop_codon": False}
        elif feature == "stop_codon":
            parent = re.search(r"Parent=([^;]+)", attrs).group(1)
            if parent in mrna_info:
                mrna_info[parent]["stop_codon"] = True

for m_id, info in mrna_info.items():
    hits[info["target"]].append(info)

print(f"{'Target':<15}{'BestChrom':<15}{'BestIdentity':<13}{'Frameshift':<12}{'StopCodon':<11}Classification")
print("-"*100)

from collections import Counter
results = []
for target in sorted(targets):
    target_hits = [h for h in hits.get(target, []) if h.get("chrom")]
    if not target_hits:
        results.append((target, "NONE", 0.0, False, False, "NO_HIT_IN_OVI (replicates deletion)"))
        continue
    best = max(target_hits, key=lambda h: h["identity"])
    if best["identity"] >= 0.90 and best["stop_codon"] and not best["frameshift"]:
        cls = "PRESENT_IN_OVI (intact, does NOT replicate)"
    elif best["identity"] >= 0.90 and best["frameshift"]:
        cls = "PSEUDOGENIZED_IN_OVI"
    elif best["identity"] < 0.60:
        cls = "DIVERGED_PARALOG_ONLY (replicates loss)"
    else:
        cls = "PARTIAL_MATCH (needs review)"
    results.append((target, best["chrom"], best["identity"], best["frameshift"], best["stop_codon"], cls))

for target, chrom, ident, fs, sc, cls in results:
    print(f"{target:<15}{chrom:<15}{ident:<13.4f}{str(fs):<12}{str(sc):<11}{cls}")

print(f"\n=== Summary ===")
cls_counts = Counter(r[5] for r in results)
for cls, n in cls_counts.items():
    print(f"  {cls}: {n}")
print(f"\nTotal: {len(results)} / 20 expected")
