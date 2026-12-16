#!/usr/bin/env python3
"""
Mirrors Script 01's logic, swapped: extracts orthogroups where TREU927
present AND IVM-t1 present AND DAL972 absent (the human-lineage-specific
candidate loss set), mapped to TREU927 gene-body coordinates.
"""
import csv, re, sys, os

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
ORTHOGROUPS_TSV = f"{BASE}/03_orthology_orthofinder/input_proteomes/OrthoFinder/Results_core3_20260730/Orthogroups/Orthogroups.tsv"
TREU927_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
OUTDIR = f"{BASE}/07_dal972_check"
os.makedirs(OUTDIR, exist_ok=True)

candidate_protein_ids = {}
with open(ORTHOGROUPS_TSV) as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    col_idx = {name: i for i, name in enumerate(header)}
    print(f"Confirmed header: {header}")
    for r in ["Orthogroup", "DAL972", "IVM-t1", "TREU927"]:
        if r not in col_idx:
            sys.exit(f"FATAL: column '{r}' not found: {header}")

    n_total = 0
    n_candidate = 0
    for row in reader:
        n_total += 1
        og = row[col_idx["Orthogroup"]]
        dal = row[col_idx["DAL972"]].strip()
        ivm = row[col_idx["IVM-t1"]].strip()
        treu = row[col_idx["TREU927"]].strip()
        # SWAPPED: DAL972 absent, TREU927 + IVM-t1 present
        if treu and ivm and not dal:
            n_candidate += 1
            for pid in [p.strip() for p in treu.split(",") if p.strip()]:
                candidate_protein_ids[pid] = og

print(f"[1] Total orthogroups scanned: {n_total}")
print(f"[1] DAL972-candidate-loss orthogroups (TREU927+IVM-t1 present, DAL972 absent): {n_candidate}")
print(f"[1] Total TREU927 protein IDs to map: {len(candidate_protein_ids)}")

protein_to_locus = {}
with open(TREU927_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "CDS": continue
        pid_match = re.search(r"protein_id=([^;]+)", cols[8])
        locus_match = re.search(r"locus_tag=([^;]+)", cols[8])
        if pid_match and locus_match:
            protein_to_locus[pid_match.group(1)] = locus_match.group(1)

locus_to_coords = {}
with open(TREU927_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        locus_match = re.search(r"locus_tag=([^;]+)", cols[8])
        if locus_match:
            locus_to_coords[locus_match.group(1)] = (cols[0], int(cols[3]), int(cols[4]))

bed_path = f"{OUTDIR}/dal972_candidate_loci.bed"
n_mapped, n_unmapped = 0, 0
with open(bed_path, "w") as bed_out:
    for pid, og in sorted(candidate_protein_ids.items()):
        locus = protein_to_locus.get(pid)
        if not locus: n_unmapped += 1; continue
        coords = locus_to_coords.get(locus)
        if not coords: n_unmapped += 1; continue
        chrom, start, end = coords
        bed_out.write(f"{chrom}\t{start-1}\t{end}\t{og}|{pid}|{locus}\n")
        n_mapped += 1

print(f"[2] Mapped: {n_mapped}, Unmapped: {n_unmapped}")
print(f"[2] Output: {bed_path}")
if n_unmapped > 0:
    print("WARNING: unmapped loci exist -- investigate before proceeding.")
