#!/usr/bin/env python3
"""
01_extract_candidate_loci.py

Extracts the candidate IVM-t1 "lost" orthogroups (present in TREU927 AND
DAL972, absent in IVM-t1) from Orthogroups.tsv, maps each TREU927 protein ID
to its gene coordinates via a two-step GFF join (protein_id -> locus_tag ->
gene coordinates), and writes a BED file with +/-10kb flanks for downstream
read-coverage validation.

Confirmed ID chain (audited 2026-07-30, no mismatch):
  Orthogroups.tsv TREU927 column  = XP_xxxxxx.1  (protein accessions)
  TREU927.faa headers             = >XP_xxxxxx.1 ...
  TREU927.gff CDS attributes      = protein_id=XP_xxxxxx.1;locus_tag=TB927.x.xx
  TREU927.gff gene attributes     = locus_tag=TB927.x.xx  (has full gene span)
"""

import csv
import re
import sys

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
ORTHOGROUPS_TSV = f"{BASE}/03_orthology_orthofinder/input_proteomes/OrthoFinder/Results_core3_20260730/Orthogroups/Orthogroups.tsv"
TREU927_GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
OUTDIR = f"{BASE}/06_gene_loss_validation"
FLANK = 10000  # bp, per Methods 3.11/3.6 design

import os
os.makedirs(OUTDIR, exist_ok=True)

# ------------------------------------------------------------------
# Step 1: identify candidate orthogroups (TREU927 present, DAL972
# present, IVM-t1 absent) and extract TREU927 protein IDs
# ------------------------------------------------------------------
candidate_protein_ids = {}  # protein_id -> orthogroup_id

with open(ORTHOGROUPS_TSV) as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    # columns: Orthogroup, DAL972, IVM-t1, TREU927  (confirm order from header)
    col_idx = {name: i for i, name in enumerate(header)}
    required = ["Orthogroup", "DAL972", "IVM-t1", "TREU927"]
    for r in required:
        if r not in col_idx:
            sys.exit(f"FATAL: expected column '{r}' not found in Orthogroups.tsv header: {header}")

    n_total = 0
    n_candidate = 0
    for row in reader:
        n_total += 1
        og = row[col_idx["Orthogroup"]]
        dal = row[col_idx["DAL972"]].strip()
        ivm = row[col_idx["IVM-t1"]].strip()
        treu = row[col_idx["TREU927"]].strip()

        if treu and dal and not ivm:
            n_candidate += 1
            # TREU927 column can have multiple comma-separated protein IDs
            # if OrthoFinder placed >1 TREU927 gene in this orthogroup;
            # take all of them, not just the first.
            for pid in [p.strip() for p in treu.split(",") if p.strip()]:
                candidate_protein_ids[pid] = og

print(f"[1] Total orthogroups scanned: {n_total}")
print(f"[1] Candidate orthogroups (TREU927+DAL972 present, IVM-t1 absent): {n_candidate}")
print(f"[1] Total TREU927 protein IDs to map (some orthogroups may have >1): {len(candidate_protein_ids)}")

# ------------------------------------------------------------------
# Step 2: build protein_id -> locus_tag map from GFF CDS lines
# ------------------------------------------------------------------
protein_to_locus = {}

with open(TREU927_GFF) as f:
    for line in f:
        if line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "CDS":
            continue
        attrs = cols[8]
        pid_match = re.search(r"protein_id=([^;]+)", attrs)
        locus_match = re.search(r"locus_tag=([^;]+)", attrs)
        if pid_match and locus_match:
            protein_to_locus[pid_match.group(1)] = locus_match.group(1)

print(f"[2] protein_id -> locus_tag mappings built from GFF: {len(protein_to_locus)}")

# ------------------------------------------------------------------
# Step 3: build locus_tag -> (chrom, start, end, strand) map from
# GFF gene lines (full gene span, not just CDS)
# ------------------------------------------------------------------
locus_to_coords = {}

with open(TREU927_GFF) as f:
    for line in f:
        if line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene":
            continue
        chrom, start, end, strand, attrs = cols[0], cols[3], cols[4], cols[6], cols[8]
        locus_match = re.search(r"locus_tag=([^;]+)", attrs)
        if locus_match:
            locus_to_coords[locus_match.group(1)] = (chrom, int(start), int(end), strand)

print(f"[3] locus_tag -> coordinates mappings built from GFF: {len(locus_to_coords)}")

# ------------------------------------------------------------------
# Step 4: join everything, write BED with +/-10kb flanks
# ------------------------------------------------------------------
bed_path = f"{OUTDIR}/candidate_lost_loci_flanked.bed"
unmapped_path = f"{OUTDIR}/candidate_lost_loci_UNMAPPED.txt"

n_mapped = 0
n_unmapped = 0

with open(bed_path, "w") as bed_out, open(unmapped_path, "w") as unmapped_out:
    for pid, og in sorted(candidate_protein_ids.items()):
        locus = protein_to_locus.get(pid)
        if locus is None:
            n_unmapped += 1
            unmapped_out.write(f"{pid}\t{og}\tNO_LOCUS_TAG_IN_GFF\n")
            continue
        coords = locus_to_coords.get(locus)
        if coords is None:
            n_unmapped += 1
            unmapped_out.write(f"{pid}\t{og}\tNO_GENE_COORDS_FOR_LOCUS_{locus}\n")
            continue
        chrom, start, end, strand = coords
        flank_start = max(0, start - 1 - FLANK)  # BED is 0-based half-open; GFF start is 1-based
        flank_end = end + FLANK
        name = f"{og}|{pid}|{locus}"
        bed_out.write(f"{chrom}\t{flank_start}\t{flank_end}\t{name}\t.\t{strand}\n")
        n_mapped += 1

print(f"[4] Successfully mapped and written to BED: {n_mapped}")
print(f"[4] Unmapped (logged separately, needs investigation): {n_unmapped}")
print(f"[4] Output BED: {bed_path}")
print(f"[4] Unmapped log: {unmapped_path}")

if n_unmapped > 0:
    print(f"\nWARNING: {n_unmapped} candidate genes could not be mapped to coordinates.")
    print("Check candidate_lost_loci_UNMAPPED.txt before proceeding -- do not silently drop these.")
