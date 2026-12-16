#!/usr/bin/env python3
import numpy as np
import os

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
REF_FASTA = f"{BASE}/01_genomes_annotations/TREU927/TREU927.fna"
GENOMES = ["DAL972", "IVM-t1", "OVI", "EATRO1125", "Lister427"]

def load_ref_fasta(path):
    seqs = {}
    chrom, seq = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if chrom: seqs[chrom] = "".join(seq)
                chrom = line[1:].split()[0]; seq = []
            else:
                seq.append(line.strip())
        if chrom: seqs[chrom] = "".join(seq)
    return seqs

print("Loading TREU927 reference...")
ref_seqs = load_ref_fasta(REF_FASTA)
chrom_lengths = {c: len(s) for c, s in ref_seqs.items()}

coverage = {g: {c: np.zeros(L, dtype=bool) for c, L in chrom_lengths.items()} for g in GENOMES}
variants = {g: {} for g in GENOMES}

for g in GENOMES:
    vcf_path = f"{BASE}/13_genomewide_snp_tree/{g}_variants.vcf"
    with open(vcf_path) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if cols[0] == "R":
                chrom, start, end = cols[1], int(cols[2]), int(cols[3])
                if chrom in coverage[g]:
                    coverage[g][chrom][start:end] = True
            elif cols[0] == "V":
                chrom, start, end = cols[1], int(cols[2]), int(cols[3])
                ref_allele, alt_allele = cols[6], cols[7]
                if len(ref_allele) == 1 and len(alt_allele) == 1 and ref_allele != "-" and alt_allele != "-":
                    variants[g][(chrom, start)] = alt_allele.upper()
    print(f"  {g}: loaded coverage and {len(variants[g])} substitution calls")

print("\nComputing core (universally-covered) positions...")
core_mask = {}
for chrom in chrom_lengths:
    mask = np.ones(chrom_lengths[chrom], dtype=bool)
    for g in GENOMES:
        mask &= coverage[g][chrom]
    core_mask[chrom] = mask
    print(f"  {chrom}: {mask.sum():,} / {chrom_lengths[chrom]:,} bp in core ({100*mask.sum()/chrom_lengths[chrom]:.1f}%)")

total_core = sum(m.sum() for m in core_mask.values())
print(f"\nTotal core alignable genome size: {total_core:,} bp")

print("\nExtracting variable sites within the core region...")
alignment = {**{g: [] for g in GENOMES}, "TREU927": []}
n_variable = 0

for chrom, mask in core_mask.items():
    positions = np.where(mask)[0]
    for pos in positions:
        ref_base = ref_seqs[chrom][pos].upper()
        bases_here = {"TREU927": ref_base}
        for g in GENOMES:
            bases_here[g] = variants[g].get((chrom, pos), ref_base)
        unique_bases = set(bases_here.values())
        if len(unique_bases) > 1:
            for name, base in bases_here.items():
                alignment[name].append(base)
            n_variable += 1

print(f"Variable sites found within core region: {n_variable:,}")

out_path = f"{BASE}/13_genomewide_snp_tree/core_snp_alignment.fasta"
with open(out_path, "w") as out:
    for name, bases in alignment.items():
        out.write(f">{name}\n{''.join(bases)}\n")

print(f"\nCore SNP alignment saved to: {out_path}")
print(f"6 taxa x {n_variable:,} variable sites (from {total_core:,} bp core region)")
