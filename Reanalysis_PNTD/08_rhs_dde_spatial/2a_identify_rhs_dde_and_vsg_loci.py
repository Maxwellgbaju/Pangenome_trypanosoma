#!/usr/bin/env python3
"""
Scans the TREU927 GFF for RHS (retrotransposon hot spot) and DDE-domain
transposase genes, and separately for VSG genes, using product/Note
annotation text. Outputs three BED files for downstream nearest-neighbor
spatial analysis (RHS/DDE loci vs. VSG loci vs. repeat architecture).
"""
import re

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
OUTDIR = f"{BASE}/08_rhs_dde_spatial"

rhs_dde_keywords = ["RHS", "retrotransposon hot spot", "DDE", "transposase"]
vsg_keywords = ["variant surface glycoprotein", "VSG"]

rhs_dde_hits = []
vsg_hits = []

with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "gene": continue
        attrs = cols[8]
        m_id = re.search(r"locus_tag=([^;]+)", attrs)
        locus = m_id.group(1) if m_id else "unknown"

        # pull Note/description text if present (gene lines often lack product=)
        m_note = re.search(r"(?:Note|description)=([^;]+)", attrs)
        text = m_note.group(1) if m_note else attrs

        if any(kw.lower() in text.lower() for kw in rhs_dde_keywords):
            rhs_dde_hits.append((cols[0], cols[3], cols[4], locus, text[:80]))
        if any(kw.lower() in text.lower() for kw in vsg_keywords):
            vsg_hits.append((cols[0], cols[3], cols[4], locus, text[:80]))

print(f"RHS/DDE-annotated loci found: {len(rhs_dde_hits)}")
print(f"VSG-annotated loci found: {len(vsg_hits)}")

with open(f"{OUTDIR}/rhs_dde_loci.bed", "w") as f:
    for chrom, start, end, locus, text in rhs_dde_hits:
        f.write(f"{chrom}\t{int(start)-1}\t{end}\t{locus}\n")

with open(f"{OUTDIR}/vsg_loci.bed", "w") as f:
    for chrom, start, end, locus, text in vsg_hits:
        f.write(f"{chrom}\t{int(start)-1}\t{end}\t{locus}\n")

print(f"\nSample RHS/DDE hits:")
for h in rhs_dde_hits[:5]:
    print(f"  {h[3]}  {h[0]}:{h[1]}-{h[2]}  {h[4]}")
print(f"\nSample VSG hits:")
for h in vsg_hits[:5]:
    print(f"  {h[3]}  {h[0]}:{h[1]}-{h[2]}  {h[4]}")

print(f"\nOutputs: {OUTDIR}/rhs_dde_loci.bed, {OUTDIR}/vsg_loci.bed")
if len(rhs_dde_hits) == 0:
    print("\nWARNING: zero RHS/DDE hits -- the gene-line Note field may not carry this")
    print("terminology in this GFF; may need to search CDS-line product= field instead.")
    print("Do not proceed to nearest-neighbor analysis until this returns real counts.")
