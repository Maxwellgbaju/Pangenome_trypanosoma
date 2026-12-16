#!/usr/bin/env python3
"""
Fixed: searches CDS-line product= field (proven to work for VSG detection
earlier in this session), not gene-line Note= field.
"""
import re

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
OUTDIR = f"{BASE}/08_rhs_dde_spatial"

rhs_dde_keywords = ["RHS", "retrotransposon hot spot", "DDE", "transposase", "VIPER", "INGI"]
vsg_keywords = ["variant surface glycoprotein"]

rhs_dde_hits = []
vsg_hits = []

with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "CDS": continue
        attrs = cols[8]
        m_locus = re.search(r"locus_tag=([^;]+)", attrs)
        locus = m_locus.group(1) if m_locus else "unknown"
        m_prod = re.search(r"product=([^;]+)", attrs)
        product = m_prod.group(1).replace("%2C", ",") if m_prod else ""

        if any(kw.lower() in product.lower() for kw in rhs_dde_keywords):
            rhs_dde_hits.append((cols[0], cols[3], cols[4], locus, product[:80]))
        if any(kw.lower() in product.lower() for kw in vsg_keywords):
            vsg_hits.append((cols[0], cols[3], cols[4], locus, product[:80]))

print(f"RHS/DDE-annotated CDS found: {len(rhs_dde_hits)}")
print(f"VSG-annotated CDS found: {len(vsg_hits)}")

with open(f"{OUTDIR}/rhs_dde_loci.bed", "w") as f:
    seen = set()
    for chrom, start, end, locus, text in rhs_dde_hits:
        if locus not in seen:
            f.write(f"{chrom}\t{int(start)-1}\t{end}\t{locus}\n")
            seen.add(locus)

with open(f"{OUTDIR}/vsg_loci.bed", "w") as f:
    seen = set()
    for chrom, start, end, locus, text in vsg_hits:
        if locus not in seen:
            f.write(f"{chrom}\t{int(start)-1}\t{end}\t{locus}\n")
            seen.add(locus)

print(f"\nSample RHS/DDE hits:")
for h in rhs_dde_hits[:8]:
    print(f"  {h[3]}  {h[0]}:{h[1]}-{h[2]}  {h[4]}")
print(f"\nSample VSG hits:")
for h in vsg_hits[:5]:
    print(f"  {h[3]}  {h[0]}:{h[1]}-{h[2]}  {h[4]}")

if len(rhs_dde_hits) == 0:
    print("\nStill zero -- next fallback would be scanning mobile_genetic_element")
    print("and repeat_region feature types directly (not CDS), matching the")
    print("approach that worked in breakpoint_characterization.py earlier today.")
