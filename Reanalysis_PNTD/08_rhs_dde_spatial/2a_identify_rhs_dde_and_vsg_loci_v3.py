#!/usr/bin/env python3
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
        # Use ID= as a fallback unique identifier when locus_tag is absent
        m_id = re.search(r"ID=([^;]+)", attrs)
        locus = m_locus.group(1) if m_locus else (m_id.group(1) if m_id else f"{cols[0]}_{cols[3]}_{cols[4]}")
        m_prod = re.search(r"product=([^;]+)", attrs)
        product = m_prod.group(1).replace("%2C", ",").replace("%3B", ";") if m_prod else ""

        if any(kw.lower() in product.lower() for kw in rhs_dde_keywords):
            rhs_dde_hits.append((cols[0], cols[3], cols[4], locus, product[:80]))
        if any(kw.lower() in product.lower() for kw in vsg_keywords):
            vsg_hits.append((cols[0], cols[3], cols[4], locus, product[:80]))

print(f"RHS/DDE-annotated CDS found: {len(rhs_dde_hits)}")
print(f"VSG-annotated CDS found: {len(vsg_hits)}")

# Dedupe by COORDINATES, not by locus_tag (fixes the 'unknown' collapse bug)
def write_deduped(hits, path):
    seen_coords = set()
    n_written = 0
    with open(path, "w") as f:
        for chrom, start, end, locus, text in hits:
            key = (chrom, start, end)
            if key not in seen_coords:
                f.write(f"{chrom}\t{int(start)-1}\t{end}\t{locus}\n")
                seen_coords.add(key)
                n_written += 1
    return n_written

n_rhs = write_deduped(rhs_dde_hits, f"{OUTDIR}/rhs_dde_loci.bed")
n_vsg = write_deduped(vsg_hits, f"{OUTDIR}/vsg_loci.bed")

print(f"Written after coordinate-based dedup: RHS/DDE={n_rhs}, VSG={n_vsg}")
print(f"(Should now match or nearly match the raw counts above -- 'unknown' locus")
print(f" entries with distinct coordinates are no longer collapsed together.)")
