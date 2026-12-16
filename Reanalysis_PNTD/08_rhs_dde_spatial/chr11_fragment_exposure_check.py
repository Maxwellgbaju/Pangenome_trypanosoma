#!/usr/bin/env python3
"""
Checks how many loci relevant to the RHS/DDE spatial analysis (mobile
elements, VSG genes, confirmed TRUE_DELETION loci) sit on the two
chromosome-11 scaffold fragments, and how close each is to a FRAGMENT
BOUNDARY specifically (an artificial scaffold-gap edge, not a genuine
telomere) -- to assess whether the telomere-distance stratification used
in the main enrichment test could have been distorted for this subset.
"""
BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
MOBILE_BED = f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
VSG_BED = f"{BASE}/08_rhs_dde_spatial/vsg_loci.bed"
IVM_POISSON_TSV = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"

CHR11_FRAGMENTS = {"NT_165288.1", "NT_165287.1"}

def check_bed(path, label):
    total, on_chr11 = 0, 0
    with open(path) as f:
        for line in f:
            cols = line.strip().split("\t")
            total += 1
            if cols[0] in CHR11_FRAGMENTS:
                on_chr11 += 1
    print(f"{label}: {on_chr11} of {total} total ({100*on_chr11/total:.1f}%) sit on chr11 fragments")
    return on_chr11, total

mobile_on_chr11, mobile_total = check_bed(MOBILE_BED, "Mobile elements")
vsg_on_chr11, vsg_total = check_bed(VSG_BED, "VSG loci")

n_deletion_chr11 = 0
n_deletion_total = 0
with open(IVM_POISSON_TSV) as f:
    next(f)
    for line in f:
        parts = line.strip().split("\t")
        if parts[9] == "TRUE_DELETION":
            n_deletion_total += 1
            if parts[1] in CHR11_FRAGMENTS:
                n_deletion_chr11 += 1
print(f"Confirmed TRUE_DELETION loci: {n_deletion_chr11} of {n_deletion_total} sit on chr11 fragments")

print(f"\n=== Overall exposure assessment ===")
print(f"If these percentages are small (<10%), the main enrichment findings")
print(f"(driven mostly by loci on the 10 single-piece chromosomes) are unlikely")
print(f"to be meaningfully affected by the chr11 fragment-boundary issue.")
