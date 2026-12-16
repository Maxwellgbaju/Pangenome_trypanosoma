#!/usr/bin/env python3
"""
Converts each codon alignment to PAML-compatible PHYLIP format, writes
the (fixed, trivial) 3-taxon unrooted tree, and generates two codeml
control files per gene (M1a: nearly neutral; M2a: positive selection)
for the site-model LRT.
"""
import os, glob

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
ALN_DIR = f"{BASE}/07_dnds_selection/codon_alignments"
PAML_DIR = f"{BASE}/07_dnds_selection/paml_runs"
os.makedirs(PAML_DIR, exist_ok=True)

# Fixed 3-taxon unrooted tree topology -- unambiguous with only 3 taxa
TREE = "(TREU927,DAL972,IVM_t1);"

def read_fasta(path):
    seqs, header, seq = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if header: seqs[header] = "".join(seq)
                header = line[1:].strip(); seq = []
            else:
                seq.append(line.strip())
        if header: seqs[header] = "".join(seq)
    return seqs

CTL_TEMPLATE = """seqfile = {seqfile}
treefile = {treefile}
outfile = {outfile}
noisy = 0
verbose = 0
runmode = 0
seqtype = 1
CodonFreq = 2
model = 0
NSsites = {nssites}
icode = 0
fix_kappa = 0
kappa = 2
fix_omega = 0
omega = 1
cleandata = 1
"""

aln_files = glob.glob(f"{ALN_DIR}/*_codon_aln.fa")
print(f"Preparing PAML inputs for {len(aln_files)} genes...")

n_prepared = 0
for aln_file in aln_files:
    og_name = os.path.basename(aln_file).replace("_codon_aln.fa", "")
    seqs = read_fasta(aln_file)
    if len(seqs) != 3:
        continue

    gene_dir = f"{PAML_DIR}/{og_name}"
    os.makedirs(gene_dir, exist_ok=True)

    # Write PHYLIP-format alignment, labeling sequences by genome name
    # (extracted from the nucleotide file naming convention established in step 01/02)
    phy_path = f"{gene_dir}/{og_name}.phy"
    seq_items = list(seqs.items())
    aln_len = len(seq_items[0][1])
    with open(phy_path, "w") as f:
        f.write(f" {len(seq_items)} {aln_len}\n")
        for pid, seq in seq_items:
            f.write(f"{pid[:10]:<12}{seq}\n")

    tree_path = f"{gene_dir}/tree.nwk"
    with open(tree_path, "w") as f:
        f.write(TREE + "\n")

    # M1a control file (NSsites=1, nearly neutral, null model)
    with open(f"{gene_dir}/m1a.ctl", "w") as f:
        f.write(CTL_TEMPLATE.format(seqfile=phy_path, treefile=tree_path,
                                     outfile=f"{gene_dir}/m1a.out", nssites=1))
    # M2a control file (NSsites=2, positive selection, alternative model)
    with open(f"{gene_dir}/m2a.ctl", "w") as f:
        f.write(CTL_TEMPLATE.format(seqfile=phy_path, treefile=tree_path,
                                     outfile=f"{gene_dir}/m2a.out", nssites=2))
    n_prepared += 1

print(f"Prepared {n_prepared} genes for codeml (M1a + M2a control files each).")
