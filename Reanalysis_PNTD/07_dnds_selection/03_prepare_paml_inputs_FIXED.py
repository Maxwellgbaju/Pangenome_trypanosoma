#!/usr/bin/env python3
import os, glob

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
ALN_DIR = f"{BASE}/07_dnds_selection/codon_alignments"
NT_DIR = f"{BASE}/07_dnds_selection/nucleotide_sequences"
PAML_DIR = f"{BASE}/07_dnds_selection/paml_runs"
os.makedirs(PAML_DIR, exist_ok=True)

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

n_prepared, n_skipped = 0, 0
skip_log = []

for aln_file in aln_files:
    og_name = os.path.basename(aln_file).replace("_codon_aln.fa", "")
    seqs = read_fasta(aln_file)

    nt_file = f"{NT_DIR}/{og_name}_nt.fa"
    if not os.path.exists(nt_file):
        n_skipped += 1
        skip_log.append(f"{og_name}: nucleotide source file missing")
        continue
    pid_to_genome = {}
    with open(nt_file) as f:
        for line in f:
            if line.startswith(">"):
                header = line[1:].strip()
                if "|" in header:
                    pid, genome = header.split("|", 1)
                    pid_to_genome[pid] = genome.replace("-", "_")

    genome_seqs = {}
    ok = True
    for pid, seq in seqs.items():
        genome = pid_to_genome.get(pid)
        if not genome:
            ok = False
            skip_log.append(f"{og_name}: {pid} has no genome mapping")
            break
        genome_seqs[genome] = seq

    if not ok or len(genome_seqs) != 3:
        n_skipped += 1
        continue

    gene_dir = f"{PAML_DIR}/{og_name}"
    os.makedirs(gene_dir, exist_ok=True)

    phy_path = f"{gene_dir}/{og_name}.phy"
    aln_len = len(next(iter(genome_seqs.values())))
    order = ["TREU927", "DAL972", "IVM_t1"]
    with open(phy_path, "w") as f:
        f.write(f" 3 {aln_len}\n")
        for genome in order:
            f.write(f"{genome:<12}{genome_seqs[genome]}\n")

    tree_path = f"{gene_dir}/tree.nwk"
    with open(tree_path, "w") as f:
        f.write(TREE + "\n")

    with open(f"{gene_dir}/m1a.ctl", "w") as f:
        f.write(CTL_TEMPLATE.format(seqfile=phy_path, treefile=tree_path,
                                     outfile=f"{gene_dir}/m1a.out", nssites=1))
    with open(f"{gene_dir}/m2a.ctl", "w") as f:
        f.write(CTL_TEMPLATE.format(seqfile=phy_path, treefile=tree_path,
                                     outfile=f"{gene_dir}/m2a.out", nssites=2))
    n_prepared += 1

print(f"\nPrepared {n_prepared} genes for codeml (M1a + M2a control files each).")
print(f"Skipped: {n_skipped}")
if skip_log:
    with open(f"{BASE}/07_dnds_selection/paml_prep_skips.log", "w") as f:
        f.write("\n".join(skip_log))
    print("First 5 skip reasons:")
    for line in skip_log[:5]:
        print(f"  {line}")
