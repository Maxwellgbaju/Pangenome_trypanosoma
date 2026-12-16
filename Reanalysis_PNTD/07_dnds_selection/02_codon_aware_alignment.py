#!/usr/bin/env python3
"""
For each of the 5,616 orthogroups: extracts protein sequences from the
existing Single_Copy_Orthologue_Sequences file, aligns them with MAFFT,
then back-translates the protein alignment onto the real nucleotide CDS
sequences (extracted in step 01) to produce a codon-aware nucleotide
alignment -- preserving reading frame and inserting gaps in multiples of
3, required for valid codeml input. This replaces PAL2NAL/MACSE, neither
of which is installed, with an equivalent, transparent, from-scratch
implementation.
"""
import os, glob, subprocess

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
SCO_DIR = f"{BASE}/03_orthology_orthofinder/input_proteomes/OrthoFinder/Results_core3_20260730/Single_Copy_Orthologue_Sequences"
NT_DIR = f"{BASE}/07_dnds_selection/nucleotide_sequences"
ALN_DIR = f"{BASE}/07_dnds_selection/codon_alignments"
TMP_DIR = f"{BASE}/07_dnds_selection/tmp_protein_aln"
os.makedirs(ALN_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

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

def back_translate(protein_aln_seq, nt_seq):
    """Maps a gapped protein alignment string back onto its real
    nucleotide sequence, inserting '---' for each protein gap."""
    codon_aln = []
    nt_pos = 0
    for aa in protein_aln_seq:
        if aa == "-":
            codon_aln.append("---")
        else:
            codon_aln.append(nt_seq[nt_pos:nt_pos+3])
            nt_pos += 3
    return "".join(codon_aln)

sco_files = glob.glob(f"{SCO_DIR}/*.fa")
print(f"Processing {len(sco_files)} orthogroups...")

n_success, n_fail = 0, 0
fail_log = []

for i, sco_file in enumerate(sco_files):
    og_name = os.path.basename(sco_file).replace(".fa", "")
    nt_file = f"{NT_DIR}/{og_name}_nt.fa"
    if not os.path.exists(nt_file):
        n_fail += 1
        fail_log.append(f"{og_name}: nucleotide file missing")
        continue

    # Run MAFFT on the existing protein file
    tmp_aln = f"{TMP_DIR}/{og_name}_prot_aln.fa"
    with open(tmp_aln, "w") as out:
        result = subprocess.run(["mafft", "--quiet", sco_file], stdout=out)
    if result.returncode != 0:
        n_fail += 1
        fail_log.append(f"{og_name}: MAFFT failed")
        continue

    protein_aln = read_fasta(tmp_aln)
    nt_seqs_raw = read_fasta(nt_file)
    # nt_file headers are "PROTEINID|GENOME" -- map back to bare protein ID
    nt_by_pid = {h.split("|")[0]: seq for h, seq in nt_seqs_raw.items()}

    codon_records = []
    ok = True
    for pid, aln_seq in protein_aln.items():
        nt_seq = nt_by_pid.get(pid)
        if not nt_seq:
            ok = False
            fail_log.append(f"{og_name}: {pid} nucleotide seq not found for back-translation")
            break
        # Sanity check: ungapped protein length * 3 should roughly match nt length
        ungapped_len = len(aln_seq.replace("-", ""))
        if abs(len(nt_seq) - ungapped_len*3) > 3:  # allow for stop codon
            ok = False
            fail_log.append(f"{og_name}: {pid} length mismatch (protein {ungapped_len}aa vs nt {len(nt_seq)}bp)")
            break
        codon_seq = back_translate(aln_seq, nt_seq)
        codon_records.append((pid, codon_seq))

    if ok:
        with open(f"{ALN_DIR}/{og_name}_codon_aln.fa", "w") as out:
            for pid, seq in codon_records:
                out.write(f">{pid}\n{seq}\n")
        n_success += 1
    else:
        n_fail += 1

    if (i+1) % 500 == 0:
        print(f"  ...{i+1}/{len(sco_files)} processed")

print(f"\nSuccessful codon alignments: {n_success} / {len(sco_files)}")
print(f"Failed: {n_fail}")
if fail_log:
    with open(f"{BASE}/07_dnds_selection/alignment_failures.log", "w") as f:
        f.write("\n".join(fail_log))
    print("First 5 failures:")
    for line in fail_log[:5]:
        print(f"  {line}")
