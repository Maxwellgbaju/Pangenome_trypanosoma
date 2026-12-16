import re, glob, subprocess
BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
FAA = f"{BASE}/01_genomes_annotations/TREU927/TREU927.faa"
IVM = glob.glob(f"{BASE}/01_genomes_annotations/IVM-t1/*.fna")[0]
TARGET, N = "Tb927.4.4440", 10
genes, l2p = [], {}
for line in open(GFF):
    if line.startswith("#"): continue
    c = line.rstrip("\n").split("\t")
    if len(c) < 9: continue
    lt = re.search(r"locus_tag=([^;]+)", c[8])
    if c[2] == "gene" and lt: genes.append((c[0], int(c[3]), int(c[4]), lt.group(1)))
    elif c[2] == "CDS" and lt:
        p = re.search(r"protein_id=([^;]+)", c[8])
        if p: l2p.setdefault(lt.group(1), p.group(1))
chrom = next(g[0] for g in genes if g[3] == TARGET)
cg = sorted([g for g in genes if g[0] == chrom], key=lambda g: g[1])
i = next(k for k, g in enumerate(cg) if g[3] == TARGET)
nb = [g for g in cg[max(0, i-N):i+N+1] if g[3] in l2p]
seqs, name, buf = {}, None, []
for line in open(FAA):
    if line.startswith(">"):
        if name: seqs[name] = "".join(buf)
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
if name: seqs[name] = "".join(buf)
with open("neighbors.faa", "w") as o:
    for g in nb: o.write(f">{g[3]}\n{seqs[l2p[g[3]]]}\n")
out = subprocess.run(f"miniprot -t8 --gff {IVM} neighbors.faa", shell=True, capture_output=True, text=True).stdout
best = {}
for line in out.splitlines():
    c = line.split("\t")
    if len(c) > 8 and c[2] == "mRNA":
        idn = float(re.search(r"Identity=([0-9.]+)", c[8]).group(1)); t = re.search(r"Target=(\S+)", c[8]).group(1)
        if t not in best or idn > best[t][0]: best[t] = (idn, c[0], int(c[3]))
print(f"Neighbors of {TARGET} on {chrom}; IVM-t1 hit of interest: CM010675.1:1,836,263-1,839,991")
print("locus\tTREU927_start\tbest_IVM_hit(chrom:pos)\tidentity")
for g in nb:
    b = best.get(g[3])
    print(f"{g[3]}\t{g[1]}\t" + (f"{b[1]}:{b[2]}\t{b[0]:.3f}" if b else "no_hit\t-"))
near_hits = [t for t, b in best.items() if b[1] == "CM010675.1" and abs(b[2] - 1836263) < 200000]
print(f"\nNeighbors landing within 200 kb of the IVM-t1 hit: {len(near_hits)}/{len(nb)}")
